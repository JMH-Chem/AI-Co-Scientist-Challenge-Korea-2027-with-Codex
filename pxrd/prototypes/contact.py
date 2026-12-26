"""Test a paired contact-distance veto on one diffraction-selected site edit.

Public-only decisions and generated element sets are immutable. Construct the
diffraction control once and offer exactly its winner to the distance check.
"""

import argparse
import json
import time
from pathlib import Path

from pymatgen.core import Structure

from pxrd.prototypes import contact_stats, coupled, edit, joint
from pxrd.refit import run
from pxrd.refit.select import read

OPERATIONS = ("add", "remove", "replace", "pair")


def proposals(atom, symbols, fixed, scan, fit):
    support = set(atom.atomic_numbers)
    if support | fixed != symbols:
        raise ValueError("inconsistent measured element set")
    # Require exact support even for elements shared with a co-phase.
    for kind, model in edit.candidates(atom, support, set()):
        if kind not in OPERATIONS[:3] or set(model.numbers) != support:
            raise ValueError("inconsistent single edit")
        yield kind, model
    for kind, model in coupled.proposals(atom, support, set(), scan, fit):
        if kind != "pair" or set(model.numbers) != support:
            raise ValueError("inconsistent double edit")
        yield kind, model


def structure(model):
    atom = Structure.from_str(model["cif"], fmt="cif")
    if not atom.is_ordered or set(atom.symbol_set) != set(model["elements"]):
        raise ValueError("changed support in serialized phase")
    return atom


def decide(old, control, table):
    before, after = old["model"], control["model"]
    joint.assert_same_support(before, after)
    score = contact_stats.compare(structure(before), structure(after), table)
    if score is None:
        return old, "unavailable"
    if score["new"] > score["old"]:
        return old, "vetoed"
    return dict(control, contact=score), "replaced"


def propose(y, elements, db, log, baseline, table):
    winner, stats = edit.propose(y, elements, db, log, baseline, generator=proposals)
    if winner is baseline:
        return baseline, baseline, stats
    if stats["edited"] != 1 or sum(stats["selected_" + kind] for kind in OPERATIONS) != 1:
        raise ValueError("single winner required")
    control = coupled.verify(y, db, log, baseline, winner)
    if control is None:
        stats["rejected_bands"] += 1
        return baseline, baseline, stats
    stats["control"] += 1
    final, decision = decide(baseline, control, table)
    stats[decision] += 1
    return control, final, stats


def main(args):
    from collections import Counter

    table = contact_stats.read(args.table, args.pin)
    ids, elements, data = run.read(args.inputs)
    fits, previous = read(args.fits), read(args.baseline)
    if (
        not ids
        or len(set(ids)) != len(ids)
        or set(ids) != fits.keys()
        or set(ids) != previous.keys()
    ):
        raise ValueError("unmatched observations")
    if any(p.exists() or p.is_symlink() for p in (args.control, args.output)):
        raise ValueError("expected fresh output files")
    start = time.monotonic()
    totals = Counter()
    run.startup()
    with args.control.open("x") as raw, args.output.open("x") as final:
        for i, sid in enumerate(ids):
            control, proposal, stats = propose(
                data[i], elements[i], run.db, fits[sid], previous[sid], table
            )
            totals.update(stats)
            for out, entry in ((raw, control), (final, proposal)):
                print(json.dumps([sid, entry], allow_nan=False, separators=(",", ":")), file=out)
            if i + 1 in (1, 10, len(ids)) or (i + 1) % 100 == 0:
                raw.flush()
                final.flush()
                print(i + 1, dict(totals), round(time.monotonic() - start, 1), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("inputs", "fits", "baseline", "table", "control", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("pin")
    main(parser.parse_args())
