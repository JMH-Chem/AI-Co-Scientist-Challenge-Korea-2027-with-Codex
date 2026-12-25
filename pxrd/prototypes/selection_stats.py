"""Check a sealed input-only trace against a single masked synthetic draw."""

import argparse
import gzip
import json
from collections import Counter
from contextlib import closing
from pathlib import Path

from pymatgen.core import Structure

from pxrd.library import connect, get_structure
from pxrd.prototypes import motif_reach, selection_trace
from pxrd.prototypes.parent_coverage import FROZEN
from pxrd.refit.lineup import digest
from pxrd.refit.select import read
from pxrd.refit.withhold import omit

STAGES = ("broad", "narrow", "fitted", "finalists")
TRUTH = Path("split/tune.json")
FILE = Path("overlap-selection-trace.jsonl.gz")


def matched(target, basis):
    if isinstance(basis, str):
        candidate = Structure.from_str(basis, fmt="cif")
    else:
        numbers, coords, cell = basis
        if motif_reach.formula(numbers) != motif_reach.formula(target.atomic_numbers):
            return False
        candidate = Structure(cell, numbers, coords)
    return motif_reach.MATCHER.fit(target, candidate)


def classify(before, stages, *, winner, absolute, relative, accepted):
    if set(stages) != set(STAGES):
        raise ValueError("missing stage")
    if stages["narrow"] and not stages["broad"]:
        raise ValueError("compressed collection not in original list")
    if accepted != (absolute and relative) or ((absolute or relative) and winner is None):
        raise ValueError("inconsistent absolute and relative gates")
    counts = Counter(n=1, previous=int(before), **{k: int(v) for k, v in stages.items()})
    for key, active in (
        ("public", winner is not None),
        ("absolute", absolute),
        ("relative", relative),
        ("veto", relative and not absolute),
        ("accepted", accepted),
    ):
        if active:
            counts[key + "_n"] += 1
            counts[key + "_hit"] += int(winner)
            counts[key + "_gain"] += int(winner and not before)
            counts[key + "_loss"] += int(before and not winner)
    return counts


def sealed(path, pin, ids):
    if digest(path) != pin:
        raise ValueError("wrong trace digest")
    with gzip.open(path) as records:
        for expected in ids:
            key, _ = json.loads(records.readline())
            if key != expected:
                raise ValueError("inconsistent trace alignment")
        if json.loads(records.readline()) != ["verified", selection_trace.OUTPUT] or records.read():
            raise ValueError("unverified or trailing predictions")


def report(pin):
    ids = [f"tune-{i:05}" for i in range(1200)]
    sealed(FILE, pin, ids)
    path = Path(selection_trace.SOURCE)
    if digest(path) != selection_trace.PINNED[str(path)] or digest(TRUTH) != FROZEN[str(TRUTH)]:
        raise ValueError("unexpected baseline or synthetic targets")
    base = read(path)
    cases = json.loads(TRUTH.read_bytes())
    if list(base) != ids or len(cases) != len(ids):
        raise ValueError("inconsistent synthetic targets")
    groups = {key: Counter() for key in ("all", "other_parents", "correct", "incorrect")}
    with closing(connect()) as db, gzip.open(FILE) as records:
        for name, rows, hidden in zip(ids, cases, omit(cases), strict=True):
            sid, trace = json.loads(records.readline())
            if sid != name or hidden not in rows:
                raise ValueError("inconsistent hidden draw")
            if trace is None:
                continue
            previous = base[name]["model"]
            if hidden in previous["parents"] or hidden in previous.get("witness", ()):
                raise ValueError("a held-out row appeared in prediction")
            exact = sorted(previous["parents"]) == sorted(set(rows) - {hidden})
            target = get_structure(db, hidden + 1)
            before = matched(target, previous["cif"])
            stages = {s: any(matched(target, basis) for basis in trace[s]) for s in STAGES}
            winner = matched(target, trace["winner"]) if "winner" in trace else None
            counts = classify(
                before,
                stages,
                winner=winner,
                absolute=trace.get("absolute", False),
                relative=trace.get("relative", False),
                accepted=trace.get("accepted", False),
            )
            group = ("correct" if before else "incorrect") if exact else "other_parents"
            groups[group].update(counts)
            groups["all"].update(counts)
    if groups["all"]["n"] != 145 or groups["all"]["accepted_n"] != 1:
        raise ValueError("unexpected size of the masked trial")
    return groups


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sha256")
    print(json.dumps(report(parser.parse_args().sha256), sort_keys=True))
