"""Index one unknown phase using the residual of predicted public co-phases.

This module is strictly input-only. Even on synthetic scans the selected depth,
held phases and proposed chemical supports all come from fit logs and inputs.
"""

import argparse
import json
import time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from pymatgen.core import Structure
from pymatgen.io.cif import CifWriter

from pxrd.library import SYMBOL
from pxrd.prototypes.cubic import library, search
from pxrd.refit import run
from pxrd.refit.fit import Scan
from pxrd.refit.profile import Shape
from pxrd.refit.select import read
from pxrd.refit.spectral import Spectrum, record_shape


def supports(elements, parent_symbols, replaced):
    """Always cover the full input, also testing shared and light elements."""
    used = frozenset().union(*parent_symbols)
    absent = elements - used
    guesses = [absent, absent | replaced]
    if "O" in used:
        guesses.append(absent | {"O"})
    return list(dict.fromkeys(g for g in guesses if 1 <= len(g) <= 4))


def jobs(info, symbols, elements):
    """Give priority to a poorly fitted lattice, then the least significant phase."""
    rows = tuple(info["rows"])
    if len(elements) <= 4:
        yield (), elements
    if len(rows) < 2:
        return
    preferred = info.get("metric_row", info.get("shifted"))
    order = sorted(range(len(rows)), key=lambda j: (rows[j] != preferred, info["drop"][j], j))
    for j in order:
        parent = rows[:j] + rows[j + 1 :]
        for support in supports(elements, [symbols[r] for r in parent], symbols[rows[j]]):
            yield parent, support


def profile_trials(info, initial, parent):
    primary = record_shape(info) if "alpha" in info else Shape(info["split"], info["width"])
    yield primary
    if not parent:
        split, width, other = initial
        yield Shape(not split, other) if split == primary.split else Shape(split, width)


def worthwhile(info):
    return info["missing"] > 0 or info["dev"] > 8501 * 1.09 or info["positive"] > 8


def choose(fit, fraction):
    """Accept only if excess deviance declines and the improvement is material."""
    if not 0 <= fraction <= 1:
        raise ValueError("invalid fraction")
    if fit["model"] is None:
        return False
    return fit["dev"] - fit["model"]["dev"] > max(120.0, fraction * (fit["dev"] - 8501))


def encode(fit, model, a, parent):
    z, f, cell = model.vectors(a)
    structure = Structure(
        np.frombuffer(cell, "<f8").reshape(3, 3),
        list(z),
        np.frombuffer(f, "<f8").reshape(-1, 3),
    )
    return {
        "parents": parent,
        "dev": float(fit.dev),
        "width": float(fit.shape.width),
        "split": fit.shape.split,
        "height": fit.amplitudes.tolist(),
        "identifier": model.motif.identifier,
        "edge": a,
        "elements": [SYMBOL[n] for n in model.z],
        "cif": str(CifWriter(structure)),
    }


def propose(
    y,
    elements,
    prev,
    picks,
    db,
    finder=search,
    accepted=None,
    revisit=False,
    *,
    preserve_fraction=0.90,
):
    old = prev["levels"][len(picks) - 1]
    if list(picks) != list(old["rows"]) or not picks or len(picks) > 4:
        raise ValueError("expected the chosen public fit")
    record = dict(original=picks, dev=old["dev"], model=None, trials=0)
    if accepted is not None:
        if accepted["original"] != list(picks) or accepted["dev"] != old["dev"]:
            raise ValueError("cannot carry over a different public fit")
        if choose(accepted, preserve_fraction):
            # This file records only the NEW proposals, before confirmation.
            return record
    if not worthwhile(old):
        return record
    symbols = {}
    for r in picks:
        data = db.execute("select numbers from systems where id=?", (int(r) + 1,)).fetchone()
        if not data:
            raise ValueError("unknown public row")
        symbols[r] = frozenset(SYMBOL[i] for i in np.frombuffer(data[0], "<i4"))
        if not symbols[r].issubset(elements):
            raise ValueError("inconsistent elements")
    scan = (Spectrum if "alpha" in old else Scan)(y, db)
    best = old["dev"] - 120.0
    initial_jobs = jobs(old, symbols, elements)
    if revisit:
        from pxrd.prototypes.co_phases import plan

        shape = next(profile_trials(old, prev["initial"], ()))
        done = {(tuple(sorted(r)), frozenset(e)) for r, e in initial_jobs}
        requests = plan(scan, shape, prev, elements, symbols, done)
    else:
        requests = ((r, support, None) for r, support in initial_jobs)
    for parent, support, witness in requests:
        for shape in profile_trials(old, prev["initial"], parent):
            record["trials"] += 1
            trial = finder(scan, parent, shape, support)
            if trial is None or trial[0].dev >= best:
                continue
            best = trial[0].dev
            record["model"] = encode(*trial, parent)
            if witness is not None:
                record["model"]["witness"] = witness
    return record


def worker(i):
    sid = ids[i]
    return sid, propose(
        y[i],
        elements[i],
        logs[sid],
        candidates[sid][method],
        run.db,
        finder,
        prior_choices.get(sid),
        revisit,
        preserve_fraction=preserve_fraction,
    )


def main(args):
    global ids, elements, y, logs, candidates, method, finder, prior_choices, revisit
    global preserve_fraction
    ids, elements, y = run.read(args.inputs)
    logs = read(args.fits)
    candidates = read(args.predictions)
    if set(ids) != logs.keys() or set(ids) != candidates.keys():
        raise ValueError("unmatched observations")
    prior_choices = read(args.preserve) if args.preserve else {}
    if args.preserve and prior_choices.keys() != set(ids):
        raise ValueError("unmatched previous proposals")
    if (args.family in ("shards", "shard_metric")) != bool(args.shards):
        raise ValueError("pass public shard paths only for the shards family")
    method = args.method
    revisit = args.family in ("co_phases", "reanchor")
    preserve_fraction = (
        0.60 if args.family in ("alex", "reanchor", "axis", "interstitial") else 0.90
    )
    analogues = (
        "substitution",
        "exchange",
        "anchor",
        "partners",
        "co_phases",
        "reanchor",
        "orbit",
        "vacancy",
        "interstitial",
    )
    if (args.family in ("public", "anrl", "ordered", "alex", "axis", *analogues)) != (
        args.donors is not None
    ):
        raise ValueError("donor argument does not match proposal family")
    if args.family in analogues:
        from pxrd.prototypes import substitute

        substitute.initialize(args.donors)
        finder = substitute.search
        if args.family == "exchange":
            from pxrd.prototypes import exchange

            finder = exchange.search
        elif args.family == "orbit":
            from pxrd.prototypes import orbit

            finder = orbit.search
        elif args.family == "vacancy":
            from pxrd.prototypes import vacancy

            finder = vacancy.search
        elif args.family == "interstitial":
            from pxrd.prototypes import interstitial

            finder = interstitial.search
        elif args.family in ("anchor", "reanchor"):
            from pxrd.prototypes import anchor

            finder = anchor.search
        elif args.family == "partners":
            from pxrd.prototypes import partners

            partners.initialize()
            finder = partners.search
    elif args.family in ("shards", "shard_metric"):
        from pxrd.prototypes import shards

        shards.initialize(args.shards)
        finder = shards.search
        if args.family == "shard_metric":
            from pxrd.prototypes import shard_metric

            finder = shard_metric.search
    elif args.family == "axis":
        from pxrd.prototypes import cells

        cells.initialize(args.donors)
        finder = cells.search
    elif args.family in ("anrl", "ordered", "alex"):
        from pxrd.prototypes import screen

        screen.initialize(args.donors, ordered=args.family == "ordered", alex=args.family == "alex")
        finder = screen.search
    elif args.family == "public":
        from pxrd.prototypes import decorate

        decorate.initialize(args.donors)
        finder = decorate.search
    elif args.family == "axial":
        from pxrd.prototypes import axial

        axial.library()
        finder = axial.search
    else:
        library()
        finder = search
    start = time.monotonic()
    counts = Counter()
    with args.output.open("x") as out, Pool(args.workers, initializer=run.startup) as pool:
        for j, (name, fit) in enumerate(pool.imap(worker, range(len(ids))), 1):
            print(json.dumps([name, fit], allow_nan=False, separators=(",", ":")), file=out)
            counts.update(
                trials=fit["trials"],
                examined=int(fit["trials"] > 0),
                loose=int(choose(fit, 0.60)),
                strict=int(choose(fit, 0.90)),
            )
            if j in [1, 10, len(ids)] or j % 100 == 0:
                out.flush()
                print(j, dict(counts), round(time.monotonic() - start, 1), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("fits", type=Path)
    p.add_argument("predictions", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--method", default="gated")
    p.add_argument(
        "--family",
        choices=(
            "cubic",
            "axial",
            "public",
            "anrl",
            "alex",
            "axis",
            "ordered",
            "substitution",
            "exchange",
            "anchor",
            "partners",
            "orbit",
            "vacancy",
            "interstitial",
            "co_phases",
            "reanchor",
            "shards",
            "shard_metric",
        ),
        default="cubic",
    )
    p.add_argument("--donors", type=Path)
    p.add_argument("--shards", type=Path, nargs="+")
    p.add_argument("--preserve", type=Path, help="skip already accepted cases")
    main(p.parse_args())
