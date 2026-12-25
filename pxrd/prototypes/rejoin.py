"""Condition public co-phase selection on an already generated crystal.

The generated CIF itself is immutable. Alternative public rows are witnessed
by this observation's earlier, input-only catalogue search. An accepted
WINDOW crystal cannot be replaced by a different generated crystal.
"""

import argparse
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np

from pxrd.library import SYMBOL
from pxrd.prototypes.co_phases import validate, witnesses
from pxrd.prototypes.complete import choose
from pxrd.prototypes.confirm import incumbent, indexed, setup, uncertainty
from pxrd.prototypes.freeze import merge
from pxrd.prototypes.window import FRACTION, outside, strong
from pxrd.refit import run
from pxrd.refit.fit import positive
from pxrd.refit.flexible import Response, prior
from pxrd.refit.select import read


def options(log, model, elements, symbols):
    """At least one co-phase, no more than three, covering exactly the input."""
    initial = tuple(sorted(model["parents"]))
    generated = frozenset(model["elements"])
    if not generated or not generated <= elements:
        raise ValueError("generated element mismatch")
    output = {}
    for group in witnesses(log):
        for k in (len(group), len(group) - 1):
            if not 1 <= k <= 3:
                continue
            for parents in combinations(group, k):
                if (
                    parents != initial
                    and generated.union(*(symbols[r] for r in parents)) == elements
                ):
                    output.setdefault(parents, group)
    return output


def shortlist(scan, shape, proposals):
    """Rank the public co-phases jointly with the fixed generated column."""
    if not proposals:
        return []
    rows = [-1, *sorted(set().union(*proposals))]
    columns = dict(zip(rows, scan.full.project(scan.design(rows, shape)), strict=True))
    by_depth = defaultdict(list)
    for group in proposals:
        design = np.stack([columns[i] for i in (-1, *group)])
        coeff = positive(design, scan.whiten)
        if coeff.min() <= 0:
            continue
        reduction = float(coeff @ (design @ scan.whiten))
        by_depth[len(group)].append((-reduction, group))
    return [g for k in sorted(by_depth) for _, g in sorted(by_depth[k])[:2]]


def tested(scan, old, new, old_variance, new_variance, penalty):
    """Require a material fit change even without the most favorable window."""
    var = np.maximum((old.mean + new.mean) / 2, 0.3 / scan.counts) / scan.counts
    var += (old_variance + new_variance) / 2
    total, rest = outside(((scan.y - old.mean) ** 2 - (scan.y - new.mean) ** 2) / var)
    if total - penalty <= 120 or rest - penalty <= 40:
        return None
    return dict(stressed=total, outside=rest)


def cost(fit):
    return float(fit.dev + prior(fit.shape))


def compare(y, db, log, original, model, proposals, public, stats):
    if not proposals:
        return []
    scan = setup(y, db)
    fixed = indexed(scan, model)
    if not fixed.active:
        return []
    h = Response(model["split"], model["width"])
    penalty = float(model.get("penalty", 0.0))
    answers = []
    for group in shortlist(scan, fixed.shape, proposals):
        stats["tested"] += 1
        trial = scan.polish((-1, *group), h, steps=4)
        end = cost(trial)
        if (
            not trial.active
            or end + penalty > len(y) * 1.09
            or cost(fixed) - end <= 120
            or not strong(public["cost"], end, penalty)
            or not strong(original["dev"], trial.dev, penalty)
        ):
            continue
        noise = uncertainty(scan, trial)
        change = tested(scan, fixed, trial, uncertainty(scan, fixed), noise, 0.0)
        evidence = tested(scan, public["fit"], trial, public["variance"], noise, penalty)
        if not change or not evidence:
            continue
        candidate = dict(
            model,
            dev=float(trial.dev),
            parents=list(group),
            witness=list(proposals[group]),
            height=trial.amplitudes.tolist(),
        )
        validate(candidate, original["original"], log)
        evidence.update(old=public["cost"], new=end, penalty=penalty)
        change.update(old=cost(fixed), new=end)
        result = dict(original, model=candidate, confirmation=evidence, rejoin=change)
        answers.append((end + penalty, result))
    return answers


def propose(y, elements, db, log, window, challengers):
    merge([window, *challengers])
    level = log["levels"][len(window["original"]) - 1]
    if window["original"] != level["rows"] or window["dev"] != level["dev"]:
        raise ValueError("different baseline record")
    active = choose(window, FRACTION)
    if active:
        candidates = [window["model"]]
    else:
        candidates = [row["model"] for row in challengers if choose(row, 0.20)]
    stats = Counter()
    if not candidates:
        return window, stats
    symbols = {}
    for row in sorted(set().union(*witnesses(log))):
        item = db.execute("select numbers from systems where id=?", (row + 1,)).fetchone()
        if not item:
            raise ValueError("unknown public co-phase")
        symbol = frozenset(SYMBOL[i] for i in np.frombuffer(item[0], "<i4"))
        if not symbol or not symbol <= elements:
            raise ValueError("public element mismatch")
        symbols[row] = symbol
    public = None
    solutions = []
    for model in candidates:
        validate(model, window["original"], log)
        alternatives = options(log, model, elements, symbols)
        if not alternatives:
            continue
        if public is None:
            scan = setup(y, db)
            fit = incumbent(scan, level)
            public = dict(fit=fit, variance=uncertainty(scan, fit), cost=cost(fit))
        stats["models"] += 1
        solutions.extend(compare(y, db, log, window, model, alternatives, public, stats))
    if not solutions:
        return window, stats
    result = min(solutions, key=lambda pair: pair[0])[1]
    if not choose(result, FRACTION) or (
        active and window["model"]["cif"] != result["model"]["cif"]
    ):
        raise ValueError("invalid new selection")
    stats["replaced" if active else "added"] += 1
    return result, stats


def main(args):
    ids, elements, y = run.read(args.inputs)
    logs, primary, *more = map(read, [args.fits, args.window, *args.challengers])
    keys = set(ids)
    if len(ids) != len(keys) or any(x.keys() != keys for x in [logs, primary, *more]):
        raise ValueError("different observations")
    run.startup()
    totals = Counter()
    with args.output.open("x") as out:
        for i, key in enumerate(ids):
            entry, stats = propose(
                y[i], elements[i], run.db, logs[key], primary[key], [b[key] for b in more]
            )
            print(json.dumps([key, entry], allow_nan=False, separators=(",", ":")), file=out)
            totals.update(stats)
            if (i + 1) % 200 == 0 or i + 1 == len(ids):
                print(i + 1, dict(totals), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("inputs", "fits", "window", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("challengers", type=Path, nargs=4)
    main(p.parse_args())
