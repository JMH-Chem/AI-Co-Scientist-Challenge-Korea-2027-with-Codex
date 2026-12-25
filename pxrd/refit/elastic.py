"""Adjust at most one reciprocal metric of a trial mixture when residuals are large."""

import argparse
import json
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.expand.sparse import load_refit
from pxrd.refit import metric, run
from pxrd.refit.fit import Scan
from pxrd.refit.profile import Shape
from pxrd.refit.rank import details
from pxrd.refit.rescue import closures, needs_search
from pxrd.refit.retrieve import Catalogue
from pxrd.refit.select import read, valid
from pxrd.refit.spectral import Spectrum, record_shape
from pxrd.refit.strain import Conditional


def directions(level):
    """Try the previously shifted phase first, followed by the weakest ones."""
    rows = level["rows"]
    options = np.argsort(level["drop"], kind="stable").tolist()
    if "shifted" in level:
        j = rows.index(level["shifted"])
        options = [j] + [v for v in options if v != j]
    return [tuple(r for j, r in enumerate(rows) if j != idx) for idx in options[:2]]


def best_for_depth(scan, cat, level, cap):
    shape = record_shape(level) if "alpha" in level else Shape(level["split"], level["width"])
    best = None
    for parent in directions(level):
        co = Conditional(scan, parent, shape)
        ids = closures(cat, parent)
        if not len(ids):
            continue
        candidates = co.guesses(cat, ids, max(8, cap))
        # Reconsider the incumbent at its best known scale as well as the
        # strongest local challengers. Do not vary two cells simultaneously.
        if "shifted" not in level or level["shifted"] not in parent:
            row = next(r for r in level["rows"] if r not in parent)
            if row in ids:
                scale = level.get("scale", 0)
                candidates.insert(0, (co.gain(scan.bragg(row), scale), row, scale))
        seen = set()
        for _, row, epsilon in candidates:
            if row in seen or len(seen) >= cap:
                continue
            seen.add(row)
            model = metric.load_metric(scan.db, row)
            if model is None or not len(model.peaks) or len(model.peaks) > 2500:
                continue
            params = metric.optimize(co, model, epsilon)
            if np.linalg.norm(params[1:]) < 2e-5:
                continue
            result = metric.fit(co, row, model, params)
            if not result.active:
                continue
            cost = result.dev + metric.regularization(params) + 35 * (len(params) - 1)
            if best is None or cost < best[0]:
                best = cost, result, row, model, params
    if best is None or best[0] + 80 >= level["dev"]:
        return None
    _, result, row, model, params = best
    cat.learn(result.rows)
    entry = details(scan, cat, result, None)
    entry.update(
        wls=result.rows,
        alternatives=level["alternatives"],
        metric_row=row,
        metric=params.tolist(),
        principal=model.principal(params).tolist(),
        previous_dev=level["dev"],
    )
    return entry


def improve(scan, cat, q, cap, first_only=False):
    levels = q["levels"]
    cat.learn(sorted({row for level in levels for row in level["rows"]}))
    for j in valid(levels):
        if first_only and j != 0:
            continue
        level = levels[j]
        if level["dev"] < 8501 * 1.07 and level["positive"] <= 7.0:
            continue
        replacement = best_for_depth(scan, cat, level, cap)
        if replacement is None:
            continue
        levels[j] = replacement
        row = list(replacement["rows"])
        if row not in q["shortlist"][j]:
            q["shortlist"][j].append(row)
    return q


def worker(i):
    sid = ids[i]
    q = logs[sid]
    if not needs_search(q):
        return sid, q
    idx = catalogue[i]
    if excluded is not None:
        idx = idx[idx != excluded[i]]
    cat = Catalogue(bank, idx, catalogue.sets(i, idx, bank), elements[i])
    cls = Spectrum if any("alpha" in v for v in q["levels"]) else Scan
    return sid, improve(cls(observed[i], run.db), cat, q, flags.cap, flags.first)


def main(args):
    global ids, elements, observed, excluded, catalogue, logs, flags, bank
    flags = args
    ids, elements, observed = run.read(args.inputs)
    logs = read(args.source)
    if logs.keys() != set(ids):
        raise ValueError("incorrect input manifest")
    excluded = None
    indices = list(range(len(ids)))
    if args.omit:
        from pxrd.refit.withhold import omit

        name = args.inputs.name
        if name not in ("tune", "test") or ids != [f"{name}-{j:05}" for j in indices]:
            raise ValueError("synthetic benchmark only")
        truth = json.loads(args.inputs.with_suffix(".json").read_text())
        excluded = omit(truth)
        if args.first:
            # This pilot measures performance at known depth 1. All other
            # cases are copied unchanged and never counted as pilot outcomes.
            indices = [i for i in indices if len(truth[i]) == 1]
    elif args.first:
        raise ValueError("first-depth diagnostic requires a synthetic omission run")
    _, _, catalogue, bank = load_refit(elements)
    start = time.monotonic()
    with args.output.open("x") as f, Pool(args.workers, initializer=run.startup) as pool:
        changed = 0
        for n, (sid, q) in enumerate(pool.imap(worker, indices), 1):
            changed += any("metric_row" in v for v in q["levels"])
            print(json.dumps([sid, q], allow_nan=False, separators=(",", ":")), file=f)
            if n in (1, 10, len(indices)) or n % 50 == 0:
                f.flush()
                print(n, changed, round(time.monotonic() - start, 1), flush=True)
        if args.first:
            chosen = set(indices)
            for i, sid in enumerate(ids):
                if i not in chosen:
                    print(json.dumps([sid, logs[sid]], separators=(",", ":")), file=f)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--cap", type=int, default=4)
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--omit", action="store_true")
    p.add_argument("--first", action="store_true")
    main(p.parse_args())
