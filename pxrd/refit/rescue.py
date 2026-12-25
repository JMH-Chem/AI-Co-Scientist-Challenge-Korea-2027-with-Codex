"""Replace at most one phase by a similar public cell with a different lattice scale."""

import argparse
import json
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.expand.sparse import load_refit
from pxrd.refit import run
from pxrd.refit.fit import Scan
from pxrd.refit.profile import Shape
from pxrd.refit.rank import details
from pxrd.refit.retrieve import Catalogue
from pxrd.refit.select import read, valid
from pxrd.refit.strain import Conditional


def needs_search(record):
    levels = record["levels"]
    best = min((levels[j] for j in valid(levels)), key=lambda q: q["dev"])
    return best["dev"] > 8501 * 1.09 or best["positive"] > 8 or best["missing"] > 0


def subsets(levels, k):
    if k == 1:
        return [()]
    parents = set()
    for j, level in enumerate(levels):
        if j + 1 < k - 1:
            continue
        row = level["rows"]
        if len(row) == k:
            for r in range(k):
                parents.add(tuple(row[:r] + row[r + 1 :]))
        else:
            rank = np.argsort(-np.asarray(level["drop"]), kind="stable")
            parents.add(tuple(sorted(row[i] for i in rank[: k - 1])))
    return sorted(parents)


def closures(cat, parents):
    missing = cat.elements.difference(*(cat.symbols[r] for r in parents))
    ix = cat.ids[cat.sets.coverage(missing) == len(missing)] if missing else cat.ids
    if parents:
        ix = ix[~np.isin(ix, parents)]
    return ix


def one_depth(cat, scan, record, k, cap):
    levels = record["levels"]
    old = levels[k - 1]
    winner = None
    shapes = [Shape(old["split"], old["width"])]
    if "alpha" in old:
        from pxrd.refit.spectral import record_shape

        shapes = [record_shape(old)]
    if k == 1:
        primary, _, alternative = record["initial"]
        shapes.append(Shape(not primary, alternative))
    for parent in subsets(levels, k):
        ids = closures(cat, parent)
        if not len(ids):
            continue
        for shape in shapes:
            co = Conditional(scan, parent, shape)
            options = co.guesses(cat, ids, cap)
            for _, r, eps in options[:3]:
                trial = co.fit(r, eps)
                if not trial.active:
                    continue
                # Prefer cells requiring a smaller correction if fit quality
                # is otherwise indistinguishable. No structure is modified.
                cost = trial.dev + 3.0 * (eps / 0.01) ** 2
                if winner is None or cost < winner[0]:
                    winner = (cost, trial, r, eps)
    if winner is None:
        return None
    cost, fitted, row, scale = winner
    if cost + 80 >= old["dev"] and not old["missing"]:
        return None
    cat.learn(fitted.rows)
    item = details(scan, cat, fitted, None)
    item.update(
        wls=fitted.rows,
        alternatives=old["alternatives"],
        shifted=row,
        scale=float(scale),
        previous_dev=old["dev"],
    )
    return item


def rescue(scan, cat, record, cap):
    cat.learn(sorted({r for item in record["levels"] for r in item["rows"]}))
    new = []
    for k, level in enumerate(record["levels"], 1):
        item = one_depth(cat, scan, record, k, cap)
        if item:
            row = list(item["rows"])
            if row not in record["shortlist"][k - 1]:
                record["shortlist"][k - 1].append(row)
        new.append(item or level)
    record["levels"] = new
    return record


def task(i):
    sid = ids[i]
    record = source[sid]
    if not needs_search(record):
        return sid, record
    idx = pool[i]
    if excluded is not None:
        idx = idx[idx != excluded[i]]
    cat = Catalogue(bank, idx, pool.sets(i, idx, bank), elements[i])
    scan_type = Scan
    if any("alpha" in v for v in record["levels"]):
        from pxrd.refit.spectral import Spectrum

        scan_type = Spectrum
    return sid, rescue(scan_type(y[i], run.db), cat, record, capacity)


def main(args):
    global ids, elements, y, bank, pool, source, capacity, excluded
    capacity = args.cap
    ids, elements, y = run.read(args.inputs)
    source = read(args.records)
    if set(ids) != set(source):
        raise ValueError("inputs and fit log must match")
    excluded = None
    if args.omit:
        from pxrd.refit.withhold import omit

        manifest = args.inputs.with_suffix(".json")
        label = manifest.stem
        if label not in {"train", "tune", "test"} or ids != [
            f"{label}-{j:05}" for j in range(len(ids))
        ]:
            raise ValueError("test masks are for synthetic experiments only")
        excluded = omit(json.loads(manifest.read_text()))
    _, _, pool, bank = load_refit(elements)
    total = sum(needs_search(q) for q in source.values())
    print("queries requiring rescue", total, flush=True)
    start = time.monotonic()
    with args.output.open("x") as f, Pool(args.workers, initializer=run.startup) as processes:
        changed = 0
        for n, row in enumerate(processes.imap(task, range(len(ids))), 1):
            changed += any("shifted" in item for item in row[1]["levels"])
            print(json.dumps(row, allow_nan=False, separators=(",", ":")), file=f)
            if n % 100 == 0 or n in [1, 10, 50, len(ids)]:
                f.flush()
                print(n, changed, round(time.monotonic() - start, 2), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("records", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--cap", type=int, default=10)
    p.add_argument("--omit", action="store_true")
    main(p.parse_args())
