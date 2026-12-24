"""Synthetic-only missing-source stress: remove a single public row before retrieval."""

import argparse
import json
import time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.expand import audit
from pxrd.expand.sparse import load
from pxrd.refit import run
from pxrd.refit.evaluate import equivalent, formula, records
from pxrd.refit.fit import Scan
from pxrd.refit.retrieve import Catalogue

SEED = 20261228


def omit(manifest):
    # Independently randomize the omitted component. This mask is confined
    # to the synthetic benchmark; the solver sees only ordinary eligible rows.
    rng = np.random.default_rng(SEED)
    return [int(rng.choice(rows)) for rows in manifest]


def solve(i):
    idx = catalogue[i]
    mask = idx != excluded[i]
    if np.sum(mask) != len(idx) - 1:
        raise ValueError("omission must remove precisely one structure")
    idx = idx[mask]
    cat = Catalogue(bank, idx, catalogue.sets(i, idx, bank), elements[i])
    return ids[i], run.solve(Scan(observations[i], run.db), cat, retain=True)


def alternate(task):
    target, excluded_row, rec, selected, *prefix = task
    limit = prefix[0] if prefix else None
    matches = equivalent(target)
    k = len(target)
    layer = rec["shortlist"][k - 1] if len(rec["shortlist"]) >= k else []
    if any(excluded_row in r for a in rec["shortlist"] for r in a):
        raise ValueError("held-out row returned")
    kept = any(matches(tuple(r)) for r in layer)
    # A single removed row may have equivalent public replacements. All
    # original peers remain available. Allow reassignment for repeated formulas.
    present = kept
    if not present:
        ratio = formula(excluded_row)
        fixed = [r for r in target if formula(r) != ratio]
        same = [r for r in target if formula(r) == ratio]
        keys = [
            int(key) - 1
            for key, _ in audit.candidates(ratio)
            if key - 1 != excluded_row and (limit is None or key <= limit)
        ]
        if len(same) == 1:
            present = any(matches(tuple([*fixed, key])) for key in keys)
        elif len(keys) >= len(same):
            from pxrd.coverage import distinct_match

            choices = []
            for r in same:
                hit = []
                for key in keys:
                    if key == r or audit.matcher.fit(audit.parse(r + 1), audit.parse(key + 1)):
                        hit.append(key)
                        if len(hit) >= len(same):
                            break
                choices.append(hit)
            present = distinct_match(choices)
    total = Counter(n=1, present=int(present), kept=int(kept))
    for name, row in selected.items():
        if excluded_row in row:
            raise ValueError("masked row selected")
        total[name + "_count"] = int(len(row) == k)
        total[name + "_covered_count"] = int(len(row) == k and present)
        total[name + "_hit"] = int(matches(tuple(row)))
    return k, total


def main(args):
    global ids, elements, observations, bank, catalogue, excluded
    labels = json.loads((args.directory / (args.name + ".json")).read_text())
    ids, elements, observations = run.read(args.directory / args.name)
    if ids != [f"{args.name}-{i:05}" for i in range(len(labels))]:
        raise ValueError("synthetic manifests only")
    excluded = omit(labels)
    if args.audit:
        selected = records(args.audit, ids)
        recs = records(args.output, ids)
        tasks = (
            (target, r, recs[sid], selected[sid]) for target, r, sid in zip(labels, excluded, ids)
        )
        result = {str(k): Counter() for k in (1, 2, 3, 4, "all")}
        with Pool(args.workers, initializer=audit.setup) as workers:
            for n, stats in workers.imap_unordered(alternate, tasks, chunksize=4):
                result[str(n)].update(stats)
                result["all"].update(stats)
        print(json.dumps(result, indent=2))
        return
    _, _, catalogue, bank = load(elements)
    start = time.monotonic()
    with args.output.open("x") as f, Pool(args.workers, initializer=run.startup) as workers:
        for n, row in enumerate(workers.imap(solve, range(len(ids))), 1):
            print(json.dumps(row, allow_nan=False, separators=(",", ":")), file=f)
            if n % 100 == 0 or n in (1, 10, len(ids)):
                f.flush()
                print(n, round(time.monotonic() - start, 2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("name", choices=("train", "tune", "test"))
    parser.add_argument("output", type=Path)
    parser.add_argument("--audit", type=Path, help="audit a completed synthetic prediction log")
    parser.add_argument("--workers", type=int, default=4)
    main(parser.parse_args())
