"""Repeat RM on the inputs for which exact count recovery changes the scale."""

import argparse
import json
from multiprocessing import Pool
from pathlib import Path

from pxrd.expand.sparse import load
from pxrd.refit import elastic, rescue, run
from pxrd.refit.fit import Scan
from pxrd.refit.quantize import revise
from pxrd.refit.rank import rerank
from pxrd.refit.retrieve import Catalogue
from pxrd.refit.select import read
from pxrd.refit.spectral import Instrument, Spectrum


def reprocess(y, cat, scale, width=16):
    scan = Scan(y, run.db, count_scale=scale)
    q = run.solve(scan, cat, width=width, retain=True)
    if q["initial"][0]:
        scan = Spectrum(y, run.db, count_scale=scale)
        q["levels"] = rerank(scan, cat, q["shortlist"], Instrument(True, q["initial"][1]))
        q["precise"] = len(scan.peaks)
    # Convert tuples to lists exactly as in the file-based RM pipeline.
    q = json.loads(json.dumps(q, allow_nan=False))
    if rescue.needs_search(q):
        q = rescue.rescue(scan, cat, q, cap=10)
    if rescue.needs_search(q):
        q = elastic.improve(scan, cat, q, cap=5)
    return json.loads(json.dumps(q, allow_nan=False))


def task(job):
    i, scale = job
    group = pool[i]
    cat = Catalogue(bank, group, pool.sets(i, group, bank), elements[i])
    return ids[i], reprocess(y[i], cat, scale)


def main(args):
    global ids, y, elements, pool, bank
    names, syms, observed = run.read(args.inputs)
    logs = read(args.fits)
    if set(names) != logs.keys():
        raise ValueError("different observations")
    jobs = []
    for i, sid in enumerate(names):
        old = logs[sid]["counts"]
        updated = revise(observed[i], old)
        if updated != old:
            jobs.append((i, old if args.control else updated))
    print("unchanged", len(names) - len(jobs), "reanalyzed", len(jobs), flush=True)
    changed = 0
    if jobs:
        ids, elements, y = zip(*[(names[i], syms[i], observed[i]) for i, _ in jobs])
        _, _, pool, bank = load(elements)
        with Pool(args.workers, initializer=run.startup) as workers:
            for sid, candidate in workers.imap(task, enumerate(scale for _, scale in jobs)):
                same = candidate == logs[sid]
                if args.control and not same:
                    changed_fields = [k for k in candidate if candidate[k] != logs[sid].get(k)]
                    raise ValueError(f"replayed fit differs in {changed_fields}")
                changed += int(not same)
                logs[sid] = candidate
    print("changed records", changed)
    if args.control:
        return
    with args.output.open("x") as f:
        for sid in names:
            print(json.dumps([sid, logs[sid]], separators=(",", ":"), allow_nan=False), file=f)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("fits", type=Path, help="existing RM search log on this bank")
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--output", type=Path)
    action.add_argument("--control", action="store_true", help="replay the old scale and verify")
    parser.add_argument("--workers", type=int, default=2)
    main(parser.parse_args())
