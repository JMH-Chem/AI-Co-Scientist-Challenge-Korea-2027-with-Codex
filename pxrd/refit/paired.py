"""Evaluate several synthetic recovery methods on exactly the same mixtures."""

import argparse
import json
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

from pxrd.expand import audit
from pxrd.refit.evaluate import equivalent, records
from pxrd.refit.withhold import omit


def evaluate(task):
    target, picks = task
    match = equivalent(target)
    k = len(target)
    ok = {tag: match(tuple(row)) for tag, row in picks.items()}
    first = next(iter(ok.values()))
    totals = Counter(n=1)
    for tag, correct in ok.items():
        totals[tag + "_ok"] = int(correct)
        totals[tag + "_count"] = int(len(picks[tag]) == k)
        totals[tag + "_gain"] = int(correct and not first)
        totals[tag + "_loss"] = int(first and not correct)
    return k, totals


def inputs(manifest, fits, methods, masked, depth=None):
    if manifest.stem not in ("tune", "test"):
        raise ValueError("requires a synthetic evaluation manifest")
    truth = json.loads(manifest.read_text())
    hidden = omit(truth) if masked else [None] * len(truth)
    ids = [f"{manifest.stem}-{i:05}" for i in range(len(truth))]
    logs = records(fits, ids)
    trials = {}
    for tag, path, name in methods:
        if tag in trials:
            raise ValueError("duplicated method label")
        data = records(Path(path), ids)
        if depth is not None:
            if not masked or name != "rows":
                raise ValueError("known-depth comparison requires masked synthetic fits")
            trials[tag] = {
                sid: d["levels"][depth - 1][name]
                for sid, d in data.items()
                if len(d["levels"]) >= depth
            }
        else:
            trials[tag] = {sid: d[name] for sid, d in data.items()}
    for sid, target, masked_row in zip(ids, truth, hidden):
        if depth is not None and len(target) != depth:
            continue
        chosen = {tag: rows[sid] for tag, rows in trials.items()}
        for row in chosen.values():
            if masked_row in row or not row or row not in logs[sid]["shortlist"][len(row) - 1]:
                raise ValueError("illegal candidate")
        yield target, chosen


def main(args):
    totals = {str(n): Counter() for n in (1, 2, 3, 4, "all")}
    tasks = inputs(args.manifest, args.fits, args.arm, args.masked, args.depth)
    with Pool(args.workers, initializer=audit.setup) as workers:
        for k, result in workers.imap_unordered(evaluate, tasks, chunksize=10):
            totals[str(k)].update(result)
            totals["all"].update(result)
    print(json.dumps(totals, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("manifest", type=Path)
    p.add_argument("fits", type=Path, help="union of all shortlisted combinations")
    p.add_argument(
        "--arm", nargs=3, action="append", metavar=("TAG", "PATH", "METHOD"), required=True
    )
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--masked", action="store_true")
    p.add_argument(
        "--depth", type=int, choices=[1, 2, 3, 4], help="synthetic diagnostic at known count only"
    )
    main(p.parse_args())
