"""Separate J REINDEX follow-up to the frozen eight-arm novelty study.

Only compare already frozen outputs. Changes to the main study, its draw, or
the supplementary export invalidate this comparison.
"""

import argparse
import json
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.expand import audit
from pxrd.expand.sparse import INDEX
from pxrd.refit import novelty, transfer

ARMS = {"j": ("WINDOW", "RECONSIDER", "REINDEX")}


def evidence(folder, draw, primary):
    path = folder / "frozen.json"
    if transfer.digest(folder / "draw.sha256") != draw or transfer.digest(path) != primary:
        raise ValueError("wrong draw or primary study")
    original = json.loads(path.read_bytes())
    if original != novelty.registered(folder):
        raise ValueError("primary exports changed")
    extra = transfer.bank_exports(folder / "j", "j", ["REINDEX"])
    return {"draw": draw, "primary": primary, "j": extra}


def evaluate(job):
    groups, counts = novelty.evaluate(job)
    for suffix, key in (("", "exact"), ("-missing", "hidden")):
        a, b = "j-RECONSIDER" + suffix, "j-REINDEX" + suffix
        if a not in counts:
            if suffix and "missing" not in groups:
                continue
            raise ValueError("missing baseline")
        if b not in counts:
            raise ValueError("missing new arm")
        counts[key + "-gain"] = int(counts[b] and not counts[a])
        counts[key + "-loss"] = int(counts[a] and not counts[b])
    return groups, counts


def crosscheck(stats, main):
    if main.keys() != stats.keys():
        raise ValueError("different group membership")
    for label, row in stats.items():
        for key, value in main[label].items():
            if key in ("n", "phases") or key.startswith(("j-WINDOW", "j-RECONSIDER")):
                if key not in row or row[key] != value:
                    raise ValueError("primary counts not reproduced")
        for suffix, key in (("", "exact"), ("-missing", "hidden")):
            before = row["j-RECONSIDER" + suffix]
            after = row["j-REINDEX" + suffix]
            if after - before != row[key + "-gain"] - row[key + "-loss"]:
                raise ValueError("inconsistent paired transitions")


def score(folder, workers, draw, primary, extra, scored):
    path = folder / "reindex.json"
    if transfer.digest(path) != extra or json.loads(path.read_bytes()) != evidence(
        folder, draw, primary
    ):
        raise ValueError("unregistered supplementary comparison")
    transfer.verify_draw(folder, draw)
    summary = folder / "score.json"
    if transfer.digest(summary) != scored:
        raise ValueError("changed primary scores")
    cases = json.loads((folder / "cases.json").read_bytes())
    markers = json.loads((folder / "groups.json").read_bytes())
    novelty.validate(
        cases, [name for name, _ in markers], len(np.memmap("spans.bin", mode="r", dtype=INDEX))
    )
    ids = [novelty.sid(i) for i in range(transfer.SIZE)]
    jobs = transfer.comparison_jobs(folder, cases, markers, ids, ARMS)
    stats = {}
    with Pool(workers, initializer=audit.setup) as pool:
        for groups, counts in pool.imap(evaluate, jobs, chunksize=2):
            for group in groups:
                stats.setdefault(group, Counter()).update(counts)
    crosscheck(stats, json.loads(summary.read_bytes()))
    return stats


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("draw")
    p.add_argument("primary")
    p.add_argument("--workers", type=int, default=1)
    action = p.add_mutually_exclusive_group(required=True)
    action.add_argument("--freeze", action="store_true")
    action.add_argument("--score", nargs=2, metavar=("EXTRA_SHA", "SCORE_SHA"))
    args = p.parse_args()
    if args.freeze:
        data = evidence(args.folder, args.draw, args.primary)
        path = args.folder / "reindex.json"
        with path.open("x") as out:
            json.dump(data, out, indent=2)
        print(transfer.digest(path))
    else:
        result = score(args.folder, args.workers, args.draw, args.primary, *args.score)
        print(json.dumps(result, indent=2))
