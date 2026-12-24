"""Synthetic transfer with one entire source absent from the search database.

Draw in the extended database, search in the original one, and use the
extension again only for generating signals and checking structure matches.
"""

import argparse
import hashlib
import json
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.expand import audit
from pxrd.expand.sparse import SparseBank
from pxrd.library import connect
from pxrd.refit.evaluate import records
from pxrd.refit.partition import bucket, classify, init_worker
from pxrd.refit.withhold import alternate

BASE = 3983209
TOTAL = 4294225
SIZE = 600
SEED = 20301015


def validate(truth, base):
    rows = [r for group in truth for r in group]
    if len(rows) != len(set(rows)) or min(rows) < 0:
        raise ValueError("a synthetic structure is repeated")
    if any(sum(r >= base for r in group) != 1 for group in truth):
        raise ValueError("each observation needs exactly one new source phase")


def draw(rows, excluded, count, limit, jobs):
    groups = Counter()
    result = {"tune": [], "test": []}
    with Pool(jobs, initializer=init_worker) as pool:
        for row, group in zip(rows, pool.imap(classify, rows, chunksize=24)):
            if group is None or row in excluded or groups[group] >= limit:
                continue
            split = bucket(group)
            if split not in result or len(result[split]) >= count:
                continue
            result[split].append(int(row))
            groups[group] += 1
            if min(map(len, result.values())) == count:
                break
    if min(map(len, result.values())) != count:
        raise RuntimeError("insufficient distinct held-out families")
    print("groups", dict(Counter(bucket(g) for g in groups)), flush=True)
    return result


def prepare(original, folder, jobs):
    prior = set()
    for name in ("train", "tune", "test"):
        data = json.loads((original / f"{name}.json").read_text())
        prior.update(row for group in data for row in group)
    database = connect()
    if database.execute(
        "select count(*),sum(source='aflow1') from systems where id>?", (BASE,)
    ).fetchone() != (TOTAL - BASE, TOTAL - BASE):
        raise ValueError("expected a prefix-preserving CFID-AFLOW-1 extension")
    database.close()
    bank = SparseBank()
    if len(bank.spans) != TOTAL:
        raise ValueError("incorrect sparse file")
    rng = np.random.default_rng(SEED)
    chemistry = json.loads(Path("chemistry.json").read_text())
    length = np.array(list(map(len, chemistry)))[bank.groups]
    keep = (length <= 6) & (bank.spans[:, 1] > 0)
    old_order = rng.permutation(np.flatnonzero(keep[:BASE]))
    new_order = rng.permutation(np.flatnonzero(keep[BASE:]) + BASE)
    new = draw(new_order, prior, SIZE, 18, jobs)
    old = draw(old_order, prior, SIZE, 16, jobs)
    folder.mkdir(exist_ok=False)
    for name in ("tune", "test"):
        counts = rng.permutation(np.tile([1, 1, 1, 2, 3, 4], SIZE // 6))
        present = iter(rng.permutation(old[name]).tolist())
        extra = rng.permutation(new[name]).tolist()
        truth = [
            sorted([row] + [next(present) for _ in range(n - 1)]) for row, n in zip(extra, counts)
        ]
        validate(truth, BASE)
        dest = folder / (name + ".json")
        dest.write_text(json.dumps(truth, separators=(",", ":")))
        print(name, len(truth), hashlib.sha256(dest.read_bytes()).hexdigest(), flush=True)


def tasks(truth, data, predictions, limit):
    validate(truth, limit)
    for target, item, pred in zip(truth, data, predictions):
        if any(row >= limit for layer in item["shortlist"] for group in layer for row in group):
            raise ValueError("hidden source entered retrieval")
        for choice in pred.values():
            if not choice or choice not in item["shortlist"][len(choice) - 1]:
                raise ValueError("predictions outside the original bank")
        yield target, max(target), item, pred, limit


def report(manifest, log, proposals, jobs):
    if manifest.stem not in {"tune", "test"}:
        raise ValueError("synthetic catalogue shift evaluation only")
    truth = json.loads(manifest.read_text())
    ids = [f"{manifest.stem}-{i:05}" for i in range(len(truth))]
    fits = records(log, ids)
    predictions = records(proposals, ids)
    todo = tasks(truth, [fits[i] for i in ids], [predictions[i] for i in ids], BASE)
    stats = {str(k): Counter() for k in [1, 2, 3, 4, "all"]}
    with Pool(jobs, initializer=audit.setup) as pool:
        for n, row in pool.imap_unordered(alternate, todo, chunksize=5):
            stats[str(n)].update(row)
            stats["all"].update(row)
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    s = p.add_mutually_exclusive_group(required=True)
    s.add_argument("--draw", nargs=2, type=Path, metavar=("PRIOR", "OUTPUT"))
    s.add_argument("--audit", nargs=3, type=Path, metavar=("MANIFEST", "FITS", "PREDICTIONS"))
    p.add_argument("--workers", type=int, default=2)
    args = p.parse_args()
    if args.draw:
        prepare(*args.draw, args.workers)
    else:
        report(*args.audit, args.workers)
