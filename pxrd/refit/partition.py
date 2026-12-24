"""Separate anonymous public structure families before simulating any scans."""

import argparse
import hashlib
import json
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.library import connect
from pxrd.search.manifest import partition, prototype

SEED = 20261226
SIZES = dict(train=6000, tune=1200, test=1200)


def init_worker():
    global db
    db = connect()


def classify(row):
    record = db.execute(
        "select numbers,positions,cell from systems where id=?", (int(row) + 1,)
    ).fetchone()
    if not 1 <= len(record[0]) // 4 <= 120:
        return None
    return prototype(record)


def bucket(group):
    index = partition(group)
    return "train" if index < 5 else ("tune" if index == 5 else "test")


def arrange(rows, size, rng):
    if size % 6 or len(rows) != size * 2:
        raise ValueError("require multiples of six and two structures per scan on average")
    seq = rng.permutation(rows).tolist()
    layout = rng.permutation(np.tile([1, 1, 1, 2, 3, 4], size // 6))
    cuts = np.cumsum(layout)
    return [sorted(seq[b - k : b]) for b, k in zip(cuts, layout)]


def draw(out, workers, sizes=SIZES, seed=SEED):
    from pxrd.expand.sparse import SparseBank

    bank = SparseBank()
    rng = np.random.default_rng(seed)
    groups = json.loads(Path("chemistry.json").read_text())
    length = np.array(list(map(len, groups)))[bank.groups]
    # Broaden representation beyond the very frequent ternary derivatives.
    # Neither validation cases nor their observed intensities enter this draw.
    order = rng.permutation(len(bank.spans))
    keep = (bank.spans[:, 1] > 0) & (length <= 6)
    keep &= (length != 3) | (rng.random(len(order)) < 0.36)
    order = order[keep[order]]
    rows = {name: [] for name in sizes}
    seen = Counter()
    out.mkdir(parents=True, exist_ok=False)
    with Pool(workers, initializer=init_worker) as workers:
        for index, group in zip(order, workers.imap(classify, order, chunksize=64)):
            if group is None:
                continue
            name = bucket(group)
            if len(rows[name]) >= 2 * sizes[name] or seen[group] >= max(1, sizes[name] // 30):
                continue
            rows[name].append(int(index))
            seen[group] += 1
            if all(len(rows[s]) == 2 * count for s, count in sizes.items()):
                break
    if len(set().union(*rows.values())) != 2 * sum(sizes.values()):
        raise RuntimeError("insufficient distinct structures")
    for name, size in sizes.items():
        path = out / (name + ".json")
        scans = arrange(rows[name], size, rng)
        data = json.dumps(scans, separators=(",", ":")).encode()
        path.write_bytes(data)
        print(
            name,
            size,
            "groups",
            sum(bucket(g) == name for g in seen),
            "arity",
            np.bincount(length[rows[name]]).tolist(),
            hashlib.sha256(data).hexdigest(),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    draw(args.destination, args.workers)
