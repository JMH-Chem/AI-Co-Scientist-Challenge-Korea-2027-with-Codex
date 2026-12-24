"""Count anonymous structure types in a fixed sample of the public catalogue.

Only the original catalogue enters this statistic. No scans, partitions,
simulator settings, source labels, or prediction files are used.
"""

import argparse
import hashlib
import json
import time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.library import connect
from pxrd.search.manifest import prototype

BASE = 3_983_209
SEED = 20450814
SIZE = 100_000


def type_key(db, row):
    record = db.execute(
        "select numbers,positions,cell from systems where id=?", (int(row) + 1,)
    ).fetchone()
    if not record:
        raise KeyError(row)
    kind = prototype(record)
    if kind is None:
        return None
    space_group, letters = kind
    return f"{space_group}/" + "".join(letters)


def start():
    global database
    database = connect()


def task(row):
    return type_key(database, row)


def draw(path, workers):
    db = connect()
    if db.execute("select count(*) from systems").fetchone() != (BASE,):
        raise ValueError("use the original public catalogue")
    db.close()
    values = np.sort(np.random.default_rng(SEED).choice(BASE, size=SIZE, replace=False))
    started = time.monotonic()
    counts = Counter()
    with Pool(workers, initializer=start) as process:
        for n, key in enumerate(process.imap(task, values.tolist(), chunksize=64), 1):
            counts[key] += 1
            if n % 10000 == 0:
                print(n, len(counts), round(time.monotonic() - started, 1), flush=True)
    data = dict(
        base=BASE,
        size=SIZE,
        seed=SEED,
        missing=counts.pop(None, 0),
        counts=counts,
        sample_hash=hashlib.sha256(values.astype("<i8").tobytes()).hexdigest(),
    )
    blob = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    with path.open("xb") as file:
        file.write(blob)
    print("anonymous types", len(counts), "unsupported", data["missing"])
    print("frequency SHA-256", hashlib.sha256(blob).hexdigest())


def distribution(path):
    data = json.loads(path.read_bytes())
    if (data["base"], data["size"], data["seed"]) != (BASE, SIZE, SEED):
        raise ValueError("incompatible reference catalogue")
    counts = data["counts"]
    if min(counts.values()) < 1 or sum(counts.values()) + data["missing"] != SIZE:
        raise ValueError("invalid frequencies")
    return counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    draw(args.output, args.workers)
