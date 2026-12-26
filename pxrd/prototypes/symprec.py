"""Restore approximate symmetry in a second, fixed collection of anonymized cells.

No observation, mixture or trial outcome is supplied to the extractor.
Rows excluded by the synthetic donor mask are dropped before standardization.
"""

import argparse
import hashlib
import heapq
import json
import sqlite3
import time
from collections import Counter, defaultdict
from contextlib import closing
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.prototypes import variants, wyckoff
from pxrd.refit.lineup import digest

DIGEST = "c0fe81199537d2d2c6bbaa818ea4ebc22f9287dc042f545b1f8dfdc3f5f89302"
TOLERANCE = 0.10
LIMIT = 32000
ROWS = {"alex": 2_433_635, "pbe": 337_911}
SOURCES = {
    f"{name}{index:02}": name
    for name, count in (("alex", 30), ("pbe", 58))
    for index in range(count)
}


def eligible(db, mask, counts, omitted):
    cursor = db.execute(
        "SELECT id,source,numbers,positions,cell FROM systems "
        "WHERE source GLOB 'alex[0-9][0-9]' OR source GLOB 'pbe[0-9][0-9]' ORDER BY id"
    )
    for i, source, *row in cursor:
        name = SOURCES[source]
        counts[name] += 1
        if not mask[i - 1]:
            omitted[name] += 1
            continue
        yield i, row


def classify(task):
    i, row = task
    outcome = wyckoff.describe(row, symprec=TOLERANCE)
    if isinstance(outcome, str):
        return outcome
    key, data = outcome
    return key, wyckoff.order(i), data


def candidates(selected, stats):
    # Drain each completed group so the memory for sketches can be reused.
    for key in sorted(selected):
        group = selected.pop(key)
        encoded = json.dumps(key, ensure_ascii=True, separators=(",", ":")).encode()
        priority = hashlib.sha256(encoded).digest()
        for rank, model in enumerate(wyckoff.choose(key, group, stats)):
            stats["available"] += 1
            yield rank, priority, key, model


def compact(entries, limit):
    if limit <= 0:
        raise ValueError("empty capacity")
    result = []
    for j, (_, _, _, model) in enumerate(heapq.nsmallest(limit, entries, key=lambda row: row[:3])):
        result.append(dict(model, identifier=f"symprec-{j:06}"))
    return result


def metadata():
    return dict(
        database=wyckoff.DB,
        mask=wyckoff.MASK,
        rows=ROWS,
        capacity=wyckoff.LIMIT,
        symprec=TOLERANCE,
        minimum=variants.MINIMUM,
        limit=variants.LIMIT,
        cap=LIMIT,
    )


def distribution(models):
    return Counter(m["family"] + str(len(set(m["sites"]))) for m in models)


def extract(bank, mask_path, output, workers):
    if workers < 1 or output.exists():
        raise ValueError("expected positive worker count and fresh output")
    start = time.monotonic()
    if digest(bank) != wyckoff.DB or digest(mask_path) != wyckoff.MASK:
        raise ValueError("unexpected catalogue or exclusion mask")
    mask = np.unpackbits(np.frombuffer(mask_path.read_bytes(), "u1"))
    if mask[wyckoff.COUNT :].any() or int(mask.sum()) != wyckoff.COUNT - 26000:
        raise ValueError("incorrect exclusion mask")
    uri = bank.resolve().as_uri() + "?mode=ro&immutable=1"
    selected, counts, omitted, stats = defaultdict(list), Counter(), Counter(), Counter()
    with (
        Pool(workers) as pool,
        closing(sqlite3.connect(uri, uri=True, check_same_thread=False)) as db,
    ):
        jobs = eligible(db, mask, counts, omitted)
        for j, outcome in enumerate(pool.imap(classify, jobs, chunksize=100), 1):
            if isinstance(outcome, str):
                stats[outcome] += 1
            else:
                key, priority, data = outcome
                wyckoff.retain(selected[key], priority, data)
                stats["usable"] += 1
            if j == 100 or j % 25000 == 0:
                print(j, len(selected), dict(stats), round(time.monotonic() - start, 1), flush=True)
    if counts != ROWS or stats.total() + omitted.total() != sum(ROWS.values()):
        raise ValueError("incomplete catalogue pass")
    summary = dict(
        **metadata(),
        omitted=omitted,
        groups=len(selected),
        retained=sum(map(len, selected.values())),
    )
    print("aggregating", summary, flush=True)
    models = compact(candidates(selected, stats), LIMIT)
    if not models:
        raise ValueError("empty public geometry library")
    summary.update(stats=stats, eligible=len(models), counts=distribution(models))
    with output.open("x") as out:
        json.dump(dict(summary=summary, models=models), out, allow_nan=False, separators=(",", ":"))
    print(summary, digest(output), flush=True)


def read(path, pin):
    if digest(path) != pin:
        raise ValueError("changed public library")
    doc = json.loads(path.read_bytes())
    info, models = doc["summary"], doc["models"]
    if (
        any(info[k] != v for k, v in metadata().items())
        or not models
        or len(models) != min(info["stats"]["available"], LIMIT)
        or info["eligible"] != len(models)
        or any(
            set(m) != {"family", "cell", "frac", "sites", "identifier"}
            or m["identifier"] != f"symprec-{i:06}"
            for i, m in enumerate(models)
        )
        or distribution(models) != info["counts"]
    ):
        raise ValueError("inconsistent geometry selection")
    return models


def libraries(path, pin):
    return variants.blocks(read(path, pin))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("bank", "mask", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    extract(args.bank, args.mask, args.output, args.workers)
