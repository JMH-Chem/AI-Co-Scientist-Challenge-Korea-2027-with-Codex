"""Extract anonymized conventional cells from four pinned public collections.

The inputs are the original catalogue and a binary synthetic exclusion mask.
Only normalized cells, site types, positions and aggregate counts survive.
"""

import argparse
import hashlib
import heapq
import json
import sqlite3
import time
from collections import Counter, defaultdict
from contextlib import closing
from functools import partial
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import spglib
from pymatgen.core import Lattice

from pxrd.library import decode
from pxrd.prototypes import variants
from pxrd.prototypes.alexandria import reduced
from pxrd.prototypes.encyclopedia import family

DB = "d7b2aced3523277afb76153927046acc57a89335da4662380f44a59eab4c8129"
MASK = "2cd16b543e0bdc9778b5a1aad92c5b22a6c098cb11db9b67bc67d94893003718"
DIGEST = "ba8c1f96d41fce5b82bf70ecb5e286fe719cf9cd079842c0b9aa34067b70f6bf"
COUNT = 3_983_209
ROWS = {"mp23": 81_286, "mp": 65_899, "oqmd": 627_204, "aflow": 284_209}
LIMIT = 32
SYMPREC = 0.01


def order(i):
    return int.from_bytes(hashlib.sha256(f"pxrd-wyckoff-{i}".encode()).digest()[:16], "big")


def retain(heap, priority, data):
    """Keep the same 32 rows regardless of worker scheduling."""
    entry = -priority, data
    if len(heap) < LIMIT:
        heapq.heappush(heap, entry)
    elif priority < -heap[0][0]:
        heapq.heapreplace(heap, entry)


def describe(row, *, symprec=SYMPREC, monoclinic=False):
    numbers, positions, cell = decode(row)
    if not 1 <= len(numbers) <= 64 or not 1 <= len(set(numbers)) <= 4:
        return "size"
    if len(positions) != len(numbers) or not np.all(np.isfinite(positions)):
        raise ValueError("corrupt site list")
    frac = (positions @ np.linalg.inv(cell)) % 1
    info = spglib.get_symmetry_dataset((cell, frac, numbers), symprec=symprec)
    if info is None:
        return "symmetry"
    sg = int(info.number)
    if not (3 <= sg <= 15 if monoclinic else 16 <= sg <= 194):
        return "other_system"
    a, x, sites = info.std_lattice, info.std_positions % 1, info.std_types
    if (
        not 1 <= len(sites) <= 48
        or reduced(sites) != reduced(numbers)
        or set(sites) != set(numbers)
    ):
        return "standard"
    volume = float(np.linalg.det(a))
    if not 1 < volume / len(sites) < 200 or not np.isfinite(x).all():
        return "geometry"
    by_type = defaultdict(list)
    for i in np.unique(info.equivalent_atoms):
        by_type[int(numbers[i])].append(info.wyckoffs[i])
    # Tie equal orbit strings by the first site of the standardized cell.
    sequence = list(dict.fromkeys(map(int, sites)))
    letters = {z: "".join(sorted(by_type[z])) for z in sequence}
    sequence.sort(key=letters.get)
    code = {z: i for i, z in enumerate(sequence)}
    labels = bytes(code[int(z)] for z in sites)
    key = sg, len(sites), tuple(letters[z] for z in sequence)
    metric = np.ascontiguousarray(a / volume ** (1 / 3), "<f8")
    # Representatives are checked for close sites before geometric selection.
    return key, (metric.tobytes(), np.asarray(x, "<f8").tobytes(), labels, volume)


def choose(key, heap, stats):
    sg, n, letters = key
    items = []
    for negative, (cell, coords, sites, volume) in heap:
        matrix = np.frombuffer(cell, "<f8").reshape(3, 3)
        xyz = np.frombuffer(coords, "<f8").reshape(n, 3)
        if len(sites) != len(xyz) or set(sites) != set(range(len(letters))):
            raise ValueError("invalid normalized basis")
        if n > 1:
            d = Lattice(matrix).get_all_distances(xyz, xyz)
            np.fill_diagonal(d, np.inf)
            if d.min() * np.cbrt(volume) < 0.5:
                stats["close"] += 1
                continue
        geom = dict(family=family(sg), cell=matrix.tolist(), frac=xyz.tolist(), sites=list(sites))
        items.append((-negative, np.log(np.linalg.norm(matrix, axis=1)), geom))
    if items:
        for _, _, model in variants.diverse(items):
            yield model


def eligible(db, mask, counts, omitted):
    cursor = db.execute(
        "SELECT id,source,numbers,positions,cell FROM systems "
        "WHERE source IN (?,?,?,?) ORDER BY id",
        tuple(ROWS),
    )
    for i, source, *row in cursor:
        counts[source] += 1
        if not mask[i - 1]:
            omitted[source] += 1
            continue
        yield i, row


def classify(task, *, monoclinic=False):
    i, row = task
    outcome = describe(row, monoclinic=monoclinic)
    if isinstance(outcome, str):
        return outcome
    key, data = outcome
    return key, order(i), data


def representative(model, i, *, monoclinic=False):
    if monoclinic:
        from pxrd.prototypes import mono_sources

        if model["family"] != "oblique":
            raise ValueError("expected monoclinic geometry")
        changed = mono_sources.condition(model)
        mono_sources.metric(changed["cell"])
        fields = {k: changed[k] for k in ("family", "cell", "frac", "sites")}
        return dict(fields, identifier=f"inclined-{i:06}")
    return dict(model, identifier=f"wyckoff-{i:06}")


def extract(db_path, mask_path, output, workers, *, monoclinic=False):
    start = time.monotonic()
    if workers < 1 or output.exists():
        raise ValueError("expected positive worker count and new output")
    with db_path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != DB:
            raise ValueError("unexpected structure bank")
    raw = mask_path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != MASK:
        raise ValueError("unexpected donor mask")
    mask = np.unpackbits(np.frombuffer(raw, "u1"))
    if mask[COUNT:].any() or int(mask.sum()) != COUNT - 26000:
        raise ValueError("bad donor population")
    selected, counts, omitted, stats = defaultdict(list), Counter(), Counter(), Counter()
    uri = db_path.resolve().as_uri() + "?mode=ro&immutable=1"
    # Pool's task feeder reads the cursor on its own thread. No concurrent
    # writes and no sharing of the connection with the forked workers.
    with (
        Pool(workers) as pool,
        closing(sqlite3.connect(uri, uri=True, check_same_thread=False)) as db,
    ):
        jobs = eligible(db, mask, counts, omitted)
        classify_row = partial(classify, monoclinic=monoclinic)
        for j, record in enumerate(pool.imap(classify_row, jobs, chunksize=100), 1):
            if isinstance(record, str):
                stats[record] += 1
            else:
                key, priority, data = record
                retain(selected[key], priority, data)
                stats["usable"] += 1
            if j % 25000 == 0:
                print(j, len(selected), dict(stats), round(time.monotonic() - start, 1), flush=True)
    if counts != ROWS or stats.total() + omitted.total() != sum(ROWS.values()):
        raise ValueError("incomplete catalogue pass")
    models = []
    retained = sum(map(len, selected.values()))
    for key, heap in sorted(selected.items()):
        for model in choose(key, heap, stats):
            models.append(representative(model, len(models), monoclinic=monoclinic))
    if not models:
        raise ValueError("empty collection")
    summary = dict(
        database=DB,
        mask=MASK,
        rows=counts,
        omitted=omitted,
        stats=stats,
        groups=len(selected),
        retained=retained,
        eligible=len(models),
        capacity=LIMIT,
        symprec=SYMPREC,
        minimum=variants.MINIMUM,
        limit=variants.LIMIT,
        counts=Counter(m["family"] + str(len(set(m["sites"]))) for m in models),
    )
    data = json.dumps(
        dict(summary=summary, models=models), allow_nan=False, separators=(",", ":")
    ).encode()
    with output.open("xb") as out:
        out.write(data)
    print(summary, hashlib.sha256(data).hexdigest(), flush=True)


def read(path, pin, *, monoclinic=False):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != pin:
        raise ValueError("changed Wyckoff geometry")
    doc = json.loads(data)
    meta, models = doc["summary"], doc["models"]
    prefix = "inclined" if monoclinic else "wyckoff"
    if (
        meta["database"] != DB
        or meta["mask"] != MASK
        or meta["rows"] != ROWS
        or meta["capacity"] != LIMIT
        or meta["symprec"] != SYMPREC
        or meta["limit"] != variants.LIMIT
        or meta["minimum"] != variants.MINIMUM
        or not models
        or len(models) != meta["eligible"]
        or any(
            set(m) != {"family", "cell", "frac", "sites", "identifier"}
            or m["identifier"] != f"{prefix}-{i:06}"
            or m["family"] not in (("oblique",) if monoclinic else ("ortho", "axial"))
            for i, m in enumerate(models)
        )
        or Counter(m["family"] + str(len(set(m["sites"]))) for m in models) != meta["counts"]
    ):
        raise ValueError("inconsistent Wyckoff selection")
    return models


def libraries(path, pin):
    return variants.blocks(read(path, pin))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("bank", type=Path)
    p.add_argument("mask", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--monoclinic", action="store_true", help="select only space groups 3-15")
    args = p.parse_args()
    extract(args.bank, args.mask, args.output, args.workers, monoclinic=args.monoclinic)
