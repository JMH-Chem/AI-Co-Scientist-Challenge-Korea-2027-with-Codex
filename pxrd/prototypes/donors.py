"""Build a compact anonymous prototype collection from independent public sources.

Omit the union of all synthetic structures before drawing donors. No validation
labels, detector signals, observed chemical supports or substitution rankings
enter the representative selection.
"""

import argparse
import hashlib
import json
import time
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import spglib

from pxrd.library import connect, decode

SEED = 20410619
OTHER_SEED = 20489117


def init():
    global db
    db = connect()


def describe(record):
    numbers, xyz, lattice = decode(record)
    if len(numbers) > 64 or not 1 <= len(set(numbers)) <= 4:
        return None
    frac = (xyz @ np.linalg.inv(lattice)) % 1
    group = spglib.get_symmetry_dataset((lattice, frac, numbers), symprec=0.04)
    if group is None or len(group.std_types) > 48:
        return None
    z = group.std_types
    labels = sorted(
        {k for k in z},
        key=lambda k: (
            sum(z == k),
            sorted(letter for n, letter in zip(numbers, group.wyckoffs) if n == k),
            k,
        ),
    )
    mapping = {a: i for i, a in enumerate(labels)}
    sites = np.array([mapping[k] for k in z])
    letters = tuple(
        "".join(sorted(c for a, c in zip(numbers, group.wyckoffs) if a == k)) for k in labels
    )
    key = (int(group.number), len(z), letters)
    cell = group.std_lattice
    x = group.std_positions % 1
    v = abs(np.linalg.det(cell))
    metric = cell @ cell.T / v ** (2 / 3)
    fingerprint = metric[np.triu_indices(3)]
    if len(x) > 1:
        offsets = x[:, None] - x
        radius = np.linalg.norm((offsets - np.rint(offsets)) @ cell, axis=2) / v ** (1 / 3)
        d = np.sort(radius[np.triu_indices(len(x), k=1)])
        fingerprint = np.r_[fingerprint, d[np.linspace(0, len(d) - 1, 12, dtype=int)]]
    # Save normalized shapes only. No atom numbers, original volumes or IDs
    # survive in the exported library.
    data = (cell / v ** (1 / 3), x, sites)
    return key, fingerprint, data


def task(i):
    row = db.execute("select numbers,positions,cell from systems where id=?", (i,)).fetchone()
    return describe(row)


def representative(items):
    points = np.array([p for p, _ in items])
    delta = points - np.median(points, axis=0)
    winner = np.argmin(np.sum(delta * delta, axis=1))
    return items[int(winner)][1]


def blocked(manifests):
    omit = set()
    for file in manifests:
        if file.stem not in ("train", "tune", "test"):
            raise ValueError("expected a synthetic split manifest")
        for mixture in json.loads(file.read_bytes()):
            if not 1 <= len(mixture) <= 4 or not all(
                isinstance(v, int) and v >= 0 for v in mixture
            ):
                raise ValueError("expected synthetic public row indices")
            omit.update(v + 1 for v in mixture)
    return omit


def build(args):
    start = time.monotonic()
    excluded = blocked(args.exclude)
    focus = args.source == "aflow"
    seed = SEED if focus else OTHER_SEED
    with connect() as source:
        if not focus and source.execute("select count(*) from systems").fetchone() != (3_983_209,):
            raise ValueError("sample donors from the original public bank")
        ids = [
            key
            for (key,) in source.execute(
                "select id from systems where (source='aflow')=? order by id", (int(focus),)
            )
            if key not in excluded
        ]
    if len(ids) < args.size or args.size < args.minimum or args.minimum < 2:
        raise ValueError("insufficient public donors")
    chosen = np.random.default_rng(seed).choice(ids, size=args.size, replace=False).tolist()
    if excluded.intersection(chosen):
        raise ValueError("split exclusion failed")
    groups = defaultdict(list)
    counts = Counter()
    with Pool(args.workers, initializer=init) as workers:
        for step, item in enumerate(workers.imap(task, chosen, chunksize=32), 1):
            if item is None:
                counts["unassigned"] += 1
                continue
            key, vector, model = item
            groups[key].append((vector, model))
            if step % 10000 == 0:
                print(step, len(groups), round(time.monotonic() - start, 1), flush=True)
    result = []
    for key, records in sorted(groups.items(), key=lambda p: (-len(p[1]), p[0])):
        if len(records) < args.minimum:
            continue
        sg, n, sites = key
        cell, coords, labels = representative(records)
        family = (
            "cubic"
            if sg >= 195
            else ("axial" if sg >= 75 else ("ortho" if sg >= 16 else "oblique"))
        )
        counts[family] += 1
        slug = f"{sg}-{n}-" + "-".join(sites)
        result.append(
            dict(
                identifier=slug,
                family=family,
                size=len(records),
                cell=cell.tolist(),
                frac=coords.tolist(),
                sites=labels.tolist(),
            )
        )
    summary = dict(
        source=args.source,
        seed=seed,
        size=args.size,
        minimum=args.minimum,
        available=len(ids),
        eligible=sum(x["size"] for x in result),
        groups=len(groups),
        counts=dict(counts),
    )
    blob = json.dumps(
        dict(summary=summary, models=result), allow_nan=False, separators=(",", ":")
    ).encode()
    with args.output.open("xb") as f:
        f.write(blob)
    print(summary, hashlib.sha256(blob).hexdigest(), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--exclude", type=Path, nargs="+", required=True)
    p.add_argument("--size", type=int, default=75000)
    p.add_argument("--source", choices=("aflow", "other"), default="aflow")
    p.add_argument("--minimum", type=int, default=45)
    p.add_argument("--workers", type=int, default=2)
    build(p.parse_args())
