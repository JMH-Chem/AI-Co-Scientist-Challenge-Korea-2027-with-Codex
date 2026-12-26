"""Element-pair contact distributions from a fixed subsample of the masked public bank.

A structure contributes one minimum distance per present pair, including
periodic images of the same atom. No diffraction data enter these summaries.
"""

import argparse
import hashlib
import json
import math
import sqlite3
import time
from array import array
from collections import Counter, defaultdict
from contextlib import closing
from pathlib import Path

import numpy as np
import spglib
from pymatgen.core import Lattice

from pxrd.library import SYMBOL, decode
from pxrd.prototypes import wyckoff

DIGEST = "926813a753d5606789c2e09d2a26da0bd3e70f61a5a3e96d93fa8ad47eac98b5"
MINIMUM = 24
FLOOR = 0.05
LIMIT = 25.0


def chosen(index):
    return hashlib.sha256(f"pxrd-contact-{index}".encode("ascii")).digest()[0] < 32


def measure(z, frac, cell):
    """Return minimum distances keyed by (number of species, Z1, Z2)."""
    z = np.asarray(z)
    if (
        z.ndim != 1
        or z.dtype.kind not in "iu"
        or not 1 <= len(z) <= 64
        or not np.all((z > 0) & (z < len(SYMBOL)))
        or np.shape(frac) != (len(z), 3)
        or np.shape(cell) != (3, 3)
        or not np.all(np.isfinite(frac))
        or not np.all(np.isfinite(cell))
    ):
        raise ValueError("invalid site data")
    labels, indices = np.unique(z, return_inverse=True)
    n = len(labels)
    if n > 4:
        raise ValueError("too many species")
    reduced = spglib.niggli_reduce(cell, eps=1.0e-8)
    if reduced is None:
        return None
    # Each site has a periodic copy at the shortest lattice translation.
    matrix = Lattice(cell).get_all_distances(frac, frac)
    np.fill_diagonal(matrix, np.linalg.norm(reduced, axis=1).min())
    if not np.isfinite(matrix).all() or matrix.min() < 0.5:
        return None
    values = np.full((n, n), np.inf)
    a = indices.ravel()
    np.minimum.at(values, (a[:, None], a[None, :]), matrix)
    return {
        (n, int(z1), int(labels[j])): float(min(values[i, j], values[j, i]))
        for i, z1 in enumerate(labels)
        for j in range(i, n)
    }


def collect(db, mask, *, progress=False):
    """Use only rows left in the public mask, before the one-in-eight sample."""
    groups = defaultdict(lambda: array("d"))
    counts = Counter()
    start = time.monotonic()
    cursor = db.execute("SELECT id,numbers,positions,cell FROM systems ORDER BY id")
    for i, *row in cursor:
        counts["rows"] += 1
        if counts["rows"] != i or i > len(mask):
            raise ValueError("non-contiguous row IDs")
        if not mask[i - 1]:
            counts["masked"] += 1
            continue
        if not chosen(i):
            continue
        counts["sampled"] += 1
        if progress and counts["sampled"] % 25000 == 0:
            print(counts["sampled"], len(groups), round(time.monotonic() - start, 1), flush=True)
        z, coords, cell = decode(row)
        if not 1 <= len(z) <= 64 or len(set(z)) > 4:
            counts["size"] += 1
            continue
        values = measure(z, coords @ np.linalg.inv(cell) % 1.0, cell)
        if values is None:
            counts["geometry"] += 1
            continue
        counts["accepted"] += 1
        counts["pairs"] += len(values)
        for key, value in values.items():
            groups[key].append(math.log(value))
    if counts["rows"] != len(mask):
        raise ValueError("truncated public bank")
    return groups, counts


def summarize(groups):
    for key, raw in sorted(groups.items()):
        if len(raw) < MINIMUM:
            continue
        values = np.asarray(raw, dtype=float)
        if not np.all(np.isfinite(values)):
            raise ValueError("invalid log distance")
        center = float(np.median(values))
        mad = float(np.median(np.abs(values - center)))
        yield [*key, len(values), center, mad]


def extract(bank, mask_path, output):
    if output.exists() or output.is_symlink():
        raise ValueError("supply a fresh file")
    with bank.open("rb") as data:
        if hashlib.file_digest(data, "sha256").hexdigest() != wyckoff.DB:
            raise ValueError("unexpected public bank")
    raw = mask_path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != wyckoff.MASK:
        raise ValueError("unexpected donor mask")
    mask = np.unpackbits(np.frombuffer(raw, "u1"))
    if mask[wyckoff.COUNT :].any() or int(mask.sum()) != wyckoff.COUNT - 26000:
        raise ValueError("bad donor population")
    uri = bank.resolve().as_uri() + "?mode=ro&immutable=1"
    with closing(sqlite3.connect(uri, uri=True)) as db:
        groups, counts = collect(db, mask[: wyckoff.COUNT], progress=True)
    summary = list(summarize(groups))
    counts.update(seen=len(groups), retained=len(summary))
    report = dict(bank=wyckoff.DB, mask=wyckoff.MASK, counts=counts, groups=summary)
    with output.open("x") as out:
        print(json.dumps(report, sort_keys=True, allow_nan=False, separators=(",", ":")), file=out)
    print(dict(counts), hashlib.sha256(output.read_bytes()).hexdigest(), flush=True)


def read(path, pin):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != pin:
        raise ValueError("unregistered distance table")
    report = json.loads(raw)
    groups = {}
    for n, a, b, count, center, mad in report["groups"]:
        if (
            (n, a, b) in groups
            or not all(type(k) is int for k in (n, a, b, count))
            or not 1 <= n <= 4
            or not 1 <= a <= b < len(SYMBOL)
            or (n == 1 and a != b)
            or count < MINIMUM
            or not math.isfinite(center)
            or not math.isfinite(mad)
            or mad < 0
        ):
            raise ValueError("invalid contact statistic")
        groups[n, a, b] = center, max(FLOOR, 1.4826 * mad)
    if (
        not groups
        or report["bank"] != wyckoff.DB
        or report["mask"] != wyckoff.MASK
        or report["counts"]["rows"] != wyckoff.COUNT
        or report["counts"]["masked"] != 26000
        or report["counts"]["retained"] != len(groups)
    ):
        raise ValueError("inconsistent table provenance")
    return groups


def compare(original, proposed, groups):
    if set(original.atomic_numbers) != set(proposed.atomic_numbers):
        raise ValueError("cannot compare different element sets")
    pairs = [
        measure(s.atomic_numbers, s.frac_coords, s.lattice.matrix) for s in (original, proposed)
    ]
    if None in pairs:
        return None
    old, new = pairs
    if old.keys() != new.keys():
        raise ValueError("pair mismatch")
    shared = sorted(old.keys() & groups.keys())
    if not shared:
        return None

    def cost(distances):
        terms = []
        for key in shared:
            center, scale = groups[key]
            z = (math.log(distances[key]) - center) / scale
            terms.append(min(LIMIT, z * z))
        return math.fsum(terms) / len(terms)

    return dict(used=len(shared), available=len(old), old=cost(old), new=cost(new))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("bank", "mask", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    extract(args.bank, args.mask, args.output)
