"""Draw public synthetic training rows without opening validation cases or labels."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import spglib

from pxrd.expand.sparse import SparseBank
from pxrd.library import connect, decode


def prototype(record):
    """Approximate anonymous type by space group and occupied Wyckoff orbits."""
    z, xyz, cell = decode(record)
    dataset = spglib.get_symmetry_dataset((cell, xyz @ np.linalg.inv(cell), z), symprec=0.1)
    if dataset is None:
        return None
    orbits = np.unique(dataset.equivalent_atoms)
    return (int(dataset.number), tuple(sorted(dataset.wyckoffs[i] for i in orbits)))


def partition(group):
    token = json.dumps(group, separators=(",", ":")).encode()
    return int.from_bytes(hashlib.sha256(token).digest()[:8], "big") % 7


def generate(size, seed):
    if size < 1 or not Path("expanded.db").is_file():
        raise ValueError("need a positive training size and expanded.db")
    bank = SparseBank()
    db = connect()
    rng = np.random.default_rng(seed)
    rows, row, groups = [], [], set()
    try:
        for i in rng.permutation(len(bank.groups)):
            if not bank.spans[i, 1]:
                continue
            key = int(i) + 1
            record = db.execute(
                "select numbers,positions,cell from systems where id=?", (key,)
            ).fetchone()
            group = prototype(record)
            # Reserve buckets 5 and 6 for future tuning and independent synthetic checks.
            if group is None or partition(group) >= 5:
                continue
            groups.add(group)
            row.append(key)
            if len(row) == 3 + len(rows) % 2:
                rows.append(sorted(row))
                row = []
                if len(rows) == size:
                    print("synthetic scans / anonymous groups", size, len(groups))
                    return rows
    finally:
        db.close()
    raise ValueError("insufficient distinct training structures")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--size", type=int, default=1200)
    parser.add_argument("--seed", type=int, default=20261225)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = json.dumps(generate(args.size, args.seed), separators=(",", ":")).encode()
    with args.output.open("xb") as out:
        out.write(data)
    print("training manifest SHA-256", hashlib.sha256(data).hexdigest())
