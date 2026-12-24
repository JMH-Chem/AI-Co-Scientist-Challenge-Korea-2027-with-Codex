"""Use chemistry-preserving joins between public archives as fractional-site donors."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from pxrd.lattice.surrogate import atoms, known, shortlist, similarity
from pxrd.library import connect, decode

TOLERANCE = 1e-8


def reorder(row, numbers, xyz, cell):
    z = atoms(row)
    i = np.argsort(z, kind="stable")
    order = np.argsort(numbers, kind="stable")
    if not np.array_equal(z[i], numbers[order]) or not len(z):
        raise ValueError("AFLOW species do not match the NOMAD metadata")
    f = np.empty((len(z), 3), "<f8")
    f[i] = (xyz[order] @ np.linalg.inv(cell)) % 1.0
    return f.tobytes()


def save(path, coords):
    ix = np.asarray(sorted(coords), dtype="<i4")
    sizes = np.array([len(coords[k]) for k in ix], dtype="<i4")
    data = b"".join(coords[k] for k in ix)
    with path.open("xb") as f:
        np.savez(f, index=ix, sizes=sizes, xyz=np.frombuffer(data, dtype="u1"))
    print("records", len(ix), "digest", hashlib.sha256(ix.tobytes() + data).hexdigest(), flush=True)


def load(path, metadata):
    with np.load(path, allow_pickle=False) as d:
        ix, sizes, data = d["index"], d["sizes"], d["xyz"].tobytes()
    if (
        len(ix) != len(sizes)
        or not len(ix)
        or np.any(ix[1:] <= ix[:-1])
        or ix[0] < 0
        or ix[-1] >= len(metadata)
        or sizes.sum() != len(data)
        or not np.array_equal(sizes, metadata["counts"][ix].sum(1) * 24)
    ):
        raise ValueError("invalid public coordinates")
    pos = 0
    result = {}
    for i, length in zip(ix.tolist(), sizes.tolist()):
        result[i] = data[pos : pos + length]
        pos += length
    return result


def joined(data, links):
    with np.load(links, allow_pickle=False) as matches:
        if not np.array_equal(data["id"], matches["ids"]):
            raise ValueError("inconsistent public index")
        rows = matches["rows"]
        available = np.flatnonzero((matches["dist"] < TOLERANCE) & (rows > 0))
    result = {}
    db = connect()
    old = None
    for k in available[np.argsort(rows[available], kind="stable")]:
        row = int(rows[k])
        if old != row:
            entry = db.execute(
                "select numbers,positions,cell from systems where id=? and source in ('aflow','aflow1')",
                (row,),
            ).fetchone()
            if entry is None:
                raise ValueError("expected the original public AFLOW donor")
            old = row
            xyz = decode(entry)
        result[int(k)] = reorder(data[k], *xyz)
    db.close()
    return result


def agreement(data, originals, archive):
    """Diagnostic of a same-metric public record join, not a structure match."""
    from pxrd.expand.precompute import init
    from pxrd.lattice.public import basis

    init()
    idx = sorted(set(originals).intersection(archive))
    cells = basis(data["lengths_angles"][idx])
    cos = np.array(
        [
            similarity(atoms(data[k]).tobytes(), originals[k], archive[k], c.tobytes())
            for k, c in zip(idx, cells)
        ]
    )
    return {
        "pairs": len(idx),
        "cos_ge_090": int((cos >= 0.9).sum()),
        "cos_ge_099": int((cos >= 0.99).sum()),
        "cos_ge_09999": int((cos >= 0.9999).sum()),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("metadata", type=Path)
    p.add_argument("links", type=Path)
    p.add_argument("cache", type=Path)
    p.add_argument("fits", type=Path)
    p.add_argument("predictions", type=Path)
    p.add_argument("target", type=Path)
    p.add_argument("folders", type=Path, nargs="+")
    p.add_argument("--expected")
    a = p.parse_args()
    data = np.load(a.metadata, allow_pickle=False, mmap_mode="r")
    raw = joined(data, a.links)
    a.target.mkdir(exist_ok=False, parents=True)
    save(a.target / "linked.npz", raw)
    subset = shortlist(a.folders, a.fits, a.predictions, pilot=True, expected=a.expected)
    coords, skipped = known(data, a.cache, subset)
    print("unavailable", len(subset) - len(coords), dict(skipped))
    save(a.target / "pilot.npz", coords)
    print(json.dumps(agreement(data, raw, coords)))
