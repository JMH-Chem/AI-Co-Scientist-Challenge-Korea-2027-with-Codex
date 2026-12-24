"""Find public AFLOW donors by decorated cell metric, without challenge labels.

The join supplies additional anonymous site examples for a screening experiment.
Matching chemistry and lattice metric alone is not a proof of equal structures.
"""

import argparse
import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from pxrd.lattice.transfer import MAX_SPECIES
from pxrd.library import SYMBOL, connect


def metrics(cells):
    """The input parameterization in NOMAD uses the original basis, not a reduced basis."""
    size = np.linalg.norm(cells, axis=-1)
    normals = cells / size[..., None]
    cosines = np.sum(normals[:, [1, 2, 0]] * normals[:, [2, 0, 1]], axis=-1)
    return np.column_stack((np.log(size), cosines))


def public_index(data):
    values = data["lengths_angles"]
    coords = np.column_stack((np.log(values[:, :3] * 1e10), np.cos(values[:, 3:])))
    keys = np.column_stack([data["z"].astype("<u2"), data["counts"]])
    return keys, coords


def query(labels, candidates, target, other, tolerance):
    """Return a zero-based index into the public catalogue or -1.

    The extra chemistry dimension only enables efficient exact blocking. Verify
    the species counts separately, irrespective of numerical tolerances.
    """
    if not 0 < tolerance < 0.0001:
        raise ValueError("expected a narrow alignment tolerance")
    n = len(labels)
    keys = np.ascontiguousarray(np.vstack((labels, candidates)), dtype="<u2")
    _, index = np.unique(keys.view("V" + str(keys.strides[0])), return_inverse=True)
    codes = index.ravel() * 0.001
    tree = cKDTree(np.column_stack((codes[n:], other)))
    dist, pos = tree.query(
        np.column_stack((codes[:n], target)), k=1, p=np.inf, distance_upper_bound=tolerance
    )
    present = np.isfinite(dist)
    if not np.array_equal(labels[present], candidates[pos[present]]):
        raise ValueError("chemistry mismatch across public archives")
    pos[~present] = -1
    return pos, dist


def extract(connection):
    ids, labels, cells = [], [], []
    for row, numbers, lat in connection.execute(
        "select id,numbers,cell from systems where source in ('aflow','aflow1') order by id"
    ):
        composition = Counter(np.frombuffer(numbers, "<i4").tolist())
        if len(composition) > MAX_SPECIES:
            continue
        order = sorted(composition, key=SYMBOL.__getitem__)
        extra = [0] * (MAX_SPECIES - len(order))
        labels.append(order + extra + [composition[z] for z in order] + extra)
        ids.append(row)
        cells.append(lat)
    if not ids:
        raise ValueError("missing public AFLOW structures")
    lattice = np.frombuffer(b"".join(cells), "<f8").reshape(-1, 3, 3)
    return np.array(ids, "i"), np.asarray(labels, dtype="<u2"), metrics(lattice)


def join(data, output):
    db = connect()
    ids, candidates, other = extract(db)
    db.close()
    labels, target = public_index(data)
    print("catalogue, metadata", len(ids), len(data), flush=True)
    pos, dist = query(labels, candidates, target, other, 5e-5)
    links = np.where(pos >= 0, ids[pos], 0)
    for tol in (1e-8, 1e-7, 1e-6, 2e-6, 5e-6, 1e-5, 5e-5):
        hit = dist < tol
        stats = {
            "tolerance": tol,
            "matches": int(hit.sum()),
            "unique": int(np.unique(links[hit]).size),
            "family": np.bincount(data["library"][hit]).tolist(),
        }
        print(json.dumps(stats), flush=True)
    with output.open("xb") as f:
        np.savez_compressed(f, ids=data["id"], rows=links, dist=dist)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("metadata", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    join(np.load(a.metadata, mmap_mode="r", allow_pickle=False), a.output)
