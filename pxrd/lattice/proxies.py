"""A separate line bank for prioritizing additional NOMAD archive downloads.

All spectra in this module are estimates. The output intentionally lacks
structure coordinates, cannot be opened as a submission database, and must
pass an independent public-chemistry check before use.
"""

import argparse
import hashlib
import json
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pxrd_cpu

from pxrd.common import GRID, STICK
from pxrd.expand.precompute import init
from pxrd.lattice.analogs import load
from pxrd.lattice.ensemble import assign
from pxrd.lattice.public import basis
from pxrd.lattice.surrogate import atoms, known, shortlist
from pxrd.refit.profile import Shape, render

SHAPE = Shape(True, 0.08)
ARM = "radii-3"


def qualified(report):
    if report.get("phase") != "test" or report.get("winner") != ARM:
        raise ValueError("expected a held-out public coordinate comparison")
    if set(report["summary"]) != {ARM}:
        raise ValueError("unexpected alternatives on the holdout")
    stats = report["summary"][ARM]
    n, converted = stats["targets"], stats["cos_ge_090"]
    if not 0 < n or not 0 <= converted <= stats["matched"] <= n:
        raise ValueError("invalid transfer summary")
    return 5 * converted >= 4 * n


def average(patterns):
    """Average L2-normalized spectra then round just once onto the sparse grid."""
    if not 1 <= len(patterns) <= 3:
        raise ValueError("expected one to three public analogs")
    angles, weights = [], []
    for lines in patterns:
        if not len(lines):
            continue
        length = np.linalg.norm(render(lines, SHAPE, step=0.02))
        if length > 1e-12:
            angles.append(lines[:, 0])
            weights.append(lines[:, 1] / length)
    if not angles:
        return b""
    bins = np.rint((np.concatenate(angles) - 5.0) * 50.0).astype(int)
    if not (0 <= bins.min() <= bins.max() < len(GRID)):
        raise ValueError("out of range Bragg positions")
    amplitude = np.bincount(bins, weights=np.concatenate(weights))
    values = np.flatnonzero(amplitude > amplitude.max() * 1e-12)
    lines = np.column_stack([GRID[values], amplitude[values]])
    norm = np.linalg.norm(render(lines, SHAPE, step=0.02))
    out = np.empty(len(lines), dtype=STICK)
    out["bin"] = values
    out["value"] = lines[:, 1] / max(norm, 1e-12)
    return out.tobytes()


def generate(index):
    k = candidates[index]
    links = nearest[index]
    z = atoms(public[k]).tobytes()
    settings = cells[index].tobytes()
    return average([pxrd_cpu.bragg(z, sites[j], settings, 0.0) for j in links if j >= 0])


def build(data, joined, original, excluded, directory, workers):
    global public, candidates, sites, nearest, cells
    if directory.exists():
        raise FileExistsError(directory)
    tmp = directory.with_name(directory.name + ".partial")
    tmp.mkdir(exist_ok=False)
    start = time.monotonic()
    public = data
    sites = {**joined, **original}
    forbidden = np.fromiter((x in excluded for x in data["id"]), bool, count=len(data))
    if int(forbidden.sum()) != len(excluded) or not set(original).issubset(
        np.flatnonzero(forbidden)
    ):
        raise ValueError("mismatched public shortlist")
    forbidden[list(sites)] = True
    targets = np.flatnonzero(~forbidden & (data["prototype"] != 0))
    print("excluded, to attempt", int(forbidden.sum()), len(targets), flush=True)
    indices = assign(public, sorted(sites), targets, "radii", 3)
    valid = indices[:, 0] >= 0
    nearest = indices[valid]
    candidates = targets[valid]
    cells = basis(public["lengths_angles"][candidates])
    print("transferable", len(candidates), round(time.monotonic() - start, 1), flush=True)
    if not len(candidates):
        raise ValueError("no eligible transfers")
    digest = hashlib.sha256()
    sizes = np.zeros(len(candidates), dtype="<i4")
    with (tmp / "estimates.bin").open("xb") as stream, Pool(workers, initializer=init) as workers:
        for n, peaks in enumerate(workers.imap(generate, range(len(candidates)), chunksize=128), 1):
            sizes[n - 1] = len(peaks) // STICK.itemsize
            stream.write(peaks)
            digest.update(peaks)
            if n == 1000 or n % 50000 == 0 or n == len(candidates):
                print(n, stream.tell(), round(time.monotonic() - start, 1), flush=True)
    with (tmp / "public_index.npz").open("xb") as f:
        np.savez(f, positions=candidates, ids=data["id"][candidates], counts=sizes)
    info = {
        "records": len(sizes),
        "empty": int((sizes == 0).sum()),
        "lines": int(sizes.sum()),
        "sha256": digest.hexdigest(),
    }
    (tmp / "summary.json").write_text(json.dumps(info, indent=2))
    tmp.rename(directory)
    return info


class Proxies:
    def __init__(self, root, metadata):
        info = json.loads((root / "summary.json").read_text())
        self.data = np.memmap(root / "estimates.bin", "u1", mode="r")
        with np.load(root / "public_index.npz", allow_pickle=False) as index:
            self.rows = index["positions"]
            self.ids = index["ids"]
            sizes = index["counts"].astype("<i8")
        if (
            not np.array_equal(metadata["id"][self.rows], self.ids)
            or info["records"] != len(self.ids)
            or len(self.ids) != len(sizes)
            or np.any(sizes < 0)
            or np.any(np.diff(self.rows) <= 0)
            or info["lines"] != sizes.sum()
            or sizes.sum() * STICK.itemsize != len(self.data)
            or hashlib.sha256(self.data).hexdigest() != info["sha256"]
        ):
            raise ValueError("inconsistent proxy bank")
        self.spans = np.column_stack(((sizes.cumsum() - sizes) * STICK.itemsize, sizes))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("metadata", type=Path)
    p.add_argument("bank", type=Path)
    p.add_argument("cache", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--profiles", nargs=2, type=Path, required=True)
    p.add_argument("--folders", nargs="+", type=Path, required=True)
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--expected")
    a = p.parse_args()
    if not qualified(json.loads((a.bank / "test.json").read_text())):
        raise ValueError("the independent transfer criterion was not met")
    data = np.load(a.metadata, mmap_mode="r", allow_pickle=False)
    linked = load(a.bank / "linked.npz", data)
    selected = shortlist(a.folders, *a.profiles, expected=a.expected)
    coords, rejected = known(data, a.cache, selected)
    print("N obtained, rejected", len(coords), dict(rejected), flush=True)
    print(build(data, linked, coords, selected, a.output, a.workers))
    Proxies(a.output, data)
