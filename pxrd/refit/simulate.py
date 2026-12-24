"""Make labelled mixtures from public rows, isolated from unlabeled inference."""

import argparse
import hashlib
import json
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

from pxrd.expand.precompute import init
from pxrd.library import connect
from pxrd.refit.lines import lines
from pxrd.refit.profile import Shape, render

GRID = np.linspace(5, 90, 8501)
SEEDS = {"train": 32717, "tune": 42823, "test": 53927}


def sample(rng, components, stress=None):
    """Unit-height components, shared instrument, smooth background, Poisson counts.

    One fifth of the scans include position, texture or width perturbations.
    They check sensitivity to mismatch between simulation and ideal templates.
    """
    if stress is None:
        stress = rng.random() < 0.20
    split = rng.random() < 0.70
    width = np.clip(rng.lognormal(np.log(0.077 if split else 0.173), 0.25), 0.037, 0.36)
    eta = np.clip(rng.normal(0.26, 0.038 if not stress else 0.11), 0.02, 0.7)
    base = Shape(split, float(width), float(eta))
    zero = rng.normal(0, 0.006) if stress else 0.0
    n = len(components)
    if rng.random() < 0.5:
        height = rng.dirichlet(np.full(n, 2.1))
    else:
        height = np.exp(rng.uniform(-2.5, 0, n))
    height = np.clip(height / height.max(), 0.035, 1.0)
    y = np.zeros_like(GRID)
    maxes = []
    for peaks, weight in zip(components, height):
        p = peaks.copy()
        shape = base
        if stress:
            q = np.radians(p[:, 0] * 0.5)
            p[:, 0] += zero - 2 * np.degrees(np.tan(q)) * rng.normal(0, 0.00010)
            p[:, 1] *= rng.lognormal(0, 0.085, len(p))
            shape = shape._replace(width=base.width * rng.uniform(0.94, 1.06))
        curve = render(p, shape)
        if not curve.max() > 0:
            raise ValueError("empty component")
        normalized = curve / curve.max()
        y += weight * normalized
        maxes.append(int(normalized.argmax()))
    y /= y.max()
    # Sample signal and background separately. These broad ranges include
    # both low-count scans and nearly noise-free profiles.
    counts = np.clip(rng.lognormal(np.log(740 if split else 495), 1.06), 55, 48000)
    if rng.random() < 0.05:
        counts *= rng.uniform(2.0, 12.0)
    background = np.clip(rng.lognormal(np.log(0.030 if split else 0.059), 1.30), 0.001, 0.84)
    x = np.linspace(5, 90, rng.integers(5, 15))
    bg = PchipInterpolator(x, rng.uniform(0.7, 1.3, len(x)))(GRID)
    bg += rng.uniform(0, 0.7) * np.exp(-(GRID - 5) / rng.uniform(5, 25))
    obs = rng.poisson(counts * (y + background * bg))
    return (obs / obs.max()).astype("f"), {
        "stress": bool(stress),
        "width": float(width),
        "doublet": bool(split),
        "height": height.tolist(),
        "peak_bins": maxes,
    }


def start():
    global db
    db = connect()
    init()


def task(data):
    seed, rows = data
    return sample(np.random.default_rng(seed), [lines(db, i) for i in rows])


def generate(directory, name, workers=3):
    from pxrd.expand.sparse import SparseBank
    from pxrd.library import SYMBOL

    rows = json.loads((directory / (name + ".json")).read_text())
    chem = [frozenset(row) for row in json.loads(Path("chemistry.json").read_text())]
    groups = SparseBank().groups
    records = []
    for j, values in enumerate(rows):
        z = sorted(frozenset.union(*(chem[groups[r]] for r in values)))
        records.append(
            dict(
                sample_id=f"{name}-{j:05}",
                elements=[SYMBOL[i] for i in z],
                wavelength_angstrom=1.54184,
            )
        )
    out = directory / name
    out.mkdir(exist_ok=False)
    tasks = [((SEEDS[name], j), values) for j, values in enumerate(rows)]
    with Pool(workers, initializer=start) as pool:
        data = list(pool.imap(task, tasks, chunksize=10))
    profiles = np.stack([v for v, _ in data])
    meta = [m for _, m in data]
    # Keep simulation metadata outside the model input path.
    (directory / (name + "-meta.json")).write_text(json.dumps(meta, separators=(",", ":")))
    (out / "samples.json").write_text(json.dumps(records, separators=(",", ":")))
    np.savez(
        out / "profiles.npz",
        two_theta_deg=GRID,
        sample_ids=[s["sample_id"] for s in records],
        profiles=profiles,
    )
    print(
        name,
        profiles.shape,
        Counter(m["stress"] for m in meta),
        "profile array SHA256",
        hashlib.sha256(profiles.tobytes()).hexdigest(),
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("split", choices=SEEDS, nargs="+")
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    for name in args.split:
        generate(args.directory, name, args.workers)
