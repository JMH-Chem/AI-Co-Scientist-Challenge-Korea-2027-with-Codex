"""New public synthetic mixtures for weak-phase selection, with a separate simulator.

The four phase counts occur equally often. This is deliberately a stress test,
not an estimate of challenge accuracy. Generation never loads challenge scans.
"""

import argparse
import hashlib
import json
import time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from pymatgen.analysis.diffraction.xrd import XRDCalculator
from scipy.interpolate import CubicSpline

from pxrd.common import WAVELENGTH
from pxrd.expand.sparse import SparseBank
from pxrd.library import SYMBOL, connect, get_structure
from pxrd.prototypes.donors import SEED as DONOR_SEED
from pxrd.prototypes.donors import blocked
from pxrd.refit.catalogue_gap import BASE, draw
from pxrd.refit.independent import ANGLE, peak

SEED = 20411211
SEEDS = {"tune": 20411212, "test": 20411213}
SIZE = 1600


def arrange(rows, rng):
    values = np.asarray(rows)
    if len(values) % 10 or len(set(rows)) != len(rows):
        raise ValueError("ten different structures per four observations required")
    layout = rng.permutation(np.tile(np.arange(1, 5), len(values) // 10))
    ordered = rng.permutation(values)
    stops = np.cumsum(layout)
    return [sorted(ordered[j - k : j].tolist()) for k, j in zip(layout, stops)]


def prepare(folder, prior, workers):
    excluded = blocked(prior)
    db = connect()
    src = [
        i
        for (i,) in db.execute("select id from systems where source='aflow' order by id")
        if i not in excluded
    ]
    db.close()
    if len(src) != 282989:
        raise ValueError("expected the original splits and the separate source experiment")
    donors = np.random.default_rng(DONOR_SEED).choice(src, size=75000, replace=False)
    excluded.update(donors.tolist())
    forbidden = {r - 1 for r in excluded}
    rng = np.random.default_rng(SEED)
    bank = SparseBank()
    if len(bank.spans) != BASE:
        raise ValueError("run in the original public bank")
    chem = json.loads(Path("chemistry.json").read_bytes())
    allowed = np.array([len(g) <= 6 for g in chem])[bank.groups] & (bank.spans[:, 1] > 0)
    order = rng.permutation(np.flatnonzero(allowed))
    groups = draw(order, forbidden, 5 * SIZE // 2, SIZE // 32, workers)
    folder.mkdir(exist_ok=False)
    for name, rows in groups.items():
        if forbidden.intersection(rows):
            raise ValueError("overlapping synthetic structures")
        forbidden.update(rows)
        cases = arrange(rows, rng)
        blob = json.dumps(cases, separators=(",", ":")).encode()
        (folder / f"{name}.json").write_bytes(blob)
        stats = Counter(len(chem[bank.groups[i]]) for i in rows)
        print(name, len(cases), dict(stats), hashlib.sha256(blob).hexdigest(), flush=True)


def initialize():
    global db, calculators
    db = connect()
    calculators = [XRDCalculator(wavelength=w, symprec=0) for w in [WAVELENGTH, "CuKa1", "CuKa2"]]


def component(row, h, eta, split, alpha, voigt, zero):
    cell = get_structure(db, row + 1)
    data = np.zeros_like(ANGLE)
    choices = [(1, alpha), (2, 1.0 - alpha)] if split else [(0, 1.0)]
    for idx, mass in choices:
        pattern = calculators[idx].get_pattern(cell, scaled=False, two_theta_range=(5.0, 90.0))
        centers = np.array(pattern.x) + zero
        index = np.searchsorted(ANGLE, centers)
        half = int(22 * h / 0.01) + 1
        for j, x, y in zip(index, centers, pattern.y):
            piece = slice(max(0, j - half), j + half + 1)
            data[piece] += mass * y * peak(ANGLE[piece] - x, h, eta, voigt)
    if not data.max() > 0:
        raise ValueError("unobservable structure")
    return data / data.max()


def heights(n, rng):
    if n not in (1, 2, 3, 4):
        raise ValueError("expected one to four phases")
    if n == 1:
        return np.ones(1)
    # Include mixtures in which recovering one weak phase depends on another.
    k = 2 if n > 2 and rng.random() < 0.25 else 1
    strong = rng.uniform(0.20, 1.0, n - k)
    weak = np.exp(rng.uniform(np.log(0.006), np.log(0.12), k))
    return rng.permutation(np.r_[strong / strong.max(), weak])


def sample(task):
    seed, rows = task
    rng = np.random.default_rng(seed)
    split = bool(rng.random() < 0.70)
    width = float(
        np.clip(
            rng.lognormal(np.log(0.078 if split else 0.18), 0.26),
            0.040 if split else 0.078,
            0.16 if split else 0.35,
        )
    )
    alpha = float(np.clip(rng.normal(0.65, 0.026), 0.56, 0.74))
    voigt = bool(rng.random() < 0.25)
    eta = 0.26 if not voigt else float(rng.uniform(0.18, 0.34))
    zero = 0.0 if not voigt else float(rng.normal(0, 0.0015))
    amps = heights(len(rows), rng)
    signals = np.stack([component(r, width, eta, split, alpha, voigt, zero) for r in rows])
    signal = amps @ signals
    t = ANGLE - 5
    baseline = np.clip(rng.lognormal(np.log(0.036 if split else 0.065), 1.13), 0.002, 0.45)
    knots = np.linspace(0.0, 85.0, rng.integers(6, 15))
    b = CubicSpline(knots, rng.uniform(0.75, 1.25, len(knots)))(t)
    background = baseline * (
        np.maximum(b, 0.2) + rng.uniform(0, 1.5) * np.exp(-t / rng.uniform(6.0, 35.0))
    )
    counts = int(np.clip(rng.lognormal(np.log(720 if split else 420), 1.12), 60, 45000))
    measured = rng.poisson(counts * (signal / signal.max() + background))
    return (measured / measured.max()).astype("f"), dict(
        height=amps.tolist(),
        stress=bool(amps.min() < 0.03),
        voigt=voigt,
        split=split,
        width=width,
        alpha=alpha,
        counts=counts,
        zero=zero,
    )


def generate(folder, name, workers):
    truth = json.loads((folder / f"{name}.json").read_text())
    if len(truth) != SIZE or Counter(map(len, truth)) != {k: SIZE // 4 for k in range(1, 5)}:
        raise ValueError("invalid synthetic layout")
    out = folder / name
    out.mkdir(exist_ok=False)
    chem = json.loads(Path("chemistry.json").read_bytes())
    groups = SparseBank().groups
    inputs = []
    for j, rows in enumerate(truth):
        symbols = sorted(set().union(*(chem[groups[r]] for r in rows)))
        inputs.append(
            dict(
                sample_id=f"{name}-{j:05}",
                elements=[SYMBOL[z] for z in symbols],
                wavelength_angstrom=WAVELENGTH,
            )
        )
    tasks = [((SEEDS[name], i), rows) for i, rows in enumerate(truth)]
    start = time.monotonic()
    signals = []
    info = []
    with Pool(workers, initializer=initialize) as pool:
        for j, (x, meta) in enumerate(pool.imap(sample, tasks, chunksize=2), 1):
            signals.append(x)
            info.append(meta)
            if j in (1, 10, len(truth)) or j % 100 == 0:
                print(
                    j,
                    sum(t["stress"] for t in info),
                    round(time.monotonic() - start, 1),
                    flush=True,
                )
    y = np.stack(signals)
    (folder / f"{name}-meta.json").write_text(json.dumps(info, separators=(",", ":")))
    (out / "samples.json").write_text(json.dumps(inputs, separators=(",", ":")))
    np.savez(
        out / "profiles.npz",
        two_theta_deg=ANGLE,
        sample_ids=[s["sample_id"] for s in inputs],
        profiles=y,
    )
    print(name, hashlib.sha256(y.tobytes()).hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    choice = p.add_mutually_exclusive_group(required=True)
    choice.add_argument("--exclude", type=Path, nargs="+")
    choice.add_argument("--generate", choices=list(SEEDS))
    p.add_argument("--workers", type=int, default=2)
    a = p.parse_args()
    if a.exclude:
        prepare(a.folder, a.exclude, a.workers)
    else:
        generate(a.folder, a.generate, a.workers)
