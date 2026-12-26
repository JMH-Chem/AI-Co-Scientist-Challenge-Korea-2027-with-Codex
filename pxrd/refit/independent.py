"""Independent synthetic doublets using pymatgen, with underrepresented weak phases."""

import argparse
import hashlib
import json
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from pymatgen.analysis.diffraction.xrd import XRDCalculator
from scipy.interpolate import CubicSpline
from scipy.special import voigt_profile

from pxrd.library import connect, get_structure

ANGLE = np.linspace(5.0, 90.0, 8501)
SEEDS = {"tune": 771219, "test": 771227}


def initialize():
    global db, calculators
    db = connect()
    calculators = [XRDCalculator(wavelength=name, symprec=0) for name in ("CuKa1", "CuKa2")]


def peak(x, width, eta, voigt):
    if voigt:
        # Physical convolution, with a similar total FWHM to the nominal profile.
        sigma, gamma = 0.90 * width / np.sqrt(8 * np.log(2)), 0.09 * width
        return voigt_profile(x, sigma, gamma) / voigt_profile(0, sigma, gamma)
    u = (x / width) ** 2
    return (1 - eta) * np.exp(-4 * np.log(2) * u) + eta / (1 + 4 * u)


def component(key, width, eta, alpha, voigt, zero):
    # Compute both patterns directly. Neither the native peak engine nor its
    # sampled convolution tables are used to synthesize these observations.
    structure = get_structure(db, key + 1)
    signal = np.zeros_like(ANGLE)
    for calc, weight in zip(calculators, [alpha, 1.0 - alpha]):
        pattern = calc.get_pattern(structure, scaled=False, two_theta_range=(5.0, 90.0))
        x = np.array(pattern.x)
        ix = np.searchsorted(ANGLE, x + zero)
        half = int(25 * width / 0.01) + 1
        for j, center, intensity in zip(ix, x, pattern.y):
            start, end = max(0, j - half), j + half
            profile = peak(ANGLE[start:end] - center - zero, width, eta, voigt)
            signal[start:end] += intensity * weight * profile
    if not signal.max() > 0:
        raise ValueError("no observable peaks")
    return signal / signal.max()


def expectation(rng, rows):
    """Return the unscaled expected intensity before drawing any counts."""
    n = len(rows)
    width = float(np.clip(rng.lognormal(np.log(0.08), 0.24), 0.041, 0.156))
    eta = float(rng.uniform(0.21, 0.31))
    alpha = float(rng.uniform(0.585, 0.725))
    voigt = bool(rng.random() < 0.33)
    height = rng.uniform(0.22, 1.0, n)
    if n > 1 and rng.random() < 0.67:
        height[rng.integers(n)] = np.exp(rng.uniform(np.log(0.008), np.log(0.095)))
    height /= height.max()
    zero = float(rng.normal(0, 0.0015)) if voigt else 0.0
    profiles = [component(i, width, eta, alpha, voigt, zero) for i in rows]
    z = height @ np.stack(profiles)
    z /= z.max()
    level = rng.uniform(0.005, 0.12)
    knots = np.linspace(5, 90, 11)
    baseline = CubicSpline(knots, rng.uniform(0.75, 1.25, len(knots)))(ANGLE)
    b = level * (np.maximum(baseline, 0.35) + rng.uniform(0, 2) * np.exp(-(ANGLE - 5) / 15))
    return z + b, {
        "stress": bool(height.min() < 0.1),
        "height": height.tolist(),
        "width": width,
        "alpha": alpha,
        "voigt": voigt,
        "zero": zero,
    }


def sample(args):
    seed, rows = args
    rng = np.random.default_rng(seed)
    mean, settings = expectation(rng, rows)
    counts = int(np.exp(rng.uniform(np.log(120), np.log(16000))))
    observed = rng.poisson(counts * mean)
    return (observed / observed.max()).astype("f"), dict(settings, counts=counts)


def generate(original, root, name, workers):
    labels = (original / f"{name}.json").read_bytes()
    rows = json.loads(labels)
    samples = (original / name / "samples.json").read_bytes()
    ids = [i["sample_id"] for i in json.loads(samples)]
    if ids != [f"{name}-{i:05}" for i in range(len(rows))]:
        raise ValueError("unexpected synthetic partition")
    directory = root / name
    directory.mkdir(exist_ok=False, parents=True)
    tasks = [((SEEDS[name], i), values) for i, values in enumerate(rows)]
    data = []
    start = time.monotonic()
    with Pool(workers, initializer=initialize) as pool:
        for j, item in enumerate(pool.imap(sample, tasks, chunksize=3), 1):
            data.append(item)
            if j % 100 == 0 or j == 1:
                print(j, round(time.monotonic() - start, 2), flush=True)
    y = np.stack([v for v, _ in data])
    info = [m for _, m in data]
    (root / f"{name}.json").write_bytes(labels)
    (directory / "samples.json").write_bytes(samples)
    (root / f"{name}-meta.json").write_text(json.dumps(info, allow_nan=False))
    np.savez(directory / "profiles.npz", profiles=y, sample_ids=ids, two_theta_deg=ANGLE)
    print(
        name,
        len(y),
        "weak",
        sum(t["stress"] for t in info),
        hashlib.sha256(y.tobytes()).hexdigest(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("original", type=Path)
    p.add_argument("root", type=Path)
    p.add_argument("name", choices=SEEDS)
    p.add_argument("--workers", type=int, default=2)
    flags = p.parse_args()
    generate(flags.original, flags.root, flags.name, flags.workers)
