"""Bounded phase-height mixtures in a new, disjoint public-row study.

A deliberately low-count half tests the sensitivity of mixture recovery to
background noise. No official scans, metadata or labels are used to generate
observations. The height convention is a hypothesis from aggregate fits.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

from pxrd.expand.sparse import SparseBank
from pxrd.library import connect
from pxrd.prototypes import donors
from pxrd.refit import faint, frequency
from pxrd.refit.catalogue_gap import BASE, draw
from pxrd.refit.independent import ANGLE

SEED = 20510104
SEEDS = dict(tune=20510105, test=20510106)


def exclude(prior, weak, counts):
    """Return zero-based public rows, including all earlier donation samples."""
    previous = donors.blocked(prior)
    all_splits = previous | donors.blocked(weak)
    forbidden = {i - 1 for i in all_splits if i <= BASE}
    if len(forbidden) != 26000:
        raise ValueError("expected the previous synthetic groups")
    db = connect()
    try:
        if db.execute("select count(*) from systems").fetchone() != (BASE,):
            raise ValueError("use the original public database")
        for flag, omitted, seed, n in [
            (1, previous, donors.SEED, 75000),
            (0, all_splits, donors.OTHER_SEED, 150000),
        ]:
            src = [
                i
                for (i,) in db.execute(
                    "select id from systems where (source='aflow')=? order by id", (flag,)
                )
                if i not in omitted
            ]
            if flag and len(src) != 282989:
                raise ValueError("wrong prior groups")
            sample = np.random.default_rng(seed).choice(src, size=n, replace=False)
            forbidden.update((sample - 1).tolist())
    finally:
        db.close()
    freq = np.random.default_rng(frequency.SEED).choice(BASE, size=frequency.SIZE, replace=False)
    digest = hashlib.sha256(np.sort(freq).astype("<i8").tobytes()).hexdigest()
    if json.loads(counts.read_bytes())["sample_hash"] != digest:
        raise ValueError("inconsistent frequency sample")
    forbidden.update(freq.tolist())
    return forbidden


def prepare(folder, prior, weak, frequency_file, workers):
    blocked = exclude(prior, weak, frequency_file)
    print("excluded", len(blocked), flush=True)
    bank = SparseBank()
    rng = np.random.default_rng(SEED)
    chem = json.loads(Path("chemistry.json").read_bytes())
    arity = np.array([len(g) for g in chem])[bank.groups]
    allowed = (arity <= 6) & (bank.spans[:, 1] > 0)
    allowed[list(blocked)] = False
    # Match the original grouping protocol. Reduce highly repeated ternary families.
    allowed &= (arity != 3) | (rng.random(len(allowed)) < 0.36)
    candidates = rng.permutation(np.flatnonzero(allowed))
    chosen = draw(candidates, blocked, 5 * faint.SIZE // 2, faint.SIZE // 32, workers)
    folder.mkdir()
    for name, rows in chosen.items():
        if blocked.intersection(rows):
            raise ValueError("overlap between sample groups")
        blocked.update(rows)
        observations = faint.arrange(rows, rng)
        blob = json.dumps(observations, separators=(",", ":")).encode()
        (folder / f"{name}.json").write_bytes(blob)
        print(name, len(observations), hashlib.sha256(blob).hexdigest(), flush=True)


def amplitudes(n, rng, floor=0.05):
    if not 1 <= n <= 4 or not 0 <= floor < 1 / n:
        raise ValueError("invalid phase count or minimum fraction")
    return floor + (1 - floor * n) * rng.dirichlet(np.ones(n))


def sample(task):
    seed, rows = task
    rng = np.random.default_rng(seed)
    stress = bool(rng.random() < 0.5)
    split = bool(rng.random() < 2 / 3)
    width = float(
        np.clip(
            rng.lognormal(np.log(0.078 if split else 0.18), 0.25 if split else 0.31),
            0.04 if split else 0.08,
            0.15 if split else 0.36,
        )
    )
    alpha = float(np.clip(rng.normal(0.65, 0.027), 0.56, 0.74))
    eta = float(np.clip(rng.normal(0.26, 0.035), 0.10, 0.48))
    amps = amplitudes(len(rows), rng)
    lines = np.vstack([faint.component(r, width, eta, split, alpha, False, 0.0) for r in rows])
    signal = amps @ lines
    if stress:
        counts = float(np.exp(rng.uniform(np.log(42), np.log(160))))
        background = float(np.exp(rng.uniform(np.log(26), np.log(155))))
    else:
        counts = float(np.clip(rng.lognormal(np.log(620 if split else 320), 1.06), 60, 18000))
        background = float(np.clip(rng.lognormal(np.log(19 if split else 31), 0.80), 2, 400))
    t = ANGLE - ANGLE[0]
    knots = np.linspace(0.0, 85.0, rng.integers(5, 14))
    baseline = PchipInterpolator(knots, rng.uniform(0.7, 1.3, len(knots)))(t)
    baseline += rng.uniform(0, 1) * np.exp(-t / rng.uniform(6, 30))
    y = rng.poisson(counts * (signal / signal.max()) + background * baseline)
    return (y / y.max()).astype("f"), dict(
        height=amps.tolist(),
        stress=stress,
        split=split,
        width=width,
        alpha=alpha,
        eta=eta,
        counts=counts,
        background=background,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--prepare", action="store_true")
    group.add_argument("--generate", choices=list(SEEDS))
    p.add_argument("--workers", type=int, default=1)
    a = p.parse_args()
    if a.prepare:
        previous = [Path(f"split/{name}.json") for name in ("train", "tune", "test")]
        previous.extend(Path(f"../afdb/cross/{name}.json") for name in SEEDS)
        weak = [Path(f"faint/{name}.json") for name in SEEDS]
        prepare(a.folder, previous, weak, Path("frequency.json"), a.workers)
    else:
        faint.generate(a.folder, a.generate, a.workers, experiment=(SEEDS[a.generate], sample))
