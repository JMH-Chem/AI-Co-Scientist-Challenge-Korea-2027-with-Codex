"""Paired add-one controls with the same elements and experimental conditions.

Only distinct public formulae in partition five are eligible. Build a shared
background first, then choose one additional phase covered by that background.
No prior observations or outcomes are read.
"""

import argparse
import json
from collections import Counter
from contextlib import closing
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from pxrd.common import WAVELENGTH
from pxrd.expand.merge import reduced
from pxrd.expand.sparse import INDEX
from pxrd.library import ATOMIC_SCATTERING_PARAMS, SYMBOL, connect
from pxrd.refit import independent
from pxrd.refit.lineup import digest
from pxrd.refit.weak_pairs import Row
from pxrd.search import feature_draw as prior
from pxrd.search.manifest import partition, prototype

SEED = 20741107
PAIRS = 400
SIZE = 2 * PAIRS
ROWS = 1400
CAP = 24
PREVIOUS = "82c05ffbd0ccb9d27241c9bcf78ad19a3e811acffebf5d1dab620bce09ca2f63"


def exclude(db):
    used = prior.earlier()
    training = prior.exclude_training(db, used)
    source = Path("feature-trial/cases.json")
    if len(used) != 45212 or digest(source) != PREVIOUS:
        raise ValueError("unexpected prior public rows")
    rows = [i for case in json.loads(source.read_bytes()) for i in case]
    previous = {prior.record(db, i)[0] for i in rows}
    if len(rows) != prior.ROWS or len(previous) != prior.ROWS or previous & used:
        raise ValueError("overlap with previous experiments")
    return used | previous, training


def eligible(db, excluded, training):
    spans = np.memmap("spans.bin", mode="r", dtype=INDEX)
    if len(spans) != prior.BASE:
        raise ValueError("unexpected catalogue")
    seen = set(excluded)
    for raw in np.random.default_rng(SEED).permutation(prior.BASE):
        i = int(raw)
        if not spans["size"][i]:
            continue
        formula, *data = prior.record(db, i)
        if formula in seen:
            continue
        z = np.frombuffer(data[0], "<i4")
        symbols = frozenset(SYMBOL[n] for n in z)
        if (
            len(z) > 64
            or not 2 <= len(symbols) <= 4
            or not symbols <= ATOMIC_SCATTERING_PARAMS.keys()
        ):
            continue
        if reduced(z.tolist()) != formula:
            raise ValueError("inconsistent stored formula")
        kind = prototype(data)
        if kind is None or partition(kind) != 5:
            continue
        if kind in training:
            raise ValueError("shared anonymous type with training")
        seen.add(formula)
        yield Row(i, symbols, kind)


def layout(pool, count=PAIRS):
    if len({row.index for row in pool}) != len(pool):
        raise ValueError("duplicate public rows")
    blocks, taken, counts = [], set(), Counter()

    def available(row, chosen):
        return (
            row.index not in taken
            and row not in chosen
            and counts[row.group] + sum(r.group == row.group for r in chosen) < CAP
        )

    for j in range(count):
        n = 2 + j % 2
        for start, first in enumerate(pool):
            if not available(first, ()):
                continue
            group = [first]
            for i in range(start + 1, len(pool)):
                if available(pool[i], group):
                    group.append(pool[i])
                    if len(group) == n:
                        break
            if len(group) != n:
                return []
            coverage = frozenset().union(*(r.elements for r in group))
            target = next((r for r in pool if r.elements <= coverage and available(r, group)), None)
            if target is None:
                continue
            group.append(target)
            taken.update(r.index for r in group)
            counts.update(r.group for r in group)
            blocks.append(group)
            break
        else:
            return []
    return blocks


def draw(db):
    excluded, training = exclude(db)
    pool = []
    for item in eligible(db, excluded, training):
        pool.append(item)
        if len(pool) not in (4096, 8192, 16384):
            continue
        blocks = layout(pool)
        if blocks:
            break
        if len(pool) == 16384:
            raise ValueError("insufficient shared-element pairs")
    else:
        raise ValueError("insufficient public rows")
    rows = [r for block in blocks for r in block]
    groups = Counter(r.group for r in rows)
    formulas = {prior.record(db, r.index)[0] for r in rows}
    if (
        len(formulas) != ROWS
        or len(rows) != ROWS
        or formulas & excluded
        or max(groups.values()) > CAP
    ):
        raise ValueError("overlap or imbalance in synthetic sources")
    print(
        "pool, excluded, selected, types, largest",
        len(pool),
        len(excluded),
        len(rows),
        len(groups),
        max(groups.values()),
        flush=True,
    )
    return blocks


def simulate(task):
    i, block = task
    rng = np.random.default_rng([SEED, 1, i])
    width = float(np.clip(rng.lognormal(np.log(0.08), 0.24), 0.041, 0.156))
    eta = float(rng.uniform(0.21, 0.31))
    alpha = float(rng.uniform(0.585, 0.725))
    voigt = bool(rng.random() < 0.33)
    zero = float(rng.normal(0, 0.0015)) if voigt else 0.0
    curves = np.stack(
        [independent.component(r.index, width, eta, alpha, voigt, zero) for r in block]
    )
    power = float(np.exp(rng.uniform(np.log(0.005), np.log(0.20))))
    height = np.r_[1.0, rng.uniform(0.30, 0.95, len(block) - 2)]
    angle = independent.ANGLE
    level = rng.uniform(0.005, 0.12)
    bg = CubicSpline(np.linspace(5, 90, 11), rng.uniform(0.75, 1.25, 11))(angle)
    bg = level * (np.maximum(bg, 0.35) + rng.uniform(0, 2) * np.exp(-(angle - 5) / 15))
    counts = int(np.exp(rng.uniform(np.log(120), np.log(16000))))
    base = bg + height @ curves[:-1]
    pair = []
    for added in (0.0, power):
        signal = rng.poisson(counts * (base + added * curves[-1]))
        if signal.max() <= 0:
            raise ValueError("zero signal")
        pair.append(signal / signal.max())
    return np.asarray(pair, dtype="<f4"), power


def generate(out, workers):
    if workers < 1 or out.exists():
        raise ValueError("expected workers and a new directory")
    prior.verify_bank()
    with closing(connect()) as db:
        blocks = draw(db)
    spectra = []
    with Pool(workers, initializer=independent.initialize) as pool:
        for j, pair in enumerate(pool.imap(simulate, enumerate(blocks)), 1):
            spectra.append(pair)
            if j % 50 == 0:
                print(j, "pairs", flush=True)
    observations, cases, meta, data = [], [], [], []
    for j, key in enumerate(np.random.default_rng([SEED, 2]).permutation(SIZE)):
        i, present = divmod(int(key), 2)
        block = blocks[i]
        pair, power = spectra[i]
        shared = set().union(*(r.elements for r in block[:-1]))
        if not block[-1].elements <= shared or len(block) != 3 + i % 2:
            raise ValueError("inconsistent public sources")
        elements = sorted(shared, key=SYMBOL.index)
        observations.append(
            dict(sample_id=f"extra-{j:04}", elements=elements, wavelength_angstrom=WAVELENGTH)
        )
        cases.append([r.index for r in (block if present else block[:-1])])
        meta.append([i, present, power, block[-1].index])
        data.append(pair[present])
    scans = np.stack(data)
    if scans.shape != (SIZE, 8501) or not np.isfinite(scans).all() or not np.all(scans.max(1) == 1):
        raise ValueError("invalid panel")
    (out / "inputs").mkdir(parents=True)
    for name, obj in zip(
        [prior.INPUTS[0], *prior.PRIVATE], [observations, cases, meta], strict=True
    ):
        (out / name).write_text(json.dumps(obj, allow_nan=False))
    np.savez(
        out / prior.INPUTS[1],
        profiles=scans,
        sample_ids=[s["sample_id"] for s in observations],
        two_theta_deg=independent.ANGLE,
    )
    with (out / "draw.sha256").open("x") as f:
        for name in (*prior.INPUTS, *prior.PRIVATE):
            print(digest(out / name), name, sep="  ", file=f)
    sha = digest(out / "draw.sha256")
    prior.verify_draw(out, sha, labels=True)
    print("draw.sha256", sha, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    generate(args.folder, args.workers)
