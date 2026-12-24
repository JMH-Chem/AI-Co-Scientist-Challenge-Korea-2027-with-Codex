"""Learn a phase count policy on independently generated diffraction mixtures only."""

import argparse
import json
import os
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d, minimum_filter1d
from sklearn.ensemble import ExtraTreesClassifier

from pxrd.common import GRID, STICK, WAVELENGTH, normalized, read_inputs
from pxrd.search.beam import predict, search
from pxrd.search.stages import beams, submit

SEED = 2027
TRAIN = 3072
HOLDOUT = 384


def component(index, bank, rng, split, sigma, zero):
    """Approximate Cu doublet, intensity scatter, width and cell-related shifts."""
    off, n = bank.spans[index]
    sticks = np.frombuffer(bank.data, STICK, offset=off, count=n)
    angle = GRID[sticks["bin"]]
    tangent = np.tan(np.radians(angle / 2))
    intensities = sticks["value"] * rng.lognormal(0, rng.uniform(0.015, 0.22), n)
    strain = rng.normal(0, 0.00018) if rng.random() < 0.16 else 0.0
    lines = np.zeros(len(GRID))
    wavelengths = [(1.54056, 2 / 3), (1.54439, 1 / 3)] if split else [(WAVELENGTH, 1.0)]
    for lam, scale in wavelengths:
        pos = (
            sticks["bin"]
            + (zero + np.degrees(2 * tangent * (lam / WAVELENGTH - 1 - strain))) / 0.02
        )
        low = np.floor(pos).astype(int)
        for i, f in [(low, 1 - (pos - low)), (low + 1, pos - low)]:
            ok = (i >= 0) & (i < len(lines))
            np.add.at(lines, i[ok], scale * intensities[ok] * f[ok])
    width = sigma * rng.uniform(0.91, 1.09) / 0.02
    curve = 0.8 * gaussian_filter1d(lines, width) + 0.2 * gaussian_filter1d(lines, 2.6 * width)
    return curve / max(curve.max(), 1e-12)


def mixture(indices, bank, rng):
    split = rng.random() < 0.8
    width = np.exp(rng.uniform(np.log(0.022), np.log(0.119)))
    zero = rng.normal(0, 0.009)
    curves = np.stack([component(i, bank, rng, split, width, zero) for i in indices])
    amplitudes = np.exp(rng.uniform(np.log(0.14), 0, len(indices)))
    y = amplitudes @ curves
    y /= max(y.max(), 1e-12)
    background = 10 ** rng.uniform(-2.35, -0.20) * np.interp(
        GRID, np.linspace(5, 90, 9), rng.uniform(0.65, 1.35, 9)
    )
    counts = 10 ** rng.uniform(1.85, 4.5)
    y = gaussian_filter1d(rng.poisson((y + background) * counts).astype(float) / counts, 0.62)
    y = np.maximum(0, y - gaussian_filter1d(minimum_filter1d(y, 81), 20))
    return (y / max(y.max(), 1e-12)).astype("f")


def features(y, els, depths, bank, pool):
    """The feature vector is identical for synthetic and real scans."""
    q = normalized(y)
    feat = [len(els), q.max(), np.median(q) / q.max(), np.linalg.norm(np.diff(q)), q.sum()]
    previous = 1.0
    for k in range(4):
        if k >= len(depths):
            feat.extend([0.0] * 15)
            continue
        best = depths[k][0]
        labels = [pool.labels[bank.groups[x]] for x in best.rows]
        sizes = list(map(len, labels))
        novel = [len(s.difference(*(labels[:j] + labels[j + 1 :]))) for j, s in enumerate(labels)]
        refs = dict(zip(best.rows, bank.dense(list(best.rows))))
        residual = q - predict(best, refs)
        peak = np.array([c * refs[x].max() for c, x in zip(best.coef, best.rows)])
        feat.extend(
            [
                best.loss,
                previous - best.loss,
                best.missing,
                best.overlap,
                min(best.coef),
                max(best.coef),
                min(peak) / q.max(),
                min(sizes),
                max(sizes),
                min(novel),
                sum(t == 0 for t in novel),
                residual.max() / q.max(),
                -residual.min() / q.max(),
                np.linalg.norm(np.maximum(residual, 0)),
                np.linalg.norm(np.diff(residual)),
            ]
        )
        previous = best.loss
    return np.asarray(feat, "f")


def task(i):
    rng = np.random.default_rng(SEED + i)
    chosen = draws[i]
    y = mixture(chosen, bank, rng)
    cand = pool[i]
    sets = pool.sets(i, cand, bank)
    depths = search(y, elements[i], cand, sets, bank, ())
    return features(y, elements[i], depths, bank, pool), len(chosen)


def simulate(workers):
    from pxrd.expand.sparse import load

    global draws, elements, bank, pool
    _, _, catalogue, bank = load([])
    rng = np.random.default_rng(SEED)
    sizes = np.array(list(map(len, catalogue.labels)))[bank.groups]
    buckets = [np.flatnonzero(sizes == i) for i in range(1, 7)]
    draws = []
    elements = []
    # Use the public class prior, not the true label of any particular scan.
    for n in rng.permutation(np.tile([1, 1, 1, 2, 3, 4], (TRAIN + HOLDOUT) // 6)):
        chosen = set()
        while len(chosen) < n:
            bucket = rng.choice(6, p=[0.01, 0.30, 0.45, 0.175, 0.05, 0.015])
            chosen.add(int(rng.choice(buckets[bucket])))
        draws.append(sorted(chosen))
        elements.append(frozenset.union(*(catalogue.labels[bank.groups[j]] for j in chosen)))
    _, _, pool, bank = load(elements)
    rows = []
    started = time.monotonic()
    with Pool(workers) as procs:
        for j, item in enumerate(procs.imap(task, range(len(draws))), 1):
            rows.append(item)
            if j % 200 == 0 or j in (10, 50):
                print(j, round(time.monotonic() - started, 1), flush=True)
    x, y = zip(*rows)
    np.savez("synthetic_counts.npz", x=x, y=y)


def infer():
    from pxrd.expand.sparse import load

    with np.load("synthetic_counts.npz") as z:
        x, y = z["x"], z["y"]
    assert len(y) == TRAIN + HOLDOUT and np.isfinite(x).all()
    model = ExtraTreesClassifier(
        n_estimators=300, min_samples_leaf=3, random_state=SEED, n_jobs=1
    ).fit(x[:TRAIN], y[:TRAIN])
    print("synthetic holdout", model.score(x[TRAIN:], y[TRAIN:]), flush=True)
    ids, elements, profiles = read_inputs()
    _, _, pool, bank = load(elements)
    choices = beams()
    assert set(ids) == set(choices)
    data = np.stack(
        [features(y, e, choices[sid], bank, pool) for sid, e, y in zip(ids, elements, profiles)]
    )
    prob = model.predict_proba(data)
    final = {}
    for sid, ps in zip(ids, prob):
        options = [d[0] for d in choices[sid]]
        feasible = [i for i, t in enumerate(options) if not t.missing]
        select = feasible if feasible else list(range(len(options)))
        final[sid] = options[max(select, key=lambda k: ps[k])]
    print("phase counts", np.bincount([len(s.rows) for s in final.values()]), flush=True)
    Path("count_probs.json").write_text(json.dumps(dict(zip(ids, prob.tolist()))))
    submit("auto", final)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers", type=int, default=int(os.environ.get("JOBS", "4")))
    p.add_argument("--simulate", action="store_true")
    a = p.parse_args()
    if a.simulate:
        simulate(a.workers)
    infer()
