"""Build near-tie contrasts for a regularized conditional choice model.

This stage is input only. It must reproduce the existing FB cases and decisions
before fitting a correction. Row indices are keys to retrieve physical features,
never model inputs.
"""

import argparse
import json
import time
from collections import Counter
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

from pxrd.refit import balance, run
from pxrd.refit.contrast import fixed_ranking, robust_cost
from pxrd.refit.evidence import Compatible, volume
from pxrd.refit.fit import Background
from pxrd.refit.flexible import Flexible, Response, prior
from pxrd.refit.frequency import distribution, type_key
from pxrd.refit.quantize import revise
from pxrd.refit.select import read

STRUCTURE = ("prevalence", "common", "orbits", "formula", "arity", "atom_volume", "size", "lines")
OBSERVED = ("poisson", "robust", "precision", "weak", "height", "minimum", "drop", "overlap")
FEATURES = STRUCTURE + OBSERVED


def features(z, cell, reduced, kind, freq, peaks):
    """Anonymous structural and peak statistics. No row or source information."""
    name = kind.split("/", 1)[-1] if kind is not None else ""
    weights = peaks[:, 1]
    eff = weights.sum() ** 2 / max(1.0e-12, weights @ weights)
    return np.array(
        [
            np.log1p(freq / 2),
            np.log1p(freq / balance.KNEE),
            np.log1p(len(name)),
            np.log(len(reduced)),
            float(len(set(reduced))),
            np.log(abs(np.linalg.det(cell)) / len(z)),
            np.log(len(z)),
            np.log1p(eff),
        ]
    )


def uncertainty(scan, trial):
    """Joint amplitude uncertainty after eliminating the fitted background."""
    group = trial.rows
    columns = scan.design(group, trial.shape)
    columns /= np.maximum(columns.max(axis=1), 1.0e-12)[:, None]
    precision = scan.counts / np.maximum(trial.mean, max(0.25 / scan.counts, 1.0e-5))
    x = Background(precision).project(columns)
    gram = x @ x.T
    amplitudes = trial.amplitudes
    flat, weak = volume(gram, amplitudes)
    # Ratios and effective separation remove dependence on the arbitrary
    # intensity scale of the original structure factors.
    ratios = amplitudes / max(amplitudes.max(), 1e-9)
    norms = np.sqrt(np.maximum(np.diag(gram), 1e-12))
    correlation = gram / np.outer(norms, norms)
    return [
        flat,
        2 * (weak - flat),
        np.log(0.01 + ratios).sum(),
        np.log(0.005 + ratios.min()),
        np.log1p(min(1000.0, trial.drop.min())),
        np.sum(np.triu(correlation**2, k=1)),
    ]


def prepared(scan, scores, structural, frequency, match):
    """Match the FB active set and uncorrected relative utilities exactly."""
    candidates = sorted(scores)
    costs = np.array([scores[g][:2] for g in candidates], float)
    costs -= costs.min(axis=0)
    blend = costs.mean(axis=1)
    idx = np.flatnonzero(np.minimum(costs[:, 0], blend) <= 20.0)
    groups = [candidates[i] for i in idx]
    if len(groups) == 1:
        return dict(groups=groups)
    utility = -blend[idx] - 0.5 * np.array([balance.penalty(g, frequency) for g in groups])
    obs = []
    for group in groups:
        wls, dev, fit = scores[group]
        robust = 0.5 * (robust_cost(scan, fit)[1] - prior(fit.shape))
        obs.append([0.5 * (wls - dev), 0.5 * (wls + dev) - robust, *uncertainty(scan, fit)])
    chemistry = np.stack([sum(structural(r) for r in group) for group in groups])
    raw = np.column_stack([chemistry, obs])
    # The model is asked only about changes relative to the uncorrected winner.
    # A large absolute residual or a single implausible model cannot dominate.
    delta = np.clip(raw - raw[utility.argmax()], -4.0, 4.0)
    if delta.shape[1] != len(FEATURES) or not np.isfinite(delta).all():
        raise ValueError("invalid candidate features")
    return dict(
        groups=groups,
        peers=balance.neighborhood(groups, match),
        base=utility.tolist(),
        x=delta.tolist(),
    )


def correction(x, beta):
    """Bound the per-candidate correction in natural log units."""
    return 3.0 * np.tanh((x @ beta) / 3.0)


def select(record, beta=None):
    groups = record["groups"]
    if len(groups) == 1:
        return groups[0]
    score = np.asarray(record["base"])
    if beta is not None:
        score = score + correction(np.asarray(record["x"]), beta)
    peers = record["peers"]
    if not np.isfinite(score).all() or len(score) != len(groups) or len(groups) != len(peers):
        raise ValueError("invalid grouped scores")
    mass = [float(logsumexp(score[indices])) for indices in peers]
    best = min(range(len(groups)), key=lambda i: (-mass[i], -score[i], groups[i]))
    return groups[best]


def contrasts(y, record, earlier, db, match, frequency, structure):
    prev = tuple(earlier["contrast_wls"])
    layer = len(prev) - 1
    if not 0 <= layer < 4 or len(set(prev)) != len(prev):
        raise ValueError("invalid phase assignment")
    if (
        earlier["original"] != record["levels"][layer]["rows"]
        or list(prev) not in record["shortlist"][layer]
    ):
        raise ValueError("inconsistent initial prediction")
    if "contrast" not in record or record["levels"][layer]["missing"]:
        return dict(groups=[prev])
    if record["contrast"]["depth"] != len(prev):
        raise ValueError("different phase count")

    def symbols(group):
        return frozenset().union(*(match.formula(r) for r in group))

    full = symbols(prev)
    valid = sorted({tuple(g) for g in record["shortlist"][layer] if symbols(g) == full})
    if len(valid) < 2:
        return dict(groups=[prev])
    scan = Flexible(y, db)
    scan.counts = revise(y, scan.counts)
    shape = Response(**record["contrast"]["shape"])
    options = fixed_ranking(scan, valid, shape)[:24]
    scored = {}
    for group in sorted(set(options) | {prev}):
        trial = scan.fit(group, shape)
        if trial.active:
            cost = (scan.energy - scan.linear(group, shape)) * scan.counts
            scored[group] = 0.5 * cost, 0.5 * trial.dev, trial
    if prev not in scored:
        return dict(groups=[prev])
    return prepared(scan, scored, lambda r: structure(r, scan), frequency, match)


def initialize():
    global matcher, label, freq
    run.startup()
    matcher = Compatible(run.db)
    label = lru_cache(maxsize=8192)(lambda r: type_key(run.db, r))
    freq = lru_cache(maxsize=8192)(lambda r: histogram.get(label(r), 0))


def structural(row, scan):
    numbers, cell = run.db.execute(
        "select numbers,cell from systems where id=?", (int(row) + 1,)
    ).fetchone()
    return features(
        np.frombuffer(numbers, "<i4"),
        np.frombuffer(cell, "<f8").reshape(3, 3),
        matcher.formula(row),
        label(row),
        freq(row),
        scan.bragg(row),
    )


def task(i):
    case = names[i]
    previous = choices[case]
    item = contrasts(profiles[i], logs[case], previous, run.db, matcher, freq, structural)
    item["original"] = previous["original"]
    item["f"] = previous["contrast_wls"]
    item["balanced"] = select(item)
    return case, item


def extract(a):
    global names, profiles, choices, logs, histogram
    names, _, profiles = run.read(a.inputs)
    logs, choices = map(read, (a.fits, a.decisions))
    if set(names) != logs.keys() or logs.keys() != choices.keys():
        raise ValueError("unmatched observations")
    histogram = distribution(a.frequency)
    check = read(a.compare) if a.compare else None
    if check is not None and check.keys() != logs.keys():
        raise ValueError("unmatched baseline")
    start = time.monotonic()
    stats = Counter()
    with a.output.open("x") as stream, Pool(a.workers, initializer=initialize) as workers:
        for j, (case, item) in enumerate(workers.imap(task, range(len(names))), 1):
            chosen = list(item["balanced"])
            if check is not None and check[case][a.arm] != chosen:
                raise ValueError("baseline changed")
            n = len(item["groups"])
            stats.update(changed=int(chosen != item["f"]), close=int(n > 1), options=n)
            print(json.dumps([case, item], allow_nan=False, separators=(",", ":")), file=stream)
            if j in (1, 10, len(names)) or j % 250 == 0:
                stream.flush()
                print(j, dict(stats), round(time.monotonic() - start, 1), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("fits", type=Path)
    p.add_argument("decisions", type=Path)
    p.add_argument("frequency", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--compare", type=Path)
    p.add_argument("--arm", default="blend_mild_pool")
    p.add_argument("--workers", type=int, default=1)
    extract(p.parse_args())
