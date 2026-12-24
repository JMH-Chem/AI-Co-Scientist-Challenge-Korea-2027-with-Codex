"""Soft support for fitted phase fractions in ambiguous, fixed-depth candidates.

Read a previously verified FB choice file, the accompanying fits and the
observations. No synthetic targets or official outcomes enter this stage.
"""

import argparse
import json
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.special import log_ndtr

from pxrd.refit import choice, run
from pxrd.refit.fit import Background
from pxrd.refit.flexible import Flexible, Response
from pxrd.refit.quantize import revise
from pxrd.refit.select import read

ARMS = ("support", "jacobian", "amount")


def evidence(a, gram, floor=0.05):
    """Approximate the probability of all height fractions exceeding a floor.

    Marginal normal CDFs include covariance with the total fitted amplitude.
    Their product neglects dependence between inequalities. The second part
    is the Laplace volume for a prior uniform in fractions and log total.
    """
    a = np.asarray(a, float)
    g = np.asarray(gram, float)
    n = len(a)
    if (
        not 1 <= n <= 4
        or g.shape != (n, n)
        or not 0 <= floor < 1 / n
        or not np.isfinite(a).all()
        or a.min() <= 0
        or not np.isfinite(g).all()
    ):
        raise ValueError("invalid mixture parameters")
    if n == 1:
        return np.zeros(2)
    eig, axes = np.linalg.eigh((g + g.T) / 2)
    if eig[-1] <= 0 or eig[0] < -1e-8 * eig[-1]:
        raise ValueError("invalid information matrix")
    eig = np.maximum(eig, eig[-1] * 1e-8)
    cov = (axes / eig) @ axes.T

    def probability(t):
        h = np.eye(n) - t
        variance = np.einsum("ij,ij->i", h @ cov, h)
        return log_ndtr((h @ a) / np.sqrt(variance)).sum()

    # Mix the lower bound with 10% unrestricted evidence. Retain candidates
    # with small fitted amplitudes even if the proposed convention fails.
    positive = probability(0.0)
    delta = min(0.0, probability(floor) - positive)
    penalty = np.logaddexp(np.log(0.10), np.log(0.90) + delta)
    jacobian = -0.5 * np.log(eig).sum() - n * np.log(a.sum()) + positive
    return np.array([penalty, jacobian])


def correction(scan, fit):
    x = scan.design(fit.rows, fit.shape)
    x /= np.maximum(x.max(axis=1)[:, None], 1e-12)
    w = scan.counts / np.maximum(fit.mean, max(0.25 / scan.counts, 1e-5))
    design = Background(w).project(x)
    return evidence(fit.amplitudes, design @ design.T)


def updated(item, terms):
    base = np.asarray(item["base"])
    if terms.shape != (len(base), 2) or not np.isfinite(terms).all():
        raise ValueError("invalid evidence")
    support, volume = terms.T
    limited = np.clip(volume - volume[base.argmax()], -1.5, 1.5)
    return {
        arm: choice.select(dict(item, base=base + delta))
        for arm, delta in zip(ARMS, (support, limited, support + limited), strict=True)
    }


def select(y, log, item, db):
    groups = item["groups"]
    selected = item["balanced"]
    if selected != choice.select(item) or selected not in groups:
        raise ValueError("different reference choice")
    n = len(selected)
    if (
        not 1 <= n <= 4
        or len(item["original"]) != n
        or log["levels"][n - 1]["rows"] != item["original"]
        or any(len(g) != n or g not in log["shortlist"][n - 1] for g in groups)
    ):
        raise ValueError("unmatched shortlist")
    result = dict(original=item["original"], f=item["f"], balanced=selected)
    if len(groups) == 1 or n < 2:
        return dict(result, **dict.fromkeys(ARMS, selected))
    h = Response(**log["contrast"]["shape"])
    scan = Flexible(y, db)
    scan.counts = revise(y, scan.counts)
    terms = []
    for group in groups:
        fitted = scan.fit(tuple(group), h)
        if not fitted.active:
            raise ValueError("inactive recovery candidate")
        terms.append(correction(scan, fitted))
    return dict(result, **updated(item, np.stack(terms)))


def task(i):
    sid = names[i]
    return sid, select(profiles[i], logs[sid], features[sid], run.db)


def main(args):
    global names, profiles, logs, features
    names, _, profiles = run.read(args.inputs)
    logs, features = read(args.log), read(args.candidates)
    if set(names) != logs.keys() or features.keys() != logs.keys():
        raise ValueError("unmatched inputs")
    totals = Counter()
    with args.output.open("x") as out, Pool(args.workers, initializer=run.startup) as pool:
        for sid, choices in pool.imap(task, range(len(names)), chunksize=8):
            totals.update({name: int(choices[name] != choices["balanced"]) for name in ARMS})
            print(json.dumps([sid, choices], allow_nan=False, separators=(",", ":")), file=out)
    print(len(names), dict(totals))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("log", type=Path)
    p.add_argument("candidates", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--workers", type=int, default=1)
    main(p.parse_args())
