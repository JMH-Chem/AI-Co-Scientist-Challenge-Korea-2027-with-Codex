"""Rank public mixtures by integrated intensity evidence and structural agreement.

Use one fixed instrumental shape per scan, ignoring the identities of the
reference phases. Only structure comparisons between proposed cells occur here.
"""

import argparse
import json
import time
from collections import Counter
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from pymatgen.analysis.structure_matcher import StructureMatcher
from scipy.special import log_ndtr, logsumexp

from pxrd.coverage import distinct_match
from pxrd.library import get_structure
from pxrd.refit import run
from pxrd.refit.contrast import fixed_ranking, robust_cost
from pxrd.refit.fit import Background
from pxrd.refit.flexible import Flexible, Response, prior
from pxrd.refit.select import read

ARMS = ("likelihood", "flat", "weak", "weighted", "robust", "pooled", "uniform_groups")


def volume(gram, amplitudes, height_scale=0.5):
    """Approximate the integral over unknown positive peak heights.

    The Fisher matrix is for peak-normalized components after background
    projection. A broad Gaussian prevents singularities. Each probability
    of positive height uses the marginal variance, ignoring correlations in
    the probability of lying in the positive orthant.
    """
    h = np.asarray(amplitudes)
    precision = gram + np.eye(len(h)) / height_scale**2
    sign, logdet = np.linalg.slogdet(precision)
    if sign <= 0:
        raise ValueError("invalid amplitude precision")
    sd = np.sqrt(np.diag(np.linalg.inv(precision)))
    smooth = np.hypot(h, sd)
    flat = -0.5 * (logdet + (h @ h) / height_scale**2) + log_ndtr(h / sd).sum()
    weak = flat - 0.5 * np.log(smooth + 0.01).sum()
    return float(flat), float(weak)


def signals(scan, group, shape):
    fit = scan.fit(group, shape)
    if not fit.active:
        return None
    columns = scan.design(group, shape)
    columns /= np.maximum(columns.max(axis=1), 1e-12)[:, None]
    weights = scan.counts / np.maximum(fit.mean, max(0.25 / scan.counts, 1e-5))
    x = Background(weights).project(columns)
    flat, weak = volume(x @ x.T, fit.amplitudes)
    dev = -0.5 * fit.dev
    # Fixed inverse-variance comparison without a positivity-violating
    # projection on nuisance amplitudes.
    wls = -0.5 * (scan.energy - scan.linear(group, shape)) * scan.counts
    robust = -0.5 * (robust_cost(scan, fit)[1] - prior(shape))
    return dict(
        likelihood=dev, flat=dev + flat, weak=dev + weak, weighted=wls + weak, robust=robust + weak
    )


class Compatible:
    """Test only candidates with a common multiset of reduced formulas."""

    def __init__(self, db):
        self.db = db
        self.matcher = StructureMatcher(ltol=0.2, stol=0.3, angle_tol=5)
        self.formula = lru_cache(maxsize=512)(self._formula)
        self.cell = lru_cache(maxsize=96)(lambda row: get_structure(db, row + 1))
        self.single = lru_cache(maxsize=4096)(self._match)

    def _formula(self, row):
        return self.db.execute(
            "select formula from systems where id=?", (int(row) + 1,)
        ).fetchone()[0]

    def _match(self, a, b):
        return a == b or (
            self.formula(a) == self.formula(b) and self.matcher.fit(self.cell(a), self.cell(b))
        )

    def __call__(self, first, second):
        if sorted(map(self.formula, first)) != sorted(map(self.formula, second)):
            return False
        return distinct_match(
            [[b for b in second if self.single(min(a, b), max(a, b))] for a in first]
        )


def choose(scores, match, window=12):
    """Compare local support for each actual output without transitive merging."""
    out = {}
    for key in ("likelihood", "flat", "weak", "weighted", "robust"):
        out[key] = min(scores, key=lambda row: (-scores[row][key], row))
    # Correctness is measured on whole mixtures. A chain of two matches need
    # not imply a third match, so do not replace groups by connected components.
    best = scores[out["robust"]]["robust"]
    close = [r for r in sorted(scores) if scores[r]["robust"] >= best - window]
    mass = {}
    for r in close:
        peers = [v for v in close if v == r or match(r, v)]
        total = float(logsumexp([scores[v]["robust"] for v in peers]))
        mass[r] = (total, total - np.log(len(peers)))
    for i, key in enumerate(("pooled", "uniform_groups")):
        out[key] = min(close, key=lambda r: (-mass[r][i], -scores[r]["robust"], r))
    return out


def alternatives(y, db, log, selected, cap):
    previous = tuple(selected["contrast_wls"])
    result = dict.fromkeys(ARMS, previous)
    if "contrast" not in log:
        return result, 0
    layer = len(previous) - 1
    if log["levels"][layer]["missing"]:
        return result, 0
    if log["contrast"]["depth"] != layer + 1:
        raise ValueError("inconsistent count")
    retained = {tuple(row) for row in log["shortlist"][layer]}
    required = set()
    for v in selected.values():
        if tuple(v) not in retained:
            raise ValueError("selection outside retained set")
        required.add(tuple(v))
    # Preserve full coverage, including repeated elements shared across phases.
    eq = Compatible(db)

    def symbols(row):
        return frozenset().union(*(eq.formula(r) for r in row))

    full = symbols(previous)
    candidates = sorted(r for r in retained if symbols(r) == full)
    scan = Flexible(y, db)
    shape = Response(**log["contrast"]["shape"])
    preview = fixed_ranking(scan, candidates, shape)[:cap]
    scores = {}
    for row in sorted(set(preview) | required):
        if (s := signals(scan, row, shape)) is not None:
            scores[row] = s
    if scores:
        result.update(choose(scores, eq))
    return result, len(scores)


def task(i):
    sid = ids[i]
    sel = picks[sid]
    new, n = alternatives(profiles[i], run.db, logs[sid], sel, limit)
    return sid, dict(F=sel["contrast_wls"], **new), n


def main(args):
    global ids, profiles, logs, picks, limit
    ids, _, profiles = run.read(args.inputs)
    logs, picks = map(read, (args.fits, args.choices))
    limit = args.cap
    if not 1 <= limit <= 128 or set(ids) != logs.keys() or set(ids) != picks.keys():
        raise ValueError("invalid inputs or limit")
    start = time.monotonic()
    changes = Counter()
    with args.output.open("x") as f, Pool(args.workers, initializer=run.startup) as workers:
        for j, (name, results, n) in enumerate(workers.imap(task, range(len(ids))), 1):
            print(json.dumps([name, results], allow_nan=False, separators=(",", ":")), file=f)
            changes.update(examined=int(n > 0), finalists=n)
            for k in ARMS:
                if tuple(results["F"]) != results[k]:
                    changes[k] += 1
            if j in (1, 10, len(ids)) or j % 100 == 0:
                f.flush()
                print(j, dict(changes), round(time.monotonic() - start, 1), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("fits", type=Path)
    parser.add_argument("choices", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--cap", type=int, default=20)
    main(parser.parse_args())
