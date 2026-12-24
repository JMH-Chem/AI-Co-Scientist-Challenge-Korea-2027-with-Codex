"""Search for a weak phase using the information left after fitting co-phases.

An input-only extension to FB. The provisional phase count stays fixed.
Binned sticks are used only in retrieval. The final ranking recomputes Bragg
angles from the exact public cells on the measurement grid.
"""

import argparse
import json
import time
from collections import Counter
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pxrd_response
from scipy.linalg import solve_triangular

from pxrd.common import GRID, WAVELENGTH
from pxrd.expand.sparse import load
from pxrd.refit import balance, run
from pxrd.refit.evidence import Compatible
from pxrd.refit.flexible import Flexible, Response
from pxrd.refit.frequency import distribution, type_key
from pxrd.refit.pairs import Residual
from pxrd.refit.quantize import revise
from pxrd.refit.rescue import closures
from pxrd.refit.retrieve import Catalogue
from pxrd.refit.select import read
from pxrd.refit.spectral import WAVES
from pxrd.search.beam import leaders

BASE = "blend_mild_pool"
CENTERS = np.arange(len(GRID)) * 2


@lru_cache(maxsize=4)
def hats(size, intervals):
    if intervals <= 0 or size <= intervals or (size - 1) % intervals:
        raise ValueError("invalid uniform knot basis")
    coordinate = np.linspace(0.0, intervals, size)
    knots = np.arange(intervals + 1, dtype=float)
    values = np.maximum(1 - np.abs(coordinate[None] - knots[:, None]), 0.0)
    values.flags.writeable = False
    return values


def nuisance(model):
    """Orthonormal row basis for the spline and projected co-phase columns."""
    root = model.bg.root
    design = hats(len(root), model.bg.blocks) * root
    chol = np.linalg.cholesky(design @ design.T)
    basis = solve_triangular(chol, design, lower=True, check_finite=False)
    if model.nuisance is not None:
        basis = np.vstack([basis, model.nuisance])
    return basis


def profiles(shape, root):
    """Whitened column for one unit stick at each 0.02-degree grid point.

    Tail length is three FWHM in this fast screen. The separate wave centres
    are included even when one would lie just outside the detector.
    """
    if (
        shape.width <= 0
        or shape.width > 0.41
        or not 0 <= shape.eta <= 1
        or not 0 <= shape.alpha <= 1
        or abs(shape.zero) > 0.01
        or root.shape != (8501,)
    ):
        raise ValueError("invalid instrument shape or grid")
    pairs = list(zip(WAVES, (shape.alpha, 1 - shape.alpha))) if shape.split else [(WAVELENGTH, 1.0)]
    wave = np.sin(np.radians(0.5 * GRID)) / WAVELENGTH
    half = int(np.ceil(300 * shape.width)) + (21 if shape.split else 2)
    offsets = np.arange(-half, half + 1)
    values = np.zeros((len(GRID), len(offsets)))
    for wavelength, strength in pairs:
        delta = 2 * np.degrees(np.arcsin(wavelength * wave)) + shape.zero - GRID
        sq = ((0.01 * offsets[None] - delta[:, None]) / shape.width) ** 2
        values += (
            strength
            * (sq <= 9.0)
            * ((1 - shape.eta) * np.exp(-4 * np.log(2) * sq) + shape.eta / (1 + 4 * sq))
        )
    padded = np.pad(root, (half, half))
    values *= np.lib.stride_tricks.sliding_window_view(padded, len(offsets))[::2]
    return values


def score(data, spans, model):
    """One-sided profile score in the orthogonal complement of known signals."""
    dense = profiles(model.shape, model.bg.root)
    probes = np.vstack([model.target, nuisance(model)])
    power = pxrd_response.information(data, spans, dense, probes)
    dot, total, known = power.T
    if not np.isfinite(power).all() or np.any(known > total * (1 + 1e-6) + 1e-9):
        raise ValueError("projection exceeds original power")
    # Limit leverage if the new phase is almost redundant with known columns.
    net = np.maximum(total - known, total * 0.03)
    return dot / np.sqrt(np.maximum(net, 1e-15))


def propose(scan, cat, rows, shape, limit=24):
    fit = scan.fit(rows, shape)
    if not fit.active:
        return []
    cat.learn(rows)
    options = set()
    for j in np.argsort(fit.drop, kind="stable")[:2]:
        held = rows[:j] + rows[j + 1 :]
        allowed = closures(cat, held)
        if not len(allowed):
            continue
        x = Residual(scan, held, shape)
        values = score(cat.bank.data, cat.bank.spans[allowed], x)
        for idx in leaders(values, limit):
            if values[idx] > 0:
                options.add(tuple(sorted((*held, int(allowed[idx])))))
    return sorted(options)


def task(i):
    sid = ids[i]
    log, old = fits[sid], decisions[sid]
    take = tuple(baseline[sid][arm])
    n = len(take)
    if (
        not 1 <= n <= 4
        or len(set(take)) != n
        or len(old["contrast_wls"]) != n
        or old["original"] != log["levels"][n - 1]["rows"]
        or old["contrast_wls"] != baseline[sid]["f"]
        or list(take) not in log["shortlist"][n - 1]
    ):
        raise ValueError("incorrect prior public prediction")
    out = dict(original=old["original"], f=old["contrast_wls"], balanced=take, informed=take)
    if n < 2 or "contrast" not in log or log["levels"][n - 1]["missing"]:
        return sid, log, out
    if log["contrast"]["depth"] != n:
        raise ValueError("changed predicted depth")
    scan = Flexible(observed[i], run.db)
    scan.counts = revise(observed[i], scan.counts)
    shape = Response(**log["contrast"]["shape"])
    choices = pool[i]
    cat = Catalogue(bank, choices, pool.sets(i, choices, bank), supports[i])
    extra = propose(scan, cat, take, shape)
    before = log["shortlist"][n - 1]
    new = [list(g) for g in extra if list(g) not in before]
    log["information_added"] = len(new)
    if new:
        before.extend(new)
        results, _ = balance.rank(observed[i], log, old, run.db, matcher, frequency)
        out["informed"] = results[BASE]
    return sid, log, out


def initialize():
    global matcher, frequency
    run.startup()
    matcher = Compatible(run.db)
    frequency = lru_cache(maxsize=16384)(lambda r: counts.get(type_key(run.db, r), 0))


def main(a):
    global ids, supports, observed, fits, decisions, baseline, arm, pool, bank, counts
    ids, supports, observed = run.read(a.inputs)
    fits, decisions, baseline = map(read, [a.fits, a.f, a.fb])
    if any(rows.keys() != set(ids) for rows in (fits, decisions, baseline)):
        raise ValueError("different observations")
    counts = distribution(a.frequency)
    arm = a.arm
    _, _, pool, bank = load(supports)
    stats = Counter()
    start = time.monotonic()
    with (
        a.output.open("x") as logs,
        a.choices.open("x") as predictions,
        Pool(a.workers, initializer=initialize) as workers,
    ):
        for j, (sid, log, choices) in enumerate(workers.imap(task, range(len(ids))), 1):
            for out, record in ((logs, log), (predictions, choices)):
                print(json.dumps([sid, record], separators=(",", ":"), allow_nan=False), file=out)
            stats.update(
                examined=int("information_added" in log),
                added=log.get("information_added", 0),
                changed=int(choices["balanced"] != choices["informed"]),
            )
            if j in (1, 10, len(ids)) or j % 100 == 0:
                print(j, dict(stats), round(time.monotonic() - start, 2), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for label in ("inputs", "fits", "f", "fb", "frequency", "output", "choices"):
        p.add_argument(label, type=Path)
    p.add_argument("--arm", choices=[BASE, "balanced"], default=BASE)
    p.add_argument("--workers", type=int, default=1)
    main(p.parse_args())
