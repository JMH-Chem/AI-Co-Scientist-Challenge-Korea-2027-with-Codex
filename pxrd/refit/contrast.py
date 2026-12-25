"""Search for weak co-phases at fixed predicted count after instrument fitting."""

import argparse
import json
import time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import fftconvolve

from pxrd.common import GRID, WAVELENGTH
from pxrd.expand import segments
from pxrd.expand.sparse import load_refit
from pxrd.refit import run
from pxrd.refit.fit import Background, normalized
from pxrd.refit.flexible import Flexible, from_record, prior
from pxrd.refit.profile import kernel
from pxrd.refit.rank import eligible
from pxrd.refit.rescue import closures
from pxrd.refit.retrieve import Catalogue
from pxrd.refit.select import read
from pxrd.refit.spectral import WAVES
from pxrd.search.beam import leaders, project_blocks


def backproject(x, h):
    """Interpolate a filtered 0.01° observation onto a 0.02° line bank."""
    response = kernel(h.width, h.eta, 0.01)[0]
    smoothed = fftconvolve(np.atleast_2d(x), response[None, :], axes=1, mode="same")
    support = np.linspace(5.0, 90.0, 8501)
    waves = list(zip(WAVES, (h.alpha, 1 - h.alpha))) if h.split else [(WAVELENGTH, 1.0)]
    transformed = np.zeros((len(smoothed), len(GRID)))
    for wave, weight in waves:
        angle = 2 * np.degrees(np.arcsin(np.sin(np.radians(GRID * 0.5)) * (wave / WAVELENGTH)))
        for out, y in zip(transformed, smoothed):
            out += weight * np.interp(angle + h.zero, support, y, left=0.0, right=0.0)
    return transformed


def parents(scan, fitted):
    """Release at most two weak phases, or the only one for single-phase fits."""
    rows = fitted.rows
    k = len(rows)
    order = np.argsort(fitted.drop, kind="stable")
    if k == 1:
        yield (), scan.full.baseline(scan.y)
        return
    for j in order[:2]:
        other = rows[:j] + rows[j + 1 :]
        reduced = scan.fit(other, fitted.shape)
        yield other, reduced.mean


def innovations(scan, mean, h):
    """Three noise models for weak peaks hidden near dominant reflections."""
    # One pass keeps the measured weights. Another uses counts predicted by
    # the co-phases, so a positive weak peak does not erase its own evidence.
    # The last adds excess variance near strong peaks to absorb shape errors.
    floor = max(0.001, 2.0 / scan.counts)
    average = np.maximum(mean, floor)
    extra = gaussian_filter1d(average, max(1.0, h.width / 0.02355))
    variances = [scan.var, average, average + 0.0025 * scan.counts * extra**2]
    resid = []
    for var in variances:
        obj = Background(1.0 / var)
        value = obj.project(scan.y - mean)
        # Limit the impact of a few gross outliers in the score view.
        if len(resid) == 1:
            value = np.clip(value, -8 / np.sqrt(scan.counts), 8 / np.sqrt(scan.counts))
        resid.append(value * obj.root)
    return backproject(np.stack(resid), h)


def extend(scan, cat, previous, cap=42):
    """Only replacements satisfying all elements enter the second pass."""
    shape = previous.shape
    extra = set()
    for fixed, mean in parents(scan, previous):
        allowed = closures(cat, fixed)
        if not len(allowed):
            continue
        probes = innovations(scan, mean, shape)
        values = segments.apply(project_blocks, cat.bank.data, cat.bank.spans[allowed], probes.T)
        for column in values.T:
            for j in leaders(column, cap):
                if column[j] > 0.0:
                    extra.add(tuple(sorted((*fixed, int(allowed[j])))))
    return sorted(extra)


def fixed_ranking(scan, groups, shape):
    """Full-grid projected least squares after the coarse line-bank scan."""
    from pxrd.search.beam import fit

    refs = {}
    keys = sorted({r for rows in groups for r in rows})
    for i in range(0, len(keys), 48):
        part = keys[i : i + 48]
        x = scan.design(part, shape)
        refs.update(zip(part, normalized(scan.full.project(x)).astype("f")))
    query = normalized(scan.whiten).astype("f")
    # Chemistry was filtered before this call, so all groups pass identically.
    symbols = {r: frozenset() for r in keys}
    states = fit(groups, groups[0], query, refs, symbols, frozenset())
    states.sort(key=lambda state: (state.loss, state.rows))
    return [s.rows for s in states]


def score(trial):
    return not trial.active, trial.dev + prior(trial.shape), trial.rows


def robust_cost(scan, trial):
    """Pseudo-Huber likelihood for the variance-stabilized residual."""
    correction = 0.375
    u = 2 * np.sqrt(scan.y * scan.counts + correction)
    v = 2 * np.sqrt(trial.mean * scan.counts + correction)
    cost = 18 * np.sum(np.sqrt(1 + ((u - v) / 3) ** 2) - 1)
    return not trial.active, float(cost + prior(trial.shape)), trial.rows


def ranked(scan, groups, shape, previous, cap=10):
    unique = sorted(set(groups))
    first = fixed_ranking(scan, unique, shape)[:cap]
    cases = {previous.rows: previous}
    for rows in first:
        if rows not in cases:
            cases[rows] = scan.fit(rows, shape)
    for trial in sorted(cases.values(), key=score)[:4]:
        if trial.rows != previous.rows:
            cases[trial.rows] = scan.polish(trial.rows, shape, steps=2)
    return (
        first[0],
        min(cases.values(), key=score),
        min(cases.values(), key=lambda a: robust_cost(scan, a)),
    )


def needs_check(level):
    if "shifted" in level or "metric_row" in level:
        return False
    return (
        level["missing"] > 0
        or not level["active"]
        or (level["gap"] is not None and level["gap"] < 25)
        or level["dev"] > 8501 * 1.065
        or level["positive"] > 7.0
        or min(level["drop"]) < 300.0
    )


def update(scan, cat, request, previous):
    layer = len(previous) - 1
    item = request["levels"][layer]
    if list(previous) != item["rows"]:
        raise ValueError("expected the chosen model at its predicted depth")
    choices = dict.fromkeys(
        ["original", "wls", "profile", "contrast", "robust", "contrast_wls"], previous
    )
    if not needs_check(item):
        return request, choices
    original = [tuple(a) for a in request["shortlist"][layer]]
    cat.learn(sorted({r for rows in original for r in rows}))
    valid = eligible(original, cat)
    if previous not in valid:
        raise ValueError("the selected arm did not maximize element coverage")
    fitted = scan.polish(previous, from_record(item))
    wls, corrected, _ = ranked(scan, valid, fitted.shape, fitted)
    additions = sorted(set(extend(scan, cat, corrected)) - set(original))
    if item["missing"]:
        additions = []
    if additions:
        updated, rescored, robust = ranked(scan, valid + additions, corrected.shape, corrected, 16)
        request["shortlist"][layer].extend(additions)
    else:
        updated, rescored, robust = ranked(scan, valid, corrected.shape, corrected, 16)
    choices.update(
        wls=wls,
        profile=corrected.rows,
        contrast=rescored.rows,
        robust=robust.rows,
        contrast_wls=updated,
    )
    request["contrast"] = {
        "depth": layer + 1,
        "added": len(additions),
        "score": score(rescored)[1],
        "start": score(fitted)[1],
        "shape": rescored.shape._asdict(),
    }
    return request, choices


def task(i):
    sid = ids[i]
    log = records[sid]
    old = tuple(picks[sid][args.method])
    rows = pool[i]
    cat = Catalogue(bank, rows, pool.sets(i, rows, bank), symbols[i])
    best, choices = update(Flexible(y[i], run.db, args.separate), cat, log, old)
    return sid, best, choices


def main(options):
    global args, ids, symbols, y, records, picks, pool, bank
    args = options
    ids, symbols, y = run.read(args.inputs)
    records, picks = map(read, (args.fits, args.predictions))
    if records.keys() != set(ids) or picks.keys() != set(ids):
        raise ValueError("unmatched observations")
    _, _, pool, bank = load_refit(symbols)
    start = time.monotonic()
    stats = Counter()
    with (
        args.output.open("x") as log,
        args.choices.open("x") as out,
        Pool(args.workers, initializer=run.startup) as procs,
    ):
        for j, (sid, q, selected) in enumerate(procs.imap(task, range(len(ids))), 1):
            for f, data in ((log, q), (out, selected)):
                print(json.dumps([sid, data], allow_nan=False, separators=(",", ":")), file=f)
            stats.update(examined=int("contrast" in q), added=q.get("contrast", {}).get("added", 0))
            for k, item in selected.items():
                if item != selected["original"]:
                    stats[k] += 1
            if j in (1, 10, len(ids)) or j % 100 == 0:
                log.flush()
                out.flush()
                print(j, dict(stats), round(time.monotonic() - start, 1), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("fits", type=Path)
    p.add_argument("predictions", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("choices", type=Path)
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--method", default="mixed")
    p.add_argument("--separate", action="store_true")
    main(p.parse_args())
