"""Compare phase intensity conventions using only fitted powder patterns.

The mass and volume estimates are relative factors under an ideal random-powder
model. The diagnostic conditions on a selected fit and reports aggregates.
It cannot identify the true mixing ratios or validate the phase assignments.
"""

import argparse
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
import pxrd_cpu
from pymatgen.core import Element

from pxrd.refit import run
from pxrd.refit.flexible import Flexible, from_record
from pxrd.refit.lines import inputs
from pxrd.refit.select import read

SCALES = ("height", "area", "stick", "mass", "volume", "atom")
QUANTILES = [0.05, 0.25, 0.5, 0.75, 0.95]


@lru_cache(maxsize=118)
def weight(z):
    return float(Element.from_Z(z).atomic_mass)


def physical(z, frac, cell):
    """Unnormalised integrated intensities per mass, volume and atom.

    A cell with double the volume and twice as many atoms has four times
    the raw stick intensity at its allowed reflections. Each of the three
    normalisations cancels this arbitrary supercell factor.
    """
    mass = sum(weight(i) for i in z)
    v = abs(np.linalg.det(np.frombuffer(cell, "<f8").reshape(3, 3)))
    if not mass > 0 or not v > 0:
        raise ValueError("zero mass or volume")
    raw = pxrd_cpu.integrated(z, frac, cell)
    if not np.isfinite(raw) or raw <= 0:
        raise ValueError("no diffraction in the measurement window")
    return raw / (v * np.array([mass, v, len(z)]))


def factors(scan, rows, shape):
    """Peak heights for equal amounts, with a common instrument response."""
    patterns = scan.design(rows, shape)
    high = patterns.max(axis=1)
    area = patterns.sum(axis=1)
    values = []
    for r, maximum, total in zip(rows, high, area, strict=True):
        sticks = scan.bragg(r)[:, 1].sum()
        if min(maximum, total, sticks) <= 0:
            raise ValueError("empty phase")
        absolute = physical(*inputs(scan.db, r))
        values.append(np.r_[1.0, maximum / total, maximum, maximum / sticks * absolute])
    return np.vstack(values)


def centered(x):
    data = np.asarray(x, dtype=float)
    if data.ndim != 2 or not np.isfinite(data).all() or data.min() <= 0:
        raise ValueError("positive finite components required")
    log = np.log(data)
    return log - log.mean(axis=0)


def contrast(height, unit):
    """Centred log amount differences for every normalisation."""
    observed = centered(np.asarray(height)[:, None])
    theory = centered(unit)
    if len(observed) < 2 or len(observed) != len(theory):
        raise ValueError("expected multiple phases of the same mixture")
    return observed - theory, theory


def report(rows):
    if not rows:
        raise ValueError("no eligible mixtures")
    n = sum(len(a) - 1 for a, _ in rows)
    values = np.vstack([a for a, _ in rows])
    units = np.vstack([u for _, u in rows])
    spread = np.stack([np.ptp(a, axis=0) for a, _ in rows])
    summary = {}
    for i, key in enumerate(SCALES):
        u = units[:, i]
        denom = float(u @ u)
        summary[key] = dict(
            sd=float(np.linalg.norm(values[:, i]) / np.sqrt(n)),
            slope=float(values[:, 0] @ u / denom) if denom > 1e-12 else None,
            log_range=np.quantile(spread[:, i], QUANTILES).tolist(),
            within_10=int((spread[:, i] <= np.log(10)).sum()),
        )
    return dict(mixtures=len(rows), phases=len(values), scales=summary)


def usable(level):
    return (
        len(level["rows"]) >= 2
        and level["active"]
        and not level["missing"]
        and 0.90 <= level["dev"] / 8501 <= 1.08
        and min(level["height"]) > 0
        and not {"metric_row", "shifted"}.intersection(level)
    )


def shares(records):
    """Fraction of fitted peak height with the weakest relative signal."""
    values = np.array([min(r["height"]) / sum(r["height"]) for r in records])
    return dict(
        mixtures=len(values),
        below_005=int((values < 0.05).sum()),
        minimum_quantiles=np.quantile(values, QUANTILES).tolist(),
    )


def study(folder, fits, picks, method):
    ids, _, y = run.read(folder)
    logs, proposals = read(fits), read(picks)
    if logs.keys() != set(ids) or proposals.keys() != set(ids):
        raise ValueError("unmatched observations")
    run.startup()
    records = []
    for sid, profile in zip(ids, y, strict=True):
        selected = proposals[sid][method]
        level = logs[sid]["levels"][len(selected) - 1]
        if level["rows"] != selected:
            raise ValueError("expected original selected fits")
        if usable(level):
            scan = Flexible(profile, run.db)
            unit = factors(scan, tuple(selected), from_record(level))
            records.append((level, contrast(level["height"], unit)))
    out = {}
    for k in ("all", 2, 3, 4):
        subset = [(r, a) for r, a in records if k == "all" or len(r["rows"]) == k]
        if subset:
            group = report([a for _, a in subset])
            group["fractions"] = shares([r for r, _ in subset])
            strong = [r for r, _ in subset if min(r["drop"]) >= 300]
            if strong:
                group["detected"] = shares(strong)
            out[str(k)] = group
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("fits", type=Path)
    p.add_argument("picks", type=Path)
    p.add_argument("--method", default="gated")
    a = p.parse_args()
    print(json.dumps(study(a.inputs, a.fits, a.picks, a.method), indent=2, allow_nan=False))
