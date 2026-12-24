"""Search a separate measured or computed catalogue under small cell changes."""

from functools import lru_cache

import numpy as np
import pxrd_cpu
from scipy.signal import fftconvolve

from pxrd.common import GRID, WAVELENGTH
from pxrd.library import SYMBOL
from pxrd.prototypes import shards, substitute
from pxrd.refit.profile import kernel
from pxrd.refit.spectral import WAVES
from pxrd.refit.strain import Conditional
from pxrd.search.beam import project_blocks

SCALES = np.arange(-30, 31) * 0.0015
PRIOR = np.exp(-0.12 * (SCALES / 0.03) ** 2).astype("f")


@lru_cache(maxsize=2)
def axes(split):
    ratio = np.sin(np.radians(GRID / 2))[None] / (1 + SCALES[:, None])
    return [
        2 * np.degrees(np.arcsin(ratio * (w / WAVELENGTH)))
        for w in (WAVES if split else [WAVELENGTH])
    ]


def probes(co):
    """Adjoint filters at the hypothesized Bragg positions, before fine fitting."""
    root = co.scan.full.root
    y = np.stack([co.resid * root, co.resid / root])
    binned = y[:, ::2].copy()
    binned[:, :-1] += 0.5 * y[:, 1::2]
    binned[:, 1:] += 0.5 * y[:, 1::2]
    broad = kernel(co.shape.width, co.shape.eta, 0.02)[0]
    signals = fftconvolve(binned, broad[None], mode="same", axes=1)
    alpha = getattr(co.shape, "alpha", 2 / 3)
    weights = (alpha, 1 - alpha) if co.shape.split else (1.0,)
    return [
        sum(
            weight * np.interp(angle, GRID, curve, left=0, right=0)
            for weight, angle in zip(weights, axes(co.shape.split), strict=True)
        ).T
        for curve in signals
    ]


def shortlist(bank, support, queries):
    rows = bank.groups.get(support)
    candidates = {}
    if rows is None:
        return candidates
    for query, limit in zip(queries, (10, 6), strict=True):
        match = project_blocks(bank.data, bank.spans[rows], query)
        match *= PRIOR
        cols = match.argmax(axis=1)
        scores = match[np.arange(len(rows)), cols]
        for i in np.argsort(-scores, kind="stable")[:limit]:
            if scores[i] <= 0:
                break
            candidates.setdefault(int(rows[i]), float(SCALES[cols[i]]))
    return candidates


def search(scan, parents, shape, elements):
    target = tuple(sorted(SYMBOL.index(s) for s in elements))
    banks = [bank for bank in shards.banks if target in bank.groups]
    if not banks:
        return None
    co = Conditional(scan, parents, shape)
    query = probes(co)
    broad = []
    for bank in banks:
        for row, initial in shortlist(bank, target, query).items():
            model, lattice = bank.cell(row)
            if model.z != target:
                raise ValueError("unexpected public support")
            if len(model.numbers) > 96:
                continue
            cell = lattice * (1 + initial)
            peaks = pxrd_cpu.bragg(*model.vectors(cell), 0.0)
            if len(peaks):
                broad.append((co.gain(peaks, 0), model, cell))
    return substitute.finish(scan, parents, shape, co, list(target), broad)
