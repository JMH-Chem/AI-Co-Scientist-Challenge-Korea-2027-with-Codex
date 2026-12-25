"""Rescore indexed templates with all intensities combined on the scan grid."""

from functools import partial
from types import SimpleNamespace

import numpy as np
import pxrd_cpu

from pxrd.refit.fit import normalized
from pxrd.refit.profile import render
from pxrd.refit.spectral import doublet, mixture

BROAD = 144
LIMIT = 12


def profile(peaks, shape):
    if shape.split and hasattr(shape, "alpha"):
        return mixture(doublet(peaks, shape), shape.alpha)
    return render(peaks, shape)


def scores(co, curves):
    """Evaluate the same projected residual in two metrics.

    The first column squared is Conditional.gain at zero strain. For the
    second, undo whitening after removing the fitted nuisance directions.
    """
    bg = co.scan.full
    v = bg.project(curves)
    if co.q is not None:
        v -= (v @ co.q) @ co.q.T
    w = normalized(v) @ co.resid
    u = normalized(v / bg.root) @ (co.resid / bg.root)
    pair = np.maximum(0.0, np.column_stack((w, u)))
    if not np.isfinite(pair).all():
        raise ValueError("nonfinite projected score")
    return pair


def evaluate(co, trials):
    """Return physically admitted proposals and their two profile scores."""
    options = []
    ranked = []
    for start in range(0, len(trials), 24):
        curves = []
        for model, cell in trials[start : start + 24]:
            if not model.plausible(cell):
                continue
            peaks = pxrd_cpu.bragg(*model.vectors(cell), 0.0)
            if not len(peaks):
                continue
            curves.append(profile(peaks, co.shape))
            options.append((model, cell))
        if curves:
            ranked.append(scores(co, np.stack(curves)))
    return options, np.concatenate(ranked) if ranked else np.empty((0, 2))


def select(options, scores, limit=LIMIT):
    if not 1 <= limit <= LIMIT:
        raise ValueError("invalid refinement budget")
    selected = {}
    for channel in scores.T:
        for i in np.argsort(-channel, kind="stable")[:limit]:
            if channel[i] <= 0:
                break
            selected.setdefault(i, options[i])
    return list(selected.values())


def shortlist(co, trials, limit=LIMIT):
    if not 1 <= limit <= LIMIT:
        raise ValueError("invalid refinement budget")
    return select(*evaluate(co, trials), limit)


def proposals(co, elements, bank, *, engine):
    return shortlist(co, engine(co, elements, bank, limit=BROAD))


def libraries(families):
    return tuple(
        SimpleNamespace(proposals=partial(proposals, engine=f.proposals), library=f.library)
        for f in families
    )
