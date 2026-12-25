"""Allow a temporary symmetry fit to affect rank, never the proposed geometry."""

from functools import partial
from types import SimpleNamespace

import numpy as np
from pymatgen.core import Structure

from pxrd.prototypes import overlap, sites

LIMIT = 36
STEPS = 3


def credit(co, model, cell):
    z = np.asarray(model.z)[model.motif.sites]
    start = Structure(cell, z, model.motif.frac)
    trial = sites.Coordinates.prepare(start)
    if trial is None or not len(trial.modes):
        return 0.0
    p, gain = sites.refine(co, trial, steps=STEPS)
    # sites.refine already charges p @ p, with the same count scale as co.
    credit = gain - trial.dimension * np.log(len(co.resid))
    if not np.isfinite(credit):
        raise ValueError("nonfinite tentative fit")
    if credit <= 0 or trial.validated(p) is None:
        return 0.0
    return float(credit / co.scan.counts)


def adjust(co, options, scores):
    if scores.shape != (len(options), 2) or not np.all(np.isfinite(scores) & (scores >= 0)):
        raise ValueError("expected two nonnegative scores per option")
    result = scores.copy()
    for i in np.argsort(-scores[:, 0], kind="stable")[:LIMIT]:
        if scores[i, 0] == 0.0:
            break
        boost = credit(co, *options[i])
        if boost > 0:
            result[i, 0] = np.sqrt(scores[i, 0] ** 2 + boost)
    return result


def proposals(co, elements, bank, *, engine):
    broad = engine(co, elements, bank, limit=overlap.BROAD)
    options, scores = overlap.evaluate(co, broad)
    return overlap.select(options, adjust(co, options, scores))


def libraries(families):
    return tuple(
        SimpleNamespace(proposals=partial(proposals, engine=f.proposals), library=f.library)
        for f in families
    )
