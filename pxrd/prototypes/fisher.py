"""Joint detector and symmetry-constrained refinement of a generated phase.

Project spline coefficients and amplitudes out of each Fisher step. Refit
both explicitly before accepting a move. The ordinary two-control decision
is rechecked separately from the optimization.
"""

import numpy as np
from pymatgen.core import Structure
from pymatgen.io.cif import CifWriter

from pxrd.prototypes import adequacy, confirm, joint, window
from pxrd.prototypes.sites import Coordinates
from pxrd.refit.fit import Background
from pxrd.refit.flexible import CENTER, STDEV, Response, prior
from pxrd.refit.spectral import ALPHA, Instrument
from pxrd.refit.texture import response

STEP = np.array([0.001, 0.01, 0.01, 0.02])
WIDTH_SCALE = 0.15


def advance(h, move):
    """Use the same physical bounds as the separate detector refit."""
    lo, hi = (0.03, 0.17) if h.split else (0.07, 0.41)
    eta, alpha, zero = np.array(h[2:]) + STDEV * move[1:]
    return Response(
        h.split,
        float(np.clip(h.width * (1 + WIDTH_SCALE * move[0]), lo, hi)),
        float(np.clip(eta, 0.1, 0.48)),
        float(np.clip(alpha, 0.55, 0.76)) if h.split else ALPHA,
        float(np.clip(zero, -0.006, 0.006)),
    )


def update(scan, model, p):
    """Invalidate all wavelength-specific centres for the changing row only."""
    scan.peaks[-1] = model.reflections(p)
    for key in tuple(scan.cache):
        if key[0] == -1:
            del scan.cache[key]


def derivatives(scan, model, p, fit, design):
    """Use free heights, so projected columns need no normalization derivative."""
    scale = fit.amplitudes / np.maximum(design.max(axis=1), 1.0e-12)
    h = fit.shape
    columns = []
    epsilon = 0.001
    for step in np.eye(len(p)) * epsilon:
        plus = response(model.reflections(p + step), h)
        minus = response(model.reflections(p - step), h)
        columns.append(scale[0] * (plus - minus) / (2 * epsilon))
    for delta, size in zip(np.diag(STEP), STEP, strict=True):
        plus = scan.design(fit.rows, advance(h, delta))
        minus = scan.design(fit.rows, advance(h, -delta))
        columns.append(scale @ (plus - minus) / (2 * size))
    return np.asarray(columns)


def system(scan, model, p, fit):
    """Profile the linear nuisance directions out of the small normal system."""
    if not fit.active or fit.rows[0] != -1:
        raise ValueError("expected active, generated-first fit")
    design = scan.design(fit.rows, fit.shape)
    jac = derivatives(scan, model, p, fit, design)
    variance = np.maximum(fit.mean, max(1.0e-5, 0.3 / scan.counts))
    bg = Background(scan.counts / variance)
    heights = bg.project(design)
    matrix = bg.project(jac)
    # Project only the numerically identifiable part of the amplitude basis.
    u, s, _ = np.linalg.svd(heights.T, full_matrices=False)
    u = u[:, s > s[0] * 1e-10]
    matrix -= (matrix @ u) @ u.T
    rhs = matrix @ bg.project(scan.y - fit.mean)
    normal = matrix @ matrix.T
    # No global prior on width. Apply a local stabilizer for each step.
    normal += np.diag(np.r_[np.ones(len(p)), (WIDTH_SCALE / 0.25) ** 2, np.ones(3)])
    rhs -= np.r_[p, 0.0, (np.array(fit.shape[2:]) - CENTER) / STDEV]
    if not np.all(np.isfinite(normal)) or not np.all(np.isfinite(rhs)):
        raise ValueError("invalid Fisher step")
    return normal, rhs


def cost(p, fit):
    return fit.dev + prior(fit.shape) + p @ p


def refine(scan, model, rows, shape, *, steps=9):
    p = np.zeros(model.dimension)
    update(scan, model, p)
    best = scan.polish(rows, shape, steps=4)
    initial = value = cost(p, best)
    damping = 0.02
    if not best.active:
        return None
    for _ in range(steps):
        normal, rhs = system(scan, model, p, best)
        for attempt in range(5):
            delta = np.linalg.solve(normal + np.diag(damping * np.diag(normal)), rhs)
            delta *= min(1.0, 1.75 / max(np.linalg.norm(delta), 1e-14))
            # Reject the step if it cannot be made feasible at finite radius.
            while not model.within(p + delta[:-4]) and np.linalg.norm(delta) > 1e-5:
                delta *= 0.5
            if np.linalg.norm(delta) < 1e-5 or not model.within(p + delta[:-4]):
                update(scan, model, p)
                return p, best, float(initial - value)
            q = p + delta[:-4]
            trial = advance(best.shape, delta[-4:])
            update(scan, model, q)
            new = scan.fit(rows, trial)
            loss = cost(q, new)
            if new.active and loss < value:
                p, best, value = q, new, loss
                damping = max(1e-4, damping * 0.4)
                break
            damping *= 6.0
        else:
            update(scan, model, p)
            break
        if np.linalg.norm(delta) < 1e-4:
            break
    return p, best, float(initial - value)


def improve(y, db, spectrum, item):
    """Keep the detector estimate separate from the nominal public-fit test."""
    atom = Structure.from_str(item["cif"], fmt="cif")
    if set(item["elements"]) != set(atom.symbol_set):
        raise ValueError("inconsistent phase")
    model = Coordinates.prepare(atom)
    if model is None:
        return None
    rows = (-1, *item["parents"])
    result = refine(confirm.setup(y, db), model, rows, Response(item["split"], item["width"]))
    if result is None:
        return None
    p, optimum, change = result
    if change <= 1.0:
        return None
    final = model.validated(p)
    if final is None:
        return None
    spectrum.peaks[-1] = model.reflections(p)
    shape = Instrument(optimum.shape.split, optimum.shape.width)
    check = spectrum.fit(rows, spectrum.refine(rows, shape))
    if not check.active:
        return None
    penalty = len(model.modes) * np.log(len(spectrum.y)) + p @ p
    return dict(
        item,
        dev=float(check.dev),
        height=check.amplitudes.tolist(),
        width=float(check.shape.width),
        edge=final.lattice.matrix.tolist(),
        identifier="fisher-" + item["identifier"],
        cif=str(CifWriter(final)),
        internal=len(model.modes),
        symmetry=model.symmetry,
        penalty=float(penalty),
    )


def select(y, db, log, base, level, public, finalists, original, fit, spectrum, stats):
    """No weak phase may be removed to make a good one-phase solution."""
    reference = confirm.setup(y, db)
    before = confirm.incumbent(reference, level)
    decisions = []
    for trial in finalists:
        stats["screened"] += 1
        model = improve(y, db, spectrum, trial["model"])
        if model is None or not window.strong(public["dev"], model["dev"], model["penalty"]):
            continue
        joint.assert_same_support(base["model"], model)
        stats["checked"] += 1
        report = window.evidence(reference, confirm.setup(y, db), before, model)
        if report is None:
            continue
        stats["accepted"] += 1
        candidate = dict(public, model=model, confirmation=report)
        if adequacy.decision(log, public, candidate)[0] != "added":
            continue
        stats["adequate"] += 1
        comparison = window.evidence(original, confirm.setup(y, db), fit, model)
        if comparison:
            decisions.append(dict(candidate, replacement=comparison))
    if not decisions:
        return base, stats
    stats["replaced"] += 1
    return min(decisions, key=lambda d: d["confirmation"]["new"] + d["model"]["penalty"]), stats
