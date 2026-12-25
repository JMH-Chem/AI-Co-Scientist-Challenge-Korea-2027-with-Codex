"""Local random-effects check for generated structures over the Poisson limit.

Compare intact, independently fitted profiles. Never optimize any lattice,
coordinates or individual reflection heights against a reference here.
"""

import numpy as np
from scipy.special import xlogy

from pxrd.prototypes import adequacy, confirm, window
from pxrd.refit import dispersion, texture
from pxrd.refit.fit import Background
from pxrd.refit.flexible import prior


def signed_root(y, mean, counts):
    """Signed per-bin square root whose squared norm is the Poisson deviance."""
    y, mean = np.asarray(y, float), np.asarray(mean, float)
    if (
        y.ndim != 1
        or y.shape != mean.shape
        or not len(y)
        or not np.isfinite(counts)
        or counts <= 0
        or not np.isfinite(y).all()
        or not np.isfinite(mean).all()
        or min(y.min(), mean.min()) < 0
    ):
        raise ValueError("invalid observation or prediction")
    mu = np.maximum(mean, 0.05 / counts)
    loss = np.maximum((mu - y) + xlogy(y, y / mu), 0.0)
    return np.sign(y - mu) * np.sqrt(2 * counts * loss)


def cost(scan, fit):
    """Approximate the detector stress mixture in signed-root coordinates.

    The log determinant in dispersion.gain penalizes flexible profiles. Emission
    doublets share a single random amplitude per reflection. Position and width
    modes are phase-specific, unlike the common instrumental nuisance terms.
    """
    if not fit.active or scan.separate or not 1 <= len(fit.rows) <= 4:
        raise ValueError("expected active phases and a shared diffraction range")
    h, rows = fit.shape, fit.rows
    design = scan.design(rows, h)
    scale = fit.amplitudes / np.maximum(design.max(axis=1), 1e-12)
    gradient = np.gradient(design, 0.01, axis=1) * scale[:, None]
    low = scan.design(rows, h._replace(width=h.width * 0.995))
    high = scan.design(rows, h._replace(width=h.width * 1.005))
    width = (high - low) * scale[:, None] / 0.01
    nuisance = np.vstack((design, gradient.sum(axis=0), width.sum(axis=0)))
    intensity = []
    for row, amp in zip(rows, fit.amplitudes, strict=True):
        # Match flexible.angular's shared cut-off, including public strains
        # which may move a line just outside the measurement interval.
        lines = scan.bragg(row)
        lines = lines[(lines[:, 0] >= 5) & (lines[:, 0] <= 90)]
        intensity.append(texture.rings(lines, h) * (texture.SIGMA * amp))
    random = np.vstack([*intensity, gradient * dispersion.MOVE, width * dispersion.WIDTH])
    variance = np.maximum(fit.mean, max(0.25 / scan.counts, 1e-5)) / scan.counts
    bg = Background(1.0 / variance)
    root = signed_root(scan.y, fit.mean, scan.counts)
    if not np.isclose(root @ root, fit.dev, rtol=1e-9, atol=1e-6):
        raise ValueError("fitted and observed deviance disagree")
    log_ratio = dispersion.gain(
        bg.project(root / bg.root), bg.project(random), bg.project(nuisance)
    )
    gain = float(np.logaddexp(np.log1p(-dispersion.RATE), np.log(dispersion.RATE) + log_ratio))
    adjusted = fit.dev - 2 * gain
    if not np.isfinite(adjusted) or adjusted < -1e-6:
        raise ValueError("invalid integrated deviance")
    return float(max(0.0, adjusted) + prior(h))


def compare(old, fit, db, level, model):
    """Require absolute adequacy and relative improvements over both controls."""
    public, new = confirm.setup(old.y, db), confirm.setup(old.y, db)
    initial = confirm.incumbent(public, level)
    trial = confirm.indexed(new, model)
    if not initial.active or not trial.active or not fit.active:
        return None
    penalty = model.get("penalty", 0)
    if not np.isfinite(penalty) or penalty < 0:
        raise ValueError("invalid structural penalty")
    proposal = cost(new, trial)
    if proposal + penalty > adequacy.LIMIT:
        return None
    generated = cost(old, fit)
    original = cost(public, initial)
    if not all(window.strong(ref, proposal, penalty) for ref in (generated, original)):
        return None
    return dict(generated=generated, public=original, proposal=proposal, penalty=penalty)
