"""Two independent near-tie checks with common instrument parameters.

Neither arm deforms a public structure. One profiles the common line response
for each mixture. The other integrates small changes of the width with angle
under the linearization of H(θ)^2 = U tan²θ + V tanθ + W.
"""

import numpy as np

from pxrd.refit.dispersion import gain
from pxrd.refit.fit import Background
from pxrd.refit.flexible import prior
from pxrd.refit.spectral import WAVES


def profile(scan, fit):
    """Replace only the Poisson term of FB, paying the common response prior."""
    alternate = scan.polish(fit.rows, fit.shape, steps=3)
    if alternate.rows != fit.rows or not alternate.active:
        raise ValueError("an active mixture must be retained")
    start = fit.dev + prior(fit.shape)
    stop = alternate.dev + prior(alternate.shape)
    if not np.isfinite([start, stop]).all() or stop > start + 1e-6:
        raise ValueError("response fit became worse")
    return float(0.25 * (start - stop))


def angular_modes(angles, slope):
    """Two relative-width modes, pivoted at 45° in 2θ.

    The factor is evaluated at the detector bin rather than each Bragg angle.
    The approximation is local in peak width. The constant width is eliminated
    separately, so the pivot adds no freedom.
    """
    x, velocity = np.asarray(angles, float), np.asarray(slope, float)
    if (
        x.ndim != 1
        or not len(x)
        or velocity.shape != x.shape
        or not np.isfinite(x).all()
        or not np.isfinite(velocity).all()
        or not 0 < x.min() <= x.max() < 180
    ):
        raise ValueError("invalid detector coordinates or width derivative")
    tangent = np.tan(np.deg2rad(x / 2))
    pivot = np.tan(np.pi / 8)
    return 0.04 * np.stack([tangent - pivot, tangent**2 - pivot**2]) * velocity


def caglioti(scan, fit):
    """Marginal evidence for mild angular broadening at the shared FB shape."""
    rows, h = fit.rows, fit.shape
    design = scan.design(rows, h)
    coeff = fit.amplitudes / np.maximum(design.max(axis=1), 1e-12)
    lower = scan.design(rows, h._replace(width=h.width * 0.995))
    upper = scan.design(rows, h._replace(width=h.width * 1.005))
    width = coeff @ (upper - lower) / 0.01
    eta = coeff @ (scan.design(rows, h._replace(eta=0.72)) - design) / (0.72 - h.eta)
    shift = np.gradient(coeff @ design, 0.01)
    nuisance = [*design, width, eta, shift]
    if h.split:
        a, b = (scan.line(rows, h, wave) for wave in WAVES)
        nuisance.append(coeff @ (a - b))
    modes = angular_modes(np.linspace(5, 90, len(scan.y)), width)
    weights = scan.counts / np.maximum(fit.mean, max(0.25 / scan.counts, 1e-5))
    bg = Background(weights)
    jac = bg.project(np.stack(nuisance))
    # Normalize columns before computing the pseudo-inverse. The zero-error
    # derivative and the weak-phase amplitude can differ greatly in scale.
    jac /= np.maximum(np.linalg.norm(jac, axis=1, keepdims=True), 1e-12)
    log_ratio = gain(bg.project(scan.y - fit.mean), bg.project(modes), jac)
    return float(np.logaddexp(np.log(0.5), np.log(0.5) + log_ratio))


def evidence(scan, shape, groups, method):
    fn = {"profile": profile, "caglioti": caglioti}[method]
    out = []
    for group in groups:
        trial = scan.fit(tuple(group), shape)
        if not trial.active:
            raise ValueError("inactive near-tie mixture")
        out.append(fn(scan, trial))
    return out
