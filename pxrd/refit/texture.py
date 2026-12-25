"""Compare two physical sources of relative reflection intensity errors.

TEXTURE uses a traceless symmetric tensor acting on reciprocal directions.
RINGS uses independent intensity perturbations for resolved Bragg families.
Neither arm changes a structure, its scale, a mixing fraction or a line position.
"""

import numpy as np
import pxrd_cpu

from pxrd.common import WAVELENGTH
from pxrd.refit import dispersion
from pxrd.refit.fit import Background
from pxrd.refit.flexible import angular
from pxrd.refit.lines import inputs
from pxrd.refit.profile import Shape, render
from pxrd.refit.spectral import WAVES, mixture

SIGMA = 0.085
LIMIT = 16


def harmonics(vector):
    """Rows have unit length and pairwise scalar products P2(cos(theta))."""
    v = np.asarray(vector, float)
    if (
        v.ndim != 2
        or v.shape[1] != 3
        or not len(v)
        or not np.allclose((v * v).sum(axis=1), 1, atol=1e-8, rtol=0)
    ):
        raise ValueError("expected unit reciprocal directions")
    x, y, z = v.T
    root = np.sqrt(3)
    return np.column_stack(
        [(x * x - y * y) * root / 2, (3 * z * z - 1) / 2, root * x * y, root * y * z, root * z * x]
    )


def response(lines, shape):
    """Reproduce the fitted detector including shift and shared doublet mass."""
    single = Shape(False, shape.width, shape.eta)

    def line(wave):
        data = angular(lines, wave, False)
        data[:, 0] += shape.zero
        return render(data, single)

    if not shape.split:
        return line(WAVELENGTH)
    return mixture([line(wave) for wave in WAVES], shape.alpha)


def directions(raw, shape):
    """Return five directional derivatives at unit height, prior to broadening loss."""
    data = np.asarray(raw, float)
    if data.ndim != 2 or data.shape[1] != 5 or not np.isfinite(data).all():
        raise ValueError("expected reciprocal lines")
    terms = harmonics(data[:, 2:])
    lines = data[:, :2]
    if np.any(lines[:, 1] < 0) or np.any((lines[:, 0] < 5) | (lines[:, 0] > 90)):
        raise ValueError("invalid diffraction intensities or angles")
    norm = response(lines, shape).max()
    if norm <= 0:
        raise ValueError("no measurable peaks")
    factors = []
    for column in terms.T:
        # The detector expects nonnegative intensities. Render the two signs
        # separately, adding the contributions of coincident reflections.
        plus = np.column_stack((lines[:, 0], lines[:, 1] * np.maximum(column, 0)))
        minus = np.column_stack((lines[:, 0], lines[:, 1] * np.maximum(-column, 0)))
        factors.append((response(plus, shape) - response(minus, shape)) / norm)
    return np.array(factors)


def rings(lines, shape):
    """A single nuisance variable controls both members of each Cu doublet."""
    lines = np.asarray(lines, float)
    if (
        lines.ndim != 2
        or lines.shape[1] != 2
        or not len(lines)
        or not np.isfinite(lines).all()
        or np.any(lines[:, 1] < 0)
        or np.any((lines[:, 0] < 5) | (lines[:, 0] > 90))
    ):
        raise ValueError("invalid Bragg families")
    norm = response(lines, shape).max()
    if norm <= 0:
        raise ValueError("no measurable peaks")
    order = np.argsort(-lines[:, 1], kind="stable")[:LIMIT]
    return np.array([response(lines[i : i + 1], shape) / norm for i in order])


def relative(scan, fit, modes):
    """Marginalize intensity errors after removing background and shared effects."""
    if not fit.active or len(modes) != len(fit.rows) or scan.separate:
        raise ValueError("expected active phases under the common detector cutoff")
    shape = fit.shape
    design = scan.design(fit.rows, shape)
    scale = fit.amplitudes / np.maximum(design.max(axis=1), 1e-12)
    shift = np.gradient(scale @ design, 0.01)
    low = scan.design(fit.rows, shape._replace(width=shape.width * 0.995))
    high = scan.design(fit.rows, shape._replace(width=shape.width * 1.005))
    width = scale @ (high - low) / 0.01
    effects = SIGMA * np.vstack([v * h for v, h in zip(modes, fit.amplitudes, strict=True)])
    nuisance = np.vstack((design, shift, width))
    precision = scan.counts / np.maximum(fit.mean, max(0.25 / scan.counts, 1e-5))
    bg = Background(precision)
    ratio = dispersion.gain(
        bg.project(scan.y - fit.mean), bg.project(effects), bg.project(nuisance)
    )
    return float(np.logaddexp(np.log1p(-dispersion.RATE), np.log(dispersion.RATE) + ratio))


def evidence(scan, shape, groups, method):
    if method not in ("texture", "rings"):
        raise ValueError("unknown intensity model")
    cache = {}
    result = []
    for group in groups:
        fit = scan.fit(tuple(group), shape)
        for row in fit.rows:
            if row not in cache:
                if method == "texture":
                    cache[row] = directions(pxrd_cpu.reciprocal(*inputs(scan.db, row)), shape)
                else:
                    cache[row] = rings(scan.bragg(row), shape)
        result.append(relative(scan, fit, [cache[row] for row in fit.rows]))
    return result
