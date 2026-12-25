"""Model-average the Poisson part of FB over two instrument responses.

Map the fitted unit-height pseudo-Voigt to the Lorentzian FWHM fraction
of a convolution using Thompson, Cox and Hastings (1987). Preserve the
observed FWHM exactly. No crystal, zero, emission or width is reoptimized.
"""

from functools import lru_cache

import numpy as np
import pxrd_response
from scipy.optimize import brentq
from scipy.special import voigt_profile

from pxrd.refit.flexible import Flexible

# A unit-height Gaussian and Lorentzian of unit FWHM have different areas.
GAUSSIAN = np.sqrt(np.pi / (4 * np.log(2)))
LORENTZIAN = np.pi / 2


@lru_cache(maxsize=128)
def parameters(width, eta):
    """Return Gaussian sigma and Lorentzian HWHM, in degrees."""
    if not 0.01 <= width <= 1 or not 0 <= eta <= 1:
        raise ValueError("invalid response")
    if eta == 0:
        return width / np.sqrt(8 * np.log(2)), 0.0
    if eta == 1:
        return 0.0, width / 2
    area = eta * LORENTZIAN / (eta * LORENTZIAN + (1 - eta) * GAUSSIAN)

    def tch(t):
        return t * (1.36603 + t * (-0.47719 + 0.11116 * t))

    ratio = brentq(lambda t: tch(t) - area, 0, 1)
    gamma = width * ratio / 2

    def half(sigma):
        return voigt_profile(width / 2, sigma, gamma) / voigt_profile(0, sigma, gamma) - 0.5

    return brentq(half, 0, width), gamma


@lru_cache(maxsize=24)
def kernel(width, eta, step):
    """Use the same truncation, support and interpolation as the FB detector."""
    if step not in (0.01, 0.02):
        raise ValueError("invalid detector step")
    sigma, gamma = parameters(width, eta)
    half = int(np.ceil(min(14 * width, 3.0) / step))
    angles = np.arange(-half, half + 1) - np.linspace(0, 1, 33)[:, None]
    curve = voigt_profile(angles * step, sigma, gamma) / voigt_profile(0, sigma, gamma)
    curve.flags.writeable = False
    return curve


class Convolution(Flexible):
    def line(self, rows, h, wave, step=0.01):
        response = kernel(h.width, h.eta, step)
        signals = []
        for row in rows:
            positions = self.centers(row, wave)
            if h.zero:
                positions = positions.copy()
                positions[:, 0] += h.zero
            signals.append(
                pxrd_response.render(positions, response, False, step, 5.0, round(85 / step) + 1)
            )
        return np.stack(signals)


def contribution(start, end):
    """Equal response priors. FB assigns half its log score to Poisson fitting."""
    if not np.isfinite([start, end]).all():
        raise ValueError("non-finite deviance")
    return float(0.5 * (np.logaddexp(0.0, 0.5 * (start - end)) - np.log(2.0)))


def evidence(scan, shape, groups):
    alt = Convolution(scan.y, scan.db, separate=scan.separate)
    alt.counts = scan.counts
    # Only the kernels differ. Share the actual Bragg and wavelength caches.
    alt.peaks, alt.cache = scan.peaks, scan.cache
    values = []
    for group in groups:
        rows = tuple(group)
        first = scan.fit(rows, shape)
        second = alt.fit(rows, shape)
        if not first.active:
            raise ValueError("inactive mixture in near-tie list")
        # No likelihood under the alternative for an invalid phase count.
        value = contribution(first.dev, second.dev) if second.active else -0.5 * np.log(2.0)
        values.append(float(value))
    return values
