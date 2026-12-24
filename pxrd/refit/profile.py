"""Finite pseudo-Voigt response, inverse-variance weights, and its sparse adjoint."""

from functools import lru_cache
from typing import NamedTuple

import numpy as np
import pxrd_response
from scipy.ndimage import gaussian_filter1d
from scipy.signal import fftconvolve

from pxrd.common import GRID, WAVELENGTH


class Shape(NamedTuple):
    split: bool
    width: float  # FWHM in degrees, common to all phases
    eta: float = 0.26  # peak-height fraction of Lorentzian
    margin: float = 0.0


SHAPES = tuple(
    Shape(double, width)
    for double, widths in [(True, (0.051, 0.070, 0.088, 0.115)), (False, (0.12, 0.17, 0.235))]
    for width in widths
)


@lru_cache(maxsize=48)
def kernel(width, eta, step, oversample=32):
    if not 0.01 <= width <= 1 or not 0 <= eta <= 1 or step <= 0:
        raise ValueError("invalid pseudo-Voigt response")
    half = int(np.ceil(min(14 * width, 3.0) / step))
    offsets = np.arange(-half, half + 1) - np.linspace(0, 1, oversample + 1)[:, None]
    square = (offsets * step / width) ** 2
    y = (1 - eta) * np.exp((-4 * np.log(2)) * square) + eta / (1 + 4 * square)
    y.flags.writeable = False
    return y


def render(peaks, shape, step=0.01):
    if step not in (0.01, 0.02):
        raise ValueError("grid step must divide the measurement range")
    return pxrd_response.render(
        peaks, kernel(shape.width, shape.eta, step), shape.split, step, 5.0, round(85 / step) + 1
    )


@lru_cache(maxsize=4)
def emission(split):
    waves = ((1.54060, 2 / 3), (1.54440, 1 / 3)) if split else ((WAVELENGTH, 1.0),)
    sin = np.sin(np.radians(GRID * 0.5))
    forwave = []
    for wave, mass in waves:
        angle = 2 * np.degrees(np.arcsin(sin * wave / WAVELENGTH))
        pos = (angle - 5) / 0.02
        ix = np.floor(pos).astype(int)
        d = pos - ix
        for idx, strength in ((ix, 1 - d), (ix + 1, d)):
            valid = (idx >= 0) & (idx < len(GRID))
            forwave.append((np.clip(idx, 0, len(GRID) - 1), mass * strength * valid))
    return forwave


def adjoint(profiles, shape):
    """Transpose of integer-grid convolution after linear emission interpolation."""
    impulse = kernel(shape.width, shape.eta, 0.02)[0]
    filtered = fftconvolve(np.atleast_2d(profiles), impulse[None, :], mode="same", axes=1)
    return sum(filtered[:, idx] * weight for idx, weight in emission(shape.split))


def estimate_counts(y):
    """Estimate effective counts at unit height, with an analogue fallback."""
    y = np.asarray(y, dtype=float)
    # Quantization can survive scaling to a unit maximum. Verify across
    # the whole scan before using it; analogue measurements need no lattice.
    if len(vals := np.unique(y)) > 12:
        gap = np.quantile(np.diff(vals), 0.05)
        if 0 < gap <= 0.1:
            scale = round(1 / gap)
            if 20 <= scale <= 1e6 and np.max(np.abs(y * scale - np.rint(y * scale))) < 0.04:
                return float(scale)
    center = gaussian_filter1d(y, 5)
    diff = np.diff(y, n=2)
    sd = np.median(np.abs(diff) / np.sqrt(6 * np.maximum(center[1:-1], 1e-5))) / 0.67449
    return float(np.clip(1 / max(sd, 1e-5) ** 2, 20, 1e6))
