"""Profile a common zero error, pseudo-Voigt mixture, width and Kα ratio.

The amplitude of each phase and the continuous spline background are nuisance
terms. All instrument parameters are shared across phases. The public cells
are fixed, so a per-phase lattice displacement cannot mimic the zero error.
"""

from typing import NamedTuple

import numpy as np

from pxrd.common import WAVELENGTH
from pxrd.refit.fit import Background, Scan
from pxrd.refit.profile import Shape, render
from pxrd.refit.spectral import ALPHA, SD, WAVES, mixture


class Response(NamedTuple):
    split: bool
    width: float
    eta: float = 0.26
    alpha: float = ALPHA
    zero: float = 0.0


# Broadening is fitted freely. Other parameters receive independent penalties.
CENTER = np.array([0.26, ALPHA, 0.0])
STDEV = np.array([0.040, SD, 0.0015])


def prior(response):
    error = (np.array(response[2:]) - CENTER) / STDEV
    return float(error @ error)


def from_record(record):
    return Response(
        record["split"],
        record["width"],
        record.get("eta", 0.26),
        record.get("alpha", ALPHA),
        record.get("zero", 0.0),
    )


def angular(peaks, wavelength, separate):
    """Change wavelength and, optionally, recompute geometric intensities.

    The interplanar spacing and the atomic scattering factors stay fixed. In
    the separate case each emission line has its own detector cut-off.
    """
    if not separate:
        peaks = peaks[(peaks[:, 0] >= 5) & (peaks[:, 0] <= 90)]
    old = np.sin(np.radians(peaks[:, 0] * 0.5))
    new = old * (wavelength / WAVELENGTH)
    changed = peaks.copy()
    changed[:, 0] = 2 * np.degrees(np.arcsin(new))
    if not separate:
        return changed

    def lp(s):
        return (1 + (1 - 2 * s**2) ** 2) / (s**2 * np.sqrt(1 - s**2))

    changed[:, 1] *= lp(new) / lp(old)
    return changed[(changed[:, 0] >= 5) & (changed[:, 0] <= 90)]


class Flexible(Scan):
    def __init__(self, y, db, separate=False):
        super().__init__(y, db, margin=0.24 if separate else 0.0)
        self.separate = separate
        self.cache = {}

    def centers(self, row, wave):
        key = (row, wave)
        if key not in self.cache:
            self.cache[key] = angular(self.bragg(row), wave, self.separate)
        return self.cache[key]

    def line(self, rows, h, wave, step=0.01):
        single = Shape(False, h.width, h.eta)
        spectra = []
        for row in rows:
            positions = self.centers(row, wave)
            if h.zero:
                positions = positions.copy()
                positions[:, 0] += h.zero
            spectra.append(render(positions, single, step))
        return np.stack(spectra)

    def design(self, rows, shape, step=0.01):
        if not shape.split:
            return self.line(rows, shape, WAVELENGTH, step)
        pair = [self.line(rows, shape, wave, step) for wave in WAVES]
        return mixture(pair, shape.alpha)

    def increment(self, fit):
        """A damped variable-projection step with approximate Fisher weights."""
        h, rows = fit.shape, fit.rows
        if h.split:
            first, second = (self.line(rows, h, wave) for wave in WAVES)
            design = mixture((first, second), h.alpha)
            ratio = first - second
        else:
            design = self.design(rows, h)
            ratio = np.zeros_like(design)
        scale = np.maximum(design.max(axis=1), 1.0e-12)
        amplitude = fit.amplitudes / scale
        total = amplitude @ design
        wide = self.design(rows, h._replace(width=h.width * 1.005))
        thin = self.design(rows, h._replace(width=h.width * 0.995))
        eta = self.design(rows, h._replace(eta=0.72))
        gradients = np.stack(
            [
                amplitude @ (wide - thin) / 0.01,
                (amplitude @ eta - total) / (0.72 - h.eta),
                amplitude @ ratio,
                -np.gradient(total) / 0.01,
            ]
        )
        # Spline, then amplitude projection. Weights use the fitted signal to
        # avoid spuriously high precision in bins with zero observed counts.
        variance = np.maximum(fit.mean, max(1.0e-5, 0.3 / self.counts))
        baseline = Background(self.counts / variance)
        active = fit.amplitudes > 1e-6
        columns = np.vstack([design[active] / scale[active, None], gradients])
        jacobian = baseline.project(columns)
        rhs = jacobian @ baseline.project(self.y - fit.mean)
        normal = jacobian @ jacobian.T
        # Weak damping on the relative width increment, no default width.
        normal[-4:, -4:] += np.diag(np.r_[1 / 0.25**2, 1 / STDEV**2])
        rhs[-3:] += (CENTER - np.array(h[2:])) / STDEV**2
        dw, de, da, dz = np.linalg.lstsq(normal, rhs, rcond=1e-12)[0][-4:]
        lo, hi = (0.03, 0.17) if h.split else (0.07, 0.41)
        return Response(
            h.split,
            float(np.clip(h.width * np.clip(1 + dw, 0.8, 1.25), lo, hi)),
            float(np.clip(h.eta + de, 0.10, 0.48)),
            float(np.clip(h.alpha + da, 0.55, 0.76)) if h.split else ALPHA,
            float(np.clip(h.zero + dz, -0.006, 0.006)),
        )

    def polish(self, rows, h, steps=3):
        best = self.fit(rows, h)
        for _ in range(steps):
            trial = self.increment(best)
            revised = self.fit(rows, trial)
            if (not best.active and revised.active) or (
                revised.active == best.active
                and revised.dev + prior(trial) + 1e-4 < best.dev + prior(best.shape)
            ):
                best = revised
            else:
                break
        return best
