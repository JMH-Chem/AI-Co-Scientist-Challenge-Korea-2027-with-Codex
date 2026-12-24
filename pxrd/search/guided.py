"""Use a frozen first-pass instrument fit to search for weaker phases."""

import numpy as np
from scipy.fft import irfft, rfft
from scipy.ndimage import gaussian_filter1d

from pxrd.common import GRID, STICK
from pxrd.search.beam import search
from pxrd.search.physics import (
    DOUBLET,
    FFT_SIZE,
    PHASE,
    SIGMA,
    SINGLET,
    TRANSFER,
    ZERO,
    diffraction,
    observation,
    shifts_for,
)


def weak_weights(profile, sigma):
    """Downweight neighborhoods of strong peaks, without thresholding weak ones."""
    envelope = gaussian_filter1d(np.maximum(profile, 0.0), sigma / 0.02)
    scale = max(float(envelope.max()), 1e-8)
    return (1 + envelope / (0.1 * scale)) ** -0.5


class Instrument:
    """Forward model for small fits and its adjoint for sparse full-DB screening.

    The screening scores use the stored bank normalization and a common line
    scale. Every shortlisted component is normalized again before refitting.
    """

    def __init__(self, bank, meta, weights):
        self.data, self.spans = bank.data, bank.spans
        self.mode = DOUBLET if meta["lines"] == 2 else SINGLET
        self.strain = meta["strain"]
        self.weights = np.asarray(weights, dtype=float)
        w = list(SIGMA).index(meta["sigma"])
        z = list(ZERO).index(meta["zero"])
        self.transfer = TRANSFER[w] * PHASE[z]
        self.shifts = shifts_for(self.mode, self.strain)
        # Reference impulse norm for the original sigma=5 bins.
        impulse = np.zeros(len(GRID))
        impulse[len(GRID) // 2] = 1
        self.scale = np.linalg.norm(gaussian_filter1d(impulse, 5)) / np.linalg.norm(
            irfft(self.transfer)
        )

    def forward(self, rows):
        sticks = [
            np.frombuffer(self.data, STICK, count=n, offset=off) for off, n in self.spans[rows]
        ]
        spectra = diffraction(sticks, self.mode, self.strain)
        return irfft(spectra * self.transfer)[:, : len(GRID)] * self.weights * self.scale

    def dense(self, rows):
        v = self.forward(rows)
        return (v / np.maximum(np.linalg.norm(v, axis=1, keepdims=True), 1e-12)).astype("f")

    def adjoint(self, residuals):
        """Transpose the weight, padded convolution and linear Bragg interpolation."""
        ft = rfft(residuals * self.weights, FFT_SIZE)
        values = irfft(ft * self.transfer.conj())[:, : len(GRID)]
        result = np.zeros_like(values)
        for base, frac, amp in self.shifts:
            for index, mass in [(base, 1 - frac), (base + 1, frac)]:
                valid = (index >= 0) & (index < len(GRID))
                result[:, valid] += values[:, index[valid]] * (amp * mass[valid])
        return result * self.scale


def combine(standard, guided, incumbent, limit=80):
    """Reserve 20 conventional slots, fill from guided search, backfill duplicates."""
    layers = []
    for i, baseline in enumerate(standard):
        preferred = [incumbent] if len(incumbent.rows) == i + 1 else []
        trial = guided[i] if i < len(guided) else []
        # Loss values from different signal spaces are not comparable.
        unique = {}
        for state in [*preferred, *baseline[:20], *trial, *baseline[20:]]:
            unique.setdefault(state.rows, state)
        layers.append(list(unique.values())[:limit])
    return layers


def guided_search(y, observed, inputs, meta, weighted, standard, incumbent):
    if meta is None:
        return standard
    elements, candidates, sets, bank, direct = inputs
    weights = weak_weights(y, meta["sigma"]) if weighted else np.ones(len(y))
    instrument = Instrument(bank, meta, weights)
    query = irfft(observation(observed))[: len(GRID)] * weights
    reserve = []
    search(
        query.astype("f"),
        elements,
        candidates,
        sets,
        instrument,
        direct,
        width=32,
        probe=instrument.adjoint,
        reserve=lambda d, states: reserve.append(states),
    )
    return combine(standard, reserve, incumbent)
