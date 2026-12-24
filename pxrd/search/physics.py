"""Physics-based rescoring of fixed-count beams; input structures remain unchanged."""

import json
import os
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.fft import rfft, rfftfreq
from scipy.ndimage import gaussian_filter1d

from pxrd.common import GRID, STICK, WAVELENGTH
from pxrd.search.stages import beams, submit

STEP = 0.02
FFT_SIZE = 4608
SIGMA = np.array([0.021, 0.031, 0.044, 0.059, 0.079, 0.110, 0.150])
ZERO = np.array([0.0, -0.02, 0.02, -0.045, 0.045])
STRAIN = (0.0, -0.0015, 0.0015)
DOUBLET = ((1.54056, 2.0 / 3), (1.54439, 1.0 / 3))
SINGLET = ((WAVELENGTH, 1.0),)
OMEGA = 2 * np.pi * rfftfreq(FFT_SIZE, d=STEP)
# Multiplicities for Parseval's identity on a one-sided spectrum.
MULT = np.full(len(OMEGA), 2.0)
MULT[[0, -1]] = 1.0
# Suppress the slowly varying background and smooth high-frequency counting noise.
LOW = np.exp(-0.5 * (0.012 * OMEGA) ** 2)
HIGH = 1 - np.exp(-0.5 * (0.60 * OMEGA) ** 2)
WINDOW = HIGH * LOW
SCALED = SIGMA[:, None] * OMEGA
# Gaussian and Lorentzian have the same FWHM and each integrates to one.
TRANSFER = WINDOW * (
    0.78 * np.exp(-0.5 * SCALED**2) + 0.22 * np.exp(-np.sqrt(2 * np.log(2)) * SCALED)
)
POWER = (MULT * TRANSFER**2).T.copy()
PHASE = np.exp(-1j * ZERO[:, None] * OMEGA)


def observation(y):
    # Edge-safe background subtraction on measured data. The same 0.60 degree
    # high pass is applied analytically to the templates in TRANSFER.
    signal = y - gaussian_filter1d(y, 0.60 / STEP, mode="nearest")
    ft = rfft(signal, FFT_SIZE) * LOW
    return ft / max(1e-12, np.sqrt(np.dot(MULT, abs(ft) ** 2)))


def shifts_for(mode, strain):
    """Compute sub-bin Bragg positions for each emission line and lattice scale."""
    sin_theta = np.sin(np.radians(GRID / 2))
    shifts = []
    for wave, amplitude in mode:
        pos = 2 * np.degrees(np.arcsin(sin_theta * wave / (WAVELENGTH * (1 + strain))))
        bins = (pos - GRID[0]) / STEP
        floor = np.floor(bins).astype(int)
        shifts.append((floor, bins - floor, amplitude))
    return shifts


def diffraction(sticks, mode, strain):
    shifts = shifts_for(mode, strain)
    lines = np.zeros((len(sticks), len(GRID)))
    for j, row in enumerate(sticks):
        for base, frac, amp in shifts:
            indices = base[row["bin"]]
            f = frac[row["bin"]]
            for ix, mass in [(indices, 1 - f), (indices + 1, f)]:
                valid = (ix >= 0) & (ix < len(GRID))
                np.add.at(lines[j], ix[valid], row["value"][valid] * (amp * mass[valid]))
    return rfft(lines, FFT_SIZE)


def refit(ft, local, probes):
    """Evaluate all mixtures over widths and zero shifts in Fourier space.

    Reject solutions with inactive phases to keep the input phase count fixed.
    Each retained positive solution also solves the nonnegative least squares fit.
    """
    k = local.shape[1]
    left, right = np.triu_indices(k)
    pairs, inv = np.unique(
        np.sort(np.stack([local[:, left], local[:, right]], axis=2), axis=2).reshape(-1, 2),
        axis=0,
        return_inverse=True,
    )
    products = (ft[pairs[:, 0]] * ft[pairs[:, 1]].conj()).real
    values = (products @ POWER)[inv.reshape(len(local), len(left))].transpose(0, 2, 1)
    gram = np.empty((len(local), len(SIGMA), k, k))
    gram[:, :, left, right] = values
    gram[:, :, right, left] = values
    norm = np.sqrt(np.maximum(np.diagonal(gram, axis1=-1, axis2=-2), 1e-16))
    gram /= norm[:, :, :, None] * norm[:, :, None, :]
    b = (ft @ probes).real.reshape(len(ft), len(SIGMA), len(ZERO))
    b = b[local].transpose(0, 2, 1, 3) / norm[:, :, :, None]
    coef = np.linalg.solve(gram + 1e-8 * np.eye(k), b)
    score = 1.0 - np.sum(b * coef, axis=2)
    score[coef.min(axis=2) < 0.005] = np.inf
    return score


def choose(y, states, bank):
    # Preserve the exact elemental constraint when it was available.
    if any(not s.missing for s in states):
        states = [s for s in states if not s.missing]
    uid, local = np.unique([s.rows for s in states], return_inverse=True)
    local = local.reshape(len(states), -1)
    sticks = [np.frombuffer(bank.data, STICK, count=n, offset=off) for off, n in bank.spans[uid]]
    # Conjugate the observation so that a positive zero shift moves calculated
    # peaks towards larger angles. The query is already L2 normalized.
    probes = (
        (TRANSFER[:, None, :] * PHASE[None, :, :] * (MULT * observation(y).conj()))
        .reshape(-1, len(OMEGA))
        .T.copy()
    )
    cost = (
        np.array([0.14 * s.missing for s in states])[:, None, None]
        + 0.002 * (ZERO[None, None, :] / 0.02) ** 2
    )
    best, meta = np.inf, None
    winner = states[0]
    for strain in STRAIN:
        for mode in (DOUBLET, SINGLET):
            model = diffraction(sticks, mode, strain)
            loss = refit(model, local, probes)
            scores = loss + cost + 0.008 * (strain / 0.0015) ** 2
            i, w, z = np.unravel_index(scores.argmin(), scores.shape)
            if scores[i, w, z] < best:
                best = scores[i, w, z]
                winner = states[i]
                meta = dict(
                    rank=int(i) + 1,
                    sigma=float(SIGMA[w]),
                    zero=float(ZERO[z]),
                    strain=strain,
                    lines=len(mode),
                    residual=float(loss[i, w, z]),
                )
    return winner, meta


def worker(i):
    sid = ids[i]
    depth = len(auto[sid])
    states = all_beams[sid][depth - 1]
    assert states[0].rows == tuple(int(Path(n).stem.split("union_")[1]) - 1 for n in auto[sid])
    winner, meta = choose(observed[i], states, bank)
    return sid, winner, meta


def main():
    from pxrd.expand.sparse import SparseBank

    global bank, ids, auto, all_beams, observed
    bank = SparseBank()
    all_beams = beams()
    auto = json.loads(Path("runs/auto/predictions.json").read_text())
    with np.load("pxrd-challenge/inputs/profiles.npz") as z:
        ids = z["sample_ids"].tolist()
        assert np.allclose(GRID, z["two_theta_deg"][::2])
        observed = gaussian_filter1d(z["profiles"].astype(float), 1, axis=1)[:, ::2].copy()
    assert set(ids) == auto.keys() == all_beams.keys()
    start = time.monotonic()
    selected = {}
    fits = {}
    with Pool(int(os.environ.get("JOBS", "4"))) as p:
        for j, (sid, item, meta) in enumerate(p.imap_unordered(worker, range(len(ids))), 1):
            selected[sid] = item
            fits[sid] = meta
            if j % 200 == 0 or j in (10, 50):
                print(j, round(time.monotonic() - start, 1), flush=True)
    Path("stage_fits.json").write_text(json.dumps(fits))
    submit("physics", {s: selected[s] for s in ids})


if __name__ == "__main__":
    main()
