"""Propose fully occupied orbits from the profile derivative of a missing atom.

The reciprocal phases come from the current model. This is a local search
direction, not a measurement of the unobserved crystallographic phases.
"""

import numpy as np
import spglib
from scipy.ndimage import maximum_filter

from pxrd.common import WAVELENGTH
from pxrd.library import ATOMIC_SCATTERING_PARAMS, SYMBOL
from pxrd.prototypes import edit, interstitial, substitute
from pxrd.refit.fit import Background
from pxrd.refit.profile import kernel
from pxrd.refit.spectral import WAVES


def reflections(cell):
    """One of each Friedel pair in the common acceptance cone."""
    cell = np.asarray(cell, float)
    if cell.shape != (3, 3) or not np.all(np.isfinite(cell)) or abs(np.linalg.det(cell)) < 1:
        raise ValueError("invalid basis")
    limits = np.floor(np.linalg.norm(cell, axis=1) * np.sqrt(2) / WAVELENGTH + 1e-8)
    if np.prod(limits * 2 + 1) > 1e6:
        raise ValueError("excessive reflection box")
    h, k, ell = limits.astype(int)
    idx = np.mgrid[0 : h + 1, -k : k + 1, -ell : ell + 1].reshape(3, -1).T
    a, b, c = idx.T
    idx = idx[(a > 0) | (b > 0) | ((b == 0) & (c > 0))]
    r = np.sum((idx @ np.linalg.inv(cell).T) ** 2, axis=1)
    s = r * (WAVELENGTH / 2) ** 2
    take = (s >= np.sin(np.pi / 72) ** 2) & (s <= 0.5)
    r, s = r[take], s[take]
    lp = (1 + (1 - 2 * s) ** 2) / (r * np.sqrt(1 - s))
    return idx[take], r / 4, 2 * np.degrees(np.arcsin(np.sqrt(s))), lp


def form(z, square):
    if not 1 <= z < len(SYMBOL):
        raise ValueError("invalid atomic number")
    return z - 41.78214 * square * sum(
        a * np.exp(-b * square) for a, b in ATOMIC_SCATTERING_PARAMS.get(SYMBOL[z], ())
    )


def amplitude(hkl, square, numbers, frac):
    phase = np.exp(2j * np.pi * (hkl @ frac.T))
    return sum(form(z, square) * phase[:, numbers == z].sum(axis=1) for z in np.unique(numbers))


def adjoint(residual, angles, shape):
    """Transpose of flexible.angular then profile.render on unit sticks."""
    if residual.shape != (8501,) or not np.isfinite(residual).all():
        raise ValueError("expected a finite profile")
    table = kernel(shape.width, shape.eta, 0.01)
    half = table.shape[1] // 2
    oversample = len(table) - 1
    # Zero extension includes shift/doublet centres outside either endpoint.
    outer = np.pad(residual, (2 * half, 2 * half))
    view = np.lib.stride_tricks.sliding_window_view(outer, table.shape[1])

    def line(wave):
        angle = 2 * np.degrees(np.arcsin(np.sin(np.radians(angles / 2)) * wave / WAVELENGTH))
        pos = (angle + shape.zero - 5.0) / 0.01
        valid = (pos >= -half) & (pos < 8501 + half)
        base = np.floor(pos[valid]).astype(int)
        sub = (pos[valid] - base) * oversample
        lo = np.minimum(sub.astype(int), oversample - 1)
        w = sub - lo
        out = np.zeros(len(pos))
        block = view[base + half]
        out[valid] = (1 - w) * np.einsum("ij,ij->i", block, table[lo])
        out[valid] += w * np.einsum("ij,ij->i", block, table[lo + 1])
        return out

    if shape.split:
        return shape.alpha * line(WAVES[0]) + (1 - shape.alpha) * line(WAVES[1])
    return line(WAVELENGTH)


def residual(scan, fit):
    """Remove the tangent space of the shared background and phase heights."""
    weights = scan.counts / np.maximum(fit.mean, 0.3 / scan.counts)
    bg = Background(weights)
    profiles = bg.project(scan.design(fit.rows, fit.shape)).T
    root = bg.project(scan.y - fit.mean)
    scale = np.linalg.lstsq(profiles, root, rcond=1e-10)[0]
    return bg.root * (root - profiles @ scale)


def density(hkl, coefficient):
    """Real part of twice the positive-frequency sum on a periodic grid."""
    size = int(np.max(np.abs(hkl)))
    side = max(48, 24 * ((2 * size) // 24 + 1))
    if side > 144:
        raise ValueError("excessive density grid")
    grid = np.zeros((side, side, side), complex)
    grid[tuple(hkl.T)] = coefficient
    return (2 * grid.size) * np.fft.ifftn(grid).real


def maxima(values):
    if values.ndim != 3 or len(set(values.shape)) != 1 or not np.isfinite(values).all():
        raise ValueError("invalid periodic density")
    peak = (values == maximum_filter(values, size=3, mode="wrap")) & (values > 0)
    strength = values[peak]
    # Round only for stable ordering of symmetry-related near ties.
    order = np.argsort(-np.round(strength / max(1e-16, strength.max(initial=0)), 10), kind="stable")
    return np.argwhere(peak)[order] / len(values)


def additions(atom, elements, scan, fit):
    """Search maxima of d(predicted intensity)/d(occupancy) under symmetry."""
    if not fit.active or fit.rows[0] != -1 or not len(atom) or not atom.is_ordered:
        return
    numbers = np.asarray(atom.atomic_numbers, "u1")
    xyz = np.asarray(atom.frac_coords % 1.0, "<f8")
    cell = atom.lattice.matrix
    maximum = min(12, len(numbers) * 2, 64 - len(numbers))
    if maximum <= 0:
        return
    group = spglib.get_symmetry_dataset((cell, xyz, numbers), symprec=0.001)
    if group is None:
        return
    sym = dict(rotations=group.rotations, translations=group.translations)
    hkl, square, angles, lp = reflections(cell)
    if not len(hkl):
        return
    weight = adjoint(residual(scan, fit), angles, fit.shape)
    basis = amplitude(hkl, square, numbers, xyz).conjugate() * lp * weight
    for z in sorted(elements):
        if len(set(numbers) | {z}) > 4:
            continue
        field = density(hkl, basis * form(z, square))
        seeds = maxima(field)
        if not len(seeds):
            continue
        radii = substitute.RADIUS[numbers] + substitute.RADIUS[z]
        clearance = atom.lattice.get_all_distances(seeds, xyz) / radii
        seen = set()
        used = 0
        for point in seeds[clearance.min(axis=1) >= 0.58]:
            positions = interstitial.orbit(point, sym)
            if not 1 <= len(positions) <= maximum or positions.tobytes() in seen:
                continue
            seen.add(positions.tobytes())
            model = substitute.Model(
                np.concatenate([numbers, np.full(len(positions), z, dtype="u1")]),
                np.vstack([xyz, positions]),
                substitute.Substitution("fourier-map"),
            )
            if model.plausible(cell):
                yield model
                used += 1
                if used == edit.ADDITIONS:
                    break


def proposals(atom, elements, fixed, scan, fit):
    """Use exact profile scoring for both kinds of atom insertions."""
    n = len(atom)

    def key(model):
        return model.numbers[n:].tobytes(), model.frac[n:].tobytes()

    seen = set()
    for kind, model in edit.candidates(atom, elements, fixed):
        if kind == "add":
            seen.add(key(model))
        yield kind, model
    for model in additions(atom, elements, scan, fit):
        if key(model) not in seen:
            seen.add(key(model))
            yield "add", model


def propose(y, elements, db, log, baseline):
    return edit.propose(y, elements, db, log, baseline, generator=proposals)
