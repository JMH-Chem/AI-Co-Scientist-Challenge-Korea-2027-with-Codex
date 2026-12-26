"""Enumerate linked occupancy changes on predicted cells without a reference."""

from itertools import combinations, product

import numpy as np
import spglib
from pymatgen.core import Lattice

from pxrd.library import SYMBOL
from pxrd.prototypes import ordering, substitute

TOL = 0.001
METHODS = ("single", "pair", "double")


def groups(z, labels):
    if np.shape(labels) != np.shape(z) or np.ndim(labels) != 1:
        raise ValueError("incomplete orbit membership")
    for label in np.unique(labels):
        indexes = np.flatnonzero(labels == label)
        if len(np.unique(z[indexes])) != 1:
            raise ValueError("mixed elements in an orbit")
        yield tuple(map(int, indexes))


def patterns(z, orbits, elements, number):
    """Retain otherwise invalid intermediate states during a coupled edit."""
    if number not in (1, 2):
        raise ValueError("one or two simultaneous changes required")
    for subset in combinations(orbits, number):
        choices = [[0, *sorted(elements - {int(z[ids[0]])})] for ids in subset]
        for trial in product(*choices):
            changed = z.copy()
            for indices, new in zip(subset, trial, strict=True):
                changed[list(indices)] = new
            yield changed


def half_patterns(z, orbits, elements):
    """Select one image of each occupied site of a single orbit.

    A non-lattice translation exchanges both images simultaneously, so
    choosing the first image of the first atom loses no configurations.
    """
    for ids in orbits:
        if not 1 <= len(ids) <= 4:
            continue
        for signs in product((0, 1), repeat=len(ids) - 1):
            indexes = np.asarray(ids) + len(z) * np.array((0, *signs))
            for new in [0, *sorted(elements - {int(z[ids[0]])})]:
                changed = np.tile(z, 2)
                changed[indexes] = new
                yield changed


def supercells(cell, frac):
    """Index two HNF cells, keeping image-major ordering within each."""
    for h in ordering.hermite(2):
        step = np.diag(h) - 1
        points = np.vstack((frac, frac + step)) @ np.linalg.inv(h)
        yield h @ cell, np.asarray(points % 1, dtype="<f8")


def checked(method, cell, frac, rows, elements, fixed):
    """Reuse minimum-image distances for every colouring on one geometry."""
    lattice = Lattice(cell)
    distances = lattice.get_all_distances(frac, frac)
    np.fill_diagonal(distances, min(lattice.get_lll_reduced_lattice().abc))
    volume = lattice.volume
    for z in rows:
        if len(z) != len(frac) or z.dtype != np.uint8:
            raise ValueError("incomplete trial occupancy")
        active = np.flatnonzero(z)
        if not 1 <= len(active) <= 64 or not 3.5 < volume / len(active) < 85:
            continue
        numbers = z[active]
        species = set(numbers)
        if len(species) > 4 or species | fixed != elements:
            continue
        radius = substitute.RADIUS[numbers]
        if not np.all(distances[np.ix_(active, active)] >= 0.58 * (radius[:, None] + radius)):
            continue
        model = substitute.Model(
            numbers,
            np.ascontiguousarray(frac[active], "<f8"),
            substitute.Substitution("order-" + method),
        )
        yield method, cell, model


def primitive(cell, frac, z):
    value = spglib.standardize_cell(
        (cell, frac, z), to_primitive=True, no_idealize=True, symprec=TOL
    )
    if value is None:
        return None
    matrix, points, numbers = value
    if not 1 <= len(numbers) <= 32:
        return None
    if (
        len(z) % len(numbers)
        or not np.array_equal(np.sort(z), np.sort(np.tile(numbers, len(z) // len(numbers))))
        or not np.isclose(
            abs(np.linalg.det(matrix)) * len(z),
            abs(np.linalg.det(cell)) * len(numbers),
            rtol=1e-6,
        )
    ):
        raise ValueError("primitive representation changed the composition or volume")
    return matrix, points % 1, np.asarray(numbers, "u1")


def generate(atom, elements, fixed, *, methods=METHODS):
    """Produce the three families in a deterministic order from one predicted phase."""
    if not methods or set(methods) - set(METHODS):
        raise ValueError("invalid family selection")
    if not atom.is_ordered or not 1 <= len(atom) <= 64:
        raise ValueError("expected a small fully occupied input")
    if not all(0 < i < len(SYMBOL) for i in elements):
        raise ValueError("invalid input element")
    cell = atom.lattice.matrix
    z = np.asarray(atom.atomic_numbers, "u1")
    frac = atom.frac_coords % 1
    if len(set(z)) > 4 or set(z) | fixed != elements:
        raise ValueError("predicted phases do not preserve the measured element set")
    info = spglib.get_symmetry_dataset((cell, frac, z), symprec=TOL)
    if info is not None:
        orbits = list(groups(z, info.equivalent_atoms))
        for count, method in enumerate(METHODS[:2], 1):
            if method not in methods:
                continue
            stream = patterns(z, orbits, elements, count)
            yield from checked(method, cell, frac, stream, elements, fixed)
    if "double" not in methods:
        return
    base = primitive(cell, frac, z)
    if base is None:
        return
    info = spglib.get_symmetry_dataset(base, symprec=TOL)
    if info is None:
        return
    cell, frac, z = base
    orbits = list(groups(z, info.equivalent_atoms))
    for matrix, points in supercells(cell, frac):
        stream = half_patterns(z, orbits, elements)
        yield from checked("double", matrix, points, stream, elements, fixed)
