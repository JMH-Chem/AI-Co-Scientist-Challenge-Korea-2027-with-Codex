"""Symmetry-preserving refinement of atomic coordinates in a proposed public motif.

Fractional atomic displacements are coupled along each orbit. Remove translation
and keep only strains invariant under the point group. No challenge labels.
"""

from dataclasses import dataclass

import numpy as np
import pxrd_cpu
import spglib
from pymatgen.core import Structure
from pymatgen.core.molecule_structure_comparator import CovalentRadius

from pxrd.library import SYMBOL
from pxrd.refit.fit import normalized
from pxrd.refit.metric import calculated, invariant_basis, project


def internal_basis(cell, frac, z, operations, tolerance=0.003):
    """Orthonormal Cartesian atomic displacements invariant under the space group."""
    n = len(z)
    if len(frac) != n or n < 1 or tolerance <= 0:
        raise ValueError("incompatible atomic coordinates")
    z = np.asarray(z)
    ids = np.arange(n)
    projection = np.zeros((n, 3, n, 3))
    inv = np.linalg.inv(cell)
    for R, t in zip(operations["rotations"], operations["translations"], strict=True):
        after = frac @ R.T + t
        d = after[:, None] - frac
        d = (d - np.rint(d)) @ cell
        allowed = (z[:, None] == z) & (np.sum(d * d, axis=-1) < tolerance * tolerance)
        if not (np.all(allowed.sum(axis=0) == 1) and np.all(allowed.sum(axis=1) == 1)):
            raise ValueError("ambiguous atomic orbit")
        rotation = cell.T @ R @ inv.T
        which = np.argmax(allowed, axis=1)
        projection[which, :, ids, :] += rotation
    # Positions differ by a fractional translation only in the input
    # representation. A rigid translation never affects intensities.
    projection -= projection.mean(axis=0, keepdims=True)
    count = len(operations["rotations"])
    if not count:
        raise ValueError("empty space group")
    projection = projection.reshape(n * 3, n * 3) / count
    eigen, dirs = np.linalg.eigh((projection + projection.T) * 0.5)
    return dirs[:, eigen > 0.999].T.reshape(-1, n, 3)


@dataclass
class Coordinates:
    z: bytes
    frac: np.ndarray
    cell: np.ndarray
    strain: np.ndarray
    modes: np.ndarray
    symmetry: int

    @property
    def dimension(self):
        return len(self.strain) + len(self.modes)

    @classmethod
    def prepare(cls, structure, limit=12):
        if not structure.is_ordered or not 1 <= len(structure) <= 64:
            return None
        z = bytes(structure.atomic_numbers)
        x = structure.frac_coords % 1.0
        cell = structure.lattice.matrix
        info = spglib.get_symmetry_dataset((cell, x, list(z)), symprec=0.001)
        if info is None:
            return None
        op = dict(rotations=info.rotations, translations=info.translations)
        modes = internal_basis(cell, x, np.frombuffer(z, "u1"), op)
        if len(modes) > limit:
            return None
        strain = invariant_basis(cell, info.rotations)
        # Work in units of 0.25% axial strain and 0.1 Angstrom of motion
        # along a normalized internal mode. The L2 penalty is rotationally
        # invariant within each displacement basis.
        return cls(z, x, cell, strain * 0.0025, modes * 0.1, int(info.number))

    def vectors(self, p):
        if np.shape(p) != (self.dimension,):
            raise ValueError("wrong coordinate dimension")
        n = len(self.strain)
        change = np.einsum("i,ijk->jk", p[:n], self.strain)
        dx = np.einsum("i,ijk->jk", p[n:], self.modes)
        return self.cell @ (np.eye(3) + change), self.frac + dx @ np.linalg.inv(self.cell)

    def within(self, p):
        if not np.isfinite(p).all():
            return False
        lattice, sites = self.vectors(p)
        stretch = np.linalg.eigvalsh(np.linalg.solve(self.cell, lattice) - np.eye(3))
        atom = np.linalg.norm((sites - self.frac) @ self.cell, axis=1)
        return np.max(np.abs(stretch)) < 0.018 and atom.max() < 0.28

    def reflections(self, p):
        lattice, frac = self.vectors(p)
        return pxrd_cpu.bragg(
            self.z, frac.astype("<f8").tobytes(), lattice.astype("<f8").tobytes(), 0.0
        )

    def validated(self, p):
        if not self.within(p):
            return None
        lattice, frac = self.vectors(p)
        info = spglib.get_symmetry_dataset((lattice, frac, list(self.z)), symprec=0.001)
        if info is None or int(info.number) != self.symmetry:
            return None
        output = Structure(lattice, list(self.z), frac % 1.0)
        if not 3.5 < output.volume / len(output) < 80.0:
            return None
        r = np.array([CovalentRadius.radius.get(SYMBOL[i], 1.35) for i in self.z])
        sep = output.distance_matrix
        np.fill_diagonal(sep, min(output.lattice.abc))
        if np.any(sep < 0.58 * (r[:, None] + r)):
            return None
        return output


def residual(co, structure, p):
    peaks = structure.reflections(p)
    if not len(peaks):
        return co.resid.copy()
    projected = normalized(project(co, calculated(peaks, co.shape)))
    return co.resid - max(0.0, float(projected @ co.resid)) * projected


def refine(co, model, steps=9):
    """Damped variable projection with a trust region on both physical changes."""
    counts = co.scan.counts
    p = np.zeros(model.dimension)
    r = residual(co, model, p)
    loss = initial = counts * (r @ r)
    damping = 0.02
    for _ in range(steps):
        columns = []
        # Each column uses the full diffraction calculation, including
        # intensity changes with the lattice and fractional coordinates.
        scale = 0.001
        for step in np.eye(model.dimension) * scale:
            columns.append(
                (residual(co, model, p + step) - residual(co, model, p - step)) / (2 * scale)
            )
        jac = np.array(columns)
        gram = counts * (jac @ jac.T) + np.eye(len(p))
        rhs = -counts * (jac @ r) - p
        accepted = False
        for _attempt in range(5):
            dp = np.linalg.solve(gram + np.diag(np.diag(gram) * damping), rhs)
            dp *= min(1.0, 1.75 / max(1e-14, np.linalg.norm(dp)))
            while not model.within(p + dp):
                dp *= 0.5
            if np.linalg.norm(dp) < 1.0e-5:
                break
            new = p + dp
            test = residual(co, model, new)
            score = counts * (test @ test) + new @ new
            if score < loss:
                p, r, loss = new, test, score
                damping = max(0.0001, damping * 0.4)
                accepted = True
                break
            damping *= 6.0
        if not accepted or np.linalg.norm(dp) < 0.0001:
            break
    return p, float(initial - loss)
