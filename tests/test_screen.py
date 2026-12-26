"""Checks for anonymous intensity tensors and the independent recalculation."""

import importlib.util
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from pymatgen.core import Lattice, Structure

from pxrd.prototypes.encyclopedia import checksum, describe, family


class ExtractionTest(unittest.TestCase):
    def test_conventional_hexagonal_counts(self):
        s = Structure.from_spacegroup(166, Lattice.hexagonal(4, 12), ["As"], [[0, 0, 0.227]])
        info = dict(
            uid="example", space_group_number=166, pearson_symbol="hR2", number_of_species=1
        )
        record = describe(s, info)
        self.assertEqual(record["sites"], 6 * [0])
        self.assertEqual(record["family"], "axial")
        self.assertAlmostEqual(np.linalg.det(record["cell"]), 1)
        self.assertEqual(describe(s, dict(info, pearson_symbol="hR6")), "multiplicity")
        self.assertEqual(describe(s, dict(info, space_group_number=167)), "symmetry")

    def test_partial_and_unsupported(self):
        s = Structure(Lattice.cubic(3), [{"Cs": 0.5, "Na": 0.5}], [[0, 0, 0]])
        self.assertEqual(describe(s, {}), "partial")
        for i in (2, 231):
            with self.assertRaises(ValueError):
                family(i)

    def test_digest_tracks_cif(self):
        with TemporaryDirectory() as d:
            root = Path(d)
            path = root / "info.json"
            path.write_text("{}")
            (root / "aflow.cif").write_text("A")
            digest = checksum(root, [path])
            (root / "aflow.cif").write_text("B")
            self.assertNotEqual(checksum(root, [path]), digest)


@unittest.skipUnless(
    all(importlib.util.find_spec("pxrd_" + s) for s in ("cpu", "response", "rings")),
    "requires compiled precise search extensions",
)
class ScreenTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from pxrd.expand.precompute import init

        init()

    @staticmethod
    def motif(name):
        from pxrd.prototypes.decorate import Pattern

        cells = {
            "cubic": np.eye(3),
            "axial": np.array([[1, 0, 0], [-0.5, np.sqrt(0.75), 0], [0, 0, 1.45]]),
            "ortho": np.diag([0.9, 1.13, 1.52]),
            "oblique": np.array([[1, 0, 0], [0, 1.3, 0], [-0.33, 0, 1.4]]),
            "triclinic": np.array([[1, 0, 0], [0.19, 1.1, 0], [0.27, -0.31, 1.36]]),
        }
        a = cells[name]
        f = np.array([[0, 0, 0], [0.5, 0.5, 0.5]])
        if name != "cubic":
            f = np.vstack([f, [0.113, 0.427, 0.643]])
        sites = np.arange(len(f)) % 2
        return Pattern(name, name, a / np.cbrt(np.linalg.det(a)), f, sites)

    def test_partial_tensor_recovers_full_sums(self):
        from pxrd.prototypes import decorate, screen

        for name in decorate.DIMENSION:
            motif = self.motif(name)
            cell = motif.cell * np.cbrt(screen.REFERENCE * len(motif.sites))
            basis = screen.partial(motif)
            q = basis[:, :3].sum(axis=1)
            for z in [(11, 17), (47, 16)]:
                a, b = [
                    np.interp(q * 4 / screen.WAVE**2, np.linspace(0, 1, 8193), screen.form(v))
                    for v in z
                ]
                i = np.sum(basis[:, 3:] * np.column_stack([a * a, a * b, b * b]), axis=1)
                exact = decorate.Model(motif, z).rings(cell)
                keys = np.argmin(
                    np.linalg.norm(exact[:, None, :3] - basis[None, :, :3], axis=2), axis=1
                )
                np.testing.assert_allclose(exact[:, :3], basis[keys, :3], atol=1e-10)
                raw = exact[:, 3] / exact[:, :3].sum(axis=1)
                np.testing.assert_allclose(raw / raw.max(), i[keys] / i.max(), atol=2e-7)

    def test_native_matches_individual_search(self):
        import pxrd_rings

        from pxrd.prototypes import decorate, screen

        motif = self.motif("axial")
        z = (11, 17)
        cell = motif.cell * np.cbrt(screen.REFERENCE * len(motif.sites))
        q = np.linspace(0.017, 0.42, 8)
        signal = np.random.default_rng(42).random((2, 8501))
        noise = np.ones(8501)
        block = screen.Group.build([motif])
        form = np.vstack([screen.form(v) for v in z])
        args = (form, q, signal, noise, 2, screen.REFERENCE)
        scores = pxrd_rings.screen(block.moments, block.offsets, [[0, 1], [1, 0]], *args)
        for j, species in enumerate([z, z[::-1]]):
            rings = decorate.Model(motif, species).rings(cell)
            candidates = pxrd_rings.search(
                rings[:32], q, signal, noise, 2, screen.REFERENCE, 7, 1.55
            )
            target = [max(row[1] for row in candidates if row[0] == k) for k in (0, 1)]
            np.testing.assert_allclose(scores[0, j], target, atol=1e-6)
        for offsets, order in [
            ([0, len(block.moments) + 1], [[0, 1]]),
            (block.offsets, [[1, 1]]),
            (block.offsets, [[-1, 0]]),
        ]:
            with self.assertRaises(ValueError):
                pxrd_rings.screen(block.moments, offsets, order, *args)

    def test_final_fit_rebuilds_cubic_structure(self):
        import pxrd_cpu

        from pxrd.prototypes import decorate, screen
        from pxrd.refit.fit import Scan
        from pxrd.refit.profile import Shape, render

        motif = self.motif("cubic")
        cell = motif.cell * 4.12
        peaks = pxrd_cpu.bragg(*decorate.Model(motif, (55, 17)).vectors(cell), 0.0)
        h = Shape(True, 0.12)
        scan = Scan(0.03 + render(peaks, h), None)
        scan.counts = 1000
        fit, model, recovered = screen.search(
            scan, (), h, {"Cs", "Cl"}, index=screen.prepare([motif])
        )
        self.assertTrue(fit.active)
        self.assertEqual(set(model.z), {55, 17})
        np.testing.assert_allclose(recovered, cell, atol=4e-4)
