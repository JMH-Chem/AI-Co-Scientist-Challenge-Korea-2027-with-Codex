"""Check a scale-only shortlist and unrestricted triclinic strain."""

import hashlib
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
import pxrd_cpu

from pxrd.expand.precompute import init
from pxrd.prototypes import alexandria, decorate, screen, triclinic, variants
from pxrd.refit.fit import Scan
from pxrd.refit.profile import Shape, render
from pxrd.refit.strain import Conditional


class TriclinicTest(unittest.TestCase):
    def setUp(self):
        init()
        self.cell = np.array([[4.52, 0, 0], [0.76, 4.95, 0], [0.82, 0.41, 5.28]])
        self.data = dict(
            family="triclinic",
            identifier="test",
            spacegroup=1,
            cell=(self.cell / np.cbrt(np.linalg.det(self.cell))).tolist(),
            frac=[[0, 0, 0], [0.42, 0.39, 0.17], [0.04, 0.63, 0.82], [0.65, 0.92, 0.48]],
            sites=[0, 1, 0, 1],
        )
        self.motif = decorate.from_json(self.data)
        self.model = decorate.Model(self.motif, (22, 8))

    def test_archive_scope_and_pins(self):
        with self.assertRaisesRegex(ValueError, "scope"):
            alexandria.collect(None, monoclinic=True, triclinic=True)
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "archive.json"
            path.write_text("{}")
            with self.assertRaisesRegex(ValueError, "changed"):
                triclinic.read(path, "f" * 64)
            items = [dict(self.data, identifier="triclinic-000000")]
            info = dict(
                **triclinic.metadata(),
                **triclinic.distribution(items),
                eligible=1,
                total=alexandria.TOTAL,
                omitted={"scope": alexandria.TOTAL - 1},
                accepted=1,
            )
            path.write_text(json.dumps(dict(summary=info, models=items)))

            def read():
                return triclinic.read(path, hashlib.sha256(path.read_bytes()).hexdigest())

            self.assertEqual(read(), items)
            info["accepted"] = 2
            path.write_text(json.dumps(dict(summary=info, models=items)))
            with self.assertRaisesRegex(ValueError, "inconsistent"):
                read()
        for items in (
            [],
            [self.data] * 2,
            [dict(self.data, spacegroup=3)],
            [dict(self.data, family="ortho")],
        ):
            with self.assertRaises(ValueError):
                triclinic.prepare(items)

    def test_distinct_groups_take_priority(self):
        cases = [(str(i), np.array([0, i / 10, 0]), self.data) for i in range(6)]
        groups = {(1, 4, ("aa", "aa")): cases, (2, 4, ("i", "i")): cases[:1]}
        self.assertEqual([m["spacegroup"] for m in triclinic.select(groups, 2)].count(1), 1)
        self.assertEqual(
            triclinic.select(groups, 4), triclinic.select(dict(reversed(groups.items())), 4)
        )
        self.assertEqual(len(variants.diverse(cases)), 3)
        self.assertEqual(len(variants.diverse(cases, limit=12)), 6)
        with self.assertRaises(ValueError):
            triclinic.select({(3, 1, ("a",)): cases})
        with self.assertRaises(ValueError):
            variants.diverse(cases, limit=0)

    def test_six_independent_symmetric_directions(self):
        self.assertEqual(self.motif.dim, 1)
        basis = decorate.BASIS["triclinic"]
        np.testing.assert_allclose(basis, basis.transpose(0, 2, 1))
        a = basis.reshape((6, 9))
        np.testing.assert_allclose(a @ a.T, np.diag([3, 1, 1, 1, 1, 1]), atol=1e-12)

    def test_cell_skew_requires_longer_translation(self):
        self.assertTrue(self.model.plausible(self.cell))
        bad = np.array([[3.0, 0.0, 0.0], [9.1, 0.4, 0.0], [0.0, 0.0, 15.0]])
        # Volume per site is 4.5. The short b-3a image is below 0.5 Angstrom.
        self.assertFalse(self.model.plausible(bad))

    def test_requires_eight_residual_peaks(self):
        bank = triclinic.prepare([self.data])
        shape = Shape(False, 0.12)
        scan = Scan(np.full(8501, 0.03), None)
        scan.counts = 1000
        co = Conditional(scan, (), shape)
        with (
            patch("pxrd.prototypes.isotropic.cells.observations", return_value=np.ones((7, 3))),
            patch.object(screen.Group, "promising") as f,
        ):
            self.assertEqual(triclinic.proposals(co, {"Ti", "O"}, bank), [])
            f.assert_not_called()

    def test_skew_cell_from_anonymous_shape(self):
        bank = triclinic.prepare([self.data])
        shape = Shape(False, 0.11)
        peaks = pxrd_cpu.bragg(*self.model.vectors(self.cell), 0.0)
        scan = Scan(0.02 + render(peaks, shape), None)
        scan.counts = 1200
        co = Conditional(scan, (), shape)
        proposals = triclinic.proposals(co, {"Ti", "O"}, bank)
        self.assertTrue(proposals)
        fitted = []
        for trial, cell in proposals:
            ratio = np.linalg.solve(self.cell, cell)
            np.testing.assert_allclose(ratio, np.eye(3) * ratio[0, 0], atol=1e-10)
            result = decorate.align(co, trial, cell)
            if result:
                fitted.append(result)
        _, best, revised, _ = max(fitted, key=lambda t: t[0])
        self.assertEqual(best.z, (22, 8))
        np.testing.assert_allclose(revised, self.cell, atol=0.003)

    def test_shape_update_recovers_shear(self):
        start = self.cell @ np.array(
            [[1.0, 0.0007, -0.0006], [0.0007, 1.0, 0.0005], [-0.0006, 0.0005, 1.0]]
        )
        shape = Shape(True, 0.15)
        peaks = pxrd_cpu.bragg(*self.model.vectors(self.cell), 0.0)
        scan = Scan(0.02 + render(peaks, shape), None)
        scan.counts = 4000
        fit = decorate.align(Conditional(scan, (), shape), self.model, start)
        self.assertIsNotNone(fit)
        self.assertLess(
            np.linalg.norm(np.array(fit[2]) - self.cell), np.linalg.norm(start - self.cell) * 0.25
        )
