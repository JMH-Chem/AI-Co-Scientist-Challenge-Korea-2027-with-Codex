"""Independent profile diagnostics use fitted CIFs and anonymous examples."""

import importlib.util
import unittest

import numpy as np


@unittest.skipUnless(
    all(importlib.util.find_spec("pxrd_" + name) for name in ("cpu", "response", "rings")),
    "requires CPU diffraction kernels",
)
class CurveTest(unittest.TestCase):
    def test_deviance_and_disjoint_evidence(self):
        from pxrd.refit.curves import WINDOW, evidence
        from pxrd.refit.fit import deviance

        y = np.ones(8501)
        y[220:240] = 0
        full = np.maximum(y, 0.01)
        reduced = full.copy()
        reduced[500 : 500 + WINDOW] *= 1.3
        reduced[720:750] *= 1.1
        row = evidence(y, 500, full, reduced)
        self.assertEqual(row["start"], 500)
        self.assertAlmostEqual(row["delta"], deviance(y, reduced, 500) - deviance(y, full, 500))
        self.assertGreater(row["outside"], 0)
        self.assertAlmostEqual(row["peak"] + row["outside"], row["delta"])
        self.assertLess(evidence(y, 500, reduced, full)["delta"], 0)
        for invalid in [y[:-1], -y, np.full_like(y, np.nan)]:
            with self.assertRaises(ValueError):
                evidence(invalid, 500, full, reduced)

    def test_lower_median_ignores_outcomes(self):
        from pxrd.refit.curves import examples

        rows = [
            dict(depth=2, generated=False, relative=height, scaled=d)
            for d, height in [(2, 0.5), (3, 0.1), (1, 0.05), (5, 0.03), (3, 0.01), (4, 0.05)]
        ]
        rows.append(dict(depth=1, generated=True, relative=1.0, scaled=2.0))
        self.assertEqual(
            examples(rows), {"1-generated-single": 6, "2-public-faint": 4, "2-public-other": 0}
        )

    def test_cif_roundtrip_and_background_only(self):
        import pxrd_cpu
        from pymatgen.core import Lattice, Structure

        from pxrd.expand.precompute import init
        from pxrd.refit.curves import fit_submission
        from pxrd.refit.profile import Shape, render

        init()
        s = Structure(Lattice.cubic(3.65), ["Fe", "Ni"], [[0, 0, 0], [0.5, 0.5, 0.5]])
        peaks = pxrd_cpu.bragg(
            bytes(s.atomic_numbers),
            s.frac_coords.astype("<f8").tobytes(),
            s.lattice.matrix.astype("<f8").tobytes(),
            0.0,
        )
        y = 0.015 + render(peaks, Shape(True, 0.12))
        raw = [(False, s.to(fmt="cif"))]
        row, labels, lines = fit_submission((y, {"Fe", "Ni"}, raw), detail=True)
        self.assertEqual(len(labels), 1)
        self.assertTrue(row["active"])
        self.assertTrue(row["response"]["split"])
        self.assertTrue(row["covered"])
        self.assertGreater(row["drops"][0]["delta"], 0)
        self.assertEqual(lines.shape, (5, 8501))
        np.testing.assert_allclose(lines[1], lines[2] + lines[3])
        with self.assertRaisesRegex(ValueError, "unexpected element"):
            fit_submission((y, {"Fe"}, raw))

    def test_overlapping_evidence_groups_and_wrong_archive(self):
        from pxrd.refit.curve_report import aggregate, compare

        row = dict(
            generated=True,
            covered=True,
            active=True,
            response={"split": False},
            scaled=1.25,
            depth=2,
            weak=0,
            drops=[{"delta": 300.0, "outside": 119.0}],
            relative=0.1,
        )
        data = dict(
            ids=["x", "y"],
            archive="unknown",
            records=[row, dict(row, depth=1, relative=1.0, scaled=1.26)],
        )
        self.assertEqual(aggregate(data)["all"], {"n": 2})
        counted = aggregate(data, {"y"})
        self.assertEqual(counted["all"], {"n": 2, "errors": 1})
        self.assertEqual(counted["poor"], {"n": 1, "errors": 0})
        self.assertEqual(counted["stronger"], counted["supported-local"])
        self.assertNotIn("faint", counted)
        self.assertNotIn("low", counted)
        with self.assertRaisesRegex(ValueError, "official digest"):
            compare(data, None, "wrong")
