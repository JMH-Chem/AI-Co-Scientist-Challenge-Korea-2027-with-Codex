"""Finite differences, line overlap, orientation and phase insertion checks."""

import sqlite3
import unittest
from contextlib import closing
from types import SimpleNamespace

import numpy as np
from pymatgen.core import Structure
from pymatgen.io.cif import CifWriter

from pxrd.expand.precompute import init
from pxrd.prototypes import fourier
from pxrd.refit.flexible import Response
from pxrd.refit.texture import response


class FourierTest(unittest.TestCase):
    def test_transpose_including_clipped_doublet_and_profile_shift(self):
        rng = np.random.default_rng(88)
        d = rng.standard_normal(8501)
        lines = np.array([[5.0, 1], [18.231, 0.4], [18.231, 0.2], [89.995, 0.7], [90, 0.1]])
        for split in (True, False):
            for width in (0.014, 0.137):
                h = Response(split, width, 0.2, 0.71, -0.0023)
                actual = fourier.adjoint(d, lines[:, 0], h)
                np.testing.assert_allclose(actual @ lines[:, 1], d @ response(lines, h), atol=1e-9)
        with self.assertRaisesRegex(ValueError, "profile"):
            fourier.adjoint(np.zeros(7), lines[:, 0], h)

    def test_occupancy_derivative_oblique_cell(self):
        # Directly perturb the complex structure factor at one grid point.
        # Keep Friedel pairs separate from accidental powder degeneracies.
        cell = np.array([[5.2, 0, 0], [0, 4.8, 0], [-1.2, 0, 6.3]])
        hkl, square, angles, lp = fourier.reflections(cell)
        self.assertTrue(np.all((angles >= 5) & (angles <= 90)))
        self.assertFalse(set(map(tuple, hkl)) & set(map(tuple, -hkl)))
        xyz = np.array([[0.1, 0.3, 0.7], [0.01, 0.11, 0.73]])
        host = fourier.amplitude(hkl, square, np.array([8, 30]), xyz)
        f = fourier.form(16, square)
        h = Response(True, 0.13, 0.24, 0.58, 0.001)
        root = np.random.default_rng(13).standard_normal(8501)
        weights = fourier.adjoint(root, angles, h)
        field = fourier.density(hkl, lp * weights * f * host.conjugate())
        point = (1, 7, 15)
        delta = f * np.exp(2j * np.pi * (hkl @ (np.array(point) / len(field))))

        def dot(eps):
            sticks = np.column_stack([angles, lp * np.abs(host + eps * delta) ** 2])
            return root @ response(sticks, h)

        np.testing.assert_allclose(field[point], (dot(1e-4) - dot(-1e-4)) / 2e-4, rtol=1e-7)

    def test_no_false_density_from_height_or_background(self):
        x = np.linspace(0.0, 1.0, 8501)
        design = np.array([np.exp(-(((x - c) / 0.05) ** 2)) for c in (0.1, 0.7)])
        mean = 0.12 + design.sum(axis=0)
        fit = SimpleNamespace(shape=None, rows=(-1, 3), mean=mean)
        scan = SimpleNamespace(
            counts=2000,
            design=lambda r, s: design,
            y=mean + 0.02 + x * 0.07 + design[0] * 0.4 - design[1] * 0.2,
        )
        np.testing.assert_allclose(fourier.residual(scan, fit), 0, atol=2e-9)

    def test_boundary_peak_and_no_positive_signal(self):
        a = np.zeros((48,) * 3)
        self.assertEqual(fourier.maxima(a).shape, (0, 3))
        a[0, 0, 0], a[-1, 0, 0], a[24, 24, 24] = 5, 4, 1
        np.testing.assert_equal(fourier.maxima(a), [[0, 0, 0], [0.5] * 3])
        with self.assertRaisesRegex(ValueError, "basis"):
            fourier.reflections(np.zeros((3, 3)))

    def test_body_centre_recovered_in_the_presence_of_geometry_control(self):
        init()
        cell = np.eye(3) * 3.9
        xyz = np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]])
        hkl, square, angles, lp = fourier.reflections(cell)
        amp = fourier.amplitude(hkl, square, np.array([29, 29]), xyz)
        lines = np.column_stack([angles, lp * np.abs(amp) ** 2])
        y = response(lines, Response(False, 0.12))
        counts = np.random.default_rng(1243).poisson((y / y.max() + 0.025) * 2000)
        y = (counts / counts.max()).astype("f")
        atom = Structure(cell, [29], xyz[:1])
        model = dict(
            parents=[],
            elements=["Cu"],
            cif=str(CifWriter(atom)),
            split=False,
            width=0.12,
            dev=30000.0,
            penalty=5.0,
        )
        base = dict(model=model, original=[0], dev=100000.0)
        log = dict(levels=[dict(rows=[0], dev=100000.0, split=False, width=0.12)])
        with closing(sqlite3.connect(":memory:")) as db:
            db.execute("create table systems (id integer, numbers blob, positions blob, cell blob)")
            db.execute(
                "insert into systems values (1,?,?,?)",
                (np.array([29], "<i4").tobytes(), xyz[:1].tobytes(), cell.tobytes()),
            )
            from pxrd.prototypes import confirm

            scan = confirm.setup(y, db)
            fit = confirm.indexed(scan, model)
            options = list(fourier.additions(atom, {29}, scan, fit))
            self.assertTrue(
                any(len(m.numbers) == 2 and np.allclose(m.frac[-1], 0.5) for m in options)
            )
            outcome, stats = fourier.propose(y, {"Cu"}, db, log, base)
        self.assertEqual(stats["edited"], 1)
        self.assertEqual(stats["add"], 1)
        self.assertEqual(len(Structure.from_str(outcome["model"]["cif"], fmt="cif")), 2)
        self.assertEqual(tuple(outcome["model"]["parents"]), ())
        self.assertGreater(outcome["replacement"]["outside"], 40)
        self.assertGreater(outcome["confirmation"]["outside"], 40)
        self.assertEqual(len(Structure.from_str(base["model"]["cif"], fmt="cif")), 1)

    def test_no_changes_to_public_result(self):
        base = dict(model=None, original=[0], dev=11000)
        result, stats = fourier.propose(
            None, None, None, {"levels": [dict(rows=[0], dev=11000)]}, base
        )
        self.assertIs(base, result)
        self.assertFalse(stats)
