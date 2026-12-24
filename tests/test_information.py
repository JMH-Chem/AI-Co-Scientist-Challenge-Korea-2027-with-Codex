"""Compare sparse overlap and nuisance power with explicit dense designs."""

import importlib.util
import unittest
from types import SimpleNamespace

import numpy as np

from pxrd.common import STICK


@unittest.skipUnless(importlib.util.find_spec("pxrd_response"), "requires native CPU extension")
class SparsePower(unittest.TestCase):
    def test_dense_calculation(self):
        import pxrd_response

        rng = np.random.default_rng(3030)
        for n, m in ((17, 5), (5, 8), (21, 1)):
            width = 2 * m + 1
            columns = rng.uniform(0, 1, size=(n, width))
            probes = rng.standard_normal((4, 2 * n - 1))
            expanded = np.zeros((n, 2 * n - 1))
            for i in range(n):
                for j in range(width):
                    k = 2 * i + j - m
                    if 0 <= k < 2 * n - 1:
                        expanded[i, k] = columns[i, j]
            sticks = [(0, 1.0), (1, 0.3), (n - 1, 0.75), (n // 2, 1.0), (n - 1, 2.0)]
            spectra = np.array(sticks, dtype=STICK)
            data = spectra.view("u1")
            spans = np.array([[0, 3], [18, 2], [30, 0]], dtype="<i8")
            result = pxrd_response.information(data, spans, columns, probes)
            values = []
            for a, b in spans:
                rows = spectra[a // 6 : a // 6 + b]
                y = rows["value"].astype(float) @ expanded[rows["bin"]]
                dots = probes @ y
                values.append([dots[0], y @ y, dots[1:] @ dots[1:]])
            np.testing.assert_allclose(result, values, atol=1e-12)
            with self.assertRaises(ValueError):
                pxrd_response.information(data, np.array([[0, 5]]), columns, probes)
            with self.assertRaises(ValueError):
                pxrd_response.information(data, np.array([[6, 6]]), columns, probes)

    def test_orthogonal_projection(self):
        from pxrd.refit.fit import Background
        from pxrd.refit.flexible import Response
        from pxrd.refit.information import nuisance, profiles

        rng = np.random.default_rng(307)
        bg = Background(rng.uniform(1, 100, 8501))
        q = nuisance(SimpleNamespace(bg=bg, nuisance=None))
        np.testing.assert_allclose(q @ q.T, np.eye(35), atol=1e-12)
        data = rng.standard_normal(8501)
        x = data * bg.root
        np.testing.assert_allclose(x - q.T @ (q @ x), bg.project(data), atol=1e-11)
        values = profiles(Response(False, 0.12), bg.root)
        h = values.shape[1] // 2
        np.testing.assert_allclose(values[:, h], bg.root[::2], rtol=1e-10)
        np.testing.assert_array_equal(values[0, :h], np.zeros(h))
        np.testing.assert_array_equal(values[-1, h + 1 :], np.zeros(h))
        self.assertTrue(np.isfinite(profiles(Response(True, 0.08), bg.root)).all())

    def test_projected_matched_filter(self):
        from pxrd.refit.fit import Background
        from pxrd.refit.flexible import Response
        from pxrd.refit.information import profiles, score

        rng = np.random.default_rng(700)
        bg = Background(rng.uniform(1, 30, 8501))
        h = Response(True, 0.077, 0.24, 0.63, 0.0004)
        dense = profiles(h, bg.root)
        co = bg.project(rng.standard_normal(8501))
        co /= np.linalg.norm(co)
        q = bg.project(rng.standard_normal(8501))
        q -= co * (co @ q)
        model = SimpleNamespace(bg=bg, nuisance=co[None], shape=h, target=q)
        arr = np.array([(0, 0.2), (1750, 0.71), (1752, 1.0), (4250, 0.83)], dtype=STICK)
        result = score(arr.view("u1"), np.array([[0, 4]]), model)
        y = np.zeros(8501)
        for k, v in arr.tolist():
            j = 2 * k + np.arange(dense.shape[1]) - dense.shape[1] // 2
            ok = (j >= 0) & (j < len(y))
            y[j[ok]] += v * dense[k, ok]
        known = bg.project(y / bg.root)
        known -= co * (co @ known)
        self.assertAlmostEqual(result[0], float(known @ q / np.linalg.norm(known)), 10)
