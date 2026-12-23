"""Checks for the nested beam, automatic count and physical ranking stages."""

import importlib.util
import unittest
from types import SimpleNamespace

import numpy as np
from scipy.fft import irfft
from scipy.ndimage import gaussian_filter1d

from pxrd.common import GRID


@unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "build the CPU extension in the workdir")
class SearchTests(unittest.TestCase):
    def setUp(self):
        from pxrd.expand.sparse import STICK, SparseBank

        self.bank = object.__new__(SparseBank)
        self.lines = [
            np.array(row, dtype=STICK)
            for row in [
                [(699, 1.0), (1312, 0.52)],
                [(1200, 1.0), (1821, 0.6)],
                [(2255, 1.0), (3058, 0.7)],
            ]
        ]
        self.bank.data = np.concatenate(self.lines).view("u1")
        self.bank.spans = np.array([[0, 2], [12, 2], [24, 2]], dtype="i8")
        self.bank.groups = np.arange(3)

    def test_batch_against_individual_scores(self):
        import pxrd_cpu

        rng = np.random.default_rng(227)
        for n in [1, 3, 16]:
            q = rng.normal(size=(4251, n)).astype("f")
            blurred = gaussian_filter1d(q, 5, axis=0, mode="constant")
            result = pxrd_cpu.project(self.bank.data, self.bank.spans, blurred)
            np.testing.assert_allclose(result, self.bank.dense([0, 1, 2]) @ q, atol=2e-6)
        with self.assertRaises(ValueError):
            pxrd_cpu.project(self.bank.data, np.array([[100, 10]], dtype="i8"), blurred)

    def test_fit_and_inactive_component(self):
        from pxrd.search.beam import fit

        refs = dict(enumerate(np.eye(3)))
        symbols = [frozenset([x]) for x in "ABC"]
        states = fit({(0, 1), (1, 2)}, None, np.array([0.6, 0.8, 0]), refs, symbols, set("AB"))
        self.assertEqual(len(states), 1)
        self.assertEqual(states[0].rows, (0, 1))
        self.assertLess(states[0].loss, 2e-6)
        np.testing.assert_allclose(states[0].coef, [0.6, 0.8], atol=1e-6)

    def test_finite_count_features_and_reproducible_mixture(self):
        from pxrd.search.beam import State
        from pxrd.search.count import features, mixture

        y = mixture([0, 1], self.bank, np.random.default_rng(1))
        np.testing.assert_array_equal(y, mixture([0, 1], self.bank, np.random.default_rng(1)))
        pool = SimpleNamespace(labels=[frozenset("A"), frozenset("B")])
        choices = [[State((0,), (0.8,), 0.3, 1, 0)], [State((0, 1), (0.8, 0.3), 0.1, 0, 0)]]
        x = features(y, set("AB"), choices, self.bank, pool)
        self.assertEqual(x.shape, (65,))
        self.assertTrue(np.isfinite(x).all())
        np.testing.assert_array_equal(x[-30:], 0)

    def test_bragg_and_integrated_intensity(self):
        from pxrd.search.physics import DOUBLET, FFT_SIZE, SINGLET, diffraction

        i = np.arange(FFT_SIZE)

        def moments(mode, strain):
            p = irfft(diffraction(self.lines, mode, strain), FFT_SIZE)
            area = p.sum(axis=1)
            np.testing.assert_allclose(area, [s["value"].sum() for s in self.lines], atol=1e-6)
            return (p @ i) / area

        self.assertTrue((moments(DOUBLET, 0.0015) < moments(DOUBLET, 0)).all())
        self.assertTrue((moments(SINGLET, 0.0015) < moments(SINGLET, 0)).all())

    def test_fourier_projection_matches_direct_fit(self):
        from pxrd.search import physics as ph

        ft = ph.diffraction(self.lines, ph.DOUBLET, 0.0)
        ix, iz = 2, 2
        calc = ft * ph.PHASE[iz] * ph.TRANSFER[ix]
        y = 0.8 * calc[0] + 0.4 * calc[2] + 0.05 * calc[1]
        y /= np.sqrt(ph.MULT @ abs(y) ** 2)
        probes = (
            (ph.TRANSFER[:, None, :] * ph.PHASE[None, :, :] * (ph.MULT * y.conj()))
            .reshape(-1, len(ph.OMEGA))
            .T.copy()
        )
        scores = ph.refit(ft, np.array([[0, 2]]), probes)[0]
        x = irfft(calc[[0, 2]]).T
        obs = irfft(y)
        est = np.linalg.lstsq(x, obs, rcond=None)[0]
        error = np.linalg.norm(x @ est - obs) ** 2 / np.linalg.norm(obs) ** 2
        self.assertAlmostEqual(scores[ix, iz], error, places=6)
        self.assertEqual(np.unravel_index(scores.argmin(), scores.shape), (ix, iz))

    def test_reranking_recovers_pair_and_preserves_size(self):
        from pxrd.search.beam import State
        from pxrd.search.physics import DOUBLET, PHASE, TRANSFER, choose, diffraction

        ft = diffraction(self.lines, DOUBLET, 0.0)
        y = irfft((ft[1] + 0.6 * ft[2]) * TRANSFER[2] * PHASE[0])[: len(GRID)]
        options = [State((0, 2), (0.8, 0.5), 0.1, 0, 0), State((1, 2), (0.8, 0.5), 0.2, 0, 0)]
        winner, meta = choose(y, options, self.bank)
        self.assertEqual(winner, options[1])
        self.assertEqual(meta["lines"], 2)
        self.assertEqual(meta["rank"], 2)
