"""Verify catalogue multiplicity corrections independently of observed PXRD scans."""

import unittest
from types import SimpleNamespace

import numpy as np
from scipy.stats import poisson

from pxrd.refit.choice import select
from pxrd.refit.crowding import correction, predict


class CrowdingTest(unittest.TestCase):
    def test_counting_overlap(self):
        rates = np.array([[1.4, 0.0, 6.9], [2.2, 0.3, 4.2]])
        a, b = poisson.pmf(np.arange(80)[:, None], rates[:, None, :])
        affinity = np.sqrt(a * b).sum(axis=0).prod()
        np.testing.assert_allclose(correction([[0, 1], [0, 1]], rates), -np.log1p(affinity))

    def test_no_chaining_or_merging_different_patterns(self):
        peers = [[0, 1], [0, 1, 2], [1, 2]]
        np.testing.assert_allclose(correction(peers, np.ones((3, 6))), -np.log([2, 3, 2]))
        np.testing.assert_allclose(correction(peers, [[0], [2000], [0]]), np.zeros(3), atol=1e-14)
        np.testing.assert_allclose(correction([[0]], [[1]]), [0])

    def test_duplicate_hypothesis(self):
        record = dict(groups=[[0], [1], [2]], peers=[[0], [1, 2], [1, 2]], base=[0, -0.1, -0.1])
        self.assertEqual(select(record), [1])
        scan = SimpleNamespace(
            counts=10, fit=lambda group, shape: SimpleNamespace(active=True, mean=np.ones(10))
        )
        answer, delta = predict(scan, None, record)
        self.assertEqual(answer, [0])
        np.testing.assert_allclose(delta, [0, -np.log(2), -np.log(2)])
        self.assertEqual(select(record), [1])

    def test_bad_inputs(self):
        for peers in ([[0], [0, 1]], [[0], [0]], [[0, 0], [1]], [[-1, 0], [1]]):
            with self.assertRaises(ValueError):
                correction(peers, [[1], [1]])
        for invalid in ([-0.1], [np.nan], []):
            with self.assertRaises(ValueError):
                correction([[0]], [invalid])
