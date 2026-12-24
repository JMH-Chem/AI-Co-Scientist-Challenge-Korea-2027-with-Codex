"""Conditional training uses only informative public candidate groups."""

import importlib.util
import unittest

import numpy as np
from scipy.optimize import check_grad


@unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "build native modules")
class Choice(unittest.TestCase):
    def examples(self):
        from pxrd.refit.choice import FEATURES

        rng = np.random.default_rng(142)
        out = []
        for n in [2, 3, 7, 8]:
            x = rng.normal(size=(n, len(FEATURES)))
            y = np.arange(n) % 2 == 1
            out.append((rng.normal(size=n), x, y))
        return out

    def test_bounded_and_agreement(self):
        from pxrd.refit.choice import FEATURES, correction, select

        x = np.zeros((3, len(FEATURES)))
        x[:, 0] = [-100, -100, 100]
        beta = np.ones(len(FEATURES))
        self.assertTrue(np.max(np.abs(correction(x, beta))) <= 3.0)
        case = dict(
            groups=[[0], [1], [2]],
            peers=[[0, 1], [0, 1], [2]],
            base=[-0.42, -0.50, -0.1],
            x=x.tolist(),
        )
        self.assertEqual(select(case), [0])
        self.assertEqual(select(case, 0 * beta), [0])
        self.assertEqual(select(case, beta), [2])
        case["base"] = [-0.1, -0.3, -12]
        self.assertEqual(select(case, beta), [0])

    def test_marginals_and_gradient(self):
        from pxrd.refit.logit import matrix, objective

        data = matrix(self.examples())
        seed = np.random.default_rng(98).normal(size=data[1].shape[1]) / 10
        diff = check_grad(lambda z: objective(z, *data)[0], lambda z: objective(z, *data)[1], seed)
        self.assertLess(diff, 1e-5)
        start = data[3]
        base = data[0] + np.repeat([-500, 300, 900, -1700], np.diff(np.r_[start, len(data[0])]))
        shifted = objective(seed, base, *data[1:])
        original = objective(seed, *data)
        self.assertAlmostEqual(shifted[0], original[0])
        np.testing.assert_allclose(shifted[1], original[1])

    def test_ablations_and_learning(self):
        from pxrd.refit.choice import FEATURES, STRUCTURE
        from pxrd.refit.logit import learn, matrix, objective

        train = self.examples()
        fits = learn(train)
        self.assertFalse(any(fits["observations"][: len(STRUCTURE)]))
        self.assertFalse(any(fits["structure"][len(STRUCTURE) :]))
        data = matrix(train)
        beta = np.asarray(fits["combined"])
        self.assertLess(objective(beta, *data)[0], objective(np.zeros(len(FEATURES)), *data)[0])
        with self.assertRaises(ValueError):
            matrix([(train[0][0], train[0][1], [False, False])])
        with self.assertRaises(ValueError):
            matrix([(train[0][0], train[0][1], [True, True])])
