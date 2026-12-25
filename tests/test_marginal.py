"""Check local stress integration independently of catalogue and labels."""

import unittest
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from pxrd.prototypes import joint, marginal
from pxrd.refit.fit import deviance
from pxrd.refit.flexible import Flexible, Response
from pxrd.refit.texture import response


class MarginalTest(unittest.TestCase):
    def test_signed_root_conserves_deviance_including_empty_bins(self):
        y = np.array([0.0, 0.1, 0.0, 0.3, 0.9])
        mean = np.array([0.3, 0, 0, 0.3, 0.2])
        w = marginal.signed_root(y, mean, 300)
        np.testing.assert_array_equal(np.sign(w), [-1, 1, -1, 0, 1])
        self.assertAlmostEqual(w @ w, deviance(y, mean, 300), places=10)
        for data in ([], [-1], [np.nan]):
            with self.assertRaises(ValueError):
                marginal.signed_root(data, data, 1)
        with self.assertRaises(ValueError):
            marginal.signed_root(y, mean, 0)

    def test_perturbed_line_weights_are_distinct_from_an_unpredicted_peak(self):
        lines = np.array([[8.221, 1], [37.15, 0.6], [49.615, 0.34], [86.21, 0.7]])
        changed = lines.copy()
        changed[:, 1] *= [1.0, 0.89, 1.14, 1.08]
        for split in (False, True):
            shape = Response(split, 0.09)
            a, b = (response(source, shape) for source in (lines, changed))
            ideal = a / a.max() + 0.03
            modified = b / b.max() + 0.03
            extra = ideal + 0.11 * np.exp(-0.5 * ((np.arange(8501) - 3701) / 3) ** 2)
            results = []
            for observed in (ideal, modified, extra):
                scan = Flexible(observed, None)
                scan.peaks[-1] = lines
                scan.counts = 10000
                fit = scan.fit((-1,), shape)
                results.append((fit.dev, marginal.cost(scan, fit)))
                fit.dev += 1
                with self.assertRaisesRegex(ValueError, "disagree"):
                    marginal.cost(scan, fit)
            self.assertGreater(results[0][1], results[0][0])
            self.assertLess(results[1][1], 0.1 * results[1][0])
            self.assertGreater(results[2][1], 0.99 * results[2][0])

    def test_reflections_moved_outside_limits_are_ignored(self):
        h = Response(True, 0.09)
        peaks = np.array([[15.0, 1.0], [32.4, 0.5], [58.3, 0.4]])
        trace = response(peaks, h)
        values = []
        for source in [peaks, np.vstack(([4.99, 2], peaks, [90.01, 5]))]:
            scan = Flexible(trace / trace.max() + 0.05, None)
            scan.peaks[6] = source
            scan.counts = 700
            values.append(marginal.cost(scan, scan.fit((6,), h)))
        self.assertAlmostEqual(*values, places=10)

    def test_integrated_fit_must_beat_both_alternatives_and_include_penalty(self):
        old = SimpleNamespace(y=None)
        fit = SimpleNamespace(active=True)
        with (
            patch.object(marginal.confirm, "setup"),
            patch.object(marginal.confirm, "incumbent", return_value=fit),
            patch.object(marginal.confirm, "indexed", return_value=fit),
            patch.object(marginal, "cost") as cost,
        ):
            cost.side_effect = [9180]
            self.assertIsNone(marginal.compare(old, fit, None, None, {"penalty": 100}))
            for values in ([8700, 8800, 15000], [8700, 15000, 8800]):
                cost.side_effect = values
                self.assertIsNone(marginal.compare(old, fit, None, None, {}))
            cost.side_effect = [8750, 14000, 16000]
            result = marginal.compare(old, fit, None, None, {"penalty": 80})
            self.assertEqual(result, dict(generated=14000, public=16000, proposal=8750, penalty=80))

    def test_reopen_only_unresolved_absolute_rejections(self):
        log = {"levels": [{"rows": [2], "dev": 50000}]}
        original = dict(parents=[], elements=["Cu", "O"], dev=19000)
        base = dict(original=[2], dev=50000, model=original, trials=3)
        fit = SimpleNamespace(active=True, dev=19000, shape=Response(True, 0.075))
        approval = dict(old=50000, new=11000, stressed=900, outside=500, penalty=0)
        proposal = dict(base, model=dict(original, dev=11000), confirmation=approval)

        def predict():
            return joint.reindex(
                None, None, log, {"Cu", "O"}, base, generator=("a",), integrate=True
            )

        with (
            patch.object(joint.confirm, "setup"),
            patch.object(joint.confirm, "indexed", return_value=fit),
            patch.object(joint, "Spectrum"),
            patch.object(joint, "challengers", return_value=[proposal]),
            patch.object(joint.window, "propose", return_value=(proposal, {})),
            patch.object(joint.window, "evidence", return_value=None) as verify,
            patch.object(marginal, "compare", return_value=None) as compare,
        ):
            self.assertIs(predict()[0], base)
            compare.assert_not_called()
            verify.return_value = {"old": 19000, "new": 11000}
            self.assertIs(predict()[0], base)
            compare.return_value = {"proposal": 8800}
            result, counts = predict()
            self.assertEqual(counts["replaced"], 1)
            self.assertEqual(result["marginal"], compare.return_value)
            approval["new"] = 8800
            self.assertIs(predict()[0], base)
            self.assertEqual(compare.call_count, 2)
