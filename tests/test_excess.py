"""Local residual selection without opening a training or development dataset."""

import math
import unittest
from collections import Counter
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from pxrd.prototypes import adequacy, excess, supported
from pxrd.refit.flexible import Response


class ResidualScanTests(unittest.TestCase):
    def test_window_sums_sign_and_grid_edges(self):
        mean = np.full(8501, 0.1)
        y = mean.copy()
        y[[0, 4123, 8500]] = 0.3
        y[7010:7021] = 0.0
        crossings = list(excess.crossings(y, mean, 1000.0))
        self.assertAlmostEqual(crossings[0][2], 2 * (700 * math.log(700 / 500) - 200))
        self.assertTrue(all(start <= 4123 or start >= 8460 for start, _, _ in crossings))
        self.assertTrue(all(value > excess.LIMIT for _, _, value in crossings))
        selected = excess.separate(crossings)
        self.assertEqual(len(selected), 3)
        self.assertEqual(selected[0]["first"], 0)
        self.assertEqual(selected[-1]["last"], 8500)
        self.assertEqual(list(excess.crossings(mean, mean, 1000)), [])

    def test_different_widths_and_spacing(self):
        intervals = [
            (0, 40, 51),
            (30, 40, 31),
            (36, 40, 30),
            (239, 243, 100),
            (240, 244, 32),
            (444, 448, 33),
        ]
        chosen = excess.separate(reversed(intervals))
        self.assertEqual([row["first"] for row in chosen], [36, 240, 444])
        with self.assertRaisesRegex(ValueError, "invalid excess"):
            excess.separate([(50, 54, excess.LIMIT)])

    def test_floor_at_each_point_before_integrating(self):
        y = np.zeros(8501)
        y[0] = 0.1
        mean = np.zeros_like(y)
        mean[0] = 0.001
        one = next(excess.crossings(y, mean, 1000))
        self.assertAlmostEqual(one[2], 2 * (100 * math.log(100 / 1.2) - 100 + 1.2))
        for values, counts in [(y[:-1], 1000), (y, 0), (y, np.inf), (-y, 1), (y * np.nan, 1000)]:
            with self.assertRaises(ValueError):
                list(excess.crossings(values, mean, counts))

    def test_material_difference_across_peak_widths(self):
        mean = np.full(8501, 0.01)
        y = mean.copy()
        y[20:61] = 0.013
        windows = list(excess.crossings(y, mean, 1000))
        self.assertTrue(windows)
        self.assertEqual({b - a + 1 for a, b, _ in windows}, {41})
        self.assertEqual(len(excess.separate(windows)), 1)


class ExcessDecisionTests(unittest.TestCase):
    def setUp(self):
        self.level = dict(rows=[2, 4], dev=9050)
        self.base = dict(original=[2, 4], model=None, dev=9050)
        self.mean = np.full(8501, 0.1)
        self.y = self.mean.copy()
        self.y[[100, 500, 801]] = 0.3
        self.log = dict(levels=[{}, self.level])
        self.response = SimpleNamespace(shape=Response(False, 0.1), mean=self.mean, dev=9000)
        self.old = SimpleNamespace(y=self.y, counts=1000.0)
        self.fixed = SimpleNamespace(rows=(2, 4), dev=9300.0, active=False, amplitudes=[1.0, 0.0])
        self.good = dict(delta=320.0, outside=130.0)

    def run_local(self):
        return supported.propose(
            self.y, None, self.log, {"O", "C"}, self.base, generator=tuple(range(7)), local=True
        )

    def test_skips_previous_large_residual_and_fewer_than_three_regions(self):
        with (
            patch.object(supported.confirm, "setup", return_value=self.old),
            patch.object(supported.confirm, "incumbent", return_value=self.response),
            patch.object(supported.ablation, "fixed") as fixed,
        ):
            self.base["dev"] = self.level["dev"] = 9500
            self.response.dev = 9400
            self.assertNotIn("scanned", self.run_local()[1])
            self.response.dev = adequacy.LIMIT
            self.y[100] = 0.1
            self.assertEqual(self.run_local()[1]["peaks_2"], 1)
            self.response.dev = 9400
            self.base["dev"] = self.level["dev"] = adequacy.LIMIT
            self.assertEqual(self.run_local()[1]["peaks_2"], 1)
            fixed.assert_not_called()

    def test_enforces_new_support_and_both_intervals_even_with_inactive_original(self):
        # Strong against the public fit but submitted only after all independent checks.
        model = dict(parents=[2], dev=8500, penalty=0, elements=["O"])
        approval = dict(old=9000, new=8500, penalty=0, stressed=500, outside=300)
        proposal = dict(self.base, model=model, confirmation=approval)
        after = SimpleNamespace(rows=(-1, 2), dev=8500.0, amplitudes=[0.1, 1.0], active=True)
        with (
            patch.object(supported.confirm, "setup", return_value=self.old),
            patch.object(supported.confirm, "incumbent", return_value=self.response),
            patch.object(
                supported.ablation,
                "fixed",
                return_value=(self.fixed, [self.good, dict(delta=0.0, outside=0.0)]),
            ),
            patch.object(supported, "requests", return_value={((2,), frozenset({"O"})): 1}),
            patch.object(supported, "Spectrum"),
            patch.object(supported.joint, "challengers", return_value=[proposal]),
            patch.object(supported.window, "propose", return_value=(proposal, Counter())),
            patch.object(supported.bands, "wide_check", return_value=150) as check,
            patch.object(supported.confirm, "indexed", return_value=after),
            patch.object(supported.ablation, "measure", return_value=self.good),
        ):
            result, stats = self.run_local()
            self.assertEqual(stats["added"], 1)
            self.assertEqual(len(result["excess"]["intervals"]), 3)
            after.amplitudes[1] = 1e-8
            self.assertIs(self.run_local()[0], self.base)
            after.amplitudes[1] = 1
            check.return_value = None
            self.assertIs(self.run_local()[0], self.base)
            check.return_value = 150
            approval["old"] = 8999
            with self.assertRaisesRegex(ValueError, "response changed"):
                self.run_local()
