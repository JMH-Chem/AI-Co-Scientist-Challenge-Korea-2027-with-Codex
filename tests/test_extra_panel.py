"""Check that blank and positive exposures cannot be swapped or reused."""

import unittest
from unittest.mock import patch

import numpy as np

from pxrd.refit import extra, extra_draw
from pxrd.refit import extra_panel_score as score
from pxrd.refit.weak_pairs import Row


def row(i, e, kind=None):
    return Row(i, frozenset(e), (i if kind is None else kind,))


class ExtraPanelTests(unittest.TestCase):
    def test_shared_element_layout_restarts_after_empty_set(self):
        pool = [row(i, e) for i, e in enumerate(("AB", "CD", "EF", "CF", "GH", "IJ", "KL", "GK"))]
        blocks = extra_draw.layout(pool, count=2)
        self.assertEqual([[v.index for v in block] for block in blocks], [[1, 2, 3], [4, 5, 6, 7]])

    def test_exhaustion_and_type_cap(self):
        pool = [row(i, "AB", 1) for i in range(7)]
        self.assertEqual(len(extra_draw.layout(pool, count=2)), 2)
        with patch.object(extra_draw, "CAP", 6):
            self.assertEqual(extra_draw.layout(pool, count=2), [])
        with self.assertRaises(ValueError):
            extra_draw.layout(pool + pool[:1])

    def test_simulations_are_separate_and_repeatable(self):
        def component(index, *_):
            values = np.zeros(8501)
            values[index * 1000 : index * 1000 + 100] = 1
            return values

        with patch.object(extra_draw.independent, "component", side_effect=component):
            task = (17, [row(i, "AB") for i in range(3)])
            pair, amplitude = extra_draw.simulate(task)
            again, value = extra_draw.simulate(task)
            np.testing.assert_array_equal(pair, again)
            self.assertEqual(amplitude, value)
            self.assertTrue(0.005 <= amplitude < 0.20)
            self.assertFalse(np.array_equal(pair[0], pair[1]))
            self.assertEqual(pair.shape, (2, 8501))
            self.assertGreaterEqual(pair.min(), 0)
            self.assertEqual(pair.max(), 1)

    def test_matching_conditions(self):
        cases = [[3, 2], [3, 2, 1]]
        meta = [[0, i, 0.13, 1] for i in (0, 1)]
        samples = [dict(sample_id=f"extra-{i:04}", elements=["Fe", "O"]) for i in range(2)]
        with (
            patch.object(extra_draw, "PAIRS", 1),
            patch.object(extra_draw, "ROWS", 3),
            patch.object(extra, "chemical", return_value={"Fe", "O"}),
            patch.object(score.audit, "db", object(), create=True),
        ):
            self.assertEqual(len(score.groups(cases, meta, samples)), 1)
            for modified in ([[3, 4], [3, 2, 1]], [[3, 2], [3, 2, 9]]):
                with self.assertRaisesRegex(ValueError, "matched pair"):
                    score.groups(modified, meta, samples)
            with self.assertRaisesRegex(ValueError, "exposure"):
                score.groups(cases, 2 * meta[:1], samples)

    def test_cost_of_increasing_count_on_blank(self):
        old = dict(original=[4, 6])
        with (
            patch.object(extra, "anchor", return_value=old),
            patch.object(score.extra_score, "accepted", return_value=(4, 5, 6)),
            patch.object(score, "matches", side_effect=lambda rows: lambda r: set(r) == set(rows)),
            patch.object(extra, "proposals", return_value=[(4, 5, 6)]),
        ):
            inputs = [dict(s={})] * 3
            blank = score.measure(("s", [4, 6], 0.1, 5, None), 0, *inputs)
            pos = score.measure(("s", [4, 6, 5], 0.1, 5, None), 1, *inputs)
        self.assertEqual([blank[k] for k in ("added", "over_added", "loss")], [1, 1, 1])
        self.assertEqual([pos[k] for k in ("parents", "available", "recovered", "gain")], [1] * 4)

    def test_positive_tail_and_interval(self):
        observed = {
            "3": dict(gain=5, loss=0, n=200),
            "4": dict(gain=5, loss=0, n=200),
            "positive": dict(gain=10, loss=0),
        }
        values = score.primary(observed)
        self.assertEqual(values, score.primary(observed))
        self.assertAlmostEqual(values["p"], 2 / 1024)
        self.assertEqual(values["pp"], 2.5)
        self.assertLess(values["interval_pp"][0], values["pp"])
