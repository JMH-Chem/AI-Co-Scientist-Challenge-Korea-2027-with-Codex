"""Blind pairing, assignment ambiguity and resampling by target, not exposure."""

import itertools
import unittest
from copy import deepcopy
from unittest.mock import patch

from pxrd.refit import weak_pairs as wp
from pxrd.refit import weak_pairs_score as panel


def example():
    cases, markers = [], []
    for i in range(2):
        a = panel.transfer.START + 5 * i
        for c, h in wp.CONDITIONS:
            rows = [a + 1, a + (2 if c == "shared" else 3)]
            if i:
                rows.append(a + 4)
            cases.append(([a] if h else []) + rows)
            markers.append([i, c, h, a])
    return cases, markers


class ExposureTests(unittest.TestCase):
    def test_validate_shuffled_panel_and_blank(self):
        cases, markers = example()
        self.assertEqual([len(a) for a in panel.validate(cases[::-1], markers[::-1], 2)], [4, 5])
        for i in (0, 1, 5, 9, 17):
            wrong = deepcopy(cases)
            wrong[i][-1] += 7
            with self.assertRaises(ValueError):
                panel.validate(wrong, markers, 2)
        with self.assertRaises(ValueError):
            panel.validate(cases, [markers[1], *markers[1:]], 2)
        with self.assertRaises(ValueError):
            panel.validate(cases[1:], markers[1:], 2)
        for rows, mark in zip(cases[9:], markers[9:]):
            rows[1 if mark[2] else 0] -= 5
        with self.assertRaises(ValueError):
            panel.validate(cases, markers, 2)

    @patch.object(panel.partial, "match", side_effect=lambda a, b: a in b)
    def test_target_in_all_optima_and_absent_target(self, match):
        exact = panel.compare(["x", "a", "b"], ["b", "x", "a"])
        self.assertEqual((exact["exact"], exact["certain"]), (1, 1))
        short = panel.compare(["x", "a", "b"], ["xa", "b"])
        self.assertEqual(
            (short["exact"], short["certain"], short["ambiguous"], short["under"]), (0, 0, 1, 1)
        )
        extra = panel.compare(["a", "b"], ["a", "b", "x"], absent="x")
        self.assertEqual((extra["exact"], extra["over"], extra["absent_fp"]), (0, 1, 1))
        swap = panel.compare(["a", "b"], ["a", "x"], absent="x")
        self.assertEqual((swap["over"], swap["absent_fp"]), (0, 1))
        self.assertNotIn("certain", swap)

    def test_integer_exact_sign_probability_including_zero_blocks(self):
        for data in ([0, 0], [2, 2, 0], [2, -1, 1, 2, -2, 0], [1, 2, 2, 1, 0]):
            possible = itertools.product(*[(v, -v) for v in data])
            n = sum(abs(sum(r)) >= abs(sum(data)) for r in possible)
            self.assertEqual(panel.exact_p(data), n / 2 ** len(data))

    def test_cluster_resampling_and_phase_count_strata(self):
        changes = [{1: 1, 3: 1}, {1: 0, 3: -1}] * 3
        result = panel.primary(changes)
        self.assertEqual(
            (result["n"], result["gain"], result["loss"], result["delta"]), (12, 6, 3, 3)
        )
        self.assertEqual(result["ci_pp"], [25.0, 25.0])
        self.assertEqual(result["histogram"]["3"]["2"], 3)
        self.assertEqual(result["histogram"]["4"]["-1"], 3)
        with self.assertRaises(ValueError):
            panel.primary([{1: 0}, {1: 0, 3: 1}])

    def test_aggregation_keeps_high_doses_and_unique_out_of_primary(self):
        records = []
        for i in (1, 0):
            for c, h in reversed(wp.CONDITIONS):
                scores = {name: dict(n=1, exact=int(name == "F")) for name in panel.ARMS}
                records.append((i, c, h, scores))
        report = panel.summarize(records, 2)
        self.assertEqual(report["primary"]["gain"], 4)
        self.assertEqual(report["primary"]["p"], 0.5)
        self.assertEqual(report["groups"]["all"]["F"]["exact"], 18)
        self.assertEqual(report["groups"]["shared-0-k3"]["FB"]["n"], 1)
        with self.assertRaises(ValueError):
            panel.summarize(records[1:], 2)
        with self.assertRaises(ValueError):
            panel.summarize(records + records[:1], 2)
