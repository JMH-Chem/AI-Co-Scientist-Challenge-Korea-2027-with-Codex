import importlib.util
import unittest

import numpy as np

from pxrd.common import GRID
from pxrd.search.guided import Instrument, combine, weak_weights
from pxrd.search.paired import ARMS, compare_one, reserve
from pxrd.search.physics import choose
from pxrd.search.pilot import case, numpy_project
from pxrd.search.retry import retry_depths


class GuidedTest(unittest.TestCase):
    def test_strong_neighborhood_is_downweighted(self):
        y = np.zeros(len(GRID))
        y[200], y[700] = 1, 0.05
        w = weak_weights(y, 0.044)
        self.assertTrue(0 < w[200] < w[700] < w[500])
        np.testing.assert_allclose(w, weak_weights(y * 9, 0.044))
        np.testing.assert_allclose(weak_weights(0 * y, 0.044), 1)

    def test_adjoint_matches_forward_on_singlets_and_doublets(self):
        inputs, _, scans = case(51, 1, 1)
        bank = inputs[3]
        probes = np.random.default_rng(14).normal(size=(4, len(GRID)))
        for lines, shift in [(1, -0.045), (2, 0.02)]:
            meta = dict(lines=lines, strain=0.0015, zero=shift, sigma=0.059)
            inst = Instrument(bank, meta, weak_weights(scans[1], 0.059))
            dot = numpy_project(bank.data, bank.spans, inst.adjoint(probes).T)
            np.testing.assert_allclose(dot[:7], inst.forward(list(range(7))) @ probes.T, atol=1e-9)

    @unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "requires CPU projection")
    def test_shared_search_matches_original_and_keeps_incumbent(self):
        inputs, _, scans = case(71, 1, 1)
        y, bank = scans[0], inputs[3]
        first, _ = reserve(inputs, y, 16)
        depth = 3
        chosen, meta = choose(y, first[depth - 1], bank)

        def policy(query, d, pool, refs):
            return pool[-8:]

        picked, rows, _ = compare_one(y, y, inputs, depth, first, chosen, meta, policy)
        for arm in ARMS:
            options = rows[arm][depth - 1]
            self.assertIn(picked[arm].rows, options)
            self.assertLessEqual(len(options), int(arm[-2:]))
            self.assertEqual(len(options), len(set(options)))
            if arm.startswith(("U", "W")):
                self.assertIn(chosen.rows, options)
                continue
            base = retry_depths(y, *inputs, first, arm, policy if arm.startswith("D") else None)
            self.assertEqual(rows[arm], [[s.rows for s in layer] for layer in base])
            self.assertEqual(picked[arm], choose(y, base[depth - 1], bank)[0])
        self.assertEqual(combine(first, [], chosen)[depth - 1][0], chosen)


@unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "requires the expanded DB modules")
class AuditTest(unittest.TestCase):
    def test_same_anonymous_prototype_stays_in_partition(self):
        from pxrd.search.manifest import partition, prototype

        def record(numbers):
            return (
                np.array(numbers, dtype="<i4").tobytes(),
                np.array([[0, 0, 0], [2, 2, 2]], dtype="<f8").tobytes(),
                (np.eye(3) * 4).tobytes(),
            )

        first = prototype(record([11, 17]))
        second = prototype(record([55, 35]))
        self.assertIsNotNone(first)
        self.assertEqual(first, second)
        self.assertEqual(partition(first), partition(second))

    def test_reject_reordered_prefix(self):
        from pxrd.search.paired_audit import validate_lists

        rows = [(1,), (2,)]
        layers = {a: [rows] for a in ARMS}
        selected = {a: rows[0] for a in ARMS}
        validate_lists(layers, selected)
        layers["B40"] = [rows[::-1]]
        with self.assertRaisesRegex(ValueError, "prefix"):
            validate_lists(layers, selected)

    def test_disjoint_error_categories_and_paired_flips(self):
        from unittest.mock import patch

        from pxrd.search.paired_audit import NAMES, diagnose, summarize

        def case(keep, winner, right_count=True):
            chosen = {a: ((0,) if a in winner else (2,)) if right_count else (1, 2) for a in NAMES}
            hits = {a: a in winner for a in NAMES}
            rows = {a: [(0,), (2,)] if a in keep else [(2,)] for a in NAMES}
            return diagnose((["x"], rows, chosen, hits))[1]

        with (
            patch("pxrd.search.paired_audit.row_matcher", return_value=lambda r: r == [1]),
            patch("pxrd.search.paired_audit.audit.evaluate", return_value=(1, {"structure": 0})),
        ):
            total = case([], []) + case(NAMES, [], False) + case(NAMES, [])
            result = summarize(total + case(["B80"], ["B80"]))
        self.assertEqual(result["outside_db"], 1)
        self.assertEqual(result["A"]["search"], 1)
        self.assertEqual(result["B80"]["rank"], 1)
        self.assertEqual(result["B80"]["count"], 1)
        self.assertEqual(
            result["paired"]["B80-B40"],
            dict(
                gain=1,
                loss=0,
                delta_pp=25.0,
                newly_retained_hit=1,
                dropped_hit=0,
                mcnemar_p_unadjusted=1.0,
            ),
        )
