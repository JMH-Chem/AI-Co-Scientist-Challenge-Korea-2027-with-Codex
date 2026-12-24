"""Diagnostics and selection contract. Does not load challenge inputs."""

import importlib.util
import unittest

import numpy as np

from pxrd.common import GRID
from pxrd.search.beam import State, project_blocks, search
from pxrd.search.pilot import case, diagnose, numpy_project, train_case
from pxrd.search.ranking import BASE, WEAK, Policy, attributes, merge, weak_peaks
from pxrd.search.retry import keys, retry_depths, should_retry


def state(i):
    return State((i,), (0.5,), i / 100, 0, 0)


class RetryTests(unittest.TestCase):
    def test_gate_and_keys(self):
        self.assertTrue(should_retry([0.25] * 4))
        self.assertFalse(should_retry([0.2, 0.301, 0.3, 0.199]))
        self.assertEqual(keys(["cifs/union_1.cif", "cifs/union_7.cif"]), (0, 6))
        for invalid in ([1, 0], [1, 0, 0, np.nan], [0.8, 0.1, -0.1, 0.2], [0.3] * 4):
            with self.assertRaises(ValueError):
                should_retry(invalid)
        with self.assertRaises(ValueError):
            keys(["cifs/mp500_1.cif"])

    def test_16_lane_projection_contract(self):
        x = np.arange(528, dtype="f").reshape(16, 33)
        calls = []

        def project(data, spans, probes):
            calls.append(probes.shape[1])
            self.assertTrue(probes.flags.c_contiguous)
            return probes[:5]

        np.testing.assert_array_equal(project_blocks(None, None, x, project), x[:5])
        self.assertEqual(calls, [16, 16, 1])

    @unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "compile the optional CPU module")
    def test_native_blocks_match_dense(self):
        inputs, _, _ = case(17, 0, 0)
        bank = inputs[3]
        rng = np.random.default_rng(42)
        from scipy.ndimage import gaussian_filter1d

        for n in (1, 16, 17, 32):
            q = rng.normal(size=(len(GRID), n)).astype("f")
            blurred = gaussian_filter1d(q, 5, axis=0, mode="constant")
            scores = project_blocks(bank.data, bank.spans, blurred)
            np.testing.assert_allclose(scores, bank.matrix @ q, atol=5e-6)

    @unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "requires native search")
    def test_retry_on_native_templates(self):
        inputs, _, scans = case(17, 1, 1)
        y = scans[0]
        first = search(y, *inputs)
        ordinary = retry_depths(y, *inputs, first, "B", None)
        small = retry_depths(y, *inputs, first, "B40", None)
        large = retry_depths(y, *inputs, first, "B80", None)
        self.assertTrue(all(len(layer) <= 40 for layer in ordinary))
        self.assertEqual(small, [level[:40] for level in large])
        self.assertTrue(any(len(level) > 40 for level in large))
        with self.assertRaises(ValueError):
            retry_depths(y, *inputs, [], "B80", None)

    def test_weak_peaks_and_no_structure_id_in_features(self):
        x = np.arange(512)
        y = np.exp(-(((x - 60) / 5) ** 2)) + 0.07 * np.exp(-(((x - 310) / 5) ** 2))
        np.testing.assert_array_equal(weak_peaks(y)[0], [310])
        np.testing.assert_array_equal(weak_peaks(10 * y)[0], [310])
        self.assertEqual(len(weak_peaks(np.zeros(512))[0]), 0)
        a = attributes(y, [state(0)], {0: y})
        b = attributes(y, [state(0)._replace(rows=(91,))], {91: y})
        self.assertEqual(a.shape, (1, len(BASE) + len(WEAK)))
        np.testing.assert_array_equal(a, b)

    def test_merge_preserves_depth_and_common_cap(self):
        first = [[state(i) for i in range(32)]]
        second = [[state(i) for i in range(20, 52)], [state(2)]]
        result = merge(first, second)
        self.assertEqual([s.rows[0] for s in result[0]], list(range(40)))
        self.assertEqual(len(merge(first, second, limit=80)[0]), 52)
        self.assertEqual(result[1], second[1])
        self.assertEqual(len(first[0]), 32)

    def test_24_plus_8_only_from_the_unselected_top_64(self):
        inputs, _, scans = case(89, 0, 1)
        first, mixed = {}, {}

        def run(width, log, policy=None):
            return search(
                scans[1],
                *inputs,
                project=numpy_project,
                width=width,
                policy=policy,
                observe=lambda d, s, rows: log.update({(d, s): rows}),
            )

        run(32, first)
        run(32, mixed, lambda query, depth, pool, refs: pool[-8:])
        base = first[1, "beam"][:24]
        extra = mixed[1, "beam"][24:]
        self.assertEqual(mixed[1, "beam"][:24], base)
        self.assertEqual(len(set(extra)), 8)
        self.assertTrue(set(extra) <= set(first[1, "top64"]) - set(base))
        self.assertEqual(len(run(16, {})), 4)
        with self.assertRaises(ValueError):
            run(16, {}, lambda *args: [])
        with self.assertRaises(ValueError):
            run(32, {}, lambda q, d, pool, refs: [pool[0]] * 8)

    def test_phase_is_not_lost_if_a_protected_path_bypasses_top64(self):
        trace = {
            (1, "generate"): [(0,)],
            (1, "fit"): [(0,)],
            (1, "beam"): [(0,)],
            (2, "generate"): [(0, 1)],
            (2, "fit"): [(0, 1)],
        }
        truth = frozenset([0, 1])
        self.assertEqual(diagnose([], trace, truth), "final")
        trace[2, "fit"] = []
        self.assertEqual(diagnose([], trace, truth), "fit")
        del trace[2, "generate"]
        self.assertEqual(diagnose([], trace, truth), "generate")
        trace[1, "beam"] = []
        self.assertEqual(diagnose([], trace, truth), "outside64")
        trace[1, "top64"] = [(0,)]
        self.assertEqual(diagnose([], trace, truth), "beam")

    def test_small_training_pass(self):
        groups = [g for i in range(10) for g in train_case((2027, i))]
        x, y = groups[0]
        with self.assertRaises(ValueError):
            Policy([(x, np.zeros_like(y))])
        policies = [Policy(groups), Policy(groups, weak=False)]
        if importlib.util.find_spec("lightgbm"):
            policies.append(Policy(groups, method="rank"))
        inputs, _, scans = case(2027, 1, 0)
        for policy in policies:
            trial = search(scans[0], *inputs, project=numpy_project, width=32, policy=policy)
            self.assertTrue(all(0 < len(d) <= 40 for d in trial))
            self.assertEqual(policy.model.n_features_in_, policy.cols)
