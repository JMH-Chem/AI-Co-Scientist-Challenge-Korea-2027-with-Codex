"""Check that extra local features and the ablations share the same candidates."""

import unittest

import numpy as np

from pxrd.search import feature_predict as study
from pxrd.search import pilot, ranking
from pxrd.search.beam import search


class LocalTests(unittest.TestCase):
    def test_maxima_are_not_peak_tails_and_handle_edges(self):
        x = np.array([0, 8, 4, 3, 2, 1, 0, 0, 1, 0], dtype="f")
        hits = ranking.nearby_maxima(x, np.array([1, 5, 8]))
        self.assertEqual(hits.shape, (3, 7))
        self.assertEqual(hits[0, 3], 8)
        self.assertEqual(hits[1].max(), 1)
        self.assertEqual(hits[2, 3], 1)
        self.assertEqual(hits[0, -1], 0)
        self.assertEqual(hits[2, -1], 0)

    def test_local_evidence_distance_height_and_overlap(self):
        x = np.zeros((2, 3, 7))
        x[0, 0, 3] = 1
        x[:, 1, 5] = 2
        x[1, 2, 3] = 6
        observed = np.array([1, 2, 3])
        score = ranking.local_evidence(observed, x, [1, 1])
        a = np.exp(-0.5)
        np.testing.assert_allclose(score, [(1 + a + 0.5) / 3, 1, 2 / 3, 1, (1 + 2 * a + 1.5) / 6])
        self.assertEqual(ranking.local_evidence(observed[:0], [], []), [0] * 5)
        with self.assertRaises(ValueError):
            ranking.local_evidence(observed, x, [-1, 1])

    def test_optional_columns_and_blind_native_search(self):
        groups = []
        for i in range(8):
            inputs, truth, scans = pilot.case(2027, 0, i)
            collect = ranking.Collect(local=True)
            search(scans[i % 3], *inputs, width=32, policy=collect, project=pilot.numpy_project)
            current = list(collect.labelled(truth.issuperset))
            initial = pilot.train_case((2027, i))
            for (extra, label), (x, y) in zip(current, initial, strict=True):
                self.assertEqual(extra.shape[1], 22)
                np.testing.assert_array_equal(extra[:, :17], x)
                np.testing.assert_array_equal(label, y)
            groups.extend(current)
        with self.assertRaises(ValueError):
            ranking.Policy(groups, weak=False, local=True)
        with self.assertRaisesRegex(ValueError, "incomplete"):
            ranking.Policy(initial, local=True)
        policies = {
            name: ranking.Policy(groups, method, weak, local=local)
            for name, (method, weak, local) in study.LEARNED.items()
        }
        self.assertEqual([p.cols for p in policies.values()], [12, 17, 12, 17, 22])
        inputs, _, scans = pilot.case(2029, 1, 0)
        records, timings, _ = study.shortlist(scans[1], scans[1].astype(float), inputs, policies)
        self.assertEqual(tuple(records), study.ARMS)
        for name, levels in records.items():
            self.assertIn("select_" + name, timings)
            for depth, (rows, best) in zip((3, 4), levels, strict=True):
                self.assertLessEqual(len(rows), 80 if name.endswith("80") else 40)
                self.assertIn(best, rows)
                self.assertTrue(all(len(r) == depth for r in rows))
        for arm in ("B", "D"):
            for x, y in zip(records[arm + "40"], records[arm + "80"], strict=True):
                self.assertEqual(x[0], y[0][:40])
