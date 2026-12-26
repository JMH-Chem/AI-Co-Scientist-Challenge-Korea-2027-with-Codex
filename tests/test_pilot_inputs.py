"""The training-only sensitivity analysis may rearrange paths only within groups."""

import unittest

import numpy as np

from pxrd.search import pilot_inputs as inputs


def pair():
    groups = np.array([2, 3])
    labels = np.array([0, 0, 1, 0, 0])
    paths = np.array([[1], [2], [2], [1], [4]])
    x = np.arange(85).reshape(5, 17)
    perm = [1, 0, 2, 4, 3]
    return (x, labels, groups, paths), (x[perm] + 100, labels[perm], groups, paths[perm])


class InputTest(unittest.TestCase):
    def test_permutation_and_mixed_rows(self):
        a, b = pair()
        np.testing.assert_array_equal(inputs.correspondence(a, b), [1, 0, 2, 4, 3])
        left, right = map(inputs.mixed, (a, b))
        np.testing.assert_array_equal(inputs.correspondence(left, right), [0, 2, 1])
        b[3][1] = b[3][0]
        with self.assertRaisesRegex(ValueError, "path set"):
            inputs.correspondence(a, b)

    def test_all_blocks_follow_paths(self):
        a, b = pair()
        all_tables = dict(inputs.exchange((a, b)))
        self.assertEqual(len(all_tables), 8)
        for key, table in all_tables.items():
            ref = (a, b)[int(key[0])]
            np.testing.assert_array_equal(table[3], ref[3])
            np.testing.assert_array_equal(table[1], ref[1])
            delta = table[0] - ref[0]
            np.testing.assert_array_equal(delta[:, :12], 100 * (int(key[1]) - int(key[0])))
            np.testing.assert_array_equal(delta[:, 12:], 100 * (int(key[2]) - int(key[0])))
        b[1][2] = 0
        with self.assertRaisesRegex(ValueError, "labels"):
            inputs.correspondence(a, b)

    def test_ties_and_different_sets(self):
        x = np.ones(13)
        sizes = [3, 10]
        same = inputs.selections(x, sizes)
        self.assertEqual(same, [set(range(3)), set(range(8))])
        x[-1] += 1
        other = inputs.selections(x, sizes)
        models = {k: k[-1] for k, t in inputs.exchange(pair())}
        choices = {k: other if k[-1] == "1" else same for k in models}
        report = inputs.contrasts(models, choices)
        self.assertEqual([r["changed"] for r in report["order"]], [0] * 4)
        self.assertEqual([r["changed"] for r in report["weak"]], [1] * 4)
        with self.assertRaises(ValueError):
            inputs.contrasts(dict.fromkeys(models, "unchanged"), choices)
