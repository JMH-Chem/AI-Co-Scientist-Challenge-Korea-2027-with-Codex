"""Check mutually exclusive limitations on FB near-tie changes."""

import importlib.util
import unittest
from unittest.mock import patch


@unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "requires native diffraction library")
class NearbyAudit(unittest.TestCase):
    def setUp(self):
        self.item = dict(
            groups=[[0], [1]], base=[1, 0], peers=[[0], [1]], balanced=[0], original=[0]
        )
        self.log = dict(levels=[dict(rows=[0])], shortlist=[[[0], [1], [2]]])

    def test_partitions(self):
        from pxrd.refit.nearby_audit import diagnosis

        def limit(row, goal, generated=False):
            return diagnosis(row, self.log["shortlist"][0], generated, lambda s: s == [goal])

        self.assertEqual(limit(self.item, 1), "reachable")
        self.assertEqual(limit(self.item, 1, True), "generated")
        self.assertEqual(limit(dict(self.item, groups=[[0]]), 1), "singleton")
        self.assertEqual(limit(dict(self.item, peers=[[0, 1], [0, 1]]), 1), "all_compatible")
        self.assertEqual(limit(self.item, 2), "outside")
        self.assertIsNone(limit(self.item, 3))
        with self.assertRaises(ValueError):
            limit(self.item, 0)
        with self.assertRaises(ValueError):
            limit(dict(self.item, balanced=[1]), 1)

    def test_reachability_requires_a_same_depth_error(self):
        from pxrd.refit.nearby_audit import assess

        before = ["cifs/union_1.cif"]

        def run(paths, submitted=before, old=False, new=False):
            return assess(paths, self.log, self.item, before, submitted, old, new)

        with patch("pxrd.refit.nearby_audit.row_matcher", return_value=lambda t: t == (2,)) as fn:
            self.assertEqual(run(["a", "b"])["rank"], 0)
            self.assertEqual(run(["a"], old=True, new=True)["rank"], 0)
            fn.assert_not_called()
            self.assertEqual(run(["a"])["reachable"], 1)
            with self.assertRaises(ValueError):
                run(["a"], ["cifs/union_2.cif"])
            with self.assertRaises(ValueError):
                run(["a"], ["cifs/indexed_2.cif"], old=True)
            self.assertEqual(run(["a"], ["cifs/indexed_2.cif"])["generated"], 1)
