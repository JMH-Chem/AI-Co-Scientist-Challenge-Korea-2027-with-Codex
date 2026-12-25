"""A new public co-phase must have evidence in the measured retrieval log."""

import importlib.util
import unittest

import numpy as np


@unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "requires native diffraction library")
class CoPhases(unittest.TestCase):
    def setUp(self):
        self.log = dict(
            levels=[dict(rows=[1]), dict(rows=[1, 3])],
            shortlist=[[[2]], [[3, 2], [1, 3], [1, 4], [1, 5], [1, 6], [1, 7], [1, 8]]],
        )
        self.model = dict(parents=[2], witness=[2, 3])

    def test_synthetic_parent_coverage_excludes_unavailable_targets(self):
        from pxrd.prototypes.parent_coverage import inspect

        symbols = {1: {"Na"}, 2: {"Cu"}, 3: {"Cu"}, 4: {"Na"}}
        log = dict(
            levels=[dict(rows=[1]), dict(rows=[1, 3], dev=12000, missing=1, drop=[100, 300])],
            shortlist=[[[1], [4]], [[1, 3]]],
        )
        window = dict(original=[1, 3], dev=12000, model=None)
        reachable = inspect([1, 2], 2, log, window, symbols.get)
        self.assertEqual(reachable["original"], 1)
        alternate = inspect([4, 2], 2, log, window, symbols.get)
        self.assertEqual(alternate["unreachable"], 1)
        self.assertEqual(alternate["witnessed"], 1)
        with self.assertRaises(ValueError):
            inspect([4, 1], 1, log, window, symbols.get)
        accepted = dict(window, model=dict(dev=9200))
        self.assertFalse(inspect([1, 2], 2, log, accepted, symbols.get))

    def test_require_witnesses_from_the_same_observation(self):
        from pxrd.prototypes.co_phases import validate, witnesses

        self.assertEqual(list(witnesses(self.log))[:4], [(1,), (2,), (1, 3), (2, 3)])
        validate(self.model, [1, 3], self.log)
        validate(dict(parents=[1]), [1, 3])
        for original, challenger, log in [
            ([1, 3], self.model, None),
            ([1, 2], self.model, self.log),
            ([1, 3], dict(parents=[2]), self.log),
            ([1, 3], dict(parents=[2], witness=[1, 3]), self.log),
            ([1, 3], dict(parents=[8], witness=[1, 8]), self.log),
            ([1, 3], dict(parents=[2, 2], witness=[2, 3]), self.log),
            ([1, 3], dict(parents=[1, 2, 3, 4], witness=[1, 2, 3, 4]), self.log),
        ]:
            with self.assertRaises(ValueError):
                validate(challenger, original, log)

    def test_no_reuse_of_hidden_row(self):
        from pxrd.prototypes.check import check

        # Synthetic-only omitted row check runs before parsing the generated CIF.
        record = dict(original=[1, 3], model=self.model)
        from unittest.mock import patch

        with patch("pxrd.prototypes.check.equivalent", return_value=lambda rows: False):
            with self.assertRaisesRegex(ValueError, "omitted"):
                check(([2, 3], record, 2, False, self.log))

    def test_cover_elements_and_skip_previous(self):
        from pxrd.prototypes.co_phases import hypotheses

        names = {1: {"Na", "Cl"}, 2: {"Cu", "O"}, 3: {"Fe", "O"}}
        universe = frozenset().union(*names.values())
        done = {((1,), frozenset({"Cu", "Fe", "O"}))}
        proposals = hypotheses([(1, 2, 3), (1, 3), (1,)], universe, names, done)
        self.assertTrue(proposals)
        for parents, options in proposals.items():
            for support in options:
                self.assertNotIn((parents, support), done)
                self.assertEqual(support.union(*(names[r] for r in parents)), universe)
                self.assertLessEqual(len(support), 4)
        self.assertIn(frozenset({"Cu", "O"}), proposals[(1, 3)])
        self.assertIn(frozenset({"Cu"}), proposals[(1, 3)])

    def test_two_active_sets_per_count(self):
        from types import SimpleNamespace

        from pxrd.prototypes.co_phases import rank_partners

        scan = SimpleNamespace(
            full=SimpleNamespace(project=lambda x: x),
            design=lambda rows, shape: np.eye(4)[rows],
            whiten=np.array([2.0, -3.0, 5.0, 1.0]),
        )
        proposals = {t: {frozenset({"H"}): 1} for t in [(0,), (1,), (2,), (3,), (0, 2), (0, 1)]}
        ranked = rank_partners(scan, None, proposals)
        self.assertEqual([p for p, _ in ranked], [(2,), (0,), (0, 2)])
