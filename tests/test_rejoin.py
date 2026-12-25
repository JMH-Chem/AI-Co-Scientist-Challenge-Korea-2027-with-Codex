"""Conditional re-selection of public co-phases after generating a fixed cell."""

import importlib.util
import unittest
from types import SimpleNamespace

import numpy as np


@unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "requires native diffraction library")
class RejoinTest(unittest.TestCase):
    def test_coverage_and_provenance(self):
        from pxrd.prototypes.co_phases import validate
        from pxrd.prototypes.rejoin import options

        log = dict(
            levels=[dict(rows=[0]), dict(rows=[0, 1]), dict(rows=[0, 1, 2])],
            shortlist=[[[1]], [[0, 2]], [[0, 1, 3]]],
        )
        model = dict(parents=[0, 1], elements=["C", "C"])
        symbols = {0: {"O"}, 1: {"Na"}, 2: {"O", "Na"}, 3: {"Cl"}}
        answers = options(log, model, {"C", "Na", "O"}, symbols)
        self.assertIn((2,), answers)
        self.assertIn((0, 2), answers)
        self.assertNotIn((0, 1), answers)
        self.assertNotIn((1,), answers)
        for group, witness in answers.items():
            self.assertNotIn(3, group)
            validate(dict(model, parents=list(group), witness=list(witness)), [0, 1, 2], log)
        with self.assertRaises(ValueError):
            options(log, model, {"Na", "O"}, symbols)

    def test_rank_with_generated_column_and_positive_amplitudes(self):
        from pxrd.prototypes.rejoin import shortlist

        data = np.eye(5)
        fake = SimpleNamespace(
            full=SimpleNamespace(project=lambda x: x),
            design=lambda rows, shape: data[rows],
            whiten=np.array([2.0, -1.0, 4.0, 3.0, 6.0]),
        )
        sets = [(0,), (1,), (2,), (3,), (0, 2), (1, 2)]
        self.assertEqual(shortlist(fake, None, sets), [(2,), (3,), (0, 2)])
        # Without an active contribution from the generated phase, reject all.
        fake.whiten[-1] = -1.0
        self.assertEqual(shortlist(fake, None, sets), [])

    def test_independent_angular_support_and_penalty(self):
        from pxrd.prototypes.rejoin import tested

        signal = np.full(8501, 0.1)
        scan = SimpleNamespace(y=signal, counts=2000)
        before = SimpleNamespace(mean=signal.copy())
        after = SimpleNamespace(mean=signal.copy())
        before.mean[100:120] += 0.1
        self.assertIsNone(tested(scan, before, after, 0, 0, 0))
        before.mean[600:620] += 0.1
        self.assertGreater(tested(scan, before, after, 0, 0, 0)["outside"], 40)
        self.assertIsNone(tested(scan, before, after, 0, 0, 5000))

    def test_no_alternative_and_no_unrelated_input(self):
        from pxrd.prototypes.rejoin import propose

        log = dict(levels=[dict(rows=[5], dev=9000)])
        old = dict(original=[5], dev=9000, model=None)
        got, counts = propose(None, {}, None, log, old, [old])
        self.assertIs(got, old)
        self.assertFalse(counts)
        with self.assertRaises(ValueError):
            propose(None, {}, None, log, old, [dict(old, dev=9100)])
