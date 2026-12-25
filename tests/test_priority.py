"""Combining predictions must preserve whole decisions and public row evidence."""

import unittest

from pxrd.prototypes.priority import combine, select


class PriorityTest(unittest.TestCase):
    def setUp(self):
        self.log = {"levels": [{}, {"rows": [1, 3], "dev": 9501}]}
        self.empty = dict(original=[1, 3], dev=9501, model=None)
        self.a = dict(self.empty, model=dict(dev=8800, parents=[1], cif="A"))
        self.b = dict(self.empty, model=dict(dev=8300, parents=[3], cif="B"))

    def test_priority_never_mixes_parents_or_compares_model_losses(self):
        x, a, b = self.empty, self.a, self.b
        self.assertEqual(select(self.log, x, x, x), ("public", x))
        self.assertEqual(select(self.log, x, x, b), ("diverse", b))
        self.assertEqual(select(self.log, x, a, x), ("protected", a))
        self.assertEqual(select(self.log, x, a, b), ("both", a))
        self.assertEqual(select(self.log, a, a, a), ("window", a))
        with self.assertRaisesRegex(ValueError, "changed"):
            select(self.log, a, a, b)

    def test_frozen_decisions_only(self):
        for bad in [
            dict(self.b, original=[1, 4]),
            dict(self.b, dev=9500),
            dict(self.b, model=dict(self.b["model"], dev=8901)),
            dict(self.b, model=dict(self.b["model"], parents=[2])),
        ]:
            with self.assertRaises(ValueError):
                select(self.log, self.empty, self.a, bad)

    def test_join_uses_identifiers_only_for_alignment(self):
        x, a, b = self.empty, self.a, self.b
        fits = {"l": self.log, "r": self.log}
        baseline = {"l": x, "r": x}
        first, second = {"r": a, "l": x}, {"l": b, "r": b}
        result, total = combine(fits, baseline, first, second)
        self.assertEqual(result, {"l": b, "r": a})
        self.assertEqual(dict(total), {"diverse": 1, "both": 1})
        with self.assertRaises(ValueError):
            combine(fits, baseline, first, {"r": b})
