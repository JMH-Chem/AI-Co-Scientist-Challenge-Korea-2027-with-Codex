"""Known differences need not belong to the newly reached cases."""

import unittest
from collections import Counter

from pxrd.prototypes.wyckoff_audit import Intersections


class IntersectionTest(unittest.TestCase):
    def test_joint_counts_cannot_be_read_from_the_margins(self):
        models = [{"x": 1} for _ in range(3)]

        def repeat(flags):
            def reach(co, model, tag, edges, target, stats):
                stats["new_other"] += next(events)

            events = iter(flags)
            probe = Intersections({id(models[2]): dict(changed=1, gain=1, loss=0)}, reach)
            stats = Counter()
            for model in models:
                probe(None, model, None, None, None, stats)
            return probe.tallies

        outside, inside = repeat([1, 1, 0]), repeat([1, 0, 1])
        self.assertEqual(outside["active"], inside["active"])
        self.assertEqual(outside["new_other"]["n"], inside["new_other"]["n"])
        self.assertEqual(outside["new_other"]["gain"], 0)
        self.assertEqual(inside["new_other"]["gain"], 1)

    def test_increment_must_be_binary(self):
        probe = Intersections({}, lambda *args: args[-1].update(new_other=2))
        with self.assertRaises(ValueError):
            probe(None, {}, None, None, None, Counter())
