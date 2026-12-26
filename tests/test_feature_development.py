"""Replay the original B40 and D40 selections with matched feature removals."""

import unittest
from types import SimpleNamespace
from unittest.mock import patch

from pxrd.search import feature_development as dev
from pxrd.search.beam import State


class FeatureDevelopmentTests(unittest.TestCase):
    def test_baseline_preserves_physics_choice_and_half_gate(self):
        left = State((6,), (1,), 0.0, 0, 0)
        right = State((5,), (1,), 0.1, 0, 0)
        ids = ["first", "second"]
        original = dict.fromkeys(ids, [[left, right]])
        auto = dict.fromkeys(ids, ["cifs/union_7.cif"])
        physics = dict.fromkeys(ids, ["cifs/union_6.cif"])
        probs = {"first": [0.5, 0, 0.25, 0.25], "second": [0.6, 0, 0.2, 0.2]}
        selections, retry = dev.baseline(ids, original, auto, physics, probs)
        self.assertEqual(selections, dict.fromkeys(ids, right))
        self.assertEqual(retry, [0])
        with self.assertRaisesRegex(ValueError, "automatic count"):
            dev.baseline(ids, original, physics, physics, probs)
        physics["first"] = ["cifs/union_1.cif"]
        with self.assertRaisesRegex(ValueError, "selection"):
            dev.baseline(ids, original, auto, physics, probs)

    def test_matching_gates_and_budget(self):
        offers = [State((i,), (1,), float(i), 0, 0) for i in range(75)]
        first = [offers[:16]]
        models = {name: (name if name != "B40" else None) for name in dev.ARMS}

        def beam(inputs, y, width, policy=None):
            if width == 16:
                return first, first
            self.assertEqual(width, 32)
            return [], [offers[5:]]

        with (
            patch.object(dev.paired, "reserve", side_effect=beam) as search,
            patch.object(dev, "choose", side_effect=lambda y, states, bank: (states[-1], {})),
        ):
            chosen, paths, _ = dev.compare_one(None, None, (1, 2, 3, 4), first, offers[0], models)
            self.assertEqual(search.call_count, 6)
            self.assertEqual(list(paths), list(dev.ARMS))
            for arm in dev.ARMS:
                self.assertEqual(paths[arm], [[(i,) for i in range(40)]])
                self.assertEqual(chosen[arm], offers[39])
            with self.assertRaisesRegex(ValueError, "A changed"):
                dev.compare_one(None, None, (), first, offers[18], models)

    def test_retrain_separately_on_the_same_examples(self):
        def make(groups, method, weak):
            return SimpleNamespace(mixed=1237, cols=17 if weak else 12)

        data = [None] * 3600
        with (
            patch.object(dev, "training_groups", return_value=data) as train,
            patch.object(dev.ranking, "Policy", side_effect=make) as policy,
        ):
            result = dev.train(1)
            train.assert_called_once()
            self.assertEqual([c.args[1:] for c in policy.call_args_list], list(dev.MODELS.values()))
            self.assertTrue(all(c.args[0] is data for c in policy.call_args_list))
            self.assertEqual([result[a].cols for a in dev.MODELS], [12, 17, 12, 17])
