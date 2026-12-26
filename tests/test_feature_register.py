"""A control match checks every retained depth and every unselected observation."""

import copy
import unittest

from pxrd.search import feature_register as study


class RegisterTests(unittest.TestCase):
    def setUp(self):
        self.previous = {"x": {a: [[[0], [1]], [[0, 2]]] for a in study.CONTROLS}}
        self.paths = {"x": {a: [[[0], [1]], [[0, 2]]] for a in study.ARMS}}
        self.baseline = {"x": ["cifs/union_1.cif"], "y": ["cifs/union_2.cif"]}
        self.probs = {"x": [0.0, 0.5, 0.25, 0.25], "y": [1, 0, 0, 0]}
        self.submissions = {a: copy.deepcopy(self.baseline) for a in study.ARMS}

    def validate(self):
        study.verify_paths(self.previous, self.paths, self.submissions, self.baseline, self.probs)

    def test_control_depth_not_used_by_winner(self):
        self.validate()
        self.paths["x"]["D40"][1][0] = [2, 3]
        with self.assertRaisesRegex(ValueError, "shortlist changed"):
            self.validate()

    def test_reject_changed_choice_and_gate(self):
        self.submissions["C0"]["x"] = ["cifs/union_2.cif"]
        self.validate()
        self.submissions["C0"]["x"] = ["cifs/union_3.cif"]
        with self.assertRaisesRegex(ValueError, "selection"):
            self.validate()
        self.submissions["C0"]["x"] = ["cifs/union_1.cif", "cifs/union_3.cif"]
        with self.assertRaisesRegex(ValueError, "phase count"):
            self.validate()
        self.submissions["C0"] = copy.deepcopy(self.baseline)
        self.submissions["C0"]["y"] = ["cifs/union_1.cif"]
        with self.assertRaisesRegex(ValueError, "non-retried"):
            self.validate()
        self.probs["y"] = self.probs["x"]
        with self.assertRaisesRegex(ValueError, "populations"):
            self.validate()

    def test_budget_range_and_missing_source(self):
        for changed in ([[0, 1]] * 2, [[2, 2]], [[0, -1]], [[1, 3983209]], [[False, 0]], []):
            self.paths["x"]["D0"][1] = changed
            with self.assertRaises(ValueError):
                self.validate()
        self.paths["x"]["D0"][1] = [[n, 41] for n in range(41)]
        with self.assertRaisesRegex(ValueError, "budget"):
            self.validate()
        self.paths["x"].pop("D0")
        with self.assertRaisesRegex(ValueError, "shortlist"):
            self.validate()
        with self.assertRaisesRegex(ValueError, "unregistered"):
            study.name("LOCAL40")
