"""Paired checks must distinguish added structures and replacements."""

import unittest
from unittest.mock import patch

from pxrd.prototypes.paired import score, signature


def record(text=None, dev=8620, **extra):
    model = None
    if text:
        model = dict(parents=[], dev=dev, cif=text, **extra)
    return dict(original=[12], dev=9501, model=model)


class ComparisonTest(unittest.TestCase):
    def compare(self, old, new, correct, hidden=1):
        truth, log = [1], dict(levels=[dict(rows=[12])])

        def judge(_, item):
            return item["cif"] in correct

        with (
            patch("pxrd.prototypes.check.equivalent", return_value=lambda r: "base" in correct),
            patch("pxrd.prototypes.check.consistent", side_effect=judge),
            patch("pxrd.prototypes.paired.consistent", side_effect=judge),
        ):
            return score((truth, old, new, hidden, False, log, False))[1]

    def test_previous_and_new_can_both_be_proposals(self):
        old = record("old")
        new = record("new")
        a = self.compare(old, new, {"old"})
        self.assertEqual((a["loss"], a["gain"], a["changed"], a["added"]), (1, 0, 1, 0))
        b = self.compare(old, new, {"new"})
        self.assertEqual((b["gain"], b["pooled_ok"]), (1, 1))
        c = self.compare(old, new, {"old", "new"})
        self.assertEqual((c["gain"], c["loss"], c["changed"]), (0, 0, 1))
        d = self.compare(old, old, {"old"})
        self.assertEqual((d["previous_ok"], d["pooled_ok"], d["changed"]), (1, 1, 0))

    def test_count_only_accepted_proposals(self):
        before = record("not selected", 8990)
        new = record("selected")
        self.assertIsNone(signature(before, 0.60))
        self.assertIsNotNone(signature(before, 0.25))
        c = self.compare(before, new, {"base"})
        self.assertEqual((c["added"], c["loss"]), (1, 1))
        d = self.compare(new, before, {"base"})
        self.assertEqual((d["removed"], d["gain"]), (1, 1))

    def test_no_omitted_or_unwitnessed_parents(self):
        with self.assertRaises(ValueError):
            self.compare(record(), record("trial"), set(), 12)
        with self.assertRaises(ValueError):
            self.compare(record(), dict(record("trial"), original=[13]), set())
        with self.assertRaises(ValueError):
            trial = record("trial")
            trial["model"]["parents"] = [1]
            self.compare(record(), trial, set())
