"""Relative gains alone are insufficient for new generated structures."""

import unittest

from pxrd.prototypes.adequacy import LIMIT, decision, filter_decisions


class AdequacyTest(unittest.TestCase):
    def setUp(self):
        self.log = {"levels": [{"rows": [3], "dev": 16000}]}
        self.before = dict(original=[3], dev=16000, model=None)
        self.model = dict(dev=9150, parents=[], penalty=20)
        self.proof = dict(old=15300, new=LIMIT - 20, penalty=20, stressed=310, outside=80)
        self.proposal = dict(self.before, model=self.model, confirmation=self.proof)

    def test_absolute_comparison_includes_internal_cost(self):
        self.assertEqual(decision(self.log, self.before, self.proposal), ("added", self.proposal))
        self.proof["new"] += 0.01
        self.assertEqual(decision(self.log, self.before, self.proposal), ("rejected", self.before))
        self.assertEqual(
            decision(self.log, self.proposal, self.proposal), ("preserved", self.proposal)
        )

    def test_partial_or_invalid_evidence(self):
        for correction in (
            {"new": float("inf")},
            {"penalty": 0},
            {"outside": 60},
            {"stressed": 140},
        ):
            proposal = dict(self.proposal, confirmation={**self.proof, **correction})
            with self.assertRaises(ValueError):
                decision(self.log, self.before, proposal)
        with self.assertRaises(ValueError):
            decision(self.log, self.before, dict(self.proposal, confirmation={}))

    def test_public_and_key_checks(self):
        fits = {"sample": self.log}
        original = {"sample": self.before}
        results, totals = filter_decisions(fits, original, original)
        self.assertEqual(results, original)
        self.assertEqual(totals, {"public": 1})
        with self.assertRaises(ValueError):
            filter_decisions(fits, original, {"unexpected": self.proposal})
