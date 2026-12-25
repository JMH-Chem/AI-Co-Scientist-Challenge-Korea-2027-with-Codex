"""Never splice phases, count votes, or select using per-sample scores."""

import copy
import unittest

from pxrd.prototypes import combined


class CombinedTests(unittest.TestCase):
    def setUp(self):
        self.log = {"levels": [{}, {"rows": [5, 3], "dev": 18000}]}
        self.public = dict(original=[5, 3], dev=18000, model=None)
        self.base = dict(
            self.public,
            model={"parents": [3], "dev": 11000, "elements": ["Mn", "Se"], "cif": "original"},
        )

    def proposed(self, name, dev, penalty=0, *, added=False):
        model = dict(self.base["model"], dev=9100, penalty=penalty, cif=name)
        report = dict(old=17300, new=dev, penalty=penalty, stressed=3300, outside=600)
        proposal = dict(self.public, model=model, confirmation=report)
        if added:
            proposal["ablation"] = dict(
                old={"delta": 2, "outside": -5}, new={"delta": 300, "outside": 120}
            )
        else:
            proposal["replacement"] = dict(report, old=11000)
        return proposal

    def test_no_votes_and_deterministic_tie(self):
        a = self.proposed("a", 8900, 100)
        b = self.proposed("b", 8960)
        c = self.proposed("c", 8940, 20)
        arms = {"root": a, "overlap": a, "orbits": b, "centering": c}
        selected, record, count = combined.choose(self.log, self.base, arms)
        self.assertEqual((selected, count), ("centering", 4))
        self.assertIs(record, c)
        self.assertEqual(
            combined.choose(self.log, self.base, dict(reversed(arms.items()))),
            (selected, record, count),
        )

    def test_complete_proposal_or_complete_fallback(self):
        arms = {"root": self.base, "ablation": self.base}
        self.assertEqual(combined.choose(self.log, self.base, arms), ("variants", self.base, 0))
        a = self.proposed("added", 9100, added=True)
        arms = {"root": self.public, "ablation": a}
        self.assertEqual(combined.choose(self.log, self.public, arms), ("ablation", a, 1))
        arms["ablation"]["ablation"]["new"]["outside"] = 119.99
        with self.assertRaisesRegex(ValueError, "support"):
            combined.choose(self.log, self.public, arms)

    def test_reject_unverified_competitor_even_when_it_would_lose(self):
        champion = self.proposed("a", 8400)
        invalid = self.proposed("b", 9100)
        for field, value in [
            ("outside", 40),
            ("stressed", 120),
            ("old", 9200),
            ("new", 8900),
            ("penalty", 21),
            ("outside", float("nan")),
        ]:
            b = copy.deepcopy(invalid)
            b["replacement"][field] = value
            with self.assertRaises(ValueError):
                combined.choose(self.log, self.base, {"root": champion, "centering": b})
        invalid["model"]["elements"] = ["Mn"]
        with self.assertRaisesRegex(ValueError, "elements"):
            combined.choose(self.log, self.base, {"root": champion, "overlap": invalid})

    def test_origin_arm_and_absolute_gates(self):
        x = self.proposed("test", 8500)
        for proposals in [
            {"root": x},
            {"root": x, "residual": self.base},
            {"root": self.base, "ablation": x},
            {"root": self.proposed("over", 9200, 70), "overlap": self.base},
            {"root": self.public, "overlap": x},
            {"root": dict(x, original=[5, 4]), "overlap": x},
        ]:
            with self.assertRaises(ValueError):
                combined.choose(self.log, self.base, proposals)

    def test_aligned_observations_and_duplicate_ids(self):
        ids = ["first", "second"]
        base = dict.fromkeys(ids, self.base)
        logs = dict.fromkeys(reversed(ids), self.log)
        a = self.proposed("a", 8700)
        arms = {"root": {**base, "second": a}, "orbits": {**base, "second": a}}
        records, totals = combined.combine(ids, logs, base, arms)
        self.assertEqual(records, {**base, "second": a})
        self.assertEqual(totals, {"variants": 1, "orbits": 1, "multiple": 1})
        for other in [[], ["first"], ids[::-1], [*ids, "first"]]:
            with self.assertRaises(ValueError):
                combined.combine(other, logs, base, arms)
        arms["root"] = dict(reversed(base.items()))
        with self.assertRaises(ValueError):
            combined.combine(ids, logs, base, arms)
