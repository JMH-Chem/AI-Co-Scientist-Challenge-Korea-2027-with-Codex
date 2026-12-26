import copy
import unittest
from collections import Counter
from unittest.mock import patch

from pxrd.prototypes import adequacy, bands, replace


class PublicReplacementTest(unittest.TestCase):
    def setUp(self):
        self.base = dict(original=[3, 7], dev=22000, trials=1, model=None)
        self.log = dict(levels=[{}, {"rows": [3, 7], "dev": 22000}])
        self.new = dict(
            self.base,
            model=dict(parents=(7,), dev=9600, penalty=10),
            confirmation=dict(new=9600, old=20000, penalty=10, stressed=800, outside=280),
            ablation=dict(
                old=dict(position=0, raw_dev=13800, amplitude=0.5, delta=299, outside=150),
                new=dict(delta=300, outside=120),
            ),
            two_bands=dict(confirmation=80),
        )

    def test_same_candidate_ceiling(self):
        at_limit = copy.deepcopy(self.new)
        at_limit["confirmation"]["new"] = adequacy.LIMIT - 10
        proposal = {"higher": self.new, "lower": at_limit, "same": self.base}
        log, base = dict.fromkeys(proposal, self.log), dict.fromkeys(proposal, self.base)
        result = bands.control(log, base, proposal, validator=replace.validate)
        self.assertIs(result["higher"], self.base)
        self.assertIs(result["lower"], at_limit)
        self.assertIs(result["same"], self.base)
        self.assertEqual(self.new["confirmation"]["new"], 9600)

    def test_second_interval_and_cost(self):
        for value in (50, 300, float("nan")):
            item = dict(self.new, two_bands=dict(confirmation=value))
            with self.assertRaisesRegex(ValueError, "two intervals"):
                replace.validate(self.log, self.base, item)
        counts = Counter()
        with patch.object(bands, "wide_check", return_value=None):
            item, counts = replace.verify(
                None, None, self.log, self.base, self.new, "rejected", counts
            )
            self.assertIs(item, self.base)
            self.assertFalse(counts)
        with patch.object(bands, "wide_check", return_value=80):
            item, counts = replace.verify(
                None, None, self.log, self.base, self.new, "rejected", counts
            )
            self.assertEqual(item, self.new)
            self.assertEqual(counts, {"over_limit": 1, "added": 1})

    def test_require_replacement_and_evidence_for_it(self):
        for key, value in (("delta", 299), ("outside", 119), ("delta", float("inf"))):
            trial = copy.deepcopy(self.new)
            trial["ablation"]["new"][key] = value
            with self.assertRaisesRegex(ValueError, "new-phase"):
                replace.validate(self.log, self.base, trial)
        supported = copy.deepcopy(self.new)
        supported["ablation"]["old"]["delta"] = 300
        with self.assertRaisesRegex(ValueError, "old phase"):
            replace.validate(self.log, self.base, supported)
        supported["ablation"]["old"]["amplitude"] = 0.0
        self.assertFalse(replace.validate(self.log, self.base, supported))
        for parents in ([], [3]):
            other = dict(self.new, model=dict(self.new["model"], parents=parents))
            with self.assertRaisesRegex(ValueError, "co-phases"):
                replace.validate(self.log, self.base, other)
        with self.assertRaisesRegex(ValueError, "public phase"):
            replace.validate(self.log, self.new, self.new)

    def test_single_phase_raw_deviance(self):
        log = dict(levels=[self.log["levels"][1]])
        log["levels"][0]["rows"] = [3]
        old = dict(self.base, original=[3])
        item = copy.deepcopy(self.new)
        item.update(original=[3], model=dict(item["model"], parents=[]))
        self.assertFalse(replace.validate(log, old, item))
        item["ablation"]["old"]["raw_dev"] = 8501 * 1.25
        with self.assertRaisesRegex(ValueError, "raw fit"):
            replace.validate(log, old, item)

    def test_preserve_public_rerank_if_rows_differ(self):
        fb = {
            "a": dict(original=[3, 7], balanced=[7, 3]),
            "b": dict(original=[3, 7], balanced=[8, 7]),
        }
        frozen = dict.fromkeys(fb, self.base)
        self.assertEqual(replace.protected(frozen, fb), {"b"})
        with self.assertRaisesRegex(ValueError, "unmatched"):
            replace.protected({}, fb)
        fb["b"]["balanced"] = [3, 3]
        with self.assertRaisesRegex(ValueError, "invalid"):
            replace.protected(frozen, fb)
