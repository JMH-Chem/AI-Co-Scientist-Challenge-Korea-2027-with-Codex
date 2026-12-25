import unittest
from types import SimpleNamespace
from unittest.mock import patch

from pxrd.prototypes import adequacy, reconsider


class ReconsiderTests(unittest.TestCase):
    def setUp(self):
        self.log = {"levels": [{"rows": [1], "dev": 20000}]}
        self.public = {"original": [1], "dev": 20000, "model": None}
        self.previous = dict(self.public, model={"parents": [], "dev": 11000})

    def test_requires_large_baseline_residual(self):
        self.assertFalse(reconsider.inadequate(self.public))
        item = dict(self.previous, confirmation={"new": adequacy.LIMIT})
        self.assertFalse(reconsider.inadequate(item))
        item["model"]["penalty"] = 2
        self.assertTrue(reconsider.inadequate(item))
        item["model"]["penalty"] = float("nan")
        with self.assertRaises(ValueError):
            reconsider.inadequate(item)

    def test_preserves_protected_additions_and_rejects_incompatible_inputs(self):
        value, stats = reconsider.reconsider(None, None, self.log, self.public, self.previous, [])
        self.assertIs(value, self.previous)
        self.assertEqual(stats["preserved"], 1)
        with self.assertRaises(ValueError):
            reconsider.reconsider(None, None, self.log, self.previous, self.public, [])
        with self.assertRaises(ValueError):
            reconsider.reconsider(
                None, None, self.log, self.public, self.previous, [dict(self.public, original=[2])]
            )

    def test_needs_two_independent_comparisons_and_an_adequate_fit(self):
        before = SimpleNamespace(active=True, dev=10000, shape=None)
        approval = dict(old=20000, new=8600, stressed=900, outside=500, penalty=0)
        new = dict(self.public, model={"parents": [], "dev": 8600}, confirmation=approval)
        args = None, None, self.log, self.previous, self.previous, [self.public]
        with (
            patch.object(reconsider.confirm, "setup", return_value="scan"),
            patch.object(reconsider.confirm, "indexed", return_value=before),
            patch.object(reconsider, "prior", return_value=0),
            patch.object(reconsider.window, "propose", return_value=(new, {})),
            patch.object(reconsider.window, "evidence", return_value=None) as check,
        ):
            value, stats = reconsider.reconsider(*args)
            self.assertIs(value, self.previous)
            self.assertEqual(stats["adequate"], 1)
            check.assert_called_once_with("scan", "scan", before, new["model"])
            check.return_value = {"old": 10000, "new": 8600}
            value, stats = reconsider.reconsider(*args)
            self.assertIs(value["replacement"], check.return_value)
            self.assertIs(value["model"], new["model"])
            self.assertNotIn("replacement", new)
            self.assertEqual(stats["replaced"], 1)
            approval["new"] = 9600
            self.assertIs(reconsider.reconsider(*args)[0], self.previous)
            approval["new"] = 8600
            before.dev = 9200
            self.assertIs(reconsider.reconsider(*args)[0], self.previous)
            before.dev, before.active = 10000, False
            self.assertIs(reconsider.reconsider(*args)[0], self.previous)
            self.assertEqual(check.call_count, 2)
