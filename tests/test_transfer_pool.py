"""Reproduce declared comparison counts before extending a synthetic study."""

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from pxrd.refit import transfer_pool as study


class PoolTransferTest(unittest.TestCase):
    def test_paired_changes_only(self):
        a, b = {"j-" + key: True for key in study.ARMS}, {"j-" + key: False for key in study.ARMS}
        a["j-RECONSIDER"] = False
        b["j-ADEQUATE"] = True
        rows = [(("all", "control"), a), (("all", "transfer"), b)]
        data = study.accumulate(rows)
        self.assertEqual(data["all"]["RECONSIDER-loss"], 1)
        self.assertEqual(data["all"]["ADEQUATE-gain"], 1)
        self.assertEqual(data["transfer"]["PROTECTED-gain"], 0)
        self.assertEqual(data["all"]["n"], 2)
        self.assertNotIn("j-WINDOW", json.dumps(data))
        with self.assertRaises(ValueError):
            study.accumulate([(("all",), {"j-WINDOW": False})])

    def test_reconsider_must_pass_every_requirement(self):
        rows = {
            "control": (300, 295, 295),
            "transfer": (300, 150, 151),
            "control-weak": (125, 120, 120),
            "transfer-weak": (123, 47, 47),
        }
        scores = {
            name: dict(n=n, WINDOW=correct, RECONSIDER=test, PROTECTED=n, ADEQUATE=n)
            for name, (n, correct, test) in rows.items()
        }
        self.assertTrue(study.qualify(scores))
        for row in scores.values():
            row["RECONSIDER"] -= 1
            self.assertFalse(study.qualify(scores))
            row["RECONSIDER"] += 1
        scores["control"]["WINDOW"] -= 1
        with self.assertRaises(ValueError):
            study.qualify(scores)

    def test_refuse_changed_freeze_without_loading_cases(self):
        with tempfile.TemporaryDirectory() as temp:
            folder = Path(temp)
            (folder / "frozen.json").write_text('{"j":{"WINDOW":"a"}}')
            (folder / study.MANIFEST).write_text("{}")
            with self.assertRaises(ValueError):
                study.registered(folder)
            with self.assertRaises(ValueError):
                study.score(folder, "0" * 64, 1)
            with patch.object(study.transfer, "digest", return_value=study.INITIAL):
                with patch.object(study.transfer, "bank_exports", return_value={"WINDOW": "b"}):
                    with self.assertRaises(ValueError):
                        study.registered(folder)
