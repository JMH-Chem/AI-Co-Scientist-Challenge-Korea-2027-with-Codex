"""Score eligibility is determined by frozen predictions alone."""

import tempfile
import unittest
from pathlib import Path

from pxrd.refit.lineup import check, decide, digest


class LineupTest(unittest.TestCase):
    def test_priority(self):
        first = {"a": (b"A",), "b": (b"B",), "c": (b"C",)}
        second = {**first, "b": (b"B", b"D")}
        third = {**second, "c": (b"D",)}
        decisions = decide({"old": first}, {"repeat": first, "tiny": second, "new": third})
        self.assertEqual(decisions["repeat"]["action"], "same")
        self.assertEqual(decisions["tiny"]["action"], "withhold")
        self.assertEqual(decisions["tiny"]["count_changed"], 1)
        self.assertEqual(decisions["new"]["action"], "score")
        self.assertEqual(decisions["new"]["changed"], 2)
        with self.assertRaises(ValueError):
            decide({"old": first}, {"other": {"a": (b"A",)}})

    def test_unregistered_edits(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            run = folder / "runs" / "model"
            run.mkdir(parents=True)
            manifest = run.with_suffix(".sha256")
            pred = run / "predictions.json"
            pred.write_text("{}")
            manifest.write_text(digest(pred) + "  runs/model/predictions.json\n")
            self.assertEqual(check(folder, "model", "model"), digest(manifest))
            pred.write_text("[]")
            with self.assertRaises(ValueError):
                check(folder, "model", "model")
            pred.write_text("{}")
            (run / "extra.cif").write_text("# not registered")
            with self.assertRaises(ValueError):
                check(folder, "model", "model")
