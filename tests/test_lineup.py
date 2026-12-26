"""Score eligibility is determined by frozen predictions alone."""

import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from pxrd.refit.lineup import PRIMARY, RUNS, check, decide, digest, plan


class LineupTest(unittest.TestCase):
    def test_main_plan_and_later_proposals_are_separate(self):
        def mock_export(root, tag, methods):
            keys = [f"{tag}-{arm}" for arm in methods]
            return {k: {} for k in keys}, {k: {"a": (b"same",)} for k in keys}

        args = SimpleNamespace(root=Path("."), tag="n", arms=None, prior=[])
        with patch("pxrd.refit.lineup.exports", side_effect=mock_export):
            self.assertEqual(tuple(plan(args)), tuple("n-" + m for m in PRIMARY))
            self.assertNotIn("SUB", PRIMARY)
            self.assertNotIn("DIVERSE", PRIMARY)
            self.assertNotIn("DIVERSEWINDOW", PRIMARY)
            args.tag = "j"
            self.assertEqual(tuple(plan(args)), ("j-P", "j-FBCA"))
            args.tag = "k"
            self.assertEqual(
                tuple(plan(args)), ("k-P", "k-WINDOW", "k-FB", "k-FBCA", "k-FBV", "k-SUB")
            )
            args.tag = "n"
            args.prior = [(".", "n", "FBCA")]
            with self.assertRaises(ValueError):
                plan(args)
            args.arms = ["FBV", "SUB", "EXCHANGE", "ANCHOR"]
            rows = plan(args)
            self.assertEqual(rows["n-SUB"]["action"], "same")
            self.assertEqual(rows["n-ANCHOR"]["closest"], "n-FBCA")
            args.arms = ["FBCA"]
            with self.assertRaises(ValueError):
                plan(args)

    def test_supplements_require_explicit_registration(self):
        for method in (
            "EDIT",
            "REINDEX",
            "VARIANTS",
            "RESIDUAL",
            "MARGINAL",
            "MONO",
            "ABLATION",
            "FOURIER",
            "ROOT",
            "FISHER",
            "OVERLAP",
            "CENTERING",
            "PREFIT",
            "SHARED",
            "WYCKOFF",
            "PARTITIONS",
            "BANDS",
            "TILT",
            "REPLACE",
            "ENSEMBLE",
            "SYMPREC",
            "CONTACT",
            "FINE",
            "BRANCHES",
            "ROUTED",
            "EXCESS",
            "INCLINED",
            "COMBINED",
        ):
            self.assertNotIn(method, PRIMARY)
            self.assertEqual(RUNS[method], (method.lower(), ""))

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
