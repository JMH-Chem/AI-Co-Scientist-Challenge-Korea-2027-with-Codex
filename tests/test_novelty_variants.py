"""Separate registration and exact paired deltas on the held-out formula draw."""

import json
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from pxrd.refit import novelty, novelty_index, transfer
from pxrd.refit import novelty_variants as study


class VariantsTests(unittest.TestCase):
    def test_distinguish_complete_and_hidden(self):
        a, b = transfer.START, novelty.PREFIX
        with (
            patch.object(novelty.audit, "parse", side_effect=lambda r: r - 1),
            patch.object(transfer, "submitted", side_effect=lambda _, r: r),
            patch.object(novelty.partial, "match", side_effect=lambda r, p: r == p),
        ):
            arms = {
                "j-WINDOW": (None, [a]),
                "j-RECONSIDER": (None, [a]),
                "j-REINDEX": (None, [b]),
            }
            case = ([a, b], ("related", [1, 0.05]), arms)
            _, before = novelty_index.evaluate(case)
            arms["j-VARIANTS"] = (None, [b, a])
            groups, row = study.evaluate(case)
            self.assertIn("related-missing-weak", groups)
            self.assertEqual(row["variants-exact-gain"], 1)
            self.assertEqual(row["variants-hidden-gain"], 0)
            main = {"all": {"n": 1, "j-WINDOW": 0}}
            study.crosscheck({"all": row}, main, {"all": before})
            with self.assertRaisesRegex(ValueError, "REINDEX counts"):
                study.crosscheck({"all": row}, main, {"all": {**before, "j-REINDEX-matches": 2}})
            row["variants-exact-gain"] = 0
            with self.assertRaisesRegex(ValueError, "inconsistent"):
                study.crosscheck({"all": row}, main, {"all": before})
            arms["j-VARIANTS"] = (None, [a])
            _, row = study.evaluate(case)
            self.assertEqual(row["variants-hidden-loss"], 1)
            self.assertEqual(row["variants-exact-loss"], 0)
            _, common = study.evaluate(([a], ("common", [1]), arms))
            self.assertNotIn("variants-hidden-loss", common)
            del arms["j-VARIANTS"]
            with self.assertRaisesRegex(ValueError, "missing paired"):
                study.evaluate(case)

    def test_reindex_registration_and_scores(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            path = folder / "reindex.json"
            first = {"j": {"REINDEX": "unchanged"}}
            path.write_text(json.dumps(first))
            args = (folder, "draw", "primary", transfer.digest(path))
            with (
                patch.object(novelty_index, "evidence", return_value=first) as prior,
                patch.object(transfer, "bank_exports", return_value={"VARIANTS": "new"}),
            ):
                digest = study.freeze(*args)
                self.assertEqual(digest, transfer.digest(folder / "variants.json"))
                with self.assertRaises(FileExistsError):
                    study.freeze(*args)
                prior.return_value = {}
                with self.assertRaisesRegex(ValueError, "unregistered REINDEX"):
                    study.evidence(*args)
                (folder / "score.json").touch()
                with self.assertRaisesRegex(ValueError, "scoring"):
                    study.freeze(*args)

    def test_guard_any_score_or_existing_export(self):
        script = Path(__file__).resolve().parents[1] / "scripts/novelty_variants.sh"
        for name in (*study.SCORES, "j/pxrd-challenge/reference", "j/runs/jvariants.sha256"):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp) / "novelty" / name
                path.parent.mkdir(parents=True)
                path.symlink_to("unavailable")
                args = ["bash", script, tmp, "a" * 64, "b" * 64, "c" * 64, "1"]
                self.assertEqual(subprocess.run(args, capture_output=True).returncode, 2)
