"""The exploratory REINDEX comparison cannot revise the eight primary exports."""

import json
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from pxrd.refit import novelty, novelty_index, transfer


class NoveltyIndexTests(unittest.TestCase):
    def test_separate_exact_and_hidden_changes(self):
        a, b = transfer.START, novelty.PREFIX
        with (
            patch.object(novelty.audit, "parse", side_effect=lambda r: r - 1),
            patch.object(transfer, "submitted", side_effect=lambda _, r: r),
            patch.object(novelty.partial, "match", side_effect=lambda r, p: r == p),
        ):
            arms = {
                "j-WINDOW": (None, [a]),
                "j-RECONSIDER": (None, [b]),
                "j-REINDEX": (None, [b, a]),
            }
            case = ([a, b], ("related", [1, 0.05]), arms)
            groups, row = novelty_index.evaluate(case)
            self.assertIn("related-missing-weak", groups)
            self.assertEqual(row["exact-gain"], 1)
            self.assertEqual(row["hidden-gain"], 0)
            self.assertEqual(row["j-REINDEX-matches"], 2)
            arms["j-REINDEX"] = (None, [a])
            groups, row = novelty_index.evaluate(case)
            self.assertEqual(row["hidden-loss"], 1)
            self.assertEqual(row["exact-loss"], 0)
            novelty_index.crosscheck({"all": row}, {"all": {"n": 1, "j-WINDOW": 0}})
            with self.assertRaisesRegex(ValueError, "primary counts"):
                novelty_index.crosscheck({"all": row}, {"all": {"n": 2}})
            row["hidden-loss"] = 0
            with self.assertRaisesRegex(ValueError, "inconsistent"):
                novelty_index.crosscheck({"all": row}, {"all": {"n": 1}})

    def test_main_freeze_and_exports_are_mandatory(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            path = folder / "frozen.json"
            draw = folder / "draw.sha256"
            draw.write_text("example")
            data = {"j": {"RECONSIDER": "unchanged"}}
            path.write_text(json.dumps(data))
            args = (folder, transfer.digest(draw), transfer.digest(path))
            with (
                patch.object(novelty, "registered", return_value=data) as main,
                patch.object(transfer, "bank_exports", return_value={"REINDEX": "pinned"}),
            ):
                self.assertEqual(novelty_index.evidence(*args)["j"]["REINDEX"], "pinned")
                main.return_value = {}
                with self.assertRaisesRegex(ValueError, "primary exports"):
                    novelty_index.evidence(*args)
                path.write_text("changed")
                with self.assertRaisesRegex(ValueError, "wrong draw"):
                    novelty_index.evidence(*args)

    def test_refuse_inference_after_main_scores(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp) / "novelty"
            folder.mkdir()
            (folder / "score.json").touch()
            script = Path(__file__).resolve().parents[1] / "scripts/novelty_reindex.sh"
            r = subprocess.run(["bash", script, tmp, "a" * 64, "b" * 64, "1"], capture_output=True)
            self.assertEqual(r.returncode, 2)
            self.assertEqual(list(folder.iterdir()), [folder / "score.json"])
