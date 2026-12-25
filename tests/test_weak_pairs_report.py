"""The portable panel reports counts only and refuses inconsistent totals."""

import hashlib
import json
import tempfile
import unittest
from collections import Counter
from pathlib import Path

from pxrd.refit import weak_pairs as wp
from pxrd.refit import weak_pairs_report as report
from pxrd.refit import weak_pairs_score as score


def panel():
    def records():
        for i in range(wp.N):
            for c, h in wp.CONDITIONS:
                row = {}
                for name in score.ARMS:
                    won = int(i >= 30 or name == "F" and i < 12)
                    row[name] = Counter(n=1, exact=won, under=0, over=0)
                    if h:
                        row[name].update(certain=won, ambiguous=0)
                    else:
                        row[name].update(absent_fp=0)
                yield i, c, h, row

    return score.summarize(records())


class PairedReportTest(unittest.TestCase):
    def test_interlocked_totals(self):
        original = panel()
        report.verify(original)
        self.assertEqual(original["primary"]["gain"], 24)
        for key in ("delta", "n", "gain", "loss", "p", "delta_pp"):
            trial = dict(original["primary"])
            trial[key] += 1
            with self.assertRaises(ValueError):
                report.verify(dict(original, primary=trial))
        original["groups"]["unique-1-k4"]["RM"]["exact"] -= 1
        with self.assertRaises(ValueError):
            report.verify(original)

    def test_impossible_counts(self):
        for row, h in (
            (dict(n=2, exact=2, under=0, over=0, absent_fp=1), 0),
            (dict(n=2, exact=1, under=0, over=1, certain=2, ambiguous=0), 3),
            (dict(n=2, exact=1, under=0, over=0, certain=0, ambiguous=1), 3),
        ):
            with self.assertRaises(ValueError):
                report.verify_counts(row, 2, h, 4)

    def test_hash_safe_fields_and_output(self):
        data = panel()
        with tempfile.TemporaryDirectory() as tmp:
            source, dest = Path(tmp) / "s", Path(tmp) / "r"
            raw = json.dumps(data).encode()
            source.write_bytes(raw)
            pin = hashlib.sha256(raw).hexdigest()
            with self.assertRaises(ValueError):
                report.write(source, "f" * 64, dest)
            report.write(source, pin, dest)
            text = dest.read_text()
            self.assertNotIn("__PANEL__", text)
            self.assertIn(pin, text)
            with self.assertRaises(FileExistsError):
                report.write(source, pin, dest)
            data["sample_id"] = "private"
            with self.assertRaises(ValueError):
                report.verify(data)
