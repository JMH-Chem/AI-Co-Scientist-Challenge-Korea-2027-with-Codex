"""Only aggregate, matched official results should appear in the public ledger."""

import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from pxrd.refit import ledger, report


class LedgerTests(unittest.TestCase):
    def test_reverse_sign_and_interval(self):
        table = [[], [[[2, 3], [1, 0], [-1, 9], 0.22, 0.44]]]
        self.assertEqual(ledger.comparison(table, 1, 0), (1, 5, [-9, 1], 0.22, 0.44))
        self.assertEqual(table[1][0][2], [-1, 9])
        with self.assertRaises(ValueError):
            ledger.comparison(table, 1, 1)

    def test_equal_totals_and_identical_decisions_are_separate(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            keys = {
                f"private-{k}-{i}": ["held-out"] * k
                for k, n in enumerate(report.GROUPS, 1)
                for i in range(n)
            }
            phase_index = folder / "truth"
            phase_index.write_text(json.dumps(keys))
            rows = []
            for i, (name, correct) in enumerate(
                [
                    ("A", [1]),
                    ("J · WINDOW", [1, 2]),
                    ("N · REINDEX", [2, 3]),
                    ("X · WINDOW", [1, 2]),
                ]
            ):
                counts = {}
                for k, n in enumerate(report.GROUPS, 1):
                    c = len(correct) if k == 1 else 0
                    counts[str(k)] = dict(total=n, correct=c, accuracy_percent=100 * c / n)
                chosen = {f"private-1-{i}" for i in correct}
                result = dict(
                    total=len(keys),
                    correct=len(correct),
                    samples={s: s in chosen for s in keys},
                    by_phase_count=counts,
                )
                file = folder / f"result-{i}-results.json"
                file.write_text(json.dumps(result))
                sha = hashlib.sha256(file.read_bytes()).hexdigest()
                rows.append(f"{sha}\t{file.name}\t{name}\n")
            manifest = folder / "manifest.tsv"
            manifest.write_text("".join(rows))
            arms = report.registry(manifest, root=folder)
            aggregate = report.summary(arms, [], phase_index=phase_index)
            output = ledger.render(aggregate, "a" * 64)
            self.assertIn("3가지", output)
            self.assertIn("6쌍", output)
            self.assertIn("J · WINDOW, N · REINDEX, X · WINDOW", output)
            self.assertIn("| 3 | N · REINDEX | 2 | 0 | 0 | 0 | 2 | 0.10% | 2 / 1 | – |", output)
            self.assertIn("| 4 | X · WINDOW | 2 | 0 | 0 | 0 | 2 | 0.10% | 1 / 0 | 2 |", output)
            for private in ("private-", "held-out", str(folder)):
                self.assertNotIn(private, output)
            aggregate["labels"][1] = "[link](target)"
            with self.assertRaisesRegex(ValueError, "unexpected"):
                ledger.render(aggregate, "a" * 64)
