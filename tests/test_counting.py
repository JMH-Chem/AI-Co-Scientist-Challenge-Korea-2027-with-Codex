"""Exercise paired inference boundaries and precision estimates on artificial data."""

import hashlib
import json
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from unittest.mock import patch

from pxrd.prototypes import bands
from pxrd.refit import counting as c
from pxrd.refit import counting_report as report
from pxrd.refit.lineup import digest

ARMS = (*c.PRIMARY, "ENSEMBLE")


def example():
    results, pairs = [], []
    for (group, k), n in c.holdout.draw.EXPECTED.items():
        for i in range(n // 2):
            pairs.append((len(results), len(results) + 1))
            groups = ["all", group, f"{group}-{k}"]
            missing = group != "common"
            if missing:
                groups.extend(["missing", f"missing-{k}"])
            for high in (False, True):
                # Identical gain in both measurements, then one gain only at high intensity.
                hit = int(missing and (i == 0 or (i == 1 and high)))
                row = Counter(
                    n=1,
                    phases=k,
                    ENSEMBLE=hit,
                    ENSEMBLE_matches=hit * k,
                    ENSEMBLE_hidden=hit,
                    ENSEMBLE_gain=hit,
                )
                results.append((groups, row))
    return results, pairs


class CountingTests(unittest.TestCase):
    def test_combined_selection_registered_without_source_access(self):
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(c.transfer, "bank_exports", return_value={"FB": "a"}),
            patch.object(c, "verify_decisions", return_value={"TILT": 5}),
        ):
            folder = Path(tmp)
            (folder / "inputs").mkdir()
            (folder / "j/pxrd-challenge").mkdir(parents=True)
            (folder / "j/pxrd-challenge/inputs").symlink_to(folder / "inputs")
            pins = []
            for key in ("primary", "ensemble", "fine", "branches"):
                body = []
                for name in c.entries(key):
                    path = folder / name
                    path.parent.mkdir(exist_ok=True, parents=True)
                    if not path.exists():
                        path.write_text("PXRD_AUDIT_ACTIVE 123" if name.endswith(".log") else name)
                    body.append(f"{digest(path)}  {name}\n")
                out = folder / (key + ".sha256")
                out.write_text("".join(body))
                pins.append(digest(out))
            draw = digest(folder / "draw.sha256")
            info = c.registration(folder, draw, *pins)
            self.assertEqual(info["activity"], dict.fromkeys(info["stages"], 1))
            self.assertFalse((folder / "pairs.json").exists())
            with self.assertRaisesRegex(ValueError, "optional"):
                c.registration(folder, draw, *pins[:2])
            with self.assertRaisesRegex(ValueError, "required"):
                c.registration(folder, draw, *pins[:2], branches=pins[-1])
            (folder / "j/tilt-j/final.jsonl").write_text("wrong")
            with self.assertRaisesRegex(ValueError, "changed forecast"):
                c.registration(folder, draw, *pins)

    def test_generated_replacement_keeps_all_co_phases(self):
        old, new = (dict(model=dict(cif=s)) for s in ("old", "new"))
        a, b = (hashlib.sha256(s).digest() for s in (b"old", b"new"))
        with patch.object(bands, "validate") as validator:
            c.verify_fine({}, old, new, (1, a), (1, b))
            validator.assert_called_once_with({}, old, new, fine=True)
            with self.assertRaisesRegex(ValueError, "co-phase"):
                c.verify_fine({}, old, new, (1, a), (2, b))
            with self.assertRaisesRegex(ValueError, "initial"):
                c.verify_fine({}, old, new, (1, 2), (1, b))
            with self.assertRaisesRegex(ValueError, "unchanged"):
                c.verify_fine({}, old, old, (1, a), (2, a))

    def test_stratified_complete_pairs(self):
        results, pairs = example()
        data = c.aggregate(results, pairs, ARMS)
        effect = data["effect"]
        self.assertEqual(effect["primary"]["gain"], 16)
        self.assertEqual(effect["primary"]["n"], 480)
        self.assertAlmostEqual(effect["primary"]["p"], 2 / 65536)
        self.assertEqual(effect["low"]["difference"], 8)
        self.assertEqual(effect["interaction"]["difference"], 8)
        self.assertEqual(
            data["agreement"]["missing"]["ENSEMBLE"],
            dict(both=8, high_only=8, low_only=0, neither=464),
        )
        self.assertEqual(c.aggregate(results, pairs, ARMS)["effect"], effect)
        for low, high in pairs:
            results[high] = results[low]
        equal = c.aggregate(results, pairs, ARMS)["effect"]
        self.assertEqual(equal["interaction"]["interval_pp"], [0, 0])
        self.assertGreater(equal["primary"]["interval_pp"][1], 0)

    def test_correlated_reversals(self):
        results, pairs = example()
        for low, high in pairs:
            for i in (low, high):
                group, row = results[i]
                if row["ENSEMBLE"]:
                    results[i] = (
                        group,
                        Counter(
                            n=1,
                            phases=row["phases"],
                            BANDS=1,
                            BANDS_matches=row["phases"],
                            BANDS_hidden=1,
                            ENSEMBLE_loss=1,
                            TILT_loss=1,
                            REPLACE_loss=1,
                            FB_loss=1,
                        ),
                    )
        effect = c.aggregate(results, pairs, ARMS)["effect"]
        self.assertEqual(effect["primary"]["loss"], 16)
        self.assertEqual(effect["interaction"]["difference"], -8)
        self.assertLess(effect["interaction"]["interval_pp"][1], 0)

    def test_unpaired_or_duplicate_measurement_fails(self):
        results, pairs = example()
        with self.assertRaisesRegex(ValueError, "duplicate"):
            c.aggregate(results, [pairs[0], *pairs[:-1]], ARMS)
        results[-1] = results[0]
        with self.assertRaisesRegex(ValueError, "unmatched"):
            c.aggregate(results, pairs, ARMS)


def example_report():
    results, pairs = example()
    for _, row in results:
        for arm in ARMS:
            for suffix in ("", "_matches", "_hidden", "_gain", "_loss"):
                row.setdefault(arm + suffix, 0)
    raw = dict(frozen="a" * 64, **c.aggregate(results, pairs, ARMS))
    return json.loads(json.dumps(raw))


class CountingReportTests(unittest.TestCase):
    def test_aggregate_recomputes_intervals_without_pairs(self):
        data = example_report()
        self.assertEqual(report.audit(data)["arms"], ARMS)
        data["effect"]["primary"]["interval_pp"][1] += 0.1
        with self.assertRaisesRegex(ValueError, "paired estimates"):
            report.audit(data)

    def test_stratum_disagrees_with_marginal_counts(self):
        data = example_report()
        table = data["effect"]["strata"]["related-1"]
        table[-1] -= 1
        table[0] += 1
        with self.assertRaisesRegex(ValueError, "margins"):
            report.audit(data)

    def test_pair_margins_and_nonnegative_counts(self):
        data = example_report()
        data["agreement"]["missing"]["ENSEMBLE"]["both"] -= 1
        with self.assertRaisesRegex(ValueError, "agreement"):
            report.audit(data)
        data = example_report()
        data["groups"]["6400"]["missing"]["BANDS_hidden"] = -1
        with self.assertRaisesRegex(ValueError, "fields"):
            report.audit(data)

    def test_html_requires_registered_score_and_fresh_path(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "score.json"
            out = Path(tmp) / "report.html"
            path.write_text(json.dumps(example_report()))
            with self.assertRaisesRegex(ValueError, "unregistered"):
                report.render(path, "a" * 64, out)
            report.render(path, digest(path), out)
            self.assertIn(digest(path), out.read_text())
            self.assertNotIn("__DATA__", out.read_text())
            with self.assertRaises(FileExistsError):
                report.render(path, digest(path), out)
