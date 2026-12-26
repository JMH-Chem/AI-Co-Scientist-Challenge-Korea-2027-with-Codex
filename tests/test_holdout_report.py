"""Build two artificial, registered count tables, without opening a PXRD bank."""

import hashlib
import json
import tempfile
import unittest
from collections import Counter, defaultdict
from pathlib import Path

from pxrd.refit import holdout as study
from pxrd.refit import holdout_report as report


def example(oblique=False, *, optional=False):
    arms = study.OBLIQUE if oblique else study.ARMS
    if optional:
        arms += ("INCLINED" if oblique else "SYMPREC",)
    primary = "TILT" if oblique else "BANDS"
    rows = defaultdict(Counter)
    layout = study.oblique_draw.DEPTHS if oblique else study.draw.COUNTS
    for section, depths in layout.items():
        for k, n in enumerate(depths, 1):
            label = section
            if section == "missing":
                label = "related" if k in (2, 3) else "unseen"
            row = Counter(n=n, phases=k * n)
            for name in arms:
                right = n - 1 if section == "common" else int(name == primary)
                row[name] = right
                row[name + "_matches"] = right * k
                row[name + "_hidden"] = 0 if section == "common" else right
                row[name + "_gain"] = row[name + "_hidden"]
                row[name + "_loss"] = 0
            keys = ["all", label, f"{label}-{k}"]
            if section != "common":
                keys += ["missing", f"missing-{k}"]
                if k == 3:
                    keys += [label + "-weak", label + "-missing-weak", "hidden-weak"]
            for key in keys:
                rows[key].update(row)
    study.check(rows, arms, oblique=oblique)
    return dict(
        frozen=("a" if oblique else "b") * 64,
        primary=study.effect(rows, oblique=oblique),
        groups=dict(rows),
    )


class ReportTest(unittest.TestCase):
    def test_accept_and_render_optional_predictions(self):
        general = report.audit(example(), oblique=False)
        second = report.audit(example(True, optional=True), oblique=True)
        self.assertEqual(general["primary"]["n"], 960)
        self.assertEqual(second["primary"]["n"], 480)
        self.assertEqual(second["arms"][-1], "INCLINED")
        self.assertNotIn("related-1", second["rows"])
        self.assertNotIn("unseen-3", second["rows"])
        self.assertIn("hidden-weak", general["rows"])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "view.html"
            with self.assertRaises(ValueError):
                report.render(general, general, path)
            report.render(general, second, path)
            self.assertNotIn("__AGGREGATES__", path.read_text())
            with self.assertRaises(FileExistsError):
                report.render(general, second, path)

    def test_check_before_render(self):
        for key in ("bad", "missing-2", "related-weak", "primary", "other"):
            source = example()
            match key:
                case "bad":
                    source["groups"]["common"]["FB_hidden"] += 1
                case "missing-2":
                    source["groups"][key]["WINDOW_gain"] += 1
                case "related-weak":
                    source["groups"][key]["phases"] = 1
                case "primary":
                    source["primary"]["interval_pp"][0] -= 1
                case "other":
                    source["groups"]["all"]["unknown"] = 5
            with self.subTest(key=key), self.assertRaises(ValueError):
                report.audit(source, oblique=False)

    def test_reject_credit_in_both_directions_at_zero(self):
        source = example()
        source["groups"]["hidden-weak"].update(FB_gain=1, FB_loss=1)
        with self.assertRaisesRegex(ValueError, "paired"):
            report.audit(source, oblique=False)

    def test_explicit_hash_and_optional_presence(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "observed.json"
            p.write_text(json.dumps(example(optional=True)))
            pin = hashlib.sha256(p.read_bytes()).hexdigest()
            result = report.load(p, pin, oblique=False)
            self.assertEqual(result["arms"][-1], "SYMPREC")
            self.assertEqual(pin, result["sha256"])
            p.write_text(p.read_text() + " ")
            with self.assertRaisesRegex(ValueError, "unregistered"):
                report.load(p, pin, oblique=False)
