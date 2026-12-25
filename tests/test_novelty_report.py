"""Synthetic aggregate-only checks. No files from any challenge partition."""

import unittest
from collections import Counter

from pxrd.refit import novelty_report as report


def row(count, hidden):
    out = Counter(n=50, phases=count * 50)
    for m in report.ARMS:
        public = m in ("j-P", "j-FB")
        out[m] = 0 if public and hidden else 7
        out[m + "-matches"] = out[m] * count
        if hidden:
            out[m + "-missing"] = out[m]
        out[m + "-gain"] = 0
        out[m + "-loss"] = 7 - out[m]
    for key in ("exact", "variants-exact", "hidden", "variants-hidden"):
        if hidden or "hidden" not in key:
            out[key + "-gain"] = out[key + "-loss"] = 0
    return out


def fixture():
    rows = {}
    rows["all"] = Counter()
    rows["missing"] = Counter()
    for label in report.LABELS:
        rows[label] = Counter()
        for n in range(1, 5):
            x = row(n, label != "common")
            rows[f"{label}-{n}"] = x
            rows[label].update(x)
            rows["all"].update(x)
            if label != "common":
                rows["missing"].update(x)
    return {k: dict(v) for k, v in rows.items()}


class ReportTest(unittest.TestCase):
    def test_all_strata_and_ties(self):
        r = fixture()
        merged = report.reconcile(r, r, r)
        self.assertEqual(report.effect(merged, "j-RECONSIDER"), (0, 0, [0, 0], 1.0))
        text = report.summary(merged, ["x", "y", "z"])
        self.assertIn("J RECONSIDER 56건", text)
        self.assertIn("X WINDOW", text)

    def test_change_in_prior_group(self):
        data = fixture()
        changed = fixture()
        changed["missing"]["j-WINDOW"] = 0
        with self.assertRaisesRegex(ValueError, "incompatible"):
            report.reconcile(changed, data, data)
        data["common-1"]["j-REINDEX-matches"] = 10
        with self.assertRaisesRegex(ValueError, "strata"):
            report.reconcile(data, data, data)

    def test_gains_losses_and_hidden_consistency(self):
        data = fixture()
        data["related"]["exact-gain"] = 1
        with self.assertRaisesRegex(ValueError, "paired"):
            report.reconcile(data, data, data)
        data = fixture()
        data["unseen"]["j-WINDOW-missing"] = 0
        with self.assertRaisesRegex(ValueError, "hidden"):
            report.reconcile(data, data, data)
        data = fixture()
        data["related-weak"] = dict(data["related"])
        data["related-missing-weak"] = dict(data["missing"])
        with self.assertRaisesRegex(ValueError, "nested"):
            report.reconcile(data, data, data)
