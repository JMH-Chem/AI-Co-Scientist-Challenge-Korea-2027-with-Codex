"""Verify the registration boundary and paired analysis independently of PXRD inputs."""

import tempfile
import unittest
from collections import Counter, defaultdict
from pathlib import Path
from unittest.mock import patch

from pxrd.refit import holdout as h
from pxrd.refit.lineup import digest


def dummy():
    totals = defaultdict(Counter)
    for (label, depth), n in h.draw.EXPECTED.items():
        row = Counter(n=n, phases=n * depth)
        if label != "common":
            row.update(BANDS=1, BANDS_matches=depth, BANDS_hidden=1, BANDS_gain=1)
        keys = ["all", label, f"{label}-{depth}"]
        if label != "common":
            keys += ["missing", f"missing-{depth}"]
        for key in keys:
            totals[key].update(row)
    return totals


def registered(folder):
    (folder / "j/runs").mkdir(parents=True)
    (folder / "j/pxrd-challenge").mkdir()
    (folder / "inputs").mkdir()
    (folder / "j/pxrd-challenge/inputs").symlink_to(folder / "inputs")
    (folder / "draw.sha256").write_text("pinned earlier")
    (folder / "j/primary.log").write_text("PXRD_AUDIT_ACTIVE 0001")
    names = ["draw.sha256", "j/primary.log"]
    for method in h.ARMS:
        name = "j/runs/j" + method.lower() + ".sha256"
        (folder / name).write_text(method)
        names.append(name)
    primary = folder / "primary.sha256"
    primary.write_text("".join(f"{digest(folder / name)}  {name}\n" for name in names))
    return digest(folder / "draw.sha256"), digest(primary)


class HoldoutTests(unittest.TestCase):
    def test_freeze_without_access_to_synthetic_truth(self):
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(h.transfer, "bank_exports", return_value={"dummy": "1"}),
        ):
            folder = Path(tmp)
            a, b = registered(folder)
            seals = h.registration(folder, a, b, None)
            self.assertEqual(seals["activity"], {"primary": 1})
            self.assertFalse((folder / "cases.json").exists())
            (folder / "symprec.sha256").write_text("other")
            with self.assertRaisesRegex(ValueError, "optional"):
                h.registration(folder, a, b, None)
            (folder / "j/primary.log").write_text("changed")
            with self.assertRaisesRegex(ValueError, "changed forecast"):
                h.registration(folder, a, b, None)

    def test_paired_strata_and_confidence(self):
        totals = dummy()
        h.check(totals, h.ARMS)
        res = h.effect(totals)
        self.assertEqual(res["n"], 960)
        self.assertEqual(res["difference"], 8)
        self.assertAlmostEqual(res["p"], 2 / 256)
        self.assertEqual(res, h.effect(totals))
        totals["missing"]["BANDS"] += 1
        with self.assertRaisesRegex(ValueError, "strata"):
            h.check(totals, h.ARMS)

    def test_gain_and_loss_counted_against_variants(self):
        groups = ["missing", "unseen-missing-weak"]
        scores = Counter({"j-WINDOW": 1, "j-VARIANTS": 0, "j-BANDS": 1, "j-BANDS-missing": 1})
        job = ([1, 2], None, {"j-" + a: None for a in h.ARMS})
        with patch.object(h.novelty, "evaluate", return_value=(groups, scores)):
            names, values = h.paired(job)
        self.assertIn("missing-2", names)
        self.assertIn("hidden-weak", names)
        self.assertEqual(values["BANDS_gain"], 1)
        self.assertEqual(values["BANDS_hidden"], 1)
        self.assertEqual(values["VARIANTS_loss"], 0)

    def test_hidden_phase_not_available_to_public_method(self):
        totals = dummy()
        totals["hidden-weak"] = Counter(n=2, phases=4, FB_hidden=1)
        with self.assertRaisesRegex(ValueError, "hidden phase"):
            h.check(totals, h.ARMS)
