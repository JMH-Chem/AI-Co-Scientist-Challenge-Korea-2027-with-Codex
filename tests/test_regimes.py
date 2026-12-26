"""Frozen predictions, exclusive routing and paired recovery on fake observations."""

import tempfile
import unittest
from collections import Counter
from pathlib import Path
from unittest.mock import patch

from pxrd.refit import regimes as r
from pxrd.refit.lineup import digest


def artificial():
    for (label, k), n in r.holdout.draw.EXPECTED.items():
        groups = ["all", label, f"{label}-{k}"]
        if label != "common":
            groups.extend(["missing", f"missing-{k}"])
        for i in range(n // 2):
            old = int(i == 2)
            row = Counter(n=1, phases=k)
            for arm in r.ARMS:
                success = old
                if arm in ("FINE", "BRANCHES", "ROUTED") and i == 0:
                    success = 1
                if arm in ("SYMPREC", "ROUTED") and i == 1:
                    success = 1
                if arm in ("ENSEMBLE", "BRANCHES", "ROUTED") and i == 2:
                    success = 0
                if arm == "FB":
                    success = 0
                row[arm] = success
                row[arm + "_matches"] = success * k
                row[arm + "_hidden"] = success if label != "common" else 0
                row[arm + "_gain"] = int(success and not old)
                row[arm + "_loss"] = int(old and not success)
            yield groups, row


class RegimesTest(unittest.TestCase):
    def test_zero_source_access_and_sealed_stages(self):
        exports = dict.fromkeys(r.ARMS, "seal")
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(r.transfer, "bank_exports", return_value=exports),
            patch.object(r.counting, "verify_decisions", return_value={}) as decisions,
        ):
            folder = Path(tmp)
            (folder / "inputs").mkdir()
            (folder / "j/pxrd-challenge").mkdir(parents=True)
            (folder / "j/pxrd-challenge/inputs").symlink_to(folder / "inputs")
            pins = []
            for phase in r.STAGES:
                manifest = []
                for name in r.entries(phase):
                    path = folder / name
                    path.parent.mkdir(parents=True, exist_ok=True)
                    if not path.exists():
                        path.write_text("PXRD_AUDIT_ACTIVE 1" if name.endswith(".log") else name)
                    manifest.append(f"{digest(path)}  {name}\n")
                out = folder / (phase + ".sha256")
                out.write_text("".join(manifest))
                pins.append(digest(out))
            draw = digest(folder / "draw.sha256")
            result = r.registration(folder, draw, *pins)
            self.assertEqual(tuple(result["forecasts"]), r.ARMS)
            self.assertEqual(decisions.call_args.kwargs["ids"], [r.draw.sid(i) for i in range(600)])
            self.assertFalse((folder / "cases.json").exists())
            with self.assertRaisesRegex(ValueError, "mandatory"):
                r.registration(folder, draw, *pins[:3], None)
            (folder / "j/symprec-j/final.jsonl").write_text("different")
            with self.assertRaisesRegex(ValueError, "changed forecast"):
                r.registration(folder, draw, *pins)

    def test_strata_disjoint_and_reproducible(self):
        study = r.aggregate(artificial())
        self.assertEqual(study, r.aggregate(artificial()))
        main = study["primary"]
        self.assertEqual(main["n"], 480)
        self.assertEqual((main["gain"], main["loss"]), (16, 8))
        self.assertEqual(main["seed"], 20780523)
        self.assertAlmostEqual(main["pp"], 100 * 8 / 480)
        missing = study["groups"]["missing"]
        self.assertEqual(missing["gain_over_BRANCHES"], 8)
        self.assertEqual(missing["loss_to_BRANCHES"], 0)
        self.assertEqual(missing["gain_over_SYMPREC"], 8)
        self.assertEqual(missing["loss_to_SYMPREC"], 8)

    def test_errors_may_not_cancel_across_rows(self):
        for field in ("ROUTED", "BRANCHES_gain", "SYMPREC_matches", "FINE_hidden"):
            batch = list(artificial())
            batch[0][1][field] += 1
            batch[1][1][field] -= 1
            with self.assertRaisesRegex(ValueError, "disjoint"):
                r.aggregate(batch)
        with self.assertRaisesRegex(ValueError, "wrong stratum"):
            r.aggregate(list(artificial())[:-1])


if __name__ == "__main__":
    unittest.main()
