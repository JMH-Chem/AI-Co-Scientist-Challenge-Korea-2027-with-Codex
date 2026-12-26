"""The monoclinic panel has a different baseline and four fixed count strata."""

import hashlib
import json
import tempfile
import unittest
from collections import Counter, defaultdict
from pathlib import Path
from unittest.mock import patch

from pxrd.refit import changes
from pxrd.refit import holdout as h


class ObliqueTests(unittest.TestCase):
    def test_primary_effect_and_reconciliation(self):
        totals = defaultdict(Counter)
        for kind, depths in h.oblique_draw.DEPTHS.items():
            for k, n in enumerate(depths, 1):
                name = kind if kind == "common" else ("unseen" if k == 1 else "related")
                row = Counter(n=n, phases=n * k)
                keys = {"all", kind, f"{kind}-{k}", name, f"{name}-{k}"}
                if kind == "missing":
                    row.update(TILT=1, TILT_gain=1, TILT_matches=k, TILT_hidden=1)
                for key in keys:
                    totals[key].update(row)
        h.check(totals, h.OBLIQUE, oblique=True)
        res = h.effect(totals, oblique=True)
        self.assertEqual(res, h.effect(totals, oblique=True))
        self.assertEqual((res["n"], res["gain"], res["loss"]), (480, 4, 0))
        self.assertEqual((res["method"], res["reference"]), ("TILT", "BANDS"))
        self.assertEqual(res["seed"], 20761231)
        self.assertAlmostEqual(res["p"], 0.125)
        totals["missing-1"]["n"] -= 1
        with self.assertRaisesRegex(ValueError, "stratum"):
            h.check(totals, h.OBLIQUE, oblique=True)

    def test_uses_the_registered_comparison(self):
        groups = ["missing", "related-missing-weak"]
        counts = Counter({"j-TILT": 1, "j-TILT-missing": 1, "j-BANDS": 0})
        job = ([5, 7], None, {"j-" + a: None for a in h.OBLIQUE})
        with patch.object(h.novelty, "evaluate", return_value=(groups, counts)) as evaluate:
            memberships, measures = h.paired(job, control="BANDS")
            evaluate.assert_called_once_with(job, baseline="j-BANDS")
        self.assertIn("missing-2", memberships)
        self.assertIn("hidden-weak", memberships)
        self.assertEqual(measures["TILT_gain"], 1)
        self.assertEqual(measures["BANDS_gain"], 0)

    def test_review_exports_without_hidden_labels(self):
        sid = h.oblique_draw.sid(0)
        base = dict(original=[3, 7], dev=22000, trials=1, model=None)
        proposal = dict(
            base,
            model=dict(parents=[7], dev=9600, penalty=10, cif="synthetic"),
            confirmation=dict(new=9600, old=20000, penalty=10, stressed=800, outside=280),
            ablation=dict(
                old=dict(position=0, raw_dev=13800, amplitude=0.5, delta=299, outside=150),
                new=dict(delta=300, outside=120),
            ),
            two_bands=dict(confirmation=80),
        )

        def put(root, filename, item):
            path = root / filename
            path.parent.mkdir(exist_ok=True)
            path.write_text(json.dumps([sid, item]) + "\n")

        with tempfile.TemporaryDirectory() as tmp, patch.object(h.oblique_draw, "SIZE", 1):
            root = Path(tmp)
            put(root, "rm-j.jsonl", dict(levels=[{}, dict(rows=[3, 7], dev=22000)]))
            put(root, "balance-j.jsonl", dict(original=[3, 7], balanced=[3, 7]))
            put(root, "bands-j/final.jsonl", base)
            put(root, "tilt-j/final.jsonl", proposal)

            def check(after):
                with patch.object(changes, "signatures", side_effect=[{sid: (1, 2)}, {sid: after}]):
                    return h.public_changes(root, ["TILT"])

            self.assertEqual(check((1, hashlib.sha256(b"synthetic").digest())), {"TILT": 1})
            with self.assertRaisesRegex(ValueError, "missing generated"):
                check((1, 3))
            with self.assertRaisesRegex(ValueError, "size"):
                check((1,))
            with self.assertRaisesRegex(ValueError, "multiple"):
                check((3, 3))
            put(root, "balance-j.jsonl", dict(original=[3, 7], balanced=[4, 7]))
            with self.assertRaisesRegex(ValueError, "protected"):
                check((1, 3))
            put(root, "bands-j/final.jsonl", proposal)
            with self.assertRaisesRegex(ValueError, "unchanged"):
                check((1, 3))
