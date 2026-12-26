"""The new exposure strata must remain disjoint from each other and old formulas."""

import json
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from unittest.mock import patch

import numpy as np

from pxrd.refit import holdout_draw as draw
from pxrd.refit import novelty, transfer
from pxrd.refit.lineup import digest


def draw_cases():
    source = dict(
        common=range(transfer.START, transfer.START + 1440),
        related=range(novelty.PREFIX, novelty.PREFIX + 480),
        unseen=range(novelty.PREFIX + 480, novelty.PREFIX + 960),
    )
    return draw.layout(source, np.random.default_rng(draw.SEED))


class HeldOutDrawTests(unittest.TestCase):
    def test_canonical_sizes_and_determinism(self):
        cases, labels = draw_cases()
        self.assertEqual((cases, labels), draw_cases())
        self.assertEqual(Counter(labels), {"common": 240, "related": 480, "unseen": 480})
        self.assertEqual(Counter(map(len, cases)), {1: 600, 2: 200, 3: 200, 4: 200})
        self.assertEqual(len(set().union(*cases)), 2400)
        self.assertEqual(len({draw.sid(i) for i in range(len(cases))}), 1200)

    def test_reused_and_misassigned_rows(self):
        cases, labels = draw_cases()
        singleton = [
            i
            for i, (case, label) in enumerate(zip(cases, labels))
            if len(case) == 1 and label == "related"
        ]
        i, j = singleton[:2]
        with self.assertRaisesRegex(ValueError, "incomplete"):
            draw.validate(cases[:-1], labels[:-1])
        cases[i] = cases[j]
        with self.assertRaisesRegex(ValueError, "duplicate"):
            draw.validate(cases, labels)
        cases[i] = [transfer.START]
        with self.assertRaisesRegex(ValueError, "unavailable"):
            draw.validate(cases, labels)

    def test_exclusion_uses_only_public_rows_and_rejects_overlap(self):
        with (
            tempfile.TemporaryDirectory() as temp,
            patch.object(draw.extra_draw, "exclude", return_value=({"A"}, None)),
            patch.object(draw.extra_draw, "ROWS", 3),
            patch.object(draw, "PRIOR", 4),
            patch.object(draw.feature_draw, "record", side_effect=lambda db, i: (db[i],)),
        ):
            path = Path(temp) / "cases.json"
            path.write_text(json.dumps([[1, 2], [1, 2, 3]]))
            pin = digest(path)
            self.assertEqual(draw.exclusion("ABCD", path, pin), set("ABCD"))
            for db in ("ABAC", "ABBC"):
                with self.assertRaisesRegex(ValueError, "duplicate"):
                    draw.exclusion(db, path, pin)
            with self.assertRaisesRegex(ValueError, "source"):
                draw.exclusion("ABCD", path, "0" * 64)
