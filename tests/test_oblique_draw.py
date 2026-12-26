"""Monoclinic omissions use fresh formulas without changing the unrestricted draw."""

import json
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from unittest.mock import MagicMock, patch

import numpy as np

from pxrd.refit import novelty, transfer
from pxrd.refit import oblique_draw as draw
from pxrd.refit.lineup import digest


class ObliqueDrawTests(unittest.TestCase):
    def test_fixed_counts_and_unfixed_composition_mix(self):
        common = {transfer.START + i: "common" for i in range(720)}
        hidden = {novelty.PREFIX + i: "related" if i < 7 else "unseen" for i in range(480)}
        result = draw.layout(common | hidden, np.random.default_rng(draw.SEED))
        cases, labels = result
        self.assertEqual(draw.layout(common | hidden, np.random.default_rng(draw.SEED)), result)
        self.assertEqual(len(set().union(*cases)), 1200)
        self.assertEqual(Counter(labels), dict(common=120, related=7, unseen=473))
        self.assertEqual(Counter(map(len, cases)), {1: 300, 2: 100, 3: 100, 4: 100})
        for case, label in zip(cases, labels, strict=True):
            if label != "common":
                self.assertEqual([hidden[i] for i in case if i in hidden], [label])
        labels[labels.index("unseen")] = "common"
        with self.assertRaisesRegex(ValueError, "unavailable"):
            draw.validate(cases, labels)

    def test_public_row_exclusion(self):
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(draw.prior, "PRIOR", 1),
            patch.object(draw.prior, "NROWS", 2),
            patch.object(draw.prior, "SIZE", 1),
            patch.object(draw, "PREVIOUS", 3),
            patch.object(draw.feature_draw, "record", side_effect=lambda db, i: (db[i],)),
        ):
            path = Path(tmp) / "cases.json"
            path.write_text(json.dumps([[1, 2]]))
            pin = digest(path)
            self.assertEqual(draw.exclude("xyz", {"x"}, path, pin), set("xyz"))
            with self.assertRaisesRegex(ValueError, "duplicate"):
                draw.exclude("xyy", {"x"}, path, pin)
            with self.assertRaisesRegex(ValueError, "unexpected"):
                draw.exclude("xyz", {"x"}, path, "0" * 64)

    def test_one_cap_across_both_missing_types(self):
        rows = [
            (4, "x", "a", {"Si"}, (3, ()), "related"),
            (5, "x", "b", {"H"}, (3, ()), "unseen"),
            (6, "x", "c", {"O"}, (15, ()), "unseen"),
        ]
        with (
            patch.object(draw, "NEEDED", (1, 2)),
            patch.object(novelty, "CAP", 1),
            patch.object(
                novelty,
                "available",
                side_effect=[
                    [(1, "y", "x", {"C"}, (195, ()), "common")],
                    rows,
                ],
            ),
        ):
            symbols, labels = draw.catalogue(None, None, None, set(), None)
            self.assertEqual(set(symbols), {1, 4, 6})
            self.assertEqual(labels[6], "unseen")

    def test_system_boundaries_are_for_missing_pool_only(self):
        db = MagicMock()
        db.execute.return_value.fetchone.return_value = (
            novelty.xbank.CORE[0],
            "Si",
            np.array([14], "<i4").tobytes(),
            b"",
            b"",
        )
        spans = np.ones(5, dtype=[("size", "i4")])
        with (
            patch.object(novelty, "PREFIX", 0),
            patch.object(novelty, "partition", return_value=6),
            patch.object(novelty, "reduced", return_value="Si"),
            patch.object(novelty, "classify", return_value="unseen"),
            patch.object(
                novelty,
                "prototype",
                side_effect=[(g, ()) for g in (2, 3, 15, 16, 3, 2, 3, 15, 16, 3)],
            ),
        ):

            def retrieve(flag):
                return list(
                    novelty.available(
                        db,
                        db,
                        spans,
                        set(),
                        np.random.default_rng(1),
                        missing=True,
                        monoclinic=flag,
                    )
                )

            self.assertEqual([r[4][0] for r in retrieve(True)], [3, 15, 3])
            self.assertEqual([r[4][0] for r in retrieve(False)], [2, 3, 15, 16, 3])
