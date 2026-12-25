"""Verify strict missing-structure checks without competition files."""

import sqlite3
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

import numpy as np

from pxrd.refit import novelty as study
from pxrd.refit import transfer


class NoveltyTests(unittest.TestCase):
    def make_draw(self):
        rows = dict(
            common=range(transfer.START, transfer.START + 22),
            related=range(study.PREFIX, study.PREFIX + 4),
            unseen=range(study.PREFIX + 4, study.PREFIX + 8),
        )
        return study.layout(rows, np.random.default_rng(15), 1)

    def test_roles_and_layout(self):
        cases, labels = self.make_draw()
        self.assertEqual((cases, labels), self.make_draw())
        study.validate(cases, labels, study.PREFIX + 8, 1)
        for label in study.GROUPS:
            self.assertCountEqual(
                [len(c) for c, k in zip(cases, labels, strict=True) if k == label], [1, 2, 3, 4]
            )
        swapped = ["common" if x == "related" else x for x in labels]
        with self.assertRaises(ValueError):
            study.validate(cases, swapped, study.PREFIX + 8, 1)
        with self.assertRaises(ValueError):
            study.validate(cases, labels, study.PREFIX + 7, 1)
        cases[0] = cases[1]
        with self.assertRaises(ValueError):
            study.validate(cases, labels, study.PREFIX + 8, 1)

    def test_structure_absence_requires_exhaustion_without_failures(self):
        j, x = sqlite3.connect(":memory:"), sqlite3.connect(":memory:")
        for db in (j, x):
            self.addCleanup(db.close)
            db.execute("create table systems(id integer,formula blob)")

        def add(db, start, count):
            db.executemany(
                "insert into systems values (?,?)", [(k, b"f") for k in range(start, start + count)]
            )

        matcher = Mock()

        def classify():
            return study.classify(j, x, b"f", study.PREFIX + 1, matcher)

        add(x, study.PREFIX + 1, 1)
        self.assertEqual(classify(), "unseen")
        add(j, 1, 1)
        self.assertIsNone(classify())
        add(x, 1, 2)
        with patch.object(study, "structure", side_effect=lambda db, key: key):
            matcher.fit.return_value = False
            self.assertEqual(classify(), "related")
            self.assertEqual(matcher.fit.call_count, 3)
            matcher.fit.side_effect = [False, False, True]
            self.assertIsNone(classify())
            matcher.fit.side_effect = ValueError("cannot compare")
            self.assertIsNone(classify())
            matcher.fit.side_effect = None
            add(j, 2, study.CATALOGUE_LIMIT)
            self.assertIsNone(classify())

    def test_marker_distinguishes_the_missing_phase(self):
        rows = [transfer.START, study.PREFIX]
        groups, column = study.groups_for(rows, ("related", [1.0, 0.03]))
        self.assertIn("related-missing-weak", groups)
        self.assertEqual(column, 1)
        groups, _ = study.groups_for(rows, ("related", [0.03, 1.0]))
        self.assertNotIn("related-missing-weak", groups)
        self.assertIn("related-weak", groups)
        with self.assertRaises(ValueError):
            study.groups_for(rows, ("related", [1.0]))

    def test_public_j_hit_on_a_missing_structure_aborts_scoring(self):
        rows = [transfer.START, study.PREFIX]
        marker = ("unseen", [1, 0.1])
        variants = {"j-WINDOW": (None, [transfer.START]), "j-RECONSIDER": (None, rows[::-1])}
        with (
            patch.object(study.audit, "parse", side_effect=lambda r: r - 1),
            patch.object(transfer, "submitted", side_effect=lambda _, r: r),
            patch.object(study.partial, "match", side_effect=lambda a, b: a == b),
        ):
            groups, counts = study.evaluate((rows, marker, variants))
            self.assertIn("missing", groups)
            self.assertEqual(counts["j-RECONSIDER-gain"], 1)
            self.assertEqual(counts["j-RECONSIDER-missing"], 1)
            self.assertEqual(counts["j-WINDOW-missing"], 0)
            variants["j-FB"] = (None, [study.PREFIX])
            with self.assertRaises(ValueError):
                study.evaluate((rows, marker, variants))

    def test_changed_exclusions_block_selection(self):
        with tempfile.TemporaryDirectory() as name:
            directory = Path(name)
            for path in study.MANIFESTS:
                dest = directory / path
                dest.parent.mkdir(exist_ok=True, parents=True)
                dest.write_text("[[1]]")
            with (
                patch.object(transfer, "validate"),
                self.assertRaisesRegex(ValueError, "unregistered"),
            ):
                study.previous_formulas(directory, None)
            self.assertEqual(len(study.MANIFESTS), 15)

    def test_cases_are_bound_to_the_input_location(self):
        with tempfile.TemporaryDirectory() as name:
            folder = Path(name)
            (folder / "inputs").mkdir()
            (folder / "j/pxrd-challenge/inputs").mkdir(parents=True)
            with self.assertRaises(ValueError):
                list(transfer.comparison_jobs(folder, [[1]], [False], ["id"], {"j": ["P"]}))
            with self.assertRaises(ValueError):
                list(transfer.comparison_jobs(folder, [[1], [2]], [True, False], ["id", "id"], {}))
