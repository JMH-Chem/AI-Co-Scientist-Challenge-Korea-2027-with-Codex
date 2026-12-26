"""Only the Poisson observations may differ within a two-count pair."""

import json
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from unittest.mock import patch

import numpy as np

from pxrd.refit import counting_draw as draw
from pxrd.refit import holdout_draw, independent, novelty, regimes_draw, transfer
from pxrd.refit.lineup import digest


def mixtures():
    catalogue = dict(
        common=range(transfer.START, transfer.START + 720),
        related=range(novelty.PREFIX, novelty.PREFIX + 240),
        unseen=range(novelty.PREFIX + 240, novelty.PREFIX + 480),
    )
    return holdout_draw.layout(catalogue, np.random.default_rng(draw.SEED), half=True)


class CountingTests(unittest.TestCase):
    def test_new_panel_counts_each_pair_only_once(self):
        cases, _ = mixtures()
        order = draw.order()
        assigned = [cases[j] for j, _ in order]
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(regimes_draw.feature_draw, "record", side_effect=lambda db, i: (i,)),
        ):
            path = Path(tmp, "cases.json")
            path.write_text(json.dumps(assigned))
            used = set(range(draw.PREVIOUS))
            excluded = regimes_draw.exclude(None, used, path, digest(path))
            self.assertEqual(len(excluded), 55612)
            self.assertEqual(len(used), 54412)
            self.assertEqual(len({regimes_draw.sid(i) for i in range(600)}), 600)
            with self.assertRaisesRegex(ValueError, "overlapping"):
                regimes_draw.exclude(None, (used - {0}) | {assigned[0][0]}, path, digest(path))
            with self.assertRaisesRegex(ValueError, "source list"):
                regimes_draw.exclude(None, used, path, "wrong")
            assigned[0] = [1]
            path.write_text(json.dumps(assigned))
            with self.assertRaisesRegex(ValueError, "different rows"):
                regimes_draw.exclude(None, used, path, digest(path))

    def test_full_and_half_use_different_sizes(self):
        cases, labels = mixtures()
        self.assertEqual(Counter(labels), {"common": 120, "related": 240, "unseen": 240})
        self.assertEqual(len(set().union(*cases)), 1200)
        self.assertEqual(Counter(map(len, cases)), {1: 300, 2: 100, 3: 100, 4: 100})
        with self.assertRaises(ValueError):
            holdout_draw.validate(cases, labels)

    def test_exposure_order_and_label_alignment(self):
        cases, labels = mixtures()
        pairs = [list(v) for v in draw.order()]
        rows = [cases[j] for j, _ in pairs]
        marks = [(labels[j], [1.0] * len(cases[j])) for j, _ in pairs]
        indices = draw.match_pairs(rows, marks, pairs)
        for j, (lo, hi) in enumerate(indices):
            self.assertEqual((pairs[lo], pairs[hi]), ([j, 400], [j, 6400]))
        self.assertEqual(len(set().union(*indices)), 1200)
        self.assertEqual(len(set(draw.sid(i) for i in range(1200))), 1200)
        with self.assertRaisesRegex(ValueError, "order"):
            draw.match_pairs(rows, marks, pairs[::-1])
        lo, hi = indices[0]
        marks[hi] = ("different", marks[lo][1])
        with self.assertRaisesRegex(ValueError, "different source"):
            draw.match_pairs(rows, marks, pairs)

    def test_sample_uses_one_mean_and_two_independent_streams(self):
        mean = np.linspace(0.07, 1.13, 8501)
        settings = {"width": 0.09, "height": [1, 0.06]}
        with patch.object(independent, "expectation", return_value=(mean, settings)) as signal:
            a = draw.sample((19, [1, 2]))
            signal.assert_called_once()
            b = draw.sample((19, [1, 2]))
        self.assertFalse(np.array_equal(a[0][0], a[1][0]))
        for (profile, data), (again, record), count in zip(a, b, draw.COUNTS, strict=True):
            origin = np.random.default_rng([20770431, 19, count]).poisson(mean * count)
            self.assertTrue(np.array_equal(profile, (origin / origin.max()).astype("f")))
            self.assertTrue(np.array_equal(profile, again))
            self.assertEqual(data, dict(settings, counts=count))
            self.assertEqual(data, record)
        with patch.object(independent, "expectation", return_value=(mean * 0.0, settings)):
            with self.assertRaisesRegex(ValueError, "empty"):
                draw.sample((19, [1, 2]))

    def test_exclude_anonymous_formulas(self):
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(draw.oblique_draw, "SIZE", 2),
            patch.object(draw.oblique_draw, "NEEDED", (2, 1)),
            patch.object(draw.oblique_draw, "PREVIOUS", 2),
            patch.object(draw, "PREVIOUS", 5),
            patch.object(draw.feature_draw, "record", side_effect=lambda db, i: (db[i],)),
        ):
            path = Path(tmp) / "cases.json"
            path.write_text(json.dumps([[0], [1, 2]]))
            used = set("DE")
            self.assertEqual(draw.exclude("ABC", used, path, digest(path)), set("ABCDE"))
            for invalid in ("DBA", "ABB"):
                with self.assertRaises(ValueError):
                    draw.exclude(invalid, used, path, digest(path))
            with self.assertRaises(ValueError):
                draw.exclude("ABC", used, path, "0" * 64)
