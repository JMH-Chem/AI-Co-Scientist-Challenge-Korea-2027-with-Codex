"""Verify broad diffraction support, the comparison fits and the ceiling control."""

import copy
import unittest
from collections import Counter
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from pxrd.prototypes import adequacy, bands, joint, window
from pxrd.refit.flexible import Response


class BandTests(unittest.TestCase):
    def setUp(self):
        self.level = dict(rows=[1], dev=22000)
        self.log = dict(levels=[self.level])
        self.model = dict(parents=[], elements=["Ge"], dev=12300, cif="a")
        self.base = dict(original=[1], dev=22000, model=self.model, trials=12)
        self.proof = dict(new=9600, old=20000, penalty=10, stressed=800, outside=280)
        self.replaced = dict(self.proof, old=13100)
        self.trial = dict(
            self.base,
            model=dict(self.model, dev=9600, penalty=10, cif="b"),
            confirmation=self.proof,
        )
        self.final = dict(
            self.trial,
            replacement=self.replaced,
            two_bands=dict(confirmation=80, replacement=90),
        )

    def test_same_winner_or_fallback_and_penalty_at_ceiling(self):
        yes = copy.deepcopy(self.final)
        for key in ("confirmation", "replacement"):
            yes[key]["new"] = adequacy.LIMIT - 10
        self.assertTrue(bands.validate(self.log, self.base, yes))
        self.assertFalse(bands.validate(self.log, self.base, self.final))
        entries = {"yes": yes, "no": self.final, "unchanged": self.base}
        baseline = dict.fromkeys(entries, self.base)
        logs = dict.fromkeys(entries, self.log)
        result = bands.control(logs, baseline, entries)
        self.assertIs(result["yes"], yes)
        self.assertIs(result["no"], self.base)
        self.assertIs(result["unchanged"], self.base)
        with self.assertRaisesRegex(ValueError, "inconsistent"):
            bands.control(logs, baseline, dict(reversed(entries.items())))

    def test_both_references_require_two_independent_intervals(self):
        for key in ("confirmation", "replacement"):
            for value in [50, 281, float("nan")]:
                bad = copy.deepcopy(self.final)
                bad["two_bands"][key] = value
                with self.assertRaisesRegex(ValueError, "two intervals"):
                    bands.validate(self.log, self.base, bad)
        for key, value in [("stressed", 130), ("old", 10300), ("penalty", 11), ("new", 9800)]:
            bad = copy.deepcopy(self.final)
            bad["replacement"][key] = value
            with self.assertRaisesRegex(ValueError, "generated-phase"):
                bands.validate(self.log, self.base, bad)

    def test_two_lines_do_not_suffice_even_if_one_band_would_pass(self):
        x = np.zeros(8501)
        x[[1000, 3000]] = [700, 400]
        self.assertEqual(window.outside(x), (1100, 400))
        self.assertEqual(window.outside(x, pair=True), (1100, 0))
        x[5320] = 55
        self.assertEqual(window.outside(x, pair=True), (1155, 55))

    def test_default_path_still_preserves_candidate_above_ceiling(self):
        fit = SimpleNamespace(active=True, dev=13100, shape=Response(False, 0.07))
        scan = SimpleNamespace(y=None, db=None)
        with (
            patch.object(bands.confirm, "setup", return_value=scan),
            patch.object(bands.confirm, "indexed", return_value=fit),
            patch.object(bands.confirm, "incumbent"),
            patch.object(joint, "Spectrum"),
            patch.object(joint, "challengers", return_value=["a"]),
            patch.object(window, "propose", return_value=(self.trial, Counter())),
            patch.object(window, "evidence") as verify,
        ):
            args = None, None, self.log, {"Ge"}, self.base
            self.assertIs(joint.reindex(*args, generator=())[0], self.base)
            verify.assert_not_called()
            wide = dict(self.replaced, outside=90)
            other = dict(self.proof, outside=80)
            for values in [[None], [self.replaced, None], [self.replaced, wide, None]]:
                verify.side_effect = values
                out, _ = joint.reindex(*args, generator=(), test_bands=True)
                self.assertIs(out, self.base)
            verify.side_effect = [self.replaced, wide, other]
            out, counts = joint.reindex(*args, generator=(), test_bands=True)
            self.assertEqual(out, self.final)
            self.assertEqual(counts["over_limit"], 1)
            self.assertEqual(counts["replaced"], 1)
            verify.side_effect = [self.replaced, wide, dict(other, new=9500)]
            with self.assertRaisesRegex(ValueError, "underlying fit"):
                joint.reindex(*args, generator=(), test_bands=True)
            with self.assertRaisesRegex(ValueError, "experimental"):
                joint.reindex(*args, generator=(), test_bands=True, integrate=True)
