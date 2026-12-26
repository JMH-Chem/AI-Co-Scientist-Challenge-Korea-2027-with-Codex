"""Keep the old large-residual experiment disjoint from FINE."""

import copy
import unittest
from collections import Counter
from types import SimpleNamespace
from unittest.mock import patch

from pxrd.prototypes import adequacy, bands, joint, window
from pxrd.refit.flexible import Response


class FineTests(unittest.TestCase):
    def setUp(self):
        self.log = {"levels": [{"rows": [2], "dev": 20000}]}
        original = dict(parents=[], dev=adequacy.LIMIT - 10, penalty=10, elements=["C"])
        self.base = dict(original=[2], dev=20000, model=original, trials=1)
        proposal = dict(original, dev=8500)
        self.report = dict(old=16900, new=8500, penalty=10, stressed=800, outside=180)
        self.new = dict(self.base, model=proposal, confirmation=self.report)
        self.proof = dict(self.report, old=adequacy.LIMIT)
        self.candidate = dict(
            self.new,
            replacement=self.proof,
            two_bands=dict(confirmation=100, replacement=100),
        )
        self.kw = dict(generator=tuple(range(6)), test_bands=True, fine=True)
        self.args = (None, None, self.log, {"C"}, self.base)

    def test_starting_and_refitted_ceiling_are_separate(self):
        self.assertTrue(bands.validate(self.log, self.base, self.candidate, fine=True))
        with self.assertRaisesRegex(ValueError, "starting fit"):
            bands.validate(self.log, self.base, self.candidate)
        for key, value in (("old", adequacy.LIMIT + 0.001), ("new", 8100)):
            bad = copy.deepcopy(self.candidate)
            bad["replacement"][key] = value
            with self.assertRaises(ValueError):
                bands.validate(self.log, self.base, bad, fine=True)
        self.base["model"]["penalty"] += 0.01
        with self.assertRaisesRegex(ValueError, "starting fit"):
            bands.validate(self.log, self.base, self.candidate, fine=True)

    def test_require_both_comparisons_and_six_fixed_libraries(self):
        for override in [dict(wide=True), dict(generator=()), dict(test_bands=False)]:
            with self.assertRaisesRegex(ValueError, "FINE"):
                joint.reindex(*self.args, **(self.kw | override))
        with patch.object(joint.confirm, "setup") as setup:
            self.assertIs(joint.reindex(*self.args, generator=())[0], self.base)
            self.base["model"]["penalty"] += 1
            self.assertIs(joint.reindex(*self.args, **self.kw)[0], self.base)
            self.base["model"] = None
            self.assertIs(joint.reindex(*self.args, **self.kw)[0], self.base)
            setup.assert_not_called()

    def test_reopen_only_adequate_and_active_instrument_fit(self):
        fit = SimpleNamespace(active=True, dev=8400, shape=Response(False, 0.1))
        scan = SimpleNamespace(y=None, db=None)
        with (
            patch.object(joint.confirm, "setup", return_value=scan),
            patch.object(joint.confirm, "indexed", return_value=fit),
            patch.object(joint.confirm, "incumbent"),
            patch.object(joint, "Spectrum"),
            patch.object(joint, "challengers", return_value=[self.new]) as found,
            patch.object(window, "propose", return_value=(self.new, Counter())),
            patch.object(window, "evidence") as check,
        ):
            fit.active = False
            self.assertIs(joint.reindex(*self.args, **self.kw)[0], self.base)
            fit.active, fit.dev = True, 9800
            self.assertIs(joint.reindex(*self.args, **self.kw)[0], self.base)
            found.assert_not_called()
            fit.dev = adequacy.LIMIT - joint.prior(fit.shape)
            check.side_effect = [
                self.proof,
                dict(self.proof, outside=100),
                dict(self.report, outside=100),
            ]
            result, stats = joint.reindex(*self.args, **self.kw)
            self.assertEqual(result, self.candidate)
            self.assertEqual(stats["under_limit"], 1)
            self.assertEqual(stats["replaced"], 1)
