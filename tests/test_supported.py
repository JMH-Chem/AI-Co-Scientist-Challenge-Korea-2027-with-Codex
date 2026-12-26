"""Supported public phases may change only under the stricter second comparison."""

import copy
import sqlite3
import unittest
from collections import Counter
from contextlib import closing
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from pxrd.prototypes import adequacy, supported
from pxrd.refit.flexible import Response


class SupportedTests(unittest.TestCase):
    def setUp(self):
        self.edge = dict(delta=300.0, outside=120.0)
        self.above = dict(delta=400.0, outside=215.0)
        self.fixed = SimpleNamespace(rows=(2, 4), dev=15000.0, active=True, amplitudes=[1.0, 0.02])
        self.good = [self.edge, self.above]
        self.log = {"levels": [{}, {"rows": [2, 4], "dev": 19000.0}]}
        self.base = dict(original=[2, 4], dev=19000.0, model=None)
        self.args = (None, None, self.log, {"C", "O"}, self.base)
        self.family = tuple(range(7))

    def test_require_every_phase_including_non_minimum(self):
        check = supported.all_supported
        self.assertTrue(check(self.fixed, self.good, original=True))
        self.assertFalse(
            check(self.fixed, [self.edge, dict(self.above, outside=119.99)], original=True)
        )
        self.fixed.amplitudes[0] = 1e-6
        self.assertFalse(check(self.fixed, self.good, original=True))
        self.fixed.amplitudes[0] = 1.0
        self.fixed.active = False
        self.assertFalse(check(self.fixed, self.good, original=False))
        with self.assertRaisesRegex(ValueError, "non-finite"):
            check(self.fixed, [self.edge, dict(self.above, delta=float("nan"))], original=True)
        with self.assertRaisesRegex(ValueError, "per phase"):
            check(self.fixed, [self.edge], original=False)

    def test_single_phase_is_disjoint_from_the_old_weak_rule(self):
        fit = SimpleNamespace(rows=(1,), dev=1.25 * 8501, active=True, amplitudes=[1.0])
        self.assertTrue(supported.all_supported(fit, [self.edge], original=True))
        fit.dev += 0.01
        self.assertFalse(supported.all_supported(fit, [self.edge], original=True))
        self.assertTrue(supported.all_supported(fit, [self.edge], original=False))

    def test_preserve_public_parent_order_and_all_elements(self):
        with closing(sqlite3.connect(":memory:")) as db:
            db.execute("create table systems (id integer, numbers blob)")
            for j, z in enumerate(([11, 8], [12], [8, 26]), 1):
                db.execute("insert into systems values (?,?)", (j, np.array(z, "<i4").tobytes()))
            rows = (1, 0, 2)
            plans = supported.requests(db, rows, {"O", "Mg", "Na", "Fe"})
            self.assertEqual(set(plans.values()), {0, 1, 2})
            for (parents, support), i in plans.items():
                self.assertEqual(parents, rows[:i] + rows[i + 1 :])
                self.assertEqual(support - {"O"}, [{"Mg"}, {"Na"}, {"Fe"}][i])
            with self.assertRaises(ValueError):
                supported.requests(db, (1, 2, 1), {"O", "Mg", "Na", "Fe"})

    def test_early_limits_and_number_of_libraries(self):
        with self.assertRaisesRegex(ValueError, "six"):
            supported.propose(*self.args, generator=self.family[:-1])
        with (
            patch.object(supported.confirm, "setup"),
            patch.object(supported.confirm, "incumbent") as refit,
            patch.object(supported.ablation, "fixed") as fixed,
        ):
            refit.return_value = SimpleNamespace(dev=8300, shape=Response(False, 0.1))
            old, stats = supported.propose(*self.args, generator=self.family)
            self.assertIs(old, self.base)
            self.assertEqual(stats, dict(flagged=1))
            fixed.assert_not_called()
            self.base["dev"] = self.log["levels"][1]["dev"] = adequacy.LIMIT
            self.assertIs(supported.propose(*self.args, generator=self.family)[0], self.base)
            self.assertEqual(refit.call_count, 1)

    def test_refit_checks_parents_even_for_the_winning_structure(self):
        model = dict(parents=[2], dev=8500, penalty=0, elements=["O"])
        comparison = dict(old=16500, new=8600, penalty=0, stressed=5200, outside=4200)
        proposal = dict(self.base, model=model, confirmation=comparison)
        refit = SimpleNamespace(dev=16500, shape=Response(False, 0.1))
        after = copy.copy(self.fixed)
        after.rows = (-1, 2)
        after.dev = 8600.0
        with (
            patch.object(supported.confirm, "setup"),
            patch.object(supported.confirm, "incumbent", return_value=refit),
            patch.object(supported.ablation, "fixed", return_value=(self.fixed, self.good)),
            patch.object(supported, "requests", return_value={((2,), frozenset({"O"})): 1}),
            patch.object(supported, "Spectrum"),
            patch.object(supported.joint, "challengers", return_value=[proposal]),
            patch.object(supported.window, "propose", return_value=(proposal, Counter())),
            patch.object(supported.bands, "wide_check", return_value=500) as outside,
            patch.object(supported.confirm, "indexed", return_value=after),
            patch.object(supported.ablation, "measure") as measure,
        ):

            def evaluate():
                return supported.propose(*self.args, generator=self.family)[0]

            measure.side_effect = [self.above, dict(self.edge, outside=20)]
            self.assertIs(evaluate(), self.base)
            measure.side_effect = self.good
            answer = evaluate()
            self.assertEqual(answer["supported"]["position"], 1)
            self.assertEqual(answer["supported"]["after"], self.good)
            outside.return_value = None
            self.assertIs(evaluate(), self.base)
            comparison["new"] = adequacy.LIMIT + 1
            outside.reset_mock()
            self.assertIs(evaluate(), self.base)
            outside.assert_not_called()
