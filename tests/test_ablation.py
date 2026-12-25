"""Check thresholds, fixed co-phases and the right to keep prior predictions."""

import importlib.util
import sqlite3
import unittest
from contextlib import closing
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np


@unittest.skipUnless(
    all(importlib.util.find_spec("pxrd_" + name) for name in ("cpu", "response", "rings")),
    "requires diffraction modules",
)
class AblationTests(unittest.TestCase):
    def test_thresholds(self):
        from pxrd.prototypes.ablation import selected, supported

        fit = SimpleNamespace(rows=(3, 8), amplitudes=[1.0, 0.1], dev=15000.0)
        strong = {"delta": 400.0, "outside": 211.0}
        edge = {"delta": 300.0, "outside": 120.0}
        self.assertIsNone(selected(fit, [strong, edge]))
        self.assertTrue(supported(edge))
        fit.amplitudes[1] = 0.0
        self.assertEqual(selected(fit, [strong, edge]), 1)
        fit.amplitudes[1] = 0.1
        for drop in (dict(edge, delta=299.999), dict(edge, outside=119.999)):
            self.assertEqual(selected(fit, [strong, drop]), 1)
            self.assertFalse(supported(drop))
        with self.assertRaisesRegex(ValueError, "removal report"):
            selected(fit, [strong])
        fit.rows = (3,)
        self.assertEqual(selected(fit, [strong]), 0)
        fit.dev = 8501 * 1.25
        self.assertIsNone(selected(fit, [strong]))

    def test_preserve_all_other_rows_and_coverage(self):
        from pxrd.prototypes.ablation import requests

        with closing(sqlite3.connect(":memory:")) as db:
            db.execute("create table systems (id integer,numbers blob)")
            for i, z in enumerate(([8, 11], [8, 17], [22], [13, 22]), 1):
                db.execute("insert into systems values (?,?)", (i, np.asarray(z, "<i4").tobytes()))
            elements = frozenset(("O", "Na", "Cl", "Ti", "Al"))
            parents, plans = requests(db, (3, 1, 0, 2), 1, elements)
            self.assertEqual(parents, (3, 0, 2))
            self.assertEqual(plans, [{"Cl"}, {"Cl", "O"}])
            self.assertEqual(requests(db, (1,), 0, {"O", "Cl"}), ((), [{"O", "Cl"}]))
            with self.assertRaisesRegex(ValueError, "incompatible"):
                requests(db, (0, 1), 0, {"O", "Na"})
            with self.assertRaisesRegex(ValueError, "unexpected"):
                requests(db, (0, 0), 0, elements)

    def test_fixed_public_gate_and_no_blind_removal(self):
        from pxrd.prototypes import ablation

        record = {"original": [4, 7], "dev": 13000.0, "model": None, "trials": 0}
        log = {"levels": [{}, {"rows": [4, 7], "dev": 13000.0}]}
        fit = SimpleNamespace(dev=13000.0, shape=ablation.Response(True, 0.09))
        with (
            patch.object(ablation.confirm, "setup", return_value=object()),
            patch.object(ablation.confirm, "incumbent", return_value=fit),
            patch.object(ablation, "weakest", return_value=None) as weak,
        ):
            out, counts = ablation.ablation(None, None, log, set(), record, generator=())
            self.assertIs(out, record)
            self.assertEqual(counts["reopened"], 1)
            weak.assert_called_once()
            fit.dev = 8501.0
            self.assertIs(
                ablation.ablation(None, None, log, set(), record, generator=())[0], record
            )
            weak.assert_called_once()
