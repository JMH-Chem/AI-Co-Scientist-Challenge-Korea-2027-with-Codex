"""Check that post-scoring signal diagnostics reconcile with the public audit."""

import unittest
from collections import Counter

from pxrd.refit.error_groups import CATEGORIES, cases, quality, reconcile


class DiagnosticTest(unittest.TestCase):
    def test_quality(self):
        q = {"rows": [2, 3], "height": [1, 0.04], "drop": [1e5, 100], "dev": 8501}
        r = quality({"counts": 165, "contrast": {}}, q)
        self.assertEqual((r["sparse_counts"], r["contrast"], r["changed_cell"]), (1, 1, 0))
        self.assertEqual((r["weak"], r["decent"], r["poor"], r["height_low"]), (1, 1, 0, 1))
        r = quality({"counts": 400}, dict(q, shifted=0, dev=11500, height=[1, 0.3]))
        self.assertEqual((r["decent"], r["poor"], r["height_low"], r["changed_cell"]), (0, 1, 0, 1))

    def test_accounting(self):
        stats = {key: Counter() for key in (*CATEGORIES, "replacement_loss")}
        stats["absent"].update(total=5, one_unavailable=3, multiple_unavailable=1, conflict=1)
        expected = {"absent": 5}
        reconcile(stats, expected)
        with self.assertRaises(ValueError):
            reconcile(stats, {"absent": 4})
        stats["absent"]["conflict"] = 0
        with self.assertRaises(ValueError):
            reconcile(stats, expected)

    def test_cases(self):
        target = {"a": ["x.cif"]}
        fits = {"a": {"shortlist": [[[4]]]}}
        picks = {"a": ["cifs/union_5.cif"]}
        flags = {"a": False}
        proposed = {"a": ["cifs/indexed_1.cif"]}
        tasks = list(cases(target, fits, picks, flags, proposed, {"a": True}))
        self.assertEqual(len(tasks), 1)
        self.assertTrue(tasks[0][-1])
        with self.assertRaises(ValueError):
            list(cases(target, fits, picks, flags, picks, {"a": True}))
        with self.assertRaises(ValueError):
            list(cases(target, {"a": {"shortlist": [[]]}}, picks, flags, picks, flags))
