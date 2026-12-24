"""Checks for public-only, leave-one-observation-out scoring."""

import importlib.util
import sqlite3
import unittest
from collections import Counter


def first(a, b):
    return dict(original=a, balanced=a, groups=[a, b], peers=[[0], [1]], base=[0.0, -0.1])


@unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "requires CPU diffraction library")
class EmpiricalPrior(unittest.TestCase):
    def test_catalogue_classes(self):
        from pxrd.refit.density import category, inventory

        db = sqlite3.connect(":memory:")
        db.execute("create table systems(source text,numbers blob)")
        db.executemany(
            "insert into systems values (?, ?)",
            [
                ("nomad_xml", bytes(16)),
                ("aflow1", bytes(12)),
                ("alex09", bytes(20)),
                ("pbe51", bytes(20)),
            ],
        )
        try:
            self.assertEqual(inventory(db), {("aflow", 2): 2, ("alex", 3): 1, ("alex_more", 3): 1})
        finally:
            db.close()
        with self.assertRaises(ValueError):
            category("unknown", 0)

    def test_removes_entire_query(self):
        from pxrd.refit.density import predict

        # With one query there is no evidence for either category. Including
        # either of its phases could change the near tie.
        a = {"one": first([10, 11], [20, 21])}
        b = dict(predict(a, lambda row: row // 10, Counter({1: 100, 2: 1})))
        self.assertEqual(b["one"]["density"], [10, 11])

    def test_permutation_and_self_exclusion(self):
        from pxrd.refit.density import predict

        cases = {"a": first([1], [2])}
        for i in range(40):
            cases[str(i)] = dict(original=[2], balanced=[2], groups=[[2]])
        population = Counter({1: 1, 2: 1})

        def pick(seq):
            return dict(predict(seq, lambda r: r, population))

        self.assertEqual(pick(cases)["a"]["density"], [2])
        self.assertEqual(pick(cases), pick(dict(reversed(cases.items()))))
        self.assertEqual(cases["a"]["balanced"], [1])

    def test_guardrails(self):
        from pxrd.refit.density import adjustment, predict

        c = Counter({1: 8, 2: 2})
        bias = adjustment(Counter({2: 10**5}), c)
        self.assertTrue(max(map(abs, bias.values())) <= 1.5)
        with self.assertRaises(ValueError):
            adjustment(Counter({1: -1}), c)
        with self.assertRaises(ValueError):
            list(predict({"a": first([1], [1, 2])}, lambda r: r, c))
        with self.assertRaises(ValueError):
            list(predict({"a": dict(first([1], [2]), balanced=[2])}, lambda r: r, c))


if __name__ == "__main__":
    unittest.main()
