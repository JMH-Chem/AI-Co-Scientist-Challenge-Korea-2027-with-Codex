"""Public IDs for XML recovery must correspond to the missing OPTIMADE section."""

import unittest

from pxrd.lattice.secondpos import missing


def row(k, step="relax2", ok=False):
    meta = {"mainfile": "LIB2/example/vasprun.xml." + step}
    if ok:
        meta["optimade"] = {"nsites": 2}
    return {"entry_id": k, "archive": {"metadata": meta}}


class MissingTest(unittest.TestCase):
    def test_limited_to_list(self):
        a, b, c = (s * 28 for s in "abc")
        self.assertEqual(missing([row(c), row(a), row(b, ok=True)], [a, b]), [a])
        self.assertEqual(missing([row(c), row(b, ok=True)], [b]), [])
        for filename in ["relax2.bz2", "relax2.xz"]:
            self.assertEqual(missing([row(b, filename, ok=True)], [b]), [])
            with self.assertRaises(ValueError):
                missing([row(b, filename)], [b])

    def test_reject_incomplete_or_inconsistent(self):
        a = "A" * 28
        for rows, keys in [
            ([row(a)], [a, a]),
            ([row(a), row(a)], [a]),
            ([row(a, "relax1")], [a]),
            ([row(a, "relax1.xz", ok=True)], [a]),
            ([], [a]),
            ([row(a)], []),
            ([row(a)], ["../bad"]),
        ]:
            with self.assertRaises(ValueError):
                missing(rows, keys)
