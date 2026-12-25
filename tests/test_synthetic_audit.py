"""Exercise post hoc verification without challenge files or saved predictions."""

import itertools
import unittest
from collections import Counter
from unittest.mock import patch

from pymatgen.core import Lattice, Structure
from pymatgen.io.cif import CifWriter

from pxrd.coverage import distinct_match
from pxrd.prototypes import synthetic_audit as audit


class SyntheticAuditTests(unittest.TestCase):
    def test_permutations_against_bipartite_matching(self):
        for n in (1, 2, 3):
            for flags in itertools.product((False, True), repeat=n * n):
                matrix = [flags[j : j + n] for j in range(0, len(flags), n)]
                edges = [[j for j, value in enumerate(row) if value] for row in matrix]
                self.assertEqual(audit.perfect(matrix), distinct_match(edges))
        self.assertTrue(audit.perfect([[i + j == 3 for j in range(4)] for i in range(4)]))
        self.assertFalse(audit.perfect([[i == j % 3 for j in range(4)] for i in range(4)]))
        for matrix in [[], [[True, True]], [[True] * 5] * 5]:
            with self.assertRaises(ValueError):
                audit.perfect(matrix)

    def test_cif_roundtrip_and_multiplicity(self):
        crystals = [Structure(Lattice.cubic(4), [z], [[0, 0, 0]]) for z in ["Na", "Al", "Al", "Ag"]]
        cif = str(CifWriter(crystals[2]))
        with patch.object(audit, "get_structure", side_effect=lambda db, n: crystals[n - 1]):
            check = audit.judge(None)
            self.assertTrue(check([0, 1, 2, 3], ((3, 0, 1), cif)))
            self.assertFalse(check([0, 1, 2, 3], ((3, 1, 2), cif)))
            self.assertTrue(check([1, 0], ((0, 2), None)))
            self.assertFalse(check([1, 0], ((2,), None)))

    def test_reject_withheld_rows_in_witness_even_if_not_submitted(self):
        log = {
            "levels": [{"rows": [1], "dev": 20000}, {"rows": [2, 3], "dev": 11000}],
            "shortlist": [[], [[6, 7]]],
        }
        model = dict(parents=[6], witness=[6, 7], elements=["C"], dev=9000, cif="c")
        entry = dict(original=[1], dev=20000, model=model)
        self.assertEqual(audit.signature(entry, log, 4), ((6,), "c"))
        for row in (1, 6, 7):
            with self.assertRaisesRegex(ValueError, "withheld"):
                audit.signature(entry, log, row)

    def test_paired_gates_and_changed_counts(self):
        a, b = ((1,), None), ((), "generated")
        up = audit.counts(a, b, False, True)
        down = audit.counts(b, a, True, False)
        same = audit.counts(a, a, True, True)
        self.assertEqual((up["added"], down["removed"], same["changed"]), (1, 1, 0))
        self.assertTrue(audit.increased([same, up, same]))
        for rows in [[up, same, same], [same, up, down], [down, up, same]]:
            self.assertFalse(audit.increased(rows))
        with self.assertRaises(ValueError):
            audit.counts(a, a, True, False)
        left = {"all": Counter(up)}
        audit.check_tally(left, {"all": up})
        for invalid in [dict(up, changed=0), dict(up, n=True), dict(up, extra=0)]:
            with self.assertRaisesRegex(ValueError, "disagreement"):
                audit.check_tally(left, {"all": invalid})

    def test_pin_mismatch_stops_before_sources_or_truth(self):
        with (
            patch.object(audit, "plan"),
            patch.object(audit, "seal", return_value="x"),
            patch.object(audit, "digest") as read_hash,
            patch.object(audit, "open_bank") as db,
        ):
            with self.assertRaisesRegex(ValueError, "digest"):
                audit.audit("y")
            read_hash.assert_not_called()
            db.assert_not_called()
