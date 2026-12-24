"""Test the range plan and the separation of alternative MP calculations."""

import unittest
from collections import Counter

from pxrd.expand import alternates, mp_relax
from pxrd.library import masks


def cell(a=4.0):
    return {
        "lattice": {"matrix": [[a, 0, 0], [0, a, 0], [0, 0, a]], "volume": a**3},
        "sites": [{"species": [{"element": "Fe", "occu": 1}], "abc": [0, 0, 0]}],
    }


def example():
    return {
        "material_id": "example",
        "builder_meta": {"license": "BY-C"},
        "deprecated": False,
        "initial_structures": [cell(3.9)],
        "structure": cell(3.95),
        "entries": {
            "GGA": {"structure": cell()},
            "PBESol": {"structure": cell()},
            "R2SCAN": {"structure": cell(4.1)},
            "HSE": None,
        },
    }


class AlternativesTest(unittest.TestCase):
    def test_projection(self):
        self.assertEqual(len(mp_relax.COLUMNS), 33)
        self.assertNotIn("initial_structures", str(mp_relax.COLUMNS))
        self.assertEqual(
            mp_relax.merge_ranges([(18, 20), (4, 8), (10, 14)], 2), [(4, 14), (18, 20)]
        )
        for plan in [[(4, 7), (6, 11)], [(0, 4)], [(4, 4)]]:
            with self.assertRaises(ValueError):
                mp_relax.merge_ranges(plan)

    def test_license(self):
        a = example()
        rows = [
            dict(a, deprecated=True),
            dict(a, builder_meta={"license": "BY-NC"}),
            dict(a, builder_meta={}),
            dict(a, deprecated=None),
            a,
        ]
        counts = Counter()
        self.assertEqual(
            [kind for kind, *_ in alternates.select(rows, counts)], ["GGA", "PBESol", "R2SCAN"]
        )
        self.assertEqual(
            (counts["current_by_c"], counts["other_license"], counts["deprecated"]), (1, 2, 2)
        )

    def test_duplicates(self):
        counts = Counter()
        allowed = masks([["Fe"]])
        new = set()
        rows = list(alternates.candidates([example()], counts, allowed, set(), new))
        self.assertEqual([r[0] for r in rows], ["example-GGA", "example-R2SCAN"])
        self.assertEqual(counts["repeated"], 1)
        self.assertFalse(list(alternates.candidates([example()], counts, allowed, new, set())))
        self.assertEqual(counts["in_summary"], 3)
        self.assertFalse(
            list(alternates.candidates([example()], counts, masks([["O"]]), set(), set()))
        )

    def test_validation(self):
        data = example()
        data["entries"]["GGA"]["structure"]["lattice"]["volume"] = 9
        with self.assertRaises(ValueError):
            list(alternates.candidates([data], Counter(), masks([["Fe"]]), set(), set()))
