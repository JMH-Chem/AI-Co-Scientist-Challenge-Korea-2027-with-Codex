"""Synthetic failure categories must be mutually exclusive and label-free at export."""

import unittest

from pymatgen.core import Lattice, Structure
from pymatgen.io.cif import CifWriter

from pxrd.prototypes import remaining


def build(species):
    return Structure(
        Lattice.cubic(4),
        species,
        [[0, 0, 0], [0.5, 0.5, 0.5], [0.25, 0.25, 0.25]][: len(species)],
    )


class RemainingTests(unittest.TestCase):
    def setUp(self):
        self.catalogue = {
            1: build(["Na", "Cl"]),
            2: build(["Cl"]),
            3: build(["Na", "Cl", "Cl"]),
        }
        self.log = {"levels": [{"rows": [3]}], "shortlist": [[[2]], [[2, 3]]]}
        self.public = {"original": [2, 3], "model": None, "dev": 10000}

    def test_true_parents_with_zero_one_or_multiple_extra_rows(self):
        for rows, group in [
            ({2}, "add"),
            ({2, 3}, "swap"),
            ({4, 2, 3}, "remove_many"),
            ({3, 4}, "missing_parent"),
        ]:
            self.assertEqual(remaining.public_group({2}, rows), group)
        label, system, flags = remaining.inspect(
            [1, 2], 1, self.public, self.log, self.catalogue.__getitem__
        )
        self.assertEqual((label, system), ("swap", "cubic"))
        self.assertEqual(flags["supported"], 1)
        self.assertEqual(flags["no_shared"], 0)
        self.assertEqual(flags["all_shared"], 0)
        self.assertEqual(flags["high"], 1)
        self.assertEqual(flags["joint_pool"], 1)

    def test_generated_chemistry_requires_matching_parents_first(self):
        target = self.catalogue[1]
        for parents, i, expected in [
            ([3], 1, "different_parents"),
            ([2], 2, "different_elements"),
            ([2], 3, "different_ratio"),
            ([2], 1, "same_ratio"),
        ]:
            trial = self.catalogue[i]
            model = dict(parents=parents, elements=trial.symbol_set, cif=str(CifWriter(trial)))
            label = remaining.family(model, target, set(target.symbol_set), {2}, {2, 3})
            self.assertEqual(label, expected)

    def test_fails_closed_on_exposure_or_unregistered_sizes(self):
        with self.assertRaisesRegex(ValueError, "one-hidden"):
            remaining.inspect([1, 2], 2, self.public, self.log, self.catalogue.__getitem__)
        with self.assertRaisesRegex(ValueError, "draw size"):
            remaining.study([[1, 2]], {}, {})
