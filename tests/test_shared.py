"""Ambiguous species assignments still have to explain the whole input."""

import sqlite3
import unittest
from contextlib import closing

import numpy as np

from pxrd.prototypes import shared


class SharedTests(unittest.TestCase):
    def test_add_drop_exchange_and_order(self):
        options = shared.alternatives({"Ca", "Si", "O"}, {"Ca", "O"}, {"Si", "O"})
        self.assertEqual(options, ({"O", "Si", "Ca"}, {"Si"}, {"Si", "Ca"}))
        for option in options:
            self.assertIn("Si", option)
        self.assertEqual(shared.alternatives({"Ca", "O"}, set(), {"O", "Ca"}), ())

    def test_no_empty_oversized_or_doubled_composition(self):
        self.assertEqual(shared.alternatives({"O"}, {"O"}, {"O"}), ())
        all_atoms = {"C", "Si", "Mn", "Li", "O"}
        current = all_atoms - {"Li"}
        options = shared.alternatives(all_atoms, all_atoms, current)
        self.assertEqual(len(options), 8)
        self.assertNotIn(current, options)
        self.assertLessEqual(max(map(len, options)), 4)
        self.assertEqual(len(options), len(set(options)))
        with self.assertRaises(ValueError):
            shared.alternatives({"C", "O"}, set(), {"O"})

    def test_public_composition_and_duplicate_co_phase(self):
        with closing(sqlite3.connect(":memory:")) as db:
            db.execute("create table systems (id integer, numbers blob)")
            for i, values in enumerate(((8, 20, 8), (8, 12)), 1):
                db.execute(
                    "insert into systems values (?,?)", (i, np.asarray(values, "<i4").tobytes())
                )
            model = {"parents": [0, 1], "elements": ["Fe"]}
            elements = {"O", "Mg", "Ca", "Fe"}
            self.assertEqual(
                shared.requests(db, model, elements),
                ({"O", "Fe"}, {"Mg", "Fe"}, {"Ca", "Fe"}),
            )
            for bad in ([1, 1], [-1], [0, 2]):
                with self.assertRaises(ValueError):
                    shared.requests(db, dict(model, parents=bad), elements)
