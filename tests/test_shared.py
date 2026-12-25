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

    def test_replacement_requires_authorized_support_and_same_co_phases(self):
        previous = dict(parents=[7], witness=[6, 7], elements=["Mg", "O"])
        allowed = (frozenset({"Mg", "Cl"}),)
        new = dict(previous, elements=["Cl", "Mg"])
        shared.check(previous, new, allowed)
        for item in (
            previous,
            dict(new, parents=[6]),
            dict(new, witness=[7]),
            dict(new, elements=["Fe"]),
        ):
            with self.assertRaises(ValueError):
                shared.check(previous, item, allowed)

    def test_shared_search_is_independent_of_ordinary_reindexing(self):
        from types import SimpleNamespace
        from unittest.mock import patch

        from pxrd.prototypes import joint
        from pxrd.refit.flexible import Response

        level = {"rows": [5, 6], "dev": 20000}
        log = {"levels": [{}, level]}
        old = dict(parents=[5], elements=["O", "Si"], dev=11000)
        base = dict(original=[5, 6], dev=20000, model=old, trials=3)
        elements = frozenset({"Si", "Ca", "O"})
        supports = shared.alternatives(elements, {"O", "Ca"}, old["elements"])
        shape = Response(True, 0.075)
        before = SimpleNamespace(active=True, dev=10000, shape=shape)
        proof = dict(old=20000, new=8600, stressed=900, outside=500, penalty=0)
        trial = dict(base, model=dict(old, elements=["Si"], dev=8600), confirmation=proof)
        with (
            patch.object(joint.confirm, "setup"),
            patch.object(joint.confirm, "indexed", return_value=before),
            patch.object(joint, "Spectrum"),
            patch.object(shared, "requests", return_value=supports),
            patch.object(joint, "profiles", return_value=[("fit", "model", "cell")]) as attempts,
            patch.object(joint, "challengers", side_effect=lambda it, _: list(it)),
            patch.object(joint.window, "propose", return_value=(trial, {})),
            patch.object(joint.window, "evidence", return_value=proof),
        ):
            data = (None, None, log, elements, base)
            result, stats = joint.reindex(*data, generator=("a", "b"), share_elements=True)
            self.assertEqual(stats["tested"], 6)
            self.assertEqual(stats["requests"], 3)
            self.assertIs(result["model"], trial["model"])
            self.assertEqual(
                [x.args[3] for x in attempts.call_args_list],
                [s for s in supports for _ in range(2)],
            )
            with self.assertRaisesRegex(ValueError, "co-phases"):
                joint.reindex(*data, generator=("a", "b"))
            with self.assertRaisesRegex(ValueError, "other experimental"):
                joint.reindex(*data, generator=("a",), share_elements=True, integrate=True)
