import sqlite3
import unittest
from contextlib import closing

import numpy as np
import pxrd_cpu
from pymatgen.core import Structure
from pymatgen.io.cif import CifWriter

from pxrd.expand.precompute import init
from pxrd.prototypes import edit
from pxrd.refit.profile import render
from pxrd.refit.spectral import Instrument


class SingleOrbitTest(unittest.TestCase):
    def test_whole_orbits_and_shared_elements(self):
        z = np.array([8, 8, 29, 12], "u1")
        groups = np.array([1, 1, 2, 3])
        allowed = {8, 29, 12}
        self.assertEqual(list(edit.mutations(z, groups, allowed, set())), [])
        options = list(edit.mutations(z, groups, allowed, {8}))
        self.assertEqual([s for s, _, _ in options], ["remove", "replace", "replace"])
        np.testing.assert_equal(options[0][1], [29, 12])
        for key, sites, mask in options:
            self.assertEqual(set(sites) | {8}, allowed)
            self.assertEqual(len(sites), mask.sum())
            if key == "replace":
                self.assertEqual(sites[0], sites[1])
                self.assertNotEqual(sites[0], 8)
        with self.assertRaisesRegex(ValueError, "inconsistent"):
            list(edit.mutations(z, groups * 0, allowed, set()))

    def test_addition_preserves_symmetry_and_keeps_the_original_atom(self):
        atom = Structure(np.eye(3) * 3.9, [29], [[0, 0, 0]])
        options = list(edit.candidates(atom, {29}, set()))
        self.assertEqual(len(options), 1)
        key, new = options[0]
        self.assertEqual(key, "add")
        self.assertEqual(new.z, (29,))
        np.testing.assert_allclose(new.frac, [[0, 0, 0], [0.5, 0.5, 0.5]])
        self.assertEqual(len(atom), 1)

    def test_recover_body_centred_cell_and_keep_search_cost(self):
        init()
        cell = np.eye(3) * 3.9
        xyz = np.array([[0.0, 0, 0], [0.5, 0.5, 0.5]])
        h = Instrument(False, 0.12)
        raw = pxrd_cpu.bragg(bytes([29, 29]), xyz.tobytes(), cell.tobytes(), 0)
        y = render(raw, h) + 0.025
        counts = np.random.default_rng(1243).poisson(2000 * y)
        y = (counts / counts.max()).astype("f")
        atom = Structure(cell, [29], xyz[:1])
        model = dict(
            parents=[],
            elements=["Cu"],
            cif=str(CifWriter(atom)),
            split=False,
            width=h.width,
            dev=30000.0,
            penalty=5.0,
        )
        base = dict(model=model, original=[0], dev=100000.0)
        log = dict(levels=[dict(rows=[0], dev=100000.0, split=False, width=h.width)])
        with closing(sqlite3.connect(":memory:")) as db:
            db.execute("create table systems (id integer, numbers blob, positions blob, cell blob)")
            db.execute(
                "insert into systems values (1,?,?,?)",
                (np.array([29], "<i4").tobytes(), xyz[:1].tobytes(), cell.tobytes()),
            )
            outcome, stats = edit.propose(y, {"Cu"}, db, log, base)
        self.assertEqual(stats["selected_add"], 1)
        self.assertEqual(len(Structure.from_str(outcome["model"]["cif"], fmt="cif")), 2)
        self.assertAlmostEqual(outcome["model"]["penalty"], 5 + 2 * np.log(2))
        self.assertGreater(outcome["replacement"]["outside"], 40)
        self.assertGreater(outcome["confirmation"]["outside"], 40)
        self.assertEqual(len(Structure.from_str(base["model"]["cif"], fmt="cif")), 1)

    def test_public_decision_is_not_modified(self):
        base = dict(model=None, original=[0], dev=20000)
        log = dict(levels=[dict(rows=[0], dev=20000)])
        value, stats = edit.propose(None, None, None, log, base)
        self.assertIs(base, value)
        self.assertFalse(stats)
