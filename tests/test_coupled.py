"""Verify a non-equivalent exchange and both two-band controls."""

import sqlite3
import unittest
from contextlib import closing
from unittest.mock import patch

import numpy as np
import pxrd_cpu
from pymatgen.core import Structure
from pymatgen.io.cif import CifWriter

from pxrd.expand.precompute import init
from pxrd.prototypes import coupled, occupation
from pxrd.refit.profile import render
from pxrd.refit.spectral import Instrument


class CoupledTests(unittest.TestCase):
    def test_only_double_edits_on_same_cell(self):
        atom = Structure(np.eye(3) * 4.6, [8, 14], [[0, 0, 0], [0.5, 0.5, 0.5]])
        with patch.object(occupation, "supercells", side_effect=AssertionError):
            trials = list(coupled.proposals(atom, {8, 14}, set(), None, None))
        self.assertEqual(len(trials), 1)
        kind, model = trials[0]
        self.assertEqual(kind, "pair")
        np.testing.assert_array_equal(model.numbers, [14, 8])
        with self.assertRaisesRegex(ValueError, "family"):
            list(occupation.generate(atom, {8, 14}, set(), methods=["unknown"]))

    def test_a_mixture_without_generation_is_preserved(self):
        record = dict(model=None, original=[0], dev=30000)
        log = dict(levels=[dict(rows=[0], dev=30000)])
        out, status = coupled.propose(None, None, None, log, record)
        self.assertIs(record, out)
        self.assertFalse(status)

    def test_either_band_comparison_can_block_the_winner(self):
        record = dict(original=[2], dev=1e6, model=dict(parents=[]))
        change = dict(record, replacement=dict(new=8000), confirmation=dict(new=8000))
        log = dict(levels=[{}])
        with (
            patch.object(coupled.confirm, "setup"),
            patch.object(coupled.confirm, "indexed"),
            patch.object(coupled.confirm, "incumbent"),
        ):
            for values in ([None], [100, None]):
                with patch.object(coupled.bands, "wide_check", side_effect=values):
                    self.assertIsNone(coupled.verify(None, None, log, record, change))
            with patch.object(coupled.bands, "wide_check", side_effect=[110, 160]):
                result = coupled.verify(None, None, log, record, change)
            self.assertEqual(result["two_bands"], dict(confirmation=160, replacement=110))
        with self.assertRaisesRegex(ValueError, "challenger"):
            coupled.verify(None, None, log, record, dict(change, model=dict(parents=[1])))

    def test_noisy_three_orbit_exchange_recovers_two_changed_occupants(self):
        init()
        cell = np.diag([4.2, 4.9, 5.4])
        xyz = np.array([[0.0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5]])
        old = np.array([8, 29, 14], "<i4")
        goal = [29, 8, 14]
        atom = Structure(cell, old.tolist(), xyz)
        h = Instrument(False, 0.12)
        raw = pxrd_cpu.bragg(bytes(goal), xyz.tobytes(), cell.tobytes(), 0)
        counts = np.random.default_rng(12019).poisson(3000 * (render(raw, h) + 0.025))
        y = (counts / counts.max()).astype("f")
        model = dict(
            parents=[],
            elements=["Cu", "O", "Si"],
            cif=str(CifWriter(atom)),
            split=False,
            width=h.width,
            dev=30000.0,
            penalty=5.0,
        )
        record = dict(model=model, original=[0], dev=100000.0)
        log = dict(levels=[dict(rows=[0], dev=100000.0, split=False, width=h.width)])
        with closing(sqlite3.connect(":memory:")) as db:
            db.execute("create table systems(id integer,numbers blob,positions blob,cell blob)")
            db.execute(
                "insert into systems values (1,?,?,?)",
                (old.tobytes(), (xyz @ cell).tobytes(), cell.tobytes()),
            )
            out, stats = coupled.propose(y, set(atom.symbol_set), db, log, record)
        self.assertEqual(stats["pair"], 3)
        self.assertEqual(stats["replaced"], 1)
        result = Structure.from_str(out["model"]["cif"], fmt="cif")
        goal_atom = Structure(cell, goal, xyz)
        self.assertTrue(goal_atom.matches(result))
        self.assertAlmostEqual(out["model"]["penalty"], 5 + 2 * np.log(4))
        for value in out["two_bands"].values():
            self.assertGreater(value, 40 + out["model"]["penalty"])
