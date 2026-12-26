"""Only the common diffraction winner can be accepted or vetoed."""

import math
import sqlite3
import unittest
from contextlib import closing
from unittest.mock import patch

import numpy as np
import pxrd_cpu
from pymatgen.core import Structure
from pymatgen.io.cif import CifWriter

from pxrd.expand.precompute import init
from pxrd.prototypes import contact
from pxrd.refit.profile import render
from pxrd.refit.spectral import Instrument


class ContactTest(unittest.TestCase):
    def test_measured_overlap_does_not_authorize_new_species(self):
        atom = Structure(np.eye(3) * 4.6, [8, 14], [[0, 0, 0], [0.5, 0.5, 0.5]])
        generated = list(contact.proposals(atom, {8, 14, 29}, {8, 29}, None, None))
        self.assertTrue(any(label == "pair" for label, m in generated))
        for _, model in generated:
            self.assertEqual(set(model.numbers), {8, 14})
        with self.assertRaises(ValueError):
            list(contact.proposals(atom, {8, 14, 29}, set(), None, None))

    def test_no_generation(self):
        baseline = dict(model=None, original=[0], dev=30000)
        log = dict(levels=[dict(rows=[0], dev=30000)])
        raw, final, stats = contact.propose(None, None, None, log, baseline, {})
        self.assertIs(raw, baseline)
        self.assertIs(final, baseline)
        self.assertFalse(stats)

    def test_common_diffraction_winner_accept_and_veto(self):
        init()
        cell = np.eye(3) * 3.9
        xyz = np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]])
        h = Instrument(False, 0.12)
        peaks = pxrd_cpu.bragg(bytes([29, 29]), xyz.tobytes(), cell.tobytes(), 0)
        noisy = np.random.default_rng(1243).poisson(2000 * (render(peaks, h) + 0.025))
        y = (noisy / noisy.max()).astype("f")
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
        near = {(1, 29, 29): (math.log(3.9 * math.sqrt(3) / 2), 0.05)}
        far = {(1, 29, 29): (math.log(3.9), 0.05)}
        with closing(sqlite3.connect(":memory:")) as db:
            db.execute("CREATE TABLE systems (id INTEGER,numbers BLOB,positions BLOB,cell BLOB)")
            db.execute(
                "INSERT INTO systems VALUES (1,?,?,?)",
                (np.array([29], "<i4").tobytes(), (xyz[:1] @ cell).tobytes(), cell.tobytes()),
            )
            raw, final, stats = contact.propose(y, {"Cu"}, db, log, base, near)
            rejected, same, other = contact.propose(y, {"Cu"}, db, log, base, far)
        self.assertEqual(stats["control"], 1)
        self.assertEqual(stats["replaced"], 1)
        self.assertEqual(raw, rejected)
        self.assertEqual(other["vetoed"], 1)
        self.assertIs(same, base)
        self.assertNotIn("contact", raw)
        self.assertEqual(raw["model"], final["model"])
        self.assertIn("two_bands", final)
        self.assertLess(final["contact"]["new"], 1e-6)
        self.assertEqual(contact.decide(base, raw, {}), (base, "unavailable"))
        with patch.object(contact.contact_stats, "compare", return_value=dict(new=5.0, old=5.0)):
            self.assertEqual(contact.decide(base, raw, near)[1], "replaced")
        with self.assertRaises(ValueError):
            contact.decide(base, dict(raw, model=dict(raw["model"], parents=[9])), near)
