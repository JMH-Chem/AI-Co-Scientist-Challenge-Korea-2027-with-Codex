"""Periodic boundaries, sampling exclusions, and robust pair distances."""

import hashlib
import json
import math
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

import numpy as np
from pymatgen.core import Structure

from pxrd.prototypes import contact_stats as contact


class ContactStatsTest(unittest.TestCase):
    def test_unit_cell_independence_and_periodic_images(self):
        lattice = np.diag([3.2, 4.5, 5.8])
        z = [11, 17]
        frac = np.array([[0.95, 0, 0], [0.15, 0, 0]])
        base = contact.measure(z, frac, lattice)
        self.assertEqual(set(base), {(2, 11, 11), (2, 11, 17), (2, 17, 17)})
        self.assertAlmostEqual(base[2, 11, 11], 3.2)
        self.assertAlmostEqual(base[2, 11, 17], 0.64)
        # No input basis vector has the length of the shortest translation.
        u = np.array([[4, 1, 0], [3, 1, 0], [0, 0, 1]])
        transformed = contact.measure(z, (frac @ np.linalg.inv(u)) % 1, u @ lattice)
        atom = Structure(lattice, z, frac) * [2, 2, 1]
        other = contact.measure(atom.atomic_numbers, atom.frac_coords, atom.lattice.matrix)
        for d in [transformed, other]:
            self.assertEqual(set(base), set(d))
            for key in base:
                self.assertAlmostEqual(base[key], d[key])

    def test_bank_mask_before_sampling_no_double_count(self):
        with closing(sqlite3.connect(":memory:")) as db:
            db.execute("CREATE TABLE systems(id INTEGER PRIMARY KEY,numbers,positions,cell)")
            cell = (np.eye(3) * 4).astype("<f8")
            pos = np.asarray([[0, 0, 0], [1, 0, 0]], "<f8")
            for i in range(3):
                z = np.array([8 + i] * 2, "<i4")
                db.execute(
                    "INSERT INTO systems VALUES (?,?,?,?)",
                    (i + 1, z.tobytes(), pos.tobytes(), cell.tobytes()),
                )
            with patch.object(contact, "chosen", side_effect=[True, False]) as chosen:
                groups, counts = contact.collect(db, [False, True, True])
            self.assertEqual([call.args for call in chosen.call_args_list], [(2,), (3,)])
            self.assertEqual(set(groups), {(1, 9, 9)})
            self.assertEqual(list(groups[1, 9, 9]), [0.0])
            self.assertEqual(counts["masked"], 1)
            self.assertEqual(counts["pairs"], 1)
            with self.assertRaises(ValueError):
                contact.collect(db, [True])
        for i in range(100):
            self.assertEqual(
                contact.chosen(i), hashlib.sha256(f"pxrd-contact-{i}".encode()).digest()[0] < 32
            )

    def test_robust_statistics_and_pin(self):
        groups = {(1, 1, 1): [1] * 23, (1, 8, 8): [1] * 24, (2, 6, 8): [2, 4] * 12}
        rows = list(contact.summarize(groups))
        self.assertEqual(rows, [[1, 8, 8, 24, 1, 0], [2, 6, 8, 24, 3, 1]])
        with tempfile.TemporaryDirectory() as folder:
            table = Path(folder) / "summary.json"
            record = dict(
                bank=contact.wyckoff.DB,
                mask=contact.wyckoff.MASK,
                groups=rows,
                counts=dict(rows=contact.wyckoff.COUNT, masked=26000, retained=2),
            )
            table.write_text(json.dumps(record))
            pin = hashlib.sha256(table.read_bytes()).hexdigest()
            result = contact.read(table, pin)
            self.assertEqual(result[1, 8, 8], (1, 0.05))
            self.assertEqual(result[2, 6, 8], (3, 1.4826))
            table.write_text(json.dumps(dict(record, groups=rows[:1] * 2)))
            with self.assertRaises(ValueError):
                contact.read(table, pin)
            with self.assertRaises(ValueError):
                contact.read(table, hashlib.sha256(table.read_bytes()).hexdigest())

    def test_cost_uses_first_distance_and_caps(self):
        def pair(d, z=8):
            return Structure(np.eye(3) * 8, [z, 11], [[0, 0, 0], [d / 8, 0, 0]])

        table = {(2, 8, 11): (math.log(2), 0.05)}
        self.assertIsNone(contact.compare(pair(2), pair(2), {}))
        self.assertIsNone(contact.compare(pair(2), pair(0.45), table))
        result = contact.compare(pair(1), pair(2), table)
        self.assertEqual(result, dict(used=1, available=3, old=25.0, new=0.0))
        with self.assertRaises(ValueError):
            contact.compare(pair(2), pair(2, 9), table)
        with patch.object(contact.spglib, "niggli_reduce", return_value=None):
            self.assertIsNone(contact.compare(pair(2), pair(2), table))
        with self.assertRaises(ValueError):
            contact.measure([2.5], np.zeros((1, 3)), np.eye(3))
