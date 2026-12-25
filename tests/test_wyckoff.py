"""Properties of the masked, anonymous public-cell extractor."""

import hashlib
import json
import sqlite3
import tempfile
import unittest
from collections import Counter
from contextlib import closing
from pathlib import Path

import numpy as np

from pxrd.prototypes import wyckoff


def encode(frac, numbers, edges=(5.1, 5.1, 4.1)):
    basis = np.diag(edges)
    return (
        np.array(numbers, "<i4").tobytes(),
        np.asarray(frac @ basis, "<f8").tobytes(),
        basis.tobytes(),
    )


class PublicCellsTest(unittest.TestCase):
    def test_same_occupied_orbit_string_twice_and_element_anonymity(self):
        # Two pairs at unrelated heights on the fourfold axis can occupy
        # independent orbits carrying the same letter.
        sites = np.array(
            [
                [0.0, 0.0, 0.15],
                [0.0, 0.0, 0.85],
                [0.0, 0.0, 0.31],
                [0.0, 0.0, 0.69],
                [0.5, 0.5, 0.0],
            ]
        )
        a = wyckoff.describe(encode(sites, [8, 8, 8, 8, 22]))
        b = wyckoff.describe(encode(sites, [40, 40, 40, 40, 6]))
        self.assertEqual(a[0], b[0])
        self.assertTrue(any(len(s) == 2 and s[0] == s[1] for s in a[0][2]))
        found = list(wyckoff.choose(a[0], [(-1, a[1])], Counter()))
        self.assertEqual(len(found), 1)
        self.assertEqual(set(found[0]), {"family", "cell", "frac", "sites"})
        self.assertEqual(set(found[0]["sites"]), {0, 1})
        self.assertAlmostEqual(np.linalg.det(found[0]["cell"]), 1.0)
        self.assertEqual(found[0]["family"], "axial")
        self.assertEqual(wyckoff.describe(encode(sites[:1], [8], (5.0, 5.0, 5.0))), "other_system")

    def test_keep_lowest_priorities_across_input_orders(self):
        def select(order):
            heap = []
            for i in order:
                wyckoff.retain(heap, wyckoff.order(i), i)
            return sorted(k for _, k in heap)

        expected = sorted(sorted(range(100), key=wyckoff.order)[:32])
        self.assertEqual(select(range(100)), expected)
        self.assertEqual(select(range(99, -1, -1)), expected)

    def test_only_unmasked_public_rows(self):
        with closing(sqlite3.connect(":memory:")) as db:
            db.execute("create table systems(id integer,source text,numbers,positions,cell)")
            db.executemany(
                "insert into systems values(?,?,0,0,0)",
                enumerate(["aflow", "mp23", "mp", "aflow1", "oqmd", "aflow"], 1),
            )
            observed, blocked = Counter(), Counter()
            rows = list(wyckoff.eligible(db, [1, 1, 0, 1, 0, 0], observed, blocked))
        self.assertEqual([i for i, _ in rows], [1, 2])
        self.assertEqual(observed, {"aflow": 2, "mp23": 1, "mp": 1, "oqmd": 1})
        self.assertEqual(blocked, {"mp": 1, "oqmd": 1, "aflow": 1})

    def test_aggregate_support_comparison_and_readback(self):
        from pxrd.prototypes.wyckoff_reach import record

        stats = Counter()
        record(stats, False, True, True)
        record(stats, True, False, True)
        record(stats, False, False, True)
        self.assertEqual(stats["new"], 2)
        self.assertEqual(stats["new_other"], 1)
        self.assertEqual(stats["baseline_other"], 1)
        self.assertEqual(stats["wyckoff_other"], 2)
        meta = dict(
            database=wyckoff.DB,
            mask=wyckoff.MASK,
            rows=wyckoff.ROWS,
            capacity=wyckoff.LIMIT,
            symprec=wyckoff.SYMPREC,
            minimum=wyckoff.variants.MINIMUM,
            limit=wyckoff.variants.LIMIT,
            eligible=1,
            counts={"axial1": 1},
        )
        v = 1.2
        geom = dict(
            identifier="wyckoff-000000",
            family="axial",
            cell=np.diag([v, v, 1 / v**2]).tolist(),
            sites=[0],
            frac=[[0, 0, 0]],
        )
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "public.json"

            def save():
                path.write_text(json.dumps(dict(summary=meta, models=[geom])))
                return hashlib.sha256(path.read_bytes()).hexdigest()

            pin = save()
            self.assertEqual(wyckoff.read(path, pin), [geom])
            axial, rect = wyckoff.libraries(path, pin)
            self.assertIn((1, False), axial.library)
            self.assertFalse(rect.library)
            geom["source_id"] = "not allowed"
            bad = save()
            with self.assertRaisesRegex(ValueError, "changed"):
                wyckoff.read(path, pin)
            with self.assertRaisesRegex(ValueError, "selection"):
                wyckoff.read(path, bad)

    def test_reject_wrong_bank_and_excessive_size(self):
        self.assertEqual(wyckoff.describe(encode(np.zeros((65, 3)), [22] * 65)), "size")
        with tempfile.TemporaryDirectory() as path:
            out = Path(path) / "empty"
            out.touch()
            with self.assertRaisesRegex(ValueError, "bank"):
                wyckoff.extract(out, out, out.with_suffix(".json"), 1)
