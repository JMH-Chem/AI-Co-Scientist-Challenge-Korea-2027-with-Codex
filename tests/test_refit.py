"""Public synthetic and local-precision PXRD tests, independent of scorer files."""

import importlib.util
import json
import sqlite3
import struct
import tempfile
import unittest
from pathlib import Path

import numpy as np

from pxrd.common import STICK, WAVELENGTH
from pxrd.refit.partition import arrange, bucket


class PartitionTest(unittest.TestCase):
    def test_counts_and_row_separation(self):
        seq = np.arange(120) + 98
        draws = arrange(seq, 60, np.random.default_rng(5))
        self.assertEqual(sorted(sum(draws, [])), seq.tolist())
        self.assertEqual(np.bincount(list(map(len, draws))).tolist(), [0, 30, 10, 10, 10])
        self.assertEqual(bucket((92, ("c", "d"))), bucket([92, ["c", "d"]]))
        with self.assertRaises(ValueError):
            arrange(seq, 50, np.random.default_rng(5))


@unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "compile the C++ extension first")
class PreciseTest(unittest.TestCase):
    def setUp(self):
        import pxrd_cpu

        from pxrd.expand.precompute import init

        self.cpu = pxrd_cpu
        init()
        self.z = bytes([14])
        self.f = np.zeros(3).tobytes()
        self.c = (np.eye(3) * 5.78).tobytes()

    def test_cubic_and_rebin(self):
        x = self.cpu.bragg(self.z, self.f, self.c, 0.0)
        expected = 2 * np.degrees(np.arcsin(WAVELENGTH / (2 * 5.78)))
        self.assertAlmostEqual(expected, x[0, 0], places=8)
        self.assertGreater(abs(x[0, 0] * 50 - round(x[0, 0] * 50)), 1.0e-4)
        self.assertTrue((np.diff(x[:, 0]) > 0).all())
        old = np.frombuffer(self.cpu.pattern(self.z, self.f, self.c), STICK)
        np.testing.assert_array_equal(old["bin"], np.rint(50 * (x[:, 0] - 5)))
        np.testing.assert_allclose(old["value"] / old["value"].max(), x[:, 1], atol=1e-6)
        with self.assertRaises(ValueError):
            self.cpu.bragg(self.z, self.f, self.c, 2.0)

    def test_append_preserves_original(self):
        import hashlib

        from pxrd.expand.append import FILES, extend
        from pxrd.refit.lines import lines

        def peaks(z):
            return self.cpu.pattern(z, self.f, self.c)

        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            db = sqlite3.connect(root / "expanded.db")
            db.executescript(
                "create table systems(id integer primary key,source,label,numbers,positions,cell,formula);"
                "create table aliases(id,source,label);"
            )
            db.execute(
                "insert into systems values(1,'base','a',?,?,?,?)",
                (struct.pack("<i", 14), self.f, self.c, self.z),
            )
            db.commit()
            db.close()
            blob = peaks(self.z)
            (root / "sparse.bin").write_bytes(blob)
            (root / "spans.bin").write_bytes(struct.pack("<qii", 0, len(blob) // 6, 0))
            (root / "source_stats.json").write_text('{"base":{"kept":1}}')
            (root / "chemistry.json").write_text("[[14]]")
            before = [(root / n).read_bytes() for n in FILES]
            db = sqlite3.connect(root / "more.db")
            db.execute("create table parts(label,z,frac,lat)")
            with (root / "more.lines").open("wb") as handle:
                for label, z in (("b", self.z), ("c", bytes([22])), ("d", bytes([22]))):
                    db.execute("insert into parts values(?,?,?,?)", (label, z, self.f, self.c))
                    value = self.cpu.canonical(z, self.f, self.c)
                    sig = hashlib.blake2b(value, digest_size=16).digest()
                    p = peaks(z)
                    handle.write(sig + struct.pack("<H", len(p) // 6) + p)
            db.commit()
            db.close()
            (root / "more.json").write_text('{"rows":3,"eligible":3}')
            out = root / "new"
            extend(out, ["more"], root, root)
            self.assertEqual(before, [(root / n).read_bytes() for n in FILES])
            self.assertEqual(json.loads((out / "chemistry.json").read_text()), [[14], [22]])
            self.assertTrue((out / "sparse.bin").read_bytes().startswith(blob))
            db = sqlite3.connect(out / "expanded.db")
            self.assertEqual(
                db.execute("select id,label from aliases order by id").fetchall(),
                [(1, "b"), (2, "d")],
            )
            self.assertGreater(len(lines(db, 1)), 0)
            db.close()
            with self.assertRaises(FileExistsError):
                extend(out, ["more"], root, root)
