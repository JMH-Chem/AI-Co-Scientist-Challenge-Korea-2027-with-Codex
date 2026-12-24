"""Independent public structure extension, including corrupted pair checks."""

import hashlib
import importlib.util
import sqlite3
import struct
import tempfile
import unittest
from pathlib import Path

import numpy as np


@unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "requires native diffraction library")
class ShardReader(unittest.TestCase):
    def test_header_check(self):
        from pxrd.prototypes.shards import offsets

        fragment = b"x" * 16 + struct.pack("<H", 2) + b"x" * 12
        np.testing.assert_equal(offsets(fragment * 2, 2), [[18, 2], [48, 2]])
        for blob in (fragment[:-1], fragment + b"x", b"x"):
            with self.assertRaises(ValueError):
                offsets(blob, 1)

    def test_projection_and_coordinates(self):
        import pxrd_cpu

        from pxrd.expand.precompute import init
        from pxrd.prototypes.shards import Shard, connection

        init()
        z = bytes([11, 17])
        f = np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]], "<f8").tobytes()
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder) / "demo"
            db = sqlite3.connect(root.with_suffix(".db"))
            db.execute("create table parts(z blob,frac blob,lat blob)")
            layout = bytearray()
            for length in (4.2, 5.6):
                lat = (np.eye(3) * length).tobytes()
                db.execute("insert into parts values(?,?,?)", (z, f, lat))
                sticks = pxrd_cpu.pattern(z, f, lat)
                layout.extend(
                    hashlib.blake2b(pxrd_cpu.canonical(z, f, lat), digest_size=16).digest()
                )
                layout.extend(struct.pack("<H", len(sticks) // 6))
                layout.extend(sticks)
            db.commit()
            db.close()
            root.with_suffix(".lines").write_bytes(layout)
            shard = Shard(root)
            try:
                model, cell = shard.cell(1)
                self.assertEqual(model.z, (11, 17))
                np.testing.assert_allclose(cell, np.eye(3) * 5.6)
                query = np.zeros((4251, 2))
                start, n = shard.spans[1]
                bins = np.frombuffer(
                    shard.data, dtype=[("b", "<u2"), ("v", "<f4")], count=n, offset=start
                )
                query[bins["b"], 0] = bins["v"]
                self.assertEqual(shard.candidates((11, 17), query, 1), [1])
                self.assertFalse(shard.candidates((11,), query))
                shard.data = shard.data.copy()
                shard.data[0] ^= 1
                with self.assertRaises(ValueError):
                    shard.cell(0)
            finally:
                connection(root.with_suffix(".db")).close()
                connection.cache_clear()


if __name__ == "__main__":
    unittest.main()
