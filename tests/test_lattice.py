"""Tests for anonymous reciprocal lattice screening."""

import importlib.util
import tempfile
import unittest
from pathlib import Path

import numpy as np

from pxrd.common import WAVELENGTH


@unittest.skipUnless(importlib.util.find_spec("pxrd_lattice"), "compile the lattice extension")
class LatticeTest(unittest.TestCase):
    def test_allowed_positions_and_rotation(self):
        import pxrd_lattice

        from pxrd.lattice.index import Atlas, Builder

        cell = np.eye(3) * 4.8
        rot = np.array([[0.8, 0.6, 0], [-0.6, 0.8, 0], [0, 0, 1]])
        with tempfile.TemporaryDirectory() as folder:
            directory = Path(folder) / "atlas"
            out = Builder(directory)
            out.add([cell, cell @ rot])
            out.add([cell[[1, 2, 0]], cell * 0])
            out.close()
            atlas = Atlas(directory)
            n = atlas.spans[0, 1]
            lines = np.frombuffer(atlas.data, dtype=[("bin", "<u2"), ("mult", "u1")])
            expected = 2 * np.degrees(np.arcsin(WAVELENGTH / (2 * 4.8)))
            self.assertLess(abs(lines[0]["bin"] / 500 + 5 - expected), 0.0011)
            np.testing.assert_array_equal(lines[:3]["mult"], [3, 6, 4])
            np.testing.assert_array_equal(lines[:n], lines[n : 2 * n])
            np.testing.assert_array_equal(lines[:n], lines[2 * n : 3 * n])
            signal = np.ones((42501, 4), "f")
            x = atlas.describe([0, 1, 2, 3], signal)
            self.assertTrue(np.isfinite(x).all())
            self.assertEqual(x[0, 0], n)
            self.assertEqual(x[3, 0], 0)
            with self.assertRaises(ValueError):
                pxrd_lattice.signals(atlas.data, np.array([[-1, 2]]), signal)

    def test_peaks(self):
        from pxrd.lattice.index import probes
        from pxrd.refit.profile import Shape, render

        for split in [True, False]:
            h = Shape(split, 0.11)
            y = 0.02 + render(np.array([[28.0, 1.0], [70.0, 0.8]]), h)
            x = probes(y, h, 800)
            self.assertEqual(x.shape, (42501, 4))
            for a in [28, 70]:
                j = (a - 5) * 500
                self.assertGreater(x[j, 1], x[j + 30, 1] * 2)
                self.assertGreater(x[j, 0], 20)


@unittest.skipUnless(importlib.util.find_spec("pxrd_lattice"), "compile the lattice extension")
class NomadTest(unittest.TestCase):
    def test_metric_and_local_eligibility(self):
        from collections import Counter

        from pxrd.lattice.acquire import decode
        from pxrd.lattice.public import basis, parse
        from pxrd.library import masks

        cell = np.array([[3.2, 0.0, 0.0], [-0.8, 4.5, 0.0], [0.3, -0.7, 7.4]])
        length = np.linalg.norm(cell, axis=1)
        angles = np.arccos(np.clip((cell @ cell.T) / np.outer(length, length), -1, 1))
        params = [*(length * 1e-10), *angles[[1, 2, 0], [2, 0, 1]]]
        np.testing.assert_allclose(basis([params])[0], cell, atol=1e-10)
        p = dict(zip(("a", "b", "c", "alpha", "beta", "gamma"), params))
        rec = {
            "entry_id": "unique",
            "mainfile": "LIB2_LIB/example/vasprun.xml.relax2.xz",
            "optimade": {"nsites": 2},
            "results": {
                "material": {"elements_exclusive": "Na Cl"},
                "properties": {"structures": {"structure_original": {"lattice_parameters": p}}},
            },
        }
        expected = masks([{"Na", "Cl", "O"}])
        stats = Counter()
        self.assertEqual(parse(rec, expected, stats)[1:3], ((11, 17), "unique"))
        self.assertIsNone(parse(rec, masks([{"Na"}]), stats))
        self.assertEqual(stats["ineligible"], 1)
        rec["mainfile"] = "vasprun.xml.relax1"
        self.assertIsNone(parse(rec, expected, stats))
        self.assertEqual(stats["other_stage"], 1)
        a = {
            "archive": {
                "metadata": {
                    "mainfile": "x/vasprun.xml.relax2",
                    "optimade": {
                        "species_at_sites": ["Na", "Cl"],
                        "lattice_vectors": cell.tolist(),
                        "cartesian_site_positions": [[0.0, 0.0, 0.0], (cell.sum(0) / 2).tolist()],
                    },
                }
            }
        }
        z, f, c = decode(a, expected)
        self.assertEqual(z, bytes([11, 17]))
        np.testing.assert_allclose(np.frombuffer(f, "<f8").reshape(-1, 3)[1], 0.5)
        self.assertEqual(c, cell.tobytes())

    def test_changes_across_chunks(self):
        import json

        from pxrd.lattice.screen import merge

        with tempfile.TemporaryDirectory() as raw:
            root = Path(raw)
            folders = []
            for j, row in enumerate([["g", "z"], ["j", "x"]]):
                folder = root / str(j)
                folder.mkdir()
                folders.append(folder)
                (folder / "origin.json").write_text(json.dumps({"begin": j, "end": j + 1}))
                np.savez(folder / "keys.npz", ids=np.array(row, "S"))
                np.savez(
                    folder / "scores.npz",
                    index=[[0, 1], [1, -1]],
                    values=[[9, 6 - j], [j, -np.inf]],
                    sample_ids=["a", "b"],
                )
            ids, winners, score = merge(folders, 2)
            self.assertEqual(winners.tolist(), [[b"g", b"j"], [b"x", b"z"]])
            with self.assertRaises(ValueError):
                merge(folders[::-1], 2)

    def test_incompatible_profiles_use_wider_retrieval(self):
        from pxrd.lattice.acquire import budget

        base = {"dev": 8501, "positive": 3, "missing": 0, "rows": [42]}
        self.assertEqual(budget({"levels": [base]}, [42], 160, 10), 10)
        for field, val in [("dev", 9800), ("positive", 9), ("missing", 1)]:
            self.assertEqual(budget({"levels": [{**base, field: val}]}, [42], 160, 10), 160)
        with self.assertRaises(ValueError):
            budget({"levels": [base]}, [41], 160, 10)

    def test_prefetch_and_final_selection_are_distinct(self):
        import json

        from pxrd.lattice.acquire import selected

        with tempfile.TemporaryDirectory() as raw:
            root = Path(raw)
            (root / "origin.json").write_text(json.dumps({"begin": 20, "end": 31}))
            keys = [c * 24 for c in "abcd"]
            np.savez(root / "keys.npz", ids=np.array(keys, "S"))
            np.savez(
                root / "combined.npz",
                index=[[0, 1, 2], [1, 2, 3]],
                values=[[3, 2, 1], [2, 0, -2]],
                sample_ids=["y", "z"],
            )
            fits, pred = root / "fits", root / "pred"
            with fits.open("w") as f, pred.open("w") as g:
                for i, sid in enumerate(["y", "z"]):
                    level = {"dev": 8501, "positive": 3 + i * 12, "missing": 0, "rows": [i]}
                    print(json.dumps([sid, {"levels": [level]}]), file=f)
                    print(json.dumps([sid, {"mixed": [i]}]), file=g)
            a = selected([root], 3, 1.0, True, [fits, pred], 1)
            self.assertEqual(a, keys[:2])
            b = selected([root], 3, -np.inf, True, [fits, pred], 1)
            self.assertEqual(b, keys)
            with self.assertRaises(ValueError):
                selected([root], 4, -np.inf, True, [fits, pred], 1)
