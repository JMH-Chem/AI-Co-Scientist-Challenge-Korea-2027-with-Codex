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
            (root / "source_stats.json").write_text('{"base":{"kept":1,"eligible":1}}')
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
            (root / "more.json").write_text('{"rows":10,"eligible":3,"duplicates":7}')
            out = root / "new"
            extend(out, ["more"], root, root)
            counts = json.loads((out / "source_stats.json").read_text())["more"]
            self.assertEqual((counts["kept"], counts["duplicates"]), (1, 2))
            self.assertEqual(counts["upstream_duplicates"], 7)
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

            from pxrd.expand import segments
            from pxrd.expand.integrity import inspect

            shared = root / "shared"
            extend(shared, ["more"], root, root, share_lines=True)
            metadata = inspect(shared, root)
            direct = inspect(out, root)
            self.assertEqual(metadata["rows"], 2)
            self.assertEqual(metadata["logical_lines_sha256"], direct["sha256"]["sparse.bin"])
            self.assertEqual(segments.load(shared).tobytes(), (out / "sparse.bin").read_bytes())
            from contextlib import chdir

            from pxrd.expand.layer import BASE_FILE, open_bank
            from pxrd.expand.sparse import SparseBank
            from pxrd.library import connect

            compact = root / "compact"
            extend(compact, ["more"], root, root, share_db=True, share_lines=True)
            same = inspect(compact, root)
            self.assertEqual(same["logical_lines_sha256"], direct["logical_lines_sha256"])
            self.assertEqual(same["rows"], direct["rows"])
            self.assertEqual(same["aliases"], direct["aliases"])
            self.assertTrue((compact / BASE_FILE).samefile(root / "expanded.db"))
            with chdir(compact):
                pair = connect()
                flat = open_bank(out)
                for sql, args in [
                    ("select * from systems order by id", ()),
                    ("select * from aliases order by id", ()),
                    ("select * from systems where formula=?", (self.z,)),
                    ("select * from systems where id=?", (1,)),
                    ("select * from systems where id=?", (2,)),
                ]:
                    self.assertEqual(
                        pair.execute(sql, args).fetchall(), flat.execute(sql, args).fetchall()
                    )
                for idx in (0, 1):
                    np.testing.assert_array_equal(lines(pair, idx), lines(flat, idx))
                plan = list(
                    pair.execute("explain query plan select * from systems where id=?", (2,))
                )
                self.assertEqual(sum("INTEGER PRIMARY KEY" in q[-1] for q in plan), 2)
                with self.assertRaises(sqlite3.OperationalError):
                    pair.execute("delete from main.systems")
                with self.assertRaises(sqlite3.OperationalError):
                    pair.execute("delete from prefix.systems")
                pair.close()
                flat.close()
            with self.assertRaisesRegex(ValueError, "layered"):
                extend(root / "nested_db", [], compact, root, share_db=True)
            (compact / BASE_FILE).unlink()
            with self.assertRaisesRegex(ValueError, "missing immutable"):
                open_bank(compact)
            with self.assertRaises(ValueError):
                inspect(compact, root)
            with chdir(shared):
                prefix = SparseBank(first_rows=1)
                self.assertIsInstance(prefix.data, np.memmap)
                self.assertFalse(prefix.data.flags.writeable)
                self.assertEqual(prefix.data.tobytes(), blob)
                self.assertEqual(prefix.groups.shape, (1,))
                full = SparseBank(first_rows=2)
                self.assertEqual(full.data.tobytes(), (out / "sparse.bin").read_bytes())
                with self.assertRaises(ValueError):
                    SparseBank(first_rows=3)
                with self.assertRaises(ValueError):
                    segments.load(prefix_bytes=5)
            self.assertFalse(segments.load(shared).flags.writeable)
            for name in FILES:
                if name != "sparse.bin":
                    self.assertEqual((shared / name).read_bytes(), (out / name).read_bytes())
            nested = root / "shared_again"
            extend(nested, [], shared, root, share_lines=True)
            self.assertEqual(
                inspect(nested, shared)["logical_lines_sha256"], metadata["logical_lines_sha256"]
            )
            materialized = root / "flat"
            extend(materialized, [], nested, root)
            self.assertEqual(
                inspect(materialized, nested)["logical_lines_sha256"],
                metadata["logical_lines_sha256"],
            )
            self.assertEqual(segments.load(materialized).tobytes(), segments.load(nested).tobytes())
            (shared / "sparse.part0001.bin").write_bytes(b"broken")
            with self.assertRaises(ValueError):
                inspect(shared, root)
            self.assertEqual(before, [(root / n).read_bytes() for n in FILES])


@unittest.skipUnless(importlib.util.find_spec("pxrd_response"), "compile the profile extension")
class ProfileTest(unittest.TestCase):
    def test_continuous_response(self):
        from pxrd.refit.profile import Shape, render

        x = np.linspace(5, 90, 8501)
        peaks = np.array([[5.128, 1.0], [39.84321, 0.45], [89.92, 0.2]])
        for split in (True, False):
            h = Shape(split, 0.054, 0.28)
            y = render(peaks, h)
            expected = np.zeros_like(y)
            modes = [(WAVELENGTH, 1.0)] if not split else [(1.54060, 2 / 3), (1.54440, 1 / 3)]
            for a, b in peaks:
                for wave, height in modes:
                    pos = 2 * np.degrees(np.arcsin(np.sin(np.deg2rad(a / 2)) * wave / WAVELENGTH))
                    dist = ((x - pos) / h.width) ** 2
                    r = 0.72 * np.exp(-4 * np.log(2) * dist) + 0.28 / (1 + 4 * dist)
                    expected += height * b * r
            np.testing.assert_allclose(y, expected, atol=5e-4)
        with self.assertRaises(ValueError):
            render(np.array([[30, -1.0]]), h)

    def test_adjoint(self):
        from pxrd.refit.profile import SHAPES, adjoint, emission, kernel

        rng = np.random.default_rng(7)
        peaks, target = rng.normal(size=(2, 4251))
        for shape in SHAPES:
            v = np.zeros_like(peaks)
            for ix, weight in emission(shape.split):
                np.add.at(v, ix, weight * peaks)
            forward = np.convolve(v, kernel(shape.width, shape.eta, 0.02)[0], mode="same")
            self.assertAlmostEqual(
                float(forward @ target), float(adjoint(target, shape)[0] @ peaks), places=8
            )

    def test_variance_projection(self):
        from pxrd.refit.fit import Background, deviance
        from pxrd.refit.profile import estimate_counts

        rng = np.random.default_rng(18)
        for n in (4251, 8501):
            u = np.linspace(0, 1, n)
            design = np.interp(u, np.linspace(0, 1, 35), rng.random(35))
            bg = Background(rng.uniform(0.1, 3, n))
            vals = rng.normal(size=(5, n))
            np.testing.assert_allclose(bg.project(design), 0, atol=1.0e-11)
            np.testing.assert_allclose(bg.project(vals) @ (design * bg.root), 0, atol=1.0e-10)
            np.testing.assert_allclose(bg.project(vals)[0], bg.project(vals[0]))
        y = (rng.poisson(50, 8501) / 1723).astype("f")
        self.assertEqual(estimate_counts(y), 1723)
        self.assertAlmostEqual(deviance(y.astype(float), y.astype(float), 1723), 0.0)
        self.assertGreater(deviance(y, y * 1.2, 1723), 0.0)
        self.assertTrue(np.isfinite(estimate_counts(np.full(8501, 0.1))))

    def test_refinement(self):
        from pxrd.refit.fit import Scan
        from pxrd.refit.profile import Shape, render

        true = Shape(True, 0.084)
        parts = [np.array([[25.671, 1.0], [68.957, 0.45]]), np.array([[35.1, 1.0]])]
        y = 0.021 + render(parts[0], true) * 0.7 + render(parts[1], true) * 0.12
        scan = Scan(y, None)
        scan.peaks = dict(enumerate(parts))
        est = scan.refine((0, 1), Shape(True, 0.07))
        self.assertAlmostEqual(est.width, true.width, places=3)
        fit = scan.fit((0, 1), est)
        self.assertTrue(fit.active)
        self.assertLess(fit.dev, scan.fit((0,), est).dev)
        self.assertGreater(fit.drop[0], fit.drop[1])


class SelectorTest(unittest.TestCase):
    @staticmethod
    def summary():
        levels = []
        for n in range(1, 5):
            levels.append(
                dict(
                    rows=list(range(n)),
                    wls=list(range(n)),
                    missing=max(2 - n, 0),
                    active=n < 4,
                    overlap=n - 1,
                    novel=0,
                    redundant=0,
                    min_elements=2,
                    max_elements=3,
                    width=0.08,
                    split=True,
                    energy=0.14 / (n + 1),
                    dev=[29010, 8512, 8503, 8500][n - 1],
                    height=[0.15] * n,
                    drop=[300] * n,
                    min_height=0.5,
                    balance=0.7,
                    positive=4.0,
                    negative=3.7,
                    tails=0.01,
                    baseline=0.012,
                )
            )
        return dict(
            elements=4, candidates=2000, counts=1200.0, median=0.02, signal=77500.0, levels=levels
        )

    def test_ids_never_enter_features(self):
        from pxrd.refit.select import features

        record = self.summary()
        x = features(record)
        record["sample_id"] = "ignored"
        record["levels"][1]["rows"] = [1000, 2000]
        record["levels"][2]["wls"] = [1000, 2000, 3000]
        self.assertEqual(features(record), x)
        self.assertEqual(len(x), 115)
        record["levels"].pop()
        self.assertEqual(len(features(record)), 115)

    def test_counts_constrained_by_elements_and_coefficients(self):
        from pxrd.refit.select import candidates, physical

        record = self.summary()
        self.assertEqual(physical(record), 1)
        selected, _ = candidates(
            record, np.array([0.9, 0.08, 0.02, 0]), np.array([0, 0.08, 0.02, 0.9])
        )
        self.assertTrue(all(len(v) == 2 for v in selected.values()))

    def test_public_page_order(self):
        from pxrd.expand.nomad import validate

        frame = {
            "pagination": {"total": 6, "next_page_after_value": "B"},
            "data": [{"entry_id": "A"}, {"entry_id": "B"}],
        }
        self.assertEqual(validate(frame, None, None), ("B", 6))
        with self.assertRaises(ValueError):
            validate(frame, "B", 6)
        with self.assertRaises(ValueError):
            validate(frame, None, 5)


@unittest.skipUnless(importlib.util.find_spec("pxrd_response"), "compile the profile extension")
class AlternativeTest(unittest.TestCase):
    def test_strained_d_spacing_and_removal(self):
        from pxrd.refit.fit import Scan
        from pxrd.refit.profile import Shape, render
        from pxrd.refit.strain import Conditional, strained

        true = Shape(False, 0.12)
        anchor = np.array([[15.32, 1.0], [35.16, 0.55]])
        variant = np.array([[26.2, 1.0], [49.2, 0.41], [71.77, 0.52]])
        moved = strained(variant, 0.012)
        np.testing.assert_allclose(
            np.sin(np.radians(moved[:, 0] / 2)) * 1.012,
            np.sin(np.radians(variant[:, 0] / 2)),
            atol=1.0e-11,
        )
        y = 0.01 + 0.8 * render(anchor, true) + 0.22 * render(moved, true)
        scan = Scan(y, None)
        scan.peaks = {1: anchor.copy(), 2: variant.copy()}
        estimator = Conditional(scan, (1,), true)
        gain, row, shift = estimator.refine(2, 0.0114)
        self.assertEqual(row, 2)
        self.assertGreater(gain, estimator.gain(variant, 0.0))
        self.assertAlmostEqual(shift, 0.012, places=4)
        self.assertLess(estimator.fit(row, shift).dev, scan.fit((1, 2), true).dev)
        np.testing.assert_array_equal(scan.peaks[2], variant)

    def test_only_element_closures(self):
        from types import SimpleNamespace

        from pxrd.expand.sparse import ElementSets, bitpair
        from pxrd.refit.rescue import closures

        # Use chemical symbols in the bitmask, including one above atomic number 64.
        elems = [frozenset(z) for z in [["O"], ["Yb"], ["O", "Yb"]]]
        sets = ElementSets(elems, np.arange(3), np.array([bitpair(s) for s in elems], dtype="u8"))
        cat = SimpleNamespace(
            sets=sets, ids=np.arange(3), symbols=dict(enumerate(elems)), elements=elems[2]
        )
        np.testing.assert_array_equal(closures(cat, ()), [2])
        np.testing.assert_array_equal(closures(cat, (0,)), [1, 2])
        np.testing.assert_array_equal(closures(cat, (0, 2)), [1])

    def test_gate_falls_back_when_the_scan_is_unexplained(self):
        from pxrd.refit.robust import blend

        q = SelectorTest.summary()
        old = np.array([0.0, 1.0, 0.0, 0.0])
        a = np.array([0.8, 0.1, 0.1, 0.0])
        b = np.array([0.6, 0.3, 0.1, 0.0])
        np.testing.assert_allclose(blend(a, b, old, q)["gated"], old)
        for item in q["levels"]:
            item["dev"] = 30000
        np.testing.assert_allclose(blend(a, b, old, q)["gated"], 0.5 * (a + b))

    def test_omission_is_reproducible(self):
        from pxrd.refit.withhold import omit

        rows = [[0], [3, 10], [4, 2, 11], [5, 8, 9, 1]]
        self.assertEqual(omit(rows), omit(rows))
        self.assertTrue(all(row in full for row, full in zip(omit(rows), rows)))

    def test_scale_requires_evidence(self):
        from pxrd.refit.guard import apply

        base = {"rows": [1], "dev": 18501, "missing": 0}
        original = {
            "elements": 2,
            "counts": 1000,
            "candidates": 4,
            "initial": [True, 0.08, 0.17],
            "levels": [base],
        }
        trial = {"rows": [5], "shifted": 5, "missing": 0, "previous_dev": 18501, "dev": 13501}
        refined = {**original, "levels": [trial], "shortlist": [[[1], [5]]]}
        result = apply(original, refined, 0.6)
        self.assertEqual(result["levels"][0]["rows"], [1])
        self.assertEqual(apply(original, refined, 0.5)["levels"][0]["rows"], [5])
        self.assertEqual(original["levels"], [base])
        trial["previous_dev"] = 20000
        with self.assertRaises(ValueError):
            apply(original, refined, 0.5)

    def test_paired_check_rejects_a_hidden_candidate(self):
        from pxrd.refit.paired import inputs

        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / "tune.json").write_text("[[53]]")
            (root / "fits").write_text(json.dumps(["tune-00000", {"shortlist": [[[53], [82]]]}]))
            (root / "pred").write_text(json.dumps(["tune-00000", {"mixed": [53]}]))
            methods = [("A", root / "pred", "mixed")]
            args = (root / "tune.json", root / "fits", methods)
            self.assertEqual(list(inputs(*args, False)), [([53], {"A": [53]})])
            with self.assertRaises(ValueError):
                list(inputs(*args, True))
            (root / "pred").write_text(json.dumps(["tune-00000", {"mixed": [98]}]))
            with self.assertRaises(ValueError):
                list(inputs(*args, False))

    def test_ratio_is_common_to_the_two_crystals(self):
        from pxrd.refit.profile import Shape
        from pxrd.refit.spectral import Instrument, Spectrum, doublet, mixture
        from pxrd.refit.strain import Conditional, strained

        for alpha in (0.59, 0.65, 0.71):
            h = Instrument(True, 0.084, alpha=alpha)
            a = np.array([[22.33, 1.0], [67.5, 0.85]])
            b = np.array([[23.43, 0.4], [51.2, 1.0], [80.23, 0.36]])
            y = 0.02 + np.array([0.9, 0.6]) @ np.stack(
                [mixture(doublet(p, h), alpha) for p in (a, b)]
            )
            s = Spectrum(y, None)
            s.peaks = {0: a, 1: b}
            s.counts = 15000
            g = s.refine((0, 1), Shape(True, 0.09))
            self.assertAlmostEqual(g.width, h.width, places=4)
            self.assertAlmostEqual(g.alpha, h.alpha, places=3)
            self.assertLess(s.fit((0, 1), g).dev, 0.01)
            s.peaks[1] = strained(b, 0.005)
            probe = Conditional(s, (0,), g)
            self.assertGreater(probe.gain(s.peaks[1], -0.005), probe.gain(s.peaks[1], 0.0))

    def test_independent_profiles(self):
        from pxrd.refit.independent import peak

        for voigt in (True, False):
            v = peak(np.array([-0.05, 0.0, 0.05]), 0.10, 0.26, voigt)
            self.assertAlmostEqual(v[1], 1.0)
            self.assertAlmostEqual(v[0], v[2])
            self.assertLess(abs(v[0] - 0.5), 0.02)


@unittest.skipUnless(
    importlib.util.find_spec("pxrd_cpu") and importlib.util.find_spec("pxrd_response"),
    "native PXRD kernels",
)
class ReciprocalMetricTest(unittest.TestCase):
    def test_approximation_preserves_the_point_group(self):
        from itertools import permutations, product

        from pxrd.refit.metric import invariant_basis

        basis = np.eye(3)
        ops = [
            basis[list(p)] * np.array(s)
            for p in permutations(range(3))
            for s in product([-1, 1], repeat=3)
        ]
        self.assertEqual(len(invariant_basis(basis, ops)), 1)
        tetragonal = [m for m in ops if abs(m[2, 2]) == 1]
        k = invariant_basis(np.diag([3.5, 3.5, 7.8]), tetragonal)
        self.assertEqual(len(k), 2)
        for op in tetragonal:
            np.testing.assert_allclose(op @ k @ op.T, k, atol=1e-10)
        self.assertEqual(len(invariant_basis(basis, [basis])), 6)

    def test_reciprocal_reflections_and_recovery(self):
        import pxrd_cpu

        from pxrd.expand.precompute import init
        from pxrd.refit import metric
        from pxrd.refit.fit import Scan, normalized
        from pxrd.refit.profile import Shape, render
        from pxrd.refit.strain import Conditional, strained

        if not hasattr(pxrd_cpu, "reciprocal"):
            self.skipTest("rebuild the optional reciprocal vector extension")
        init()
        cell = np.diag([4.6, 4.6, 7.2])
        args = (
            bytes([22, 8, 8]),
            np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.3], [0.5, 0.5, 0.7]], dtype="<f8").tobytes(),
            cell.tobytes(),
        )
        rows = pxrd_cpu.reciprocal(*args)
        self.assertEqual(rows.shape[1], 5)
        np.testing.assert_allclose(np.linalg.norm(rows[:, 2:], axis=1), 1.0)
        basis = np.stack([np.eye(3), np.diag([1, 1, -2]) / np.sqrt(6)])
        m = metric.Metric(rows, basis)
        h = Shape(False, 0.144)
        p = m.start(0.01)
        expected = render(strained(pxrd_cpu.bragg(*args, 0.0), 0.01), h)
        np.testing.assert_allclose(
            normalized(render(m.values(p), h)), normalized(expected), atol=1e-6
        )
        true = p.copy()
        true[1] = 0.004
        y = render(m.values(true), h)
        scan = Scan(0.02 + y / y.max(), None)
        scan.counts = 2000
        fitted = metric.optimize(Conditional(scan, (), h), m, 0.01)
        np.testing.assert_allclose(fitted, true, atol=1e-5)
        self.assertLess(np.max(abs(m.principal(fitted))), 0.05)
        with self.assertRaises(ValueError):
            metric.optimize(Conditional(scan, (), h), m, 0.06)

    def test_mixture_loads_anchor_elements_before_replacement(self):
        from types import SimpleNamespace
        from unittest.mock import patch

        from pxrd.refit.elastic import improve

        level = {
            "rows": [9, 18],
            "missing": 0,
            "active": True,
            "dev": 23000.0,
            "positive": 9.0,
            "drop": [90, 40],
        }
        catalogue = SimpleNamespace(symbols={})

        def learn(rows):
            for key in rows:
                catalogue.symbols[key] = frozenset(["Cl" if key == 18 else "Na"])

        catalogue.learn = learn

        def check_parent(scan, cat, old, cap):
            self.assertEqual(cat.symbols[old["rows"][0]], {"Na"})
            self.assertEqual(cat.symbols[old["rows"][1]], {"Cl"})

        impossible = {
            "rows": [4],
            "missing": 1,
            "active": True,
            "dev": 25000.0,
            "positive": 14.0,
            "drop": [10],
        }
        with patch("pxrd.refit.elastic.best_for_depth", side_effect=check_parent) as mock:
            improve(None, catalogue, {"levels": [impossible, level]}, 4)
            self.assertEqual(mock.call_count, 1)


class FrozenOutputTest(unittest.TestCase):
    def test_bundle_rejects_changes_and_exports_only_one_arm(self):
        import hashlib
        import zipfile

        from pxrd.refit.bundle import write

        with tempfile.TemporaryDirectory() as root:
            folder = Path(root) / "runs" / "first"
            (folder / "cifs").mkdir(parents=True)
            answers = folder / "predictions.json"
            answers.write_text(json.dumps({"s": ["cifs/union_5.cif"]}))
            cif = folder / "cifs" / "union_5.cif"
            cif.write_text("data_a")
            manifest = Path(root) / "arms.sha256"
            manifest.write_text(
                "".join(
                    f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path}\n"
                    for path in (answers, cif)
                )
                + "b" * 64
                + "  runs/other/predictions.json\n"
            )
            a = Path(root) / "one.zip"
            write(folder, manifest, a)
            with zipfile.ZipFile(a) as z:
                self.assertEqual(z.namelist(), ["predictions.json", "cifs/union_5.cif"])
            b = Path(root) / "two.zip"
            write(folder, manifest, b)
            self.assertEqual(a.read_bytes(), b.read_bytes())
            cif.write_text("data_changed")
            with self.assertRaises(ValueError):
                write(folder, manifest, Path(root) / "three.zip")

    @unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "requires compiled extension")
    def test_no_hidden_source_in_catalogue_search(self):
        from pxrd.refit.catalogue_gap import tasks, validate

        target = [[12], [7, 13]]
        proposals = [{"a": [8]}, {"a": [4, 7]}]
        data = [{"shortlist": [[[8]]]}, {"shortlist": [[[4]], [[4, 7]]]}]
        self.assertEqual([q[1] for q in tasks(target, data, proposals, 10)], [12, 13])
        with self.assertRaises(ValueError):
            validate([[4, 10], [3, 10]], 10)
        with self.assertRaises(ValueError):
            validate([[9, 12, 14]], 10)
        data[1]["shortlist"][1].append([7, 14])
        with self.assertRaises(ValueError):
            list(tasks(target, data, proposals, 10))
