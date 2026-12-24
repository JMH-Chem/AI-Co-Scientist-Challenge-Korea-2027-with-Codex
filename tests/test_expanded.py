"""Load these optional integration tests from a workdir with a compiled CPU extension."""

import importlib.util
import unittest
from collections import Counter
from pathlib import Path

import numpy as np

from pxrd.library import pattern
from pxrd.select import pursuit, select_parts


@unittest.skipUnless(importlib.util.find_spec("pyarrow"), "requires bulk importer")
class TestAdditionalSources(unittest.TestCase):
    def test_earlier_cells_keep_changes_in_basis_independent_volume_and_composition(self):
        from pxrd.expand.historical import reason, select
        from pxrd.library import masks

        cell = np.eye(3) * 4
        contemporary = [bytes([26, 26]), cell]
        self.assertEqual(reason([26], cell, None), "old_id")
        self.assertEqual(reason([26, 8], cell, contemporary), "old_ratio")
        self.assertEqual(reason([26], np.diag([-2, 4, 4]), contemporary), "near_volume")
        for rel, result in [
            (1.00005, "near_volume"),
            (1.00025, "over_0.01_percent"),
            (0.998, "over_0.1_percent"),
            (1.02, "over_1_percent"),
        ]:
            self.assertEqual(reason([26], np.diag([2 * rel, 4, 4]), contemporary), result)

        def example(label, element):
            atoms = dict(
                elements=[element],
                lattice_mat=np.diag([2, 4, 4]),
                coords=[[0, 0, 0]],
                cartesian=True,
            )
            return dict(_oqmd_entry_id=label, atoms=atoms)

        rows = [
            example(4, "??"),
            example(4, "Zn"),
            example(4, " Fe "),
            example(4, "Fe"),
            example(6, "Fe"),
        ]
        counts = Counter()
        subset = list(select(rows, {6: contemporary}.get, masks([["Fe"]]), counts))
        self.assertEqual([s[0] for s in subset], ["4"])
        self.assertEqual(
            counts,
            dict(
                surveyed=5, unresolved=1, other_elements=1, repeated_ids=1, near_volume=1, old_id=1
            ),
        )

    def test_mp_filter_requires_a_current_record_with_individual_license(self):
        from pxrd.expand.import_db import mp_summary

        example = {
            "material_id": "mp-example",
            "structure": {
                "sites": [{"species": [{"element": "Fe", "occu": 1.0}], "abc": [0, 0, 0]}],
                "lattice": {"matrix": np.eye(3).tolist()},
            },
            "deprecated": False,
            "builder_meta": {"license": "BY-C"},
        }
        rows = [
            example,
            dict(example, deprecated=True),
            dict(example, deprecated=None),
            dict(example, builder_meta={"license": "BY-NC"}),
            {"deprecated": False},
        ]
        counts = Counter()
        found = list(mp_summary(rows, counts))
        self.assertEqual(len(found), 1)
        self.assertEqual(found[0][:2], ("mp-example", [26]))
        self.assertEqual(counts, {"deprecated": 2, "other_license": 2, "surveyed": 5})


@unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "build the CPU extension in the workdir")
class TestExpanded(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import pxrd_cpu

        from pxrd.expand.precompute import init

        init()
        cls.backend = pxrd_cpu
        cls.z = np.array([11, 17, 11, 17], dtype="u1")
        cls.x = np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.5], [0.7, 0.1, 0.1], [0.2, 0.6, 0.6]])
        cls.lattice = np.array([[5.4, 0.0, 0.0], [0.2, 6.7, 0.0], [-0.3, 0.6, 7.0]])

    def test_equivalent_cells_and_polymorphs(self):
        def sig(z, x, lat):
            return self.backend.canonical(z.tobytes(), (x % 1).tobytes(), lat.tobytes())

        expected = sig(self.z, self.x, self.lattice)
        p = [3, 1, 2, 0]
        t = np.array([[0, 1, 0], [0, 0, -1], [1, 0, 0]], dtype=float)
        rotate = np.array([[0.8, 0.6, 0.0], [-0.6, 0.8, 0.0], [0.0, 0.0, 1.0]])
        self.assertEqual(
            expected, sig(self.z[p], self.x[p] @ t.T + 0.12345, t @ self.lattice @ rotate)
        )
        y = self.x.copy()
        y[1, 2] += 0.02
        self.assertNotEqual(expected, sig(self.z, y, self.lattice))
        self.assertNotEqual(expected, sig(self.z, self.x, self.lattice * 1.005))

    def test_sparse_patterns_and_scores(self):
        from pxrd.expand.sparse import SparseBank

        rows = [
            self.backend.pattern(self.z.tobytes(), self.x.tobytes(), (self.lattice * a).tobytes())
            for a in [1.0, 1.1]
        ]
        bank = object.__new__(SparseBank)
        bank.data = np.frombuffer(b"".join(rows), "u1")
        bank.spans = np.array(
            [[0, len(rows[0]) // 6], [len(rows[0]), len(rows[1]) // 6]], dtype=np.int64
        )
        dense = np.stack(
            [pattern(self.z, self.x @ (self.lattice * a), self.lattice * a) for a in [1.0, 1.1]]
        )
        np.testing.assert_allclose(bank.dense([0, 1]), dense, atol=2e-6)
        query = np.random.default_rng(1).normal(size=4251).astype("f")
        np.testing.assert_allclose(bank[[0, 1]] @ query, dense @ query, atol=4e-6)

    def test_bitwise_coverage(self):
        from pxrd.expand.sparse import ElementSets, bitpair

        labels = [{"Na"}, {"Cl"}, {"Cl", "Na", "Np"}]
        pairs = np.array([bitpair(s) for s in labels], dtype=np.uint64)
        sets = ElementSets(labels, [0, 1, 2], pairs)
        np.testing.assert_array_equal(sets.coverage({"Cl", "Np"}), [0, 1, 2])
        np.testing.assert_array_equal(sets.equal(labels[2]), [False, False, True])
        refs = np.eye(3)
        y = np.array([1.0, 0.6, 0])
        self.assertEqual(pursuit(y, refs, sets, labels[2]), pursuit(y, refs, labels, labels[2]))
        self.assertEqual(
            select_parts([y], refs, sets, labels[2]), select_parts([y], refs, labels, labels[2])
        )

    @unittest.skipUnless(Path("expanded.db").exists(), "generate an expanded catalogue first")
    def test_join(self):
        from pxrd.expand.sparse import SparseBank
        from pxrd.library import connect

        bank = SparseBank()
        db = connect()
        size = len(bank.groups)
        self.assertEqual(db.execute("select count(*) from systems").fetchone()[0], size)
        for key in np.random.default_rng(27).integers(1, size + 1, 64):
            nums, pos, cell = db.execute(
                "select numbers,positions,cell from systems where id=?", (int(key),)
            ).fetchone()
            ref = pattern(
                np.frombuffer(nums, "<i4"),
                np.frombuffer(pos, "<f8").reshape(-1, 3),
                np.frombuffer(cell, "<f8").reshape(3, 3),
            )
            got = bank.dense([key - 1])[0]
            self.assertGreater(float(ref @ got), 0.99999)


class TestProgressive(unittest.TestCase):
    def test_alias_labels(self):
        from pxrd.expand.merge import ORDER
        from pxrd.expand.progressive import STAGES, stage

        self.assertEqual(len(ORDER), 95)
        self.assertEqual({stage(s) for s in ORDER}, set(range(len(STAGES))))
        self.assertEqual(stage("mp23"), stage("mp"))
        self.assertEqual(stage("alex00"), stage("pbe57"))
        self.assertNotEqual(stage("mp500"), stage("mp"))

    def test_shared_candidate_does_not_complete_two_phases(self):
        from unittest.mock import patch

        from pxrd.expand import progressive

        # The first source offers one crystal matching both phases. The second
        # provides a distinct crystal matching only the first phase.
        with (
            patch.object(progressive, "priority", [255, 0, 1], create=True),
            patch.object(
                progressive.audit, "find_matches", return_value=([[1, 2], [1]], [True, True], 3)
            ),
        ):
            _, _, stages, _ = progressive.evaluate(("s", ["a", "b"]))
        self.assertEqual(stages[0]["present_phases"], 2)
        self.assertEqual(stages[0]["structure"], 0)
        self.assertEqual(stages[1]["structure"], 1)

    def test_reduced(self):
        from pxrd.expand.merge import reduced

        self.assertEqual(reduced([26, 8, 8, 8, 26] * 4), bytes([8, 8, 8, 26, 26]))
        self.assertNotEqual(reduced([26, 8]), reduced([26, 8, 8]))
