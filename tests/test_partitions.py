"""Anonymous repartitioning preserves occupied sites and complete orbits."""

import hashlib
import itertools
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from pxrd.prototypes import partitions as p


class PartitionsTest(unittest.TestCase):
    def test_set_partitions_exactly_once(self):
        for n, counts in ((3, (3, 1)), (4, (7, 6))):
            divisions = p.divisions(n)
            self.assertEqual(tuple(sum(max(d) == i for d in divisions) for i in (1, 2)), counts)
            expected = {
                p.canonical(row)
                for row in itertools.product(range(3), repeat=n)
                if len(set(row)) > 1
            }
            self.assertEqual(len(divisions), len(expected))
            self.assertEqual(set(divisions), expected)
        with self.assertRaises(ValueError):
            p.divisions(2)

    def test_same_element_occurs_on_independent_orbits(self):
        eq = [0, 1, 0, 3, 3]
        first = list(p.alternatives([1, 2, 1, 2, 2], eq, "ababb"))
        second = list(p.alternatives([5, 1, 5, 1, 1], [2, 1, 2, 4, 4], "ababb"))
        self.assertEqual(first, second)
        self.assertEqual(len(first), 3)
        for key, labels in first:
            self.assertEqual(labels[0], labels[2])
            self.assertEqual(labels[3], labels[4])
            self.assertNotEqual(labels, (0, 1, 0, 1, 1))
            self.assertEqual(sum(n for group in key for _, n in group), 5)
        with self.assertRaises(ValueError):
            list(p.alternatives([3, 3, 2, 3, 3], eq, "ababb"))

    def test_repeat_letter_preserves_multiplicity(self):
        records = dict(p.alternatives([1, 2, 3], [0, 1, 2], "aaa"))
        self.assertIn(((("a", 1),), (("a", 1), ("a", 1))), records)

    def test_collected_groups_are_order_independent(self):
        example = {
            "family": "ortho",
            "cell": np.eye(3).tolist(),
            "frac": [[0, 0, 0], [0.5, 0.5, 0.5], [0, 0.5, 0.5]],
            "sites": [0, 1, 2],
        }
        ds = SimpleNamespace(number=47, equivalent_atoms=[0, 1, 2], wyckoffs="abc")
        with patch.object(p.spglib, "get_symmetry_dataset", return_value=ds):
            rows = {str(i): dict(example, identifier=str(i)) for i in range(35)}
            forward, stats = p.collect(rows)
            reverse, _ = p.collect(dict(reversed(list(rows.items()))))
        self.assertEqual(stats["assignments"], 35 * 3)
        a, b = p.representatives(rows, forward), p.representatives(rows, reverse)
        self.assertEqual(a, b)
        self.assertEqual(len(a["ortho2"]), 3)
        for _, _, result in a["ortho2"]:
            self.assertEqual(result["frac"], example["frac"])
            self.assertEqual(result["cell"], example["cell"])

    def test_wrong_release_and_duplicate_identifier_are_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            expect = {}
            for j in (1, 2):
                data = json.dumps({"models": [dict(identifier="duplicate", sites=[j])]}).encode()
                (root / str(j)).write_bytes(data)
                expect[str(j)] = hashlib.sha256(data).hexdigest()
            with patch.object(p, "INPUTS", expect):
                with self.assertRaisesRegex(ValueError, "repeated identifier"):
                    p.sources(root)
                (root / "1").write_bytes(b"bad input")
                with self.assertRaisesRegex(ValueError, "unregistered"):
                    p.sources(root)

    def test_random_control_order_and_readback(self):
        from pxrd.prototypes import partitions_reach as reach

        def unit(k, kind, i):
            matrix = np.diag([1, 1, 1]) if kind == "axial" else np.diag([0.9, 1.0, 1 / 0.9])
            sites = list(range(k))
            return dict(
                identifier=f"parts-{i:06d}",
                family=kind,
                cell=matrix.tolist(),
                frac=[[i / 1000, 0, 0], [0.5, 0.5, 0.5], [0.5, 0.5, 0]][:k],
                sites=sites,
            )

        motifs = [unit(2, "axial", i) for i in range(10)]
        for k, kind in ((3, "axial"), (2, "ortho"), (3, "ortho")):
            motifs.append(unit(k, kind, len(motifs)))
        meta = dict(
            inputs=p.INPUTS,
            cap=p.CAP,
            pool=p.POOL,
            symprec=p.SYMPREC,
            reference=p.REFERENCE,
            maximum=p.MAXIMUM,
            eligible=len(motifs),
            counts={"axial2": 10, "axial3": 1, "ortho2": 1, "ortho3": 1},
        )
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "bank.json"

            def save():
                path.write_text(json.dumps(dict(models=motifs, summary=meta)))
                return hashlib.sha256(path.read_bytes()).hexdigest()

            original = save()
            rows = p.read(path, original)
            self.assertEqual(rows, motifs)
            labels = []
            for _ in range(2):
                rng = np.random.default_rng(reach.SEED)
                with patch.object(reach.decorate.Model, "plausible", return_value=True):
                    trials = list(reach.controls(rows, "axial", 2, rng))
                self.assertEqual(len(trials), 8)
                self.assertTrue(all(tuple(t.atomic_numbers) == (22, 34) for t in trials))
                np.testing.assert_allclose([t.volume for t in trials], 40)
                labels.append([t.frac_coords[0, 0] for t in trials])
            self.assertEqual(len(set(labels[0])), 8)
            self.assertEqual(labels[0], labels[1])
            with self.assertRaisesRegex(ValueError, "too few"):
                list(reach.controls(rows, "ortho", 3, np.random.default_rng(1)))
            motifs[0]["source"] = "not permitted"
            changed = save()
            with self.assertRaisesRegex(ValueError, "unregistered"):
                p.read(path, original)
            with self.assertRaisesRegex(ValueError, "invalid"):
                p.read(path, changed)
