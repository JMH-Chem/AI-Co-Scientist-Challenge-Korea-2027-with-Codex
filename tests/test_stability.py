"""Stratified resampling must preserve pairs and never publish sample records."""

import hashlib
import itertools
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from pxrd.refit.report import GROUPS, registry, render, summary
from pxrd.refit.stability import exact, holm, interval, paired


class TestStability(unittest.TestCase):
    def test_enumerated_pairs(self):
        # Exhaust the 3^3 * 4^4 possible resamples with their multiplicities.
        outcomes = [[-1, 0, 1]] * 3 + [[1, 1, 0, 0]] * 4
        draws = sorted(sum(item) for item in itertools.product(*outcomes))
        expected = np.quantile(draws, [0.025, 0.975], method="inverted_cdf")
        self.assertEqual(interval(((3, 1, 1), (4, 2, 0))), expected.tolist())
        self.assertEqual(interval(((1000, 1000, 0), (300, 0, 300))), [700, 700])
        self.assertEqual(interval(((1000, 0, 0),)), [0, 0])
        for arg in [(), ((4, 3, 2),), ((9, 3, -1),), ((0, 0, 0),)]:
            with self.assertRaises(ValueError):
                interval(arg)

    def test_exact(self):
        self.assertEqual(exact(4, 1), 0.375)
        self.assertEqual(exact(1, 4), 0.375)
        self.assertEqual(exact(8, 0), 0.0078125)
        self.assertEqual(exact(0, 0), 1.0)
        self.assertEqual(exact(1000, 1000), 1.0)

    def test_holm(self):
        self.assertEqual(holm([]), [])
        values = (0.03, 0.001, 0.03, 0.07, 0.81, 0.9)
        np.testing.assert_allclose(holm(iter(values)), [0.15, 0.006, 0.15, 0.21, 1.0, 1.0])
        for value in (1.2, -0.2, np.nan):
            with self.assertRaises(ValueError):
                holm([value])

    def test_includes_all_unordered_pairs(self):
        index = {k: ["one"] for k in range(9)}
        all_ids = set(index)
        ok = [all_ids, set(), all_ids]
        matrix = paired(index, (9,), all_ids, [[9], [0], [9]], ok)
        self.assertEqual(matrix[2][0][3:], [1.0, 1.0])
        self.assertEqual(matrix[1][0][3:], [1 / 256, 3 / 256])
        self.assertEqual(matrix[1][0][3:], matrix[2][1][3:])

    def test_registry(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            manifest = folder / "scores.tsv"
            digest = hashlib.sha256(b"{}").hexdigest()
            lines = []
            for k in ("a", "b"):
                (folder / f"{k}-results.json").write_bytes(b"{}")
                lines.append(f"{digest}\t{k}-results.json\t{k.upper()}")
            manifest.write_text("\n".join(lines))
            self.assertEqual(registry(manifest, folder)[1], ("B", folder / "b-results.json"))
            for bad in (
                lines[1],
                lines[0].replace("a-results", "../a-results"),
                lines[0].replace("a-results", "b-results"),
                lines[0][:-1] + "B",
                "0" * 64 + lines[0][64:],
            ):
                manifest.write_text("\n".join((bad, lines[1])))
                with self.assertRaises(ValueError):
                    registry(manifest, folder)

    def test_hit_counts_must_agree(self):
        samples = dict(a=[1], b=[2], c=[3, 4])
        ok = [{"a", "b"}, {"b", "c"}]
        matrix = paired(samples, [2, 1], samples.keys(), [[2, 0], [1, 1]], ok)
        self.assertEqual(matrix[1][0][:2], [[0, 1], [1, 0]])
        for group, phases in [([1, 2], [[2, 0], [1, 1]]), ([2, 1], [[1, 1], [1, 1]])]:
            with self.assertRaises(ValueError):
                paired(samples, group, samples.keys(), phases, ok)
        with self.assertRaises(ValueError):
            paired(dict(a="x"), [1], {"a"}, [[1]], [{"a"}])

    def test_report_excludes_private_index(self):
        counts = {
            f"private-{i}-{j}": ["private.cif"] * i
            for i, size in enumerate(GROUPS, 1)
            for j in range(size)
        }
        data = dict(
            samples={k: False for k in counts},
            correct=0,
            total=sum(GROUPS),
            by_phase_count={
                str(i): dict(total=size, correct=0, accuracy_percent=0.0)
                for i, size in enumerate(GROUPS, 1)
            },
        )
        with tempfile.TemporaryDirectory() as folder:
            index, score = Path(folder) / "index", Path(folder) / "score"
            score.write_text(json.dumps(data))
            index.write_text(json.dumps(counts))
            model = summary([("A", score), ("B", score)], [], phase_index=index)
            self.assertEqual(model["stability"][1][0][2], [0, 0])
            self.assertNotIn("private", render(model))
