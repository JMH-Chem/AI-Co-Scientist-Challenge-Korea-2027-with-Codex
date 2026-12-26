"""Aggregate checks on anonymous artificial public lists and mock outcomes."""

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from pxrd.refit import panel_overlap as audit
from pxrd.refit.lineup import digest


class PanelOverlapTests(unittest.TestCase):
    def test_recompute_reduced_atomic_ratio(self):
        numbers = np.array([8, 1, 8, 1, 1, 1], dtype="<i4")
        self.assertEqual(audit.normalized(numbers.tobytes()), bytes([1, 1, 8]))
        self.assertEqual(audit.normalized(numbers[::-1].tobytes()), bytes([1, 1, 8]))
        for x in ([], [0], [119]):
            with self.assertRaises(ValueError):
                audit.normalized(np.array(x, dtype="<i4").tobytes())

    def test_ranking_is_one_based_and_pairs_are_deduplicated(self):
        rows = "[[1,2],[1,2],[1,3]]"
        self.assertEqual(audit.indices(rows), {1, 2, 3})
        self.assertEqual(audit.indices(rows, ranking=True), {0, 1, 2})
        with self.assertRaises(ValueError):
            audit.indices("[[0]]", ranking=True)
        with self.assertRaises(ValueError):
            audit.indices("[[true]]")

    def test_aggregate_shared_types_and_row_counts(self):
        groups = {"one": [(1, "a"), (2, "b")], "two": [(1, "a"), (1, "a"), (3, "c")]}
        self.assertEqual(
            audit.type_comparisons(groups), {"one / two": dict(shared_types=1, right_rows=2)}
        )

    def test_formula_phase_and_observation_denominators(self):
        rows = [("x", "x"), ("y", "x"), ("y",), ("z",)]
        pools = {"training": {"x", "a"}, "all": {"x", "y", "a"}}
        data = audit.membership(rows, pools, {"baseline": [True, False, True, False]})
        self.assertEqual(data["distinct_development"], 3)
        self.assertEqual(
            data["overlap"]["training"], dict(distinct=2, shared=1, phases=3, observations=2)
        )
        self.assertEqual(data["subsets"]["training"]["shared"]["all"], dict(n=2, baseline=1))
        self.assertEqual(data["subsets"]["training"]["other"]["2"], dict(n=0, baseline=0))
        self.assertEqual(data["subsets"]["all"]["shared"]["1"], dict(n=1, baseline=1))
        with self.assertRaises(ValueError):
            audit.membership(rows, pools, {"bad": [1]})

    def test_grade_digest_and_manifest_chain(self):
        with tempfile.TemporaryDirectory() as path:
            folder = Path(path)
            draw = folder / "draw.sha256"
            draw.write_text("forecast inputs")
            frozen = folder / "frozen.json"
            frozen.write_text(json.dumps({"draw": digest(draw)}))
            score = folder / "score.json"
            score.write_text(json.dumps({"frozen": digest(frozen)}))
            pin = digest(score)
            audit.completed(folder, pin)
            draw.write_text("edited")
            with self.assertRaisesRegex(ValueError, "draw"):
                audit.completed(folder, pin)
            frozen.write_text("edited")
            with self.assertRaisesRegex(ValueError, "forecasts"):
                audit.completed(folder, pin)


if __name__ == "__main__":
    unittest.main()
