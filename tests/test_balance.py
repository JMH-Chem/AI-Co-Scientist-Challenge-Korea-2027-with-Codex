import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np


@unittest.skipUnless(
    importlib.util.find_spec("pxrd_cpu") and importlib.util.find_spec("pxrd_response"),
    "requires the structural search environment",
)
class PublicFrequencyTests(unittest.TestCase):
    def test_frequencies(self):
        from pxrd.refit.frequency import BASE, SEED, SIZE, distribution

        info = dict(base=BASE, seed=SEED, size=SIZE, missing=2, counts={"1/a": SIZE - 2})
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "table"
            path.write_text(json.dumps(info))
            self.assertEqual(distribution(path), info["counts"])
            info["counts"]["1/a"] -= 3
            path.write_text(json.dumps(info))
            with self.assertRaises(ValueError):
                distribution(path)

    def test_common_and_rare(self):
        from pxrd.refit.balance import ARMS, decide, penalty

        count = {1: 2000, 2: 1, 4: 10}.__getitem__
        groups = {(1, 4): (0, 0), (2, 4): (0.5, 0.1)}
        got, n = decide(groups, lambda a, b: False, count)
        self.assertEqual(n, 2)
        self.assertEqual(tuple(got), ARMS)
        for cost in ("wls", "blend"):
            self.assertEqual(got[f"{cost}_raw"], (1, 4))
            self.assertEqual(got[f"{cost}_full_pool"], (2, 4))
        self.assertEqual(penalty((1, 4), count), penalty((4, 1), count))

    def test_dont_merge_chain_or_far_tails(self):
        from pxrd.refit.balance import decide, neighborhood

        groups = [(1,), (2,), (3,)]

        def match(a, b):
            return abs(a[0] - b[0]) == 1

        self.assertEqual(neighborhood(groups, match), [[0, 1], [1, 0, 2], [2, 1]])
        costs = {(1,): (2, 2), (2,): (2.5, 2.5), (3,): (2.1, 2.1), (5,): (60, 60)}
        result, kept = decide(costs, match, lambda r: 0)
        self.assertEqual(kept, 3)
        self.assertEqual(result["wls_raw"], (1,))
        self.assertEqual(result["wls_raw_pool"], (2,))
        self.assertEqual(result["wls_full_pool"], (2,))

    def test_no_lookup_when_separated_or_invalid(self):
        from pxrd.refit.balance import decide

        def forbidden(*args):
            raise AssertionError("unexpected lookup")

        costs = {(1,): (7000, 6000), (2,): (7021, 6022)}
        result, n = decide(costs, forbidden, forbidden)
        self.assertEqual(n, 1)
        self.assertEqual(set(result.values()), {(1,)})
        with self.assertRaises(ValueError):
            decide({(1,): (np.inf, 0)}, forbidden, forbidden)
        with self.assertRaises(ValueError):
            decide({}, forbidden, forbidden)

    def test_only_registered_ranker_is_exported(self):
        from pxrd.refit.balance import retain

        old = {"original": [1, 4], "contrast_wls": [2, 4]}
        picks = {"f": [2, 4], "wls_raw": (2, 4), "blend_mild_pool": (3, 4)}
        new = retain(picks, old, "blend_mild_pool")
        self.assertEqual(new, {"f": [2, 4], "original": [1, 4], "balanced": (3, 4)})
        self.assertIs(picks, retain(picks, old, None))
        with self.assertRaises(ValueError):
            retain(dict(picks, f=[1, 4]), old, "wls_raw")
        with self.assertRaises(ValueError):
            retain(dict(picks, wls_raw=[1]), old, "wls_raw")
