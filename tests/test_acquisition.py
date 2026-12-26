"""Guard attribution of historical public coordinate nominations."""

import unittest
from pathlib import Path
from unittest.mock import patch

from pxrd.refit import acquisition as a

X = "cifs/union_1.cif"
Y = "cifs/union_2.cif"
Z = "cifs/union_3.cif"
G = "cifs/indexed_000004.cif"


class AcquisitionTests(unittest.TestCase):
    def test_mapping_requires_unique_observations_and_codes(self):
        rows = [("a", ["id1", "id2"]), ("b", ["id1"]), ("c", [])]
        self.assertEqual(a.nominations({"a", "b", "c"}, rows), {"id1": {"a", "b"}, "id2": {"a"}})
        for invalid in (rows[:-1], rows + [rows[0]], rows[:-1] + [("c", ["dup", "dup"])]):
            with self.assertRaises(ValueError):
                a.nominations({"a", "b", "c"}, invalid)

    def test_only_other_request_takes_precedence_at_sample_level(self):
        requests = {1: ("nomad_xml", {"a", "b"}), 2: ("cod_exp", {"a"})}
        results = {"a": [X, Y, Y], "b": [X, Y, G], "c": [X, Z], "d": [G, Z]}
        data = a.aggregate(results, results.keys(), {"b", "d"}, requests)
        self.assertEqual(
            data["phases"],
            dict(own_only=2, own_and_others=2, others_only=2, generated=2, other_public=2),
        )
        self.assertEqual(data["sources"]["nomad_xml"]["others_only"], 1)
        self.assertEqual(data["sources"]["cod_exp"]["own_only"], 2)
        self.assertEqual(
            data["observations"],
            {
                "others_only_present": dict(samples=2, correct=1),
                "own_present": dict(samples=1, correct=0),
                "no_direct_request": dict(samples=1, correct=1),
            },
        )

    def test_unmatched_source_missing_ids_and_unknown_rows_abort(self):
        for records, correct, owners in (
            ({"s": [X]}, {"s"}, set()),
            ({"s": [X]}, {"s"}, {"x"}),
            ({"s": [X]}, {"x"}, {"s"}),
            ({"x": [X]}, set(), {"s"}),
            ({"s": ["cifs/union_4639428.cif"]}, set(), {"s"}),
            ({"s": ["cifs/union_0.cif"]}, set(), {"s"}),
            ({"s": ["cifs/other_1.cif"]}, set(), {"s"}),
            ({"s": []}, set(), {"s"}),
            ({"s": [X] * 5}, set(), {"s"}),
        ):
            with self.subTest(records=records), self.assertRaises(ValueError):
                a.aggregate(records, {"s"}, correct, {1: ("nomad_final", owners)})

    def test_replay_of_public_requests_defaults_to_no_score_files(self):
        with (
            patch.object(a, "reproduce", return_value=({"a", "b"}, {"first": {"x": {"a", "b"}}})),
            patch.object(a, "catalogue", return_value={1: ("nomad_final", {"a", "b"})}),
            patch.object(a, "analyze", side_effect=AssertionError("score access")),
        ):
            data = a.audit(Path.cwd(), None, 1)
        self.assertEqual(data["sources"]["first"], dict(ids=1, requests=2, shared=1))
        self.assertNotIn("methods", data)
        with self.assertRaises(ValueError):
            a.audit(Path.cwd(), None, 1, Path("ledger"))
        with self.assertRaises(ValueError):
            a.audit(Path.cwd(), None, 1, frozen="a" * 64)

    def test_acquisition_pins_cover_offline_sources_only(self):
        listing = Path(__file__).resolve().parents[1] / "docs/acquisition-inputs.sha256"
        self.assertEqual(a.digest(listing), a.PIN)
        names = [row.split("  ")[1] for row in listing.read_text().splitlines()]
        self.assertEqual(len(names), len(set(names)))
        self.assertEqual(len(names), 99)
        self.assertTrue(all("reference" not in k and "results" not in k for k in names))
