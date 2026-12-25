"""Only supported, licensed cells from the registered summary pass through."""

import io
import json
import unittest
from collections import Counter

from pxrd.expand.mp_history import filtered, layout, project
from pxrd.library import masks


def record(element="Fe", license_name="BY-C", occ=1.0):
    return dict(
        material_id="unit",
        deprecated=False,
        builder_meta=dict(license=license_name),
        structure=dict(
            sites=[dict(abc=[0, 0, 0], species=[dict(element=element, occu=occ)])],
            lattice=dict(matrix=[[3, 0, 0], [0, 3, 0], [0, 0, 3]], volume=27),
        ),
    )


class HistoryTests(unittest.TestCase):
    def test_reject_before_structure_read(self):
        rows = [
            record(),
            record(occ=0.8),
            dict(deprecated=True),
            dict(deprecated=False, builder_meta=dict(license="BY-NC")),
            dict(deprecated=False),
        ]
        out = io.BytesIO()
        counts = project(map(json.dumps, rows), out)
        self.assertEqual(
            counts, dict(surveyed=5, retained=1, unsupported=1, deprecated=1, other_license=2)
        )
        self.assertEqual(json.loads(out.getvalue())[0], "unit")

    def test_overlap_and_geometry(self):
        out = io.BytesIO()
        project(map(json.dumps, [record(), record(), record("Ca")]), out)
        table = masks([["Fe"]])
        emitted, stats = set(), Counter()
        data = out.getvalue().splitlines()
        self.assertEqual(len(list(filtered(data, stats, table, set(), emitted))), 1)
        self.assertEqual(stats, Counter(repeated=1, ineligible=1))
        self.assertFalse(list(filtered(data, stats, table, emitted, set())))
        self.assertEqual(stats["in_summary"], 2)
        bad = json.loads(data[0])
        bad[-1] = 20
        with self.assertRaises(ValueError):
            list(filtered([json.dumps(bad)], stats, table, set(), set()))

    def test_layout(self):
        entries = [
            dict(key=f"collections/2025-09-25/summary/{i:036d}.jsonl.gz", size=20_000_000)
            for i in range(21)
        ]
        entries[-1]["size"] = 9_114_391
        layout(entries)
        with self.assertRaises(ValueError):
            layout(entries[::-1])
        with self.assertRaises(ValueError):
            layout(entries[1:])
        entries[-1]["key"] = "other"
        with self.assertRaises(ValueError):
            layout(entries)
