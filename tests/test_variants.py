"""Only the undeployed Alexandria geometries can enter the extra search."""

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from pxrd.prototypes import geometry_audit, variants


def candidate(name, x, shift=0):
    frac = (np.array([[0, 0, 0], [x, 0.25, 0.5]]) + shift) % 1
    model = dict(family="ortho", cell=np.eye(3).tolist(), frac=frac.tolist(), sites=[0, 1])
    return name + ".cif", np.zeros(3), model


class VariantTests(unittest.TestCase):
    def test_distance_is_periodic_and_skips_repeated_geometry(self):
        a = candidate("a", 0.1)
        b = candidate("b", 0.1, 0.79)
        c = candidate("c", 0.49)
        d = candidate("d", 0.35)
        np.testing.assert_allclose(variants.descriptor(*a[1:]), variants.descriptor(*b[1:]))
        rows = [b, d, c, a]
        for order in [rows, rows[::-1]]:
            self.assertEqual([r[0] for r in variants.diverse(order)], ["a.cif", "c.cif", "d.cif"])
        bad = dict(a[2], cell=(np.eye(3) * 2).tolist())
        with self.assertRaisesRegex(ValueError, "normalized"):
            variants.descriptor(a[1], bad)

    def test_omits_identical_published_centre_but_keeps_unseen_groups(self):
        a, b = candidate("a", 0.1), candidate("b", 0.45)
        rows = {(62, 2, ("a", "b")): [a, b], (64, 2, ("c", "d")): [candidate("c", 0.1)]}
        past = {"alex-a": dict(a[2], identifier="alex-a")}
        self.assertEqual(
            [r["identifier"] for r in variants.extra(rows, past)], ["alex-b", "alex-c"]
        )
        self.assertEqual(len(variants.extra(rows, {})), 3)
        with self.assertRaisesRegex(ValueError, "changed"):
            variants.extra(rows, {"alex-b": dict(b[2], identifier="alex-b")})
        with self.assertRaisesRegex(ValueError, "unrecovered"):
            variants.extra(rows, {"ghost": {}})

    def test_locked_centre_and_source(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "axis-templates.json").write_text(json.dumps({}))
            with self.assertRaisesRegex(ValueError, "changed"):
                variants.extract(root / "archive", root, root / "export.json")
            self.assertFalse((root / "export.json").exists())

    def test_support_diagnostic_cannot_count_a_leaked_parent(self):
        record = {"model": dict(parents=[20], dev=1e5)}
        with self.assertRaisesRegex(ValueError, "missing"):
            geometry_audit.count([[10, 20]], [record], [20], None)
        result = geometry_audit.count([[10, 30]], [record], [10], None)
        self.assertEqual(result["totals"], {"high": 1})
