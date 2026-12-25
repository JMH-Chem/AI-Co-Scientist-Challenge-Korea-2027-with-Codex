"""Anonymous archive parsing, grouping and preservation of prior decisions."""

import importlib.util
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from pxrd.prototypes import alexandria as alex


def dummy():
    return (
        "_symmetry_Int_Tables_number 1\n"
        "_cell_length_a 4\n_cell_length_b 4\n_cell_length_c 4\n"
        "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
        "_cell_volume 64\nloop_\n"
        + "\n".join(alex.FIELDS)
        + "\nXxa0+ Xxa0 1 0 0 0 1.0\nXxb0+ Xxb1 1 0.5 0.5 0.5 1.0\n"
    ).encode()


class ArchiveTest(unittest.TestCase):
    def test_anonymous_sites(self):
        key, shape, model = alex.describe(dummy(), 2, [1, 1], 221)
        self.assertEqual(key[:2], (221, 2))
        self.assertEqual(key[-1], ("a", "b"))
        self.assertEqual(model["sites"], [0, 1])
        self.assertEqual(model["family"], "cubic")
        self.assertAlmostEqual(np.linalg.det(model["cell"]), 1)
        np.testing.assert_allclose(shape, 0, atol=1e-10)
        self.assertEqual(alex.describe(dummy(), 2, [1, 1], 225), "symmetry")
        self.assertEqual(alex.describe(dummy(), 2, [1, 2], 221), "composition")
        self.assertEqual(alex.reduced([2, 2, 1, 1, 2, 2]), [1, 2])

    def test_out_of_scope_name_with_nine_groups(self):
        # Two files in the pinned archive reside in folder 8 but have labels A-I.
        formula = "ABCDE2F4G8H8I38"
        match = alex.PATH.fullmatch(f"prototypes/8/{formula}/{formula}_0_spg10.cif")
        self.assertIsNotNone(match)
        self.assertEqual(match[2], formula)
        self.assertIsNone(alex.PATH.fullmatch("prototypes/8/A9/B_0_spg10.cif"))

    def test_bad_source(self):
        for before, after in [
            (b"Xxa0+", b"Cs"),
            (b" 1.0", b" 0.5"),
            (b"0.5 ", b"nan "),
            (b"volume 64", b"volume 65"),
            (b"number 1", b"number 100"),
        ]:
            with self.assertRaises(ValueError):
                alex.anonymous(dummy().replace(before, after), 2)
        with TemporaryDirectory() as tmp:
            file = Path(tmp) / "x"
            file.write_bytes(dummy())
            with self.assertRaisesRegex(ValueError, "pinned archive"):
                alex.extract(file, file.with_suffix(".json"))

    def test_central_member_and_limit(self):
        key = (221, 2, ("a", "b"))
        items = [(name, np.array([value]), {}) for name, value in zip("dacb", [3, 1, 4, 2])]
        groups = {key: items, (221, 3, ("a", "c")): [items[0]]}
        caps = {"cubic": [1, 1, 1, 1]}
        self.assertEqual(alex.select(groups, caps), [{"identifier": "alex-b"}])
        self.assertEqual(alex.select({key: list(reversed(items))}, caps), alex.select(groups, caps))

    @unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "native search extensions")
    def test_preserve_window(self):
        from pxrd.prototypes.complete import propose

        state = dict(levels=[dict(rows=[1], dev=12000)])
        accepted = dict(original=[1], dev=12000, model=dict(dev=9500))
        row = propose(None, set(), state, [1], None, accepted=accepted, preserve_fraction=0.6)
        self.assertEqual(row["trials"], 0)
        self.assertIsNone(row["model"])
