"""Verify the separation of ranker training, public rows and spectra."""

import tempfile
import unittest
from pathlib import Path

from pxrd.refit.lineup import digest
from pxrd.search import feature_draw as draw


class FeatureDrawTests(unittest.TestCase):
    def test_balanced_reduced_groups_and_sorted_elements(self):
        rows = list(range(7))
        groups = [{"O"}, {"Zn"}, {"Zn"}, {"H"}, {"Au"}, {"O"}, {"Zr"}]
        self.assertEqual(
            draw.layout(rows, groups),
            [([0, 1, 2], ["O", "Zn"]), ([3, 4, 5, 6], ["H", "O", "Zr", "Au"])],
        )
        for bad in [rows[:-1], [0] * 7]:
            with self.assertRaises(ValueError):
                draw.layout(bad, groups)

    def test_inference_uses_only_two_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / "inputs").mkdir()
            manifest = d / "draw.sha256"
            with manifest.open("x") as out:
                for name in (*draw.INPUTS, *draw.PRIVATE):
                    (d / name).write_text(name)
                    print(digest(d / name), name, sep="  ", file=out)
            pin = digest(manifest)
            draw.verify_draw(d, pin, labels=True)
            (d / draw.PRIVATE[0]).write_text("withheld")
            draw.verify_draw(d, pin)
            with self.assertRaisesRegex(ValueError, "changed"):
                draw.verify_draw(d, pin, labels=True)
            (d / draw.INPUTS[0]).write_text("changed")
            with self.assertRaisesRegex(ValueError, "changed"):
                draw.verify_draw(d, pin)
            with self.assertRaisesRegex(ValueError, "digest"):
                draw.verify_draw(d, "x")
            manifest.write_text(manifest.read_text() + "x  outside\n")
            with self.assertRaisesRegex(ValueError, "unregistered"):
                draw.verify_draw(d, digest(manifest))
