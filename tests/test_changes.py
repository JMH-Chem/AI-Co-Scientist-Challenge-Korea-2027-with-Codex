import json
import tempfile
import unittest
from pathlib import Path

from pxrd.refit.changes import compare, report, signatures


class BlindCounts(unittest.TestCase):
    def test_cif_contents(self):
        with tempfile.TemporaryDirectory() as root:
            paths = [Path(root) / v for v in ("before", "after")]
            for idx, folder in enumerate(paths):
                (folder / "cifs").mkdir(parents=True)
                for item, content in [("c", "c"), ("d", "c" if idx else "x"), ("e", "e")]:
                    (folder / "cifs" / (item + ".cif")).write_text(content)
                data = {
                    "i": ["c", "e"] if idx else ["e", "c"],
                    "j": ["c", "d"],
                    "k": ["e"] if idx else ["c", "e"],
                }
                (folder / "predictions.json").write_text(
                    json.dumps({a: [f"cifs/{v}.cif" for v in values] for a, values in data.items()})
                )
            result = report(paths)[0]
            self.assertEqual(
                (result["total"], result["changed"], result["count_changed"]), (3, 2, 1)
            )
            self.assertNotIn("i", result)
            (paths[0] / "predictions.json").write_text('{"a":["../hidden.cif"]}')
            with self.assertRaises(ValueError):
                signatures(paths[0])
        with self.assertRaises(ValueError):
            compare({"j": (1,)}, {"i": (2,)})
