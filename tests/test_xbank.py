"""The X inference plan must not depend on synthetic or official outcomes."""

import tempfile
import unittest
from pathlib import Path

from pxrd.expand import xbank


class XBankTests(unittest.TestCase):
    def test_input_order_and_registration(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / "staging").mkdir()
            for name in (*xbank.CORE, *xbank.OPTIONAL):
                for ext in ("db", "json", "lines"):
                    (root / "staging" / f"{name}.{ext}").write_bytes(b"example")
            xbank.register(root, ["vcollections", "nomad_mp"])
            self.assertEqual(xbank.sources(root), [*xbank.CORE, "nomad_mp", "vcollections"])
            with self.assertRaises(FileExistsError):
                xbank.register(root, [])
            file = root / xbank.MANIFEST
            rows = file.read_text().splitlines()
            for changed in (
                rows[:-1],
                rows[::-1],
                rows + [rows[-1]],
                rows[:3] + rows[6:],
                [r.replace("mc3d_pbe_v1", "unknown") for r in rows],
                [r.replace("staging/", "../") for r in rows],
            ):
                file.write_text("\n".join(changed) + "\n")
                with self.assertRaises(ValueError):
                    xbank.sources(root)

    def test_rejects_missing_extra_and_invalid_names(self):
        for names in [["test"], ["nomad_mp", "nomad_mp"], ["nomad_oqmd"]]:
            with self.assertRaises(ValueError):
                xbank.order(names)
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            with self.assertRaises(ValueError):
                xbank.register(root, [])
            self.assertFalse((root / xbank.MANIFEST).exists())
