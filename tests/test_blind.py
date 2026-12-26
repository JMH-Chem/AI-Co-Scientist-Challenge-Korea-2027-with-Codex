"""Order and ID changes must preserve profiles, duplicates and phase multiplicity."""

import json
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch

import numpy as np

from pxrd.refit import blind


class BlindBatchTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.parent = Path(folder.name)

    def test_identity_replaced_permutation_with_faithful_byte_order(self):
        rows = [{"sample_id": f"old-{i}", "elements": ["Al", "Fe"]} for i in range(2000)]
        y = np.arange(8000, dtype="<f4").reshape(2000, 4)
        order = blind.arrange(2000)
        self.assertEqual(order, blind.arrange(2000))
        self.assertEqual(set(range(2000)), {i for i, _ in order})
        self.assertEqual(2000, len({key for _, key in order}))
        self.assertNotEqual(list(range(2000)), [i for i, _ in order])
        rec, profiles = blind.chunk(rows, y, order)
        for j, (i, key) in enumerate(order):
            self.assertEqual(rec[j]["sample_id"], key)
            self.assertTrue(key.startswith("blind-"))
            self.assertEqual(rec[j]["elements"], rows[i]["elements"])
            self.assertEqual(profiles[j].tobytes(), y[i].tobytes())
            self.assertEqual(rows[i]["sample_id"], f"old-{i}")

    def archive(self, name, predictions, cifs):
        path = self.parent / name
        with zipfile.ZipFile(path, "x") as z:
            z.writestr("predictions.json", json.dumps(predictions))
            for filename, payload in cifs.items():
                z.writestr(filename, payload)
        return blind.signatures(path)

    def test_cif_filenames_and_order_are_unimportant_but_duplicates_are_not(self):
        a, b, c = "cifs/union_8.cif", "cifs/indexed_000001.cif", "cifs/indexed_000002.cif"
        first = self.archive("one", {"s": [a, b, b]}, {a: b"Al", b: b"Zn"})
        same = self.archive("two", {"s": [c, c, a]}, {a: b"Al", c: b"Zn"})
        count = self.archive("three", {"s": [c, a]}, {a: b"Al", c: b"Zn"})
        changed = self.archive("four", {"s": [c, c, a]}, {a: b"Al", c: b"Zn!"})
        self.assertEqual(first, same)
        self.assertEqual(blind.changes.compare(same, count)["count_changed"], 1)
        self.assertEqual(blind.changes.compare(same, changed)["fixed_count_changed"], 1)

    def test_extra_paths_and_blank_cifs_are_rejected(self):
        for i, filename in enumerate(("../bad", "cifs/union_17.cif")):
            with self.assertRaises(ValueError):
                self.archive(str(i), {"s": [filename]}, {filename: b"" if i else b"Al"})
        name = "cifs/union_3.cif"
        with self.assertRaises(ValueError):
            self.archive("extra", {"s": [name]}, {name: b"Fe", "result": b"wrong"})

    def test_manifest_rejects_duplicates_omissions_and_changed_files(self):
        f = self.parent / "observations"
        seal = self.parent / "files"
        f.write_bytes(b"obs")
        record = blind.digest(f) + "  observations\n"
        seal.write_text(record)
        pin = blind.digest(seal)
        blind.check(seal, pin, {"observations"})
        with self.assertRaises(ValueError):
            blind.check(seal, pin, {"observations", "results"})
        f.write_bytes(b"changed")
        with self.assertRaises(ValueError):
            blind.check(seal, pin, {"observations"})
        seal.write_text(2 * record)
        with self.assertRaises(ValueError):
            blind.check(seal, blind.digest(seal), {"observations"})

    def test_previous_prediction_prevents_batch_restart(self):
        root = self.parent
        (root / "0").mkdir()
        (root / "0/old").touch()
        with patch.object(blind, "check"), self.assertRaises(FileExistsError):
            blind.predict(root, "", 0, root, root, 1)

    def test_pins_and_access_observer_are_both_required(self):
        (self.parent / "inputs").mkdir()
        lines = []
        for name in blind.FILES:
            path = self.parent / "inputs" / name
            path.write_bytes(b"obs")
            lines.append(blind.digest(path) + "  inputs/" + name)
        (self.parent / "forward.sha256").write_text("\n".join(lines))
        log = self.parent / "predict.log"
        log.write_text("PXRD_AUDIT_ACTIVE 123\n")
        self.assertEqual(blind.inputs(self.parent), 1)
        for msg in ("", "PXRD_AUDIT_ACTIVE\nPXRD_AUDIT_DENIED"):
            log.write_text(msg)
            with self.assertRaises(ValueError):
                blind.inputs(self.parent)
        log.write_text("PXRD_AUDIT_ACTIVE\n")
        path.write_bytes(b"other")
        with self.assertRaises(ValueError):
            blind.inputs(self.parent)
