"""Keep the original seven forecasts separate from scoring and simulation data."""

import hashlib
import io
import json
import tempfile
import unittest
from pathlib import Path
from zipfile import ZipFile

from pxrd.refit import retry_grade, retry_pack


def example(names, extra=()):
    buf = io.BytesIO()
    with ZipFile(buf, "w") as z:
        z.writestr("predictions.json", json.dumps({"s": names}))
        for item in (*sorted(set(names)), *extra):
            z.writestr(item, b"test")
    return ZipFile(buf)


class RetryPackageTests(unittest.TestCase):
    def test_allowed_files_only(self):
        with example(["cifs/union_1.cif"]) as z:
            self.assertEqual(retry_pack.validate(z, 1, 1), ("s",))
            with self.assertRaisesRegex(ValueError, "predictions"):
                retry_pack.validate(z, 1, 2)
        with example(["cifs/union_1.cif"], ["scores.json"]) as z:
            with self.assertRaisesRegex(ValueError, "unexpected"):
                retry_pack.validate(z, 1, 1)
        for path in ["../x.cif", "/x.cif", "notcifs/union_1.cif", "cifs/truth.json"]:
            with example([path]) as z, self.assertRaisesRegex(ValueError, "unexpected"):
                retry_pack.validate(z, 1, 1)

    def test_archive_registry_and_distinct_names(self):
        self.assertEqual(tuple(retry_grade.expected()), retry_pack.ARMS)
        self.assertEqual(len(set(map(retry_pack.member, retry_pack.ARMS))), 7)
        self.assertEqual(retry_pack.source("D40"), Path("runs/retry_d40"))
        with self.assertRaises(ValueError):
            retry_pack.source("other")
        with self.assertRaisesRegex(ValueError, "distinct"):
            retry_grade.run(None, None, None, None, ["B80", "B80"])

    def test_separate_control_registry_and_archives(self):
        self.assertEqual(tuple(retry_grade.expected(features=True)), ("D0", "C40", "C0"))
        self.assertFalse(set(retry_pack.ARMS) & set(retry_pack.CONTROLS))
        self.assertEqual(retry_pack.source("C40"), Path("runs/retry_c40"))
        with self.assertRaisesRegex(ValueError, "distinct"):
            retry_grade.run(None, None, None, None, ["D0"])
        with self.assertRaisesRegex(ValueError, "distinct"):
            retry_grade.run(None, None, None, None, ["D40"], features=True)
        with example(["cifs/union_1.cif"]) as fake:
            with self.assertRaisesRegex(ValueError, "submissions"):
                retry_grade.extract(fake, "D0", None, methods=retry_pack.CONTROLS)

    def test_pinned_score_and_internal_tallies(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp, "grade.json")
            record = dict(
                correct=1,
                total=2000,
                samples={str(i): int(i == 1) for i in range(2000)},
                by_phase_count={"1": {"correct": 1}},
            )
            path.write_text(json.dumps(record))
            pin = hashlib.sha256(path.read_bytes()).hexdigest()
            self.assertEqual(retry_grade.result(path, pin), 1)
            record["correct"] = 2
            path.write_text(json.dumps(record))
            with self.assertRaisesRegex(ValueError, "differs"):
                retry_grade.result(path, pin)
            with self.assertRaisesRegex(ValueError, "inconsistent"):
                retry_grade.result(path, retry_grade.file_hash(path))
