import hashlib
import io
import tarfile
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from pxrd.prototypes import package


class TemplatePackageTest(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.docs = self.root / "docs"
        self.docs.mkdir()
        (self.root / "precision").mkdir()
        self.payload = self.root / "precision" / "example.json"
        self.sources = self.docs / "example-sources.md"
        self.payload.write_bytes(b"[]")
        self.sources.write_bytes(b"public examples")
        (self.root / "precision" / "unrelated").write_bytes(b"other contents")
        pins = tuple(
            hashlib.sha256(p.read_bytes()).hexdigest() for p in [self.payload, self.sources]
        )
        mock = patch.dict(package.INPUTS, example=pins)
        mock.start()
        self.addCleanup(mock.stop)

    def test_exact_members_and_header(self):
        data = package.template_tar(self.root, self.docs, "example")
        self.assertEqual(data, package.template_tar(self.root, self.docs, "example"))
        with tarfile.open(fileobj=io.BytesIO(data)) as bundle:
            self.assertEqual(bundle.getnames(), ["precision/example.json", "example-sources.md"])
            for entry, original in zip(bundle, (self.payload, self.sources), strict=True):
                self.assertTrue(entry.isfile())
                self.assertEqual(entry.mtime, 0)
                self.assertEqual(bundle.extractfile(entry).read(), original.read_bytes())

    def test_content_checks_before_compression(self):
        for path in (self.sources, self.payload):
            previous = path.read_bytes()
            path.write_bytes(b"altered")
            with self.assertRaisesRegex(ValueError, "changed template"):
                package.template_tar(self.root, self.docs, "example")
            path.write_bytes(previous)

    def test_no_overwrite(self):
        with self.assertRaises(FileExistsError):
            package.package(self.root, self.docs, "example", self.payload)
        self.assertEqual(self.payload.read_bytes(), b"[]")


class TemplateSourceTest(unittest.TestCase):
    def test_actual_provenance_files(self):
        docs = Path(__file__).resolve().parents[1] / "docs"
        for name, (_, pin) in package.INPUTS.items():
            self.assertEqual(
                hashlib.sha256((docs / f"{name}-sources.md").read_bytes()).hexdigest(), pin
            )
