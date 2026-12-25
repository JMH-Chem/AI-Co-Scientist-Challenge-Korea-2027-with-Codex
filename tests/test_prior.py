"""The full prior comparison should work in a tree with no score files."""

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from pxrd.refit import prior


def write(folder, contents):
    (folder / "cifs").mkdir(parents=True)
    (folder / "cifs/a.cif").write_bytes(b"first")
    (folder / "cifs/b.cif").write_bytes(b"second")
    (folder / "predictions.json").write_text(
        json.dumps({str(k): [f"cifs/{v}.cif" for v in values] for k, values in enumerate(contents)})
    )


class PriorTests(unittest.TestCase):
    def test_no_score_access_and_legacy_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = root / "ledger"
            manifest.write_text("a" * 64 + "\tphysics-results.json\tA\n")
            write(root / "runs/physics", ["ab", "b", "a"])
            candidate = root / "jdb/runs/jreindex"
            write(candidate, ["ba", "a", "ab"])
            frozen = candidate.with_suffix(".sha256")
            frozen.write_text(
                "".join(
                    f"{prior.digest(file)}  {file.relative_to(root / 'jdb')}\n"
                    for file in candidate.rglob("*")
                    if file.is_file()
                )
            )
            args = (root, manifest, prior.digest(manifest), "jdb", "jreindex", prior.digest(frozen))
            with patch.object(prior, "TOTAL", 3):
                values = prior.differences(*args)
                self.assertEqual(
                    values, [dict(total=3, changed=2, fixed_count_changed=1, count_changed=1)]
                )
                with self.assertRaisesRegex(ValueError, "unverified"):
                    prior.differences(*args[:-1], "b" * 64)
                manifest.write_text("")
                with self.assertRaisesRegex(ValueError, "changed"):
                    prior.differences(*args)

    def test_reject_unsafe_or_repeated_prior(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            registry = root / "ledger"
            for filename in ("../unsafe", "/absolute", "a/../b", "two\\names", "a/space here"):
                registry.write_text("b" * 64 + f"\t{filename}-results.json\tQ\n")
                with self.assertRaisesRegex(ValueError, "invalid"):
                    list(prior.locations(root, registry, prior.digest(registry)))
            registry.write_text(("c" * 64 + "\txdb/xwindow-results.json\tX\n") * 2)
            with self.assertRaisesRegex(ValueError, "repeated"):
                list(prior.locations(root, registry, prior.digest(registry)))
