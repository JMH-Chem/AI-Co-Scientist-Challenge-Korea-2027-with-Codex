"""Offline overview tests use artificial scores and predictions only."""

import io
import json
import tempfile
import unittest
from pathlib import Path
from zipfile import ZipFile

from pxrd.refit import kit


def fake_model():
    labels = [*kit.TRIALS, *kit.STEPS]
    labels.extend(f"test-{k}" for k in range(114 - len(labels)))
    labels.extend(("J · FINE", "N · FINE"))
    return dict(
        labels=labels,
        groups=(1000, 334, 333, 333),
        results=[[i, 0, 0, 0] for i in range(114)] + [[980, 310, 308, 279]] * 2,
        gained=[[max(0, j - i) for j in range(116)] for i in range(116)],
    )


def submission(extra=None):
    rows = {str(i): ["cifs/row-1.cif"] for i in range(2000)}
    paths = {"predictions.json": json.dumps(rows).encode(), "cifs/row-1.cif": b"example"}
    if extra:
        paths[extra] = b"unknown"
    data = io.BytesIO()
    listing = ""
    with ZipFile(data, "w") as output:
        for name, content in paths.items():
            output.writestr(name, content)
            listing += f"{kit.sha(content)}  runs/jfine/{name}\n"
    return data.getvalue(), listing


class KitTest(unittest.TestCase):
    def test_first_leader_and_pair_orientation(self):
        selected = kit.select(fake_model())
        last = selected["leader"]
        self.assertEqual(selected["names"][last], "J · FINE")
        self.assertEqual(selected["gains"][0][last], 114)
        self.assertEqual(selected["gains"][last][0], 0)
        self.assertNotIn("test-0", selected["names"])
        self.assertEqual(selected["names"][:10], kit.TRIALS)

    def test_offline_page_uses_pinned_links_and_aggregate_fields(self):
        doc = kit.select(fake_model())
        doc.update(
            pages={},
            study="full.html",
            curves="curves.html",
            bestzip="best.zip",
            proposal="c" * 64,
            registry="e" * 64,
            phases=4100,
            cifs=3900,
        )
        text = kit.render(doc, "1" * 40)
        self.assertIn("93.85", text)
        self.assertIn("J · FINE", text)
        self.assertIn("/blob/" + "1" * 40 + "/docs/", text)
        self.assertNotIn("[[score]]", text)
        self.assertNotIn("predictions.json", text)
        with self.assertRaisesRegex(ValueError, "source commit"):
            kit.render(doc, "main")

    def test_only_sealed_referenced_files(self):
        raw, listing = submission()
        self.assertEqual(kit.forecast(raw, listing, "jfine"), (2000, 1))
        with self.assertRaisesRegex(ValueError, "changed"):
            kit.forecast(raw, "0" * 64 + listing[64:], "jfine")
        with self.assertRaisesRegex(ValueError, "unexpected"):
            kit.forecast(*submission("score.json"), "jfine")
        with self.assertRaisesRegex(ValueError, "unreferenced"):
            kit.forecast(*submission("cifs/unused.cif"), "jfine")

    def test_flat_reproducible_archive(self):
        with tempfile.TemporaryDirectory() as folder:
            one, two = (Path(folder) / file for file in ("a.zip", "b.zip"))
            items = {"index.html": b"example", "test.zip": b"fixture"}
            kit.archive(one, items)
            kit.archive(two, items)
            self.assertEqual(one.read_bytes(), two.read_bytes())
            with ZipFile(one) as archive:
                self.assertIn(kit.sha(b"example"), archive.read("SHA256SUMS").decode())
            with self.assertRaises(FileExistsError):
                kit.archive(one, items)
            with self.assertRaises(ValueError):
                kit.archive(one.with_name("c.zip"), {"../a.html": b"bad"})


if __name__ == "__main__":
    unittest.main()
