"""Check outcome accounting with invented observations, without a PXRD dataset."""

import tempfile
import unittest
from pathlib import Path

from pxrd.refit import extra_report as chart


class ExtraReportTests(unittest.TestCase):
    def test_decomposition(self):
        row = dict.fromkeys(chart.PRESENT, 0)
        row.update(
            n=10,
            rm=3,
            extra=5,
            gain=2,
            added=3,
            under_rm=6,
            under_extra=3,
            parents=6,
            available=4,
            recovered=2,
        )
        chart.check_row(row, chart.PRESENT)
        for key, value in (
            ("parents", 7),
            ("available", 1),
            ("recovered", 3),
            ("gain", 4),
            ("under_extra", 5),
            ("loss", True),
            ("over_added", 1),
            ("added", 2),
        ):
            with self.subTest(key=key), self.assertRaises(ValueError):
                chart.check_row(dict(row, **{key: value}), chart.PRESENT)

    def test_two_partitions_and_paired_statistic(self):
        none = dict.fromkeys(chart.PRESENT, 0)
        data = dict(positive=dict(none, n=400), blank=dict.fromkeys(chart.BASE, 0))
        data["blank"]["n"] = 400
        for name in chart.HEIGHT:
            data[name] = dict(none, n=100)
        for name in chart.DEPTH:
            data[name] = dict(none, n=200)
        info = dict(
            counts=data,
            draw=chart.DRAW,
            predictions=chart.PREDICTIONS,
            primary=dict(seed=20741117, difference=0, p=1, interval_pp=[0, 0], pp=0),
        )
        chart.verify_pairs(info)
        info["primary"]["p"] = 0.999
        with self.assertRaisesRegex(ValueError, "primary"):
            chart.verify_pairs(info)
        data["<2"]["n"] -= 1
        with self.assertRaisesRegex(ValueError, "partition"):
            chart.verify_pairs(info)

    def test_controls_and_safe_export(self):
        template = dict.fromkeys(chart.CONTROL, 0)
        rows = {k: dict(template, n=6 if k == "1" else 2) for k in "1234"}
        rows["all"] = dict(template, n=12)
        chart.control(rows, 12)
        rows["1"]["changed"] = 1
        with self.assertRaisesRegex(ValueError, "partition"):
            chart.control(rows, 12)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "out.html"
            chart.render(dict(tag="</script><script>"), path)
            self.assertNotIn("</script><script>", path.read_text())
            with self.assertRaises(FileExistsError):
                chart.render({}, path)
            root = Path(directory)
            (root / "extra-trial").mkdir()
            (root / "extra-trial/score.json").write_text("{}")
            with self.assertRaisesRegex(ValueError, "unregistered"):
                chart.load(root)
