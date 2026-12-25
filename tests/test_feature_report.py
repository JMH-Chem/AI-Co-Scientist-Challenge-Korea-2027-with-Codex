"""A report must preserve every paired margin and only expose fixed aggregates."""

import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from pxrd.search import feature_report as report
from pxrd.search import feature_score as score


def example():
    data = []
    for i in range(1200):
        outputs = {}
        for j, name in enumerate(score.ARMS):
            retained = int(i % 17 < (16 if name in ("D80", "B80") else 8 + j % 8))
            top = retained * int(i % 5 > 0)
            outputs[name] = dict(retained=retained, top=top, empty=0)
        data.append((3 + i % 2, i % 3 > 0, outputs))
    results = score.summarize(data)
    return dict(groups=results, primary=score.primary(results), draw="a" * 64, forecast="b" * 64)


def log_record():
    cpu = dict(initial=12, instrument=3)
    cpu.update({"select_" + name: 1.5 for name in score.ARMS})
    cpu.update({"search_" + name: 5 for name in score.ARMS if name not in ("B80", "D80")})
    return "\n".join(
        ["PXRD_AUDIT_ACTIVE 22", "CPU seconds " + json.dumps(cpu), score.ARCHIVE + " " + "b" * 64]
    )


class ReportTests(unittest.TestCase):
    def test_sealed_self_contained_html(self):
        with tempfile.TemporaryDirectory() as root:
            a, b, out = (Path(root) / x for x in ["score.json", "predict.log", "view.html"])
            a.write_text(json.dumps(example()))
            b.write_text(log_record() + "\nunused secret\n")
            pin, stamp = [hashlib.sha256(p.read_bytes()).hexdigest() for p in (a, b)]
            for x, y in ((pin, pin), (stamp, stamp)):
                with self.assertRaisesRegex(ValueError, "unregistered"):
                    report.write(a, x, b, y, out)
            report.write(a, pin, b, stamp, out)
            page = out.read_text()
            self.assertNotIn("unused secret", page)
            self.assertNotIn("__PAYLOAD__", page)
            self.assertNotIn("https://", page)
            self.assertIn(pin, page)
            self.assertIn(stamp, page)
            with self.assertRaises(FileExistsError):
                report.write(a, pin, b, stamp, out)

    def test_invalid_joint_and_partial_counts(self):
        record = example()
        report.verify(record)
        record["primary"]["points"] = 0.1
        with self.assertRaisesRegex(ValueError, "primary"):
            report.verify(record)
        record["groups"]["weak"] = record["groups"]["3"]
        with self.assertRaisesRegex(ValueError, "subgroup"):
            report.verify(record)
        group = record["groups"]["all"]
        pair = group["top"]["D40-D0"]
        pair.update(gain=10, loss=1200)
        with self.assertRaisesRegex(ValueError, "margins"):
            report.verify_table(group)
        group["totals"]["D40"]["empty"] = 1200
        with self.assertRaisesRegex(ValueError, "impossible"):
            report.verify_table(group)

    def test_no_lost_hits_inside_a_longer_prefix(self):
        group = example()["groups"]["all"]
        pair = group["retained"]["B80-B40"]
        pair.update(gain=pair["gain"] + 1, loss=pair["loss"] + 1)
        with self.assertRaisesRegex(ValueError, "prefix"):
            report.verify_table(group)

    def test_resource_counters_require_blind_predictor_and_finite_weights(self):
        source = log_record()
        for bad in (
            source + "\nPXRD_AUDIT_DENIED",
            source.replace("PXRD_AUDIT_ACTIVE", "quiet"),
            source.replace("1.5", "NaN"),
            source.replace("1.5", "-1"),
            source.replace("initial", "surplus"),
            source.replace("b" * 64, "c" * 64),
            source + "\n" + source,
        ):
            with self.assertRaises(ValueError):
                report.extract_cost(bad, "b" * 64)
