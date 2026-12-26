"""Only scheduling order may change in the two asynchronous retry outputs."""

import tempfile
import unittest
from pathlib import Path

from pxrd.refit.retry_records import by_sample


class OrderTests(unittest.TestCase):
    def test_sample_schedule_can_change_but_candidates_cannot(self):
        with tempfile.TemporaryDirectory() as directory:
            beam = Path(directory, "beam.jsonl")
            left = '["s1",[[1,2],[3,4]]]\n'
            right = '["s2",[[4,3]]]\n'
            beam.write_text(left + right)
            ref = by_sample(beam, 2)
            beam.write_text(right + left)
            self.assertEqual(by_sample(beam, 2), ref)
            beam.write_text(right + left.replace("[1,2]", "[2,1]"))
            self.assertNotEqual(by_sample(beam, 2), ref)
            for text in (left + left, right, '["x",1,2]\n' + left, '{"s1":[]}\n' + right):
                beam.write_text(text)
                with self.assertRaises(ValueError):
                    by_sample(beam, 2)

    def test_reject_duplicate_keys_including_nested_and_nonfinite(self):
        with tempfile.TemporaryDirectory() as directory:
            fit = Path(directory, "stage_fits.json")
            fit.write_text('{"a":{"sigma":2.0},"b":{"sigma":3.0}}')
            ref = by_sample(fit, 2)
            fit.write_text('{"b":{"sigma":3.0}, "a":{"sigma":2.0}}')
            self.assertEqual(by_sample(fit, 2), ref)
            fit.write_text('{"b":{"sigma":3.0}, "a":{"sigma":2.00000000000001}}')
            self.assertNotEqual(by_sample(fit, 2), ref)
            for text in (
                '{"a":2,"a":1,"b":2}',
                '{"a":{"x":1,"x":1},"b":2}',
                '{"a":1,"b":NaN}',
                '{"a":Infinity,"b":0}',
                "[1,2]",
            ):
                fit.write_text(text)
                with self.assertRaises(ValueError):
                    by_sample(fit, 2)
