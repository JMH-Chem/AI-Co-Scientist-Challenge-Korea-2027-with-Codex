"""The mapped and contiguous data paths must preserve scores and candidate order."""

import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pxrd_cpu
import pxrd_response

from pxrd.common import STICK
from pxrd.expand import segments, sparse
from pxrd.search.beam import project_blocks


class MappedPartsTest(unittest.TestCase):
    def setUp(self):
        holder = tempfile.TemporaryDirectory()
        self.addCleanup(holder.cleanup)
        root = Path(holder.name)
        sticks = np.array([(0, 1.0), (25, 0.4), (42, 0.2), (99, 1.1), (1800, 0.02)], dtype=STICK)
        for i, group in enumerate([sticks[:2], sticks[2:2], sticks[2:3], sticks[3:]]):
            group.tofile(root / segments.label(i))
        self.all = segments.load(root)
        self.view = segments.MappedParts(segments.paths(root))
        self.spans = np.array([[12, 1], [0, 2], [18, 0], [18, 2], [12, 1], [30, 0]], dtype="i8")

    def test_refit_default_and_legacy_override(self):
        with patch.dict(os.environ), patch.object(sparse, "load") as load:
            os.environ.pop("PXRD_MAP_PARTS", None)
            inputs = [["Li", "O"]]
            for value, expected in ((None, True), ("0", False), ("1", True)):
                if value is not None:
                    os.environ["PXRD_MAP_PARTS"] = value
                self.assertIs(sparse.load_refit(inputs), load.return_value)
                load.assert_called_with(inputs, mapped=expected)

    def test_equal_native_scores_with_mixed_order_and_repeat(self):
        rng = np.random.default_rng(41)
        q = rng.uniform(size=4251).astype("f")
        probes = rng.normal(size=(4251, 20)).astype("f")
        for op, query in (
            (pxrd_cpu.dots, q),
            (pxrd_response.reliability, q),
            (project_blocks, probes),
        ):
            for rows in (self.spans, self.spans[:1], self.spans[:0], self.spans[::-1].copy()):
                old = rows.copy()
                actual = segments.apply(op, self.view, rows, query)
                expected = op(self.all, rows, query)
                self.assertEqual(actual.dtype, expected.dtype)
                np.testing.assert_array_equal(actual, expected)
                np.testing.assert_array_equal(old, rows)

    def test_direct_stick_buffer_and_boundaries(self):
        self.assertEqual(len(self.all), len(self.view))
        for off, count in self.spans:
            data, pos = segments.buffer(self.view, off, count)
            self.assertFalse(data.flags.writeable)
            np.testing.assert_array_equal(
                np.frombuffer(self.all, STICK, count=count, offset=off),
                np.frombuffer(data, STICK, count=count, offset=pos),
            )
        for args in [(6, 2), (7, 1), (-6, 1), (18, -1), (30, 1), (36, 0)]:
            with self.assertRaises(ValueError):
                segments.buffer(self.view, *args)
            with self.assertRaises(ValueError):
                self.view.apply(None, np.array([args], dtype="i8"))
