"""Check add-one rules, blocked rows and independent blank controls."""

import sqlite3
import unittest
from contextlib import closing
from unittest.mock import patch

import numpy as np
import pxrd_cpu

from pxrd.expand.precompute import init
from pxrd.refit import extra, extra_score
from pxrd.refit.profile import render
from pxrd.refit.spectral import Instrument


def source():
    level = dict(rows=[0], active=True, missing=0, dev=15900, split=False, width=0.12)
    return dict(candidates=20, levels=[level], shortlist=[[[0], [1], [1]]])


class ExtraTests(unittest.TestCase):
    def test_evidence_and_single_band_failure(self):
        terms = np.ones(extra.BINS)
        good = extra.decide(12000, 9000, terms, 20)
        extra_score.verify(good, 20)
        self.assertIsNone(extra.decide(12000, 9500, terms, 20))
        self.assertIsNone(extra.decide(9500, 9000, terms, 20))
        self.assertIsNone(extra.decide(9001, 9000, terms, 20))
        self.assertIsNone(extra.decide(12000, 9000, terms / 500, 20))
        terms[1::2] = 0
        self.assertIsNone(extra.decide(12000, 9000, terms, 20))
        terms[:] = 0
        terms[:201] = 1
        self.assertIsNone(extra.decide(12000, 9000, terms, 20))
        terms[-1] = np.nan
        with self.assertRaises(ValueError):
            extra.decide(12000, 9000, terms, 20)
        with self.assertRaises(ValueError):
            extra_score.verify(good, 21)
        with self.assertRaises(ValueError):
            extra_score.verify(dict(good, interleaved=[1, 2]), 20)

    def test_anchors_and_candidate_limits(self):
        log = source()
        log["levels"].append(dict(rows=[1, 2], dev=9000))
        log["shortlist"].append([[1, 2], [2, 3]])
        self.assertEqual(extra.proposals(log, [1, 2]), [(0, 1, 2), (1, 2, 3)])
        self.assertEqual(extra.anchor(log, dict(gated=[1, 2]))["dev"], 9000)
        with self.assertRaisesRegex(ValueError, "different public"):
            extra.anchor(log, dict(gated=[2, 3]))
        with self.assertRaises(ValueError):
            extra.proposals(log, [5])
        with self.assertRaises(ValueError):
            extra.proposals(dict(log, candidates=3), [0])
        log["shortlist"][1].append([3, 3])
        with self.assertRaises(ValueError):
            extra.proposals(log, [0])

    def test_omit_and_prior_change(self):
        log = source()
        base = extra.anchor(log, dict(gated=[0]))
        proof = extra.decide(12000, 9000, np.ones(extra.BINS), 20)
        trial = dict(rows=[0, 1], public=proof, generated=None)
        self.assertEqual(extra_score.accepted(log, base, trial), (0, 1))
        with self.assertRaisesRegex(ValueError, "withheld"):
            extra_score.accepted(log, base, trial, hidden=1)
        with patch.object(extra_score, "BASE", 1), self.assertRaisesRegex(ValueError, "withheld"):
            extra_score.accepted(log, base, trial, limited=True)
        with self.assertRaisesRegex(ValueError, "comparison"):
            extra_score.accepted(log, base, dict(trial, generated=proof))
        fb = dict(original=[0], balanced=[1])
        decision, stats = extra.add(None, None, None, log, base, fb)
        self.assertIsNone(decision)
        self.assertEqual(stats["preserve_fb"], 1)

    def test_known_weak_phase_with_negative_control(self):
        init()
        atoms = np.array([8, 29, 14], "<i4")
        xyz = np.array([[0.0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5]])
        shapes = [[4.2, 4.9, 5.4], [5.0, 4.2, 6.5]]
        rng = np.random.default_rng(90083)
        log = source()
        base = extra.anchor(log, dict(gated=[0]))
        refs = []
        with closing(sqlite3.connect(":memory:")) as db:
            db.execute("create table systems(id integer,numbers blob,positions blob,cell blob)")
            for i, axes in enumerate(shapes, 1):
                cell = np.diag(axes)
                db.execute(
                    "insert into systems values (?,?,?,?)",
                    (i, atoms.tobytes(), (xyz @ cell).tobytes(), cell.tobytes()),
                )
                raw = pxrd_cpu.bragg(bytes(atoms.tolist()), xyz.tobytes(), cell.tobytes(), 0)
                refs.append(render(raw, Instrument(False, 0.12)))
            for amplitude in (0.0, 0.07):
                counts = rng.poisson(3000 * (refs[0] + amplitude * refs[1] + 0.025))
                data = (counts / counts.max()).astype("f")
                result, stats = extra.add(data, {"Cu", "Si", "O"}, db, log, base)
                self.assertEqual(stats["added"], int(amplitude > 0))
                rows = extra_score.accepted(log, base, result)
                self.assertEqual(rows, (0, 1) if amplitude else None)
