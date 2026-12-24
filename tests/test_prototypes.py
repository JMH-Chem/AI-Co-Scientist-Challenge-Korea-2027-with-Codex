"""Small noise-free examples, with no validation labels or external database."""

import importlib.util
import unittest

import numpy as np


@unittest.skipUnless(
    importlib.util.find_spec("pxrd_cpu") and importlib.util.find_spec("pxrd_response"),
    "requires compiled PXRD extensions",
)
class CubicTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from pxrd.expand.precompute import init

        init()

    def test_radius_and_periodicity(self):
        from pxrd.prototypes.cubic import separations

        f = np.array([[0, 0, 0], [0.9, 0, 0], [0.4, 0.0, 0.0]])
        z = np.array([0, 0, 1])
        np.testing.assert_allclose(separations(f, z), [[0.1, 0.4], [0.4, 1.0]], atol=1.0e-8)

    def test_private_cubic_templates_are_not_required(self):
        from pxrd.prototypes.cubic import decorate, search
        from pxrd.refit.fit import Scan
        from pxrd.refit.profile import Shape, render

        for label, syms, edge in [
            ("AB_cF8_225_a_b", {"Na", "Cl"}, 5.6308),
            ("AB3_cP4_221_a_c", {"Cu", "Au"}, 3.7419),
            ("ABC_cF12_216_b_c_a", {"Mg", "Cu", "As"}, 5.9820),
        ]:
            m = next(r for r in decorate(syms) if r.motif.identifier == label)
            for split in [False, True]:
                h = Shape(split, 0.085 if split else 0.18)
                scan = Scan(0.03 + render(m.pattern(edge), h), None)
                scan.counts = 1000
                fit, proposal, a = search(scan, (), h, syms)
                self.assertEqual(proposal.motif.identifier, label)
                self.assertAlmostEqual(a, edge, places=4)
                self.assertLess(fit.dev, 0.01)
                self.assertFalse(scan.peaks)
                self.assertEqual(set(m.z), set(proposal.z))

    def test_rare_elements_are_not_dropped_from_the_search(self):
        from pxrd.library import SYMBOL
        from pxrd.prototypes.cubic import decorate

        for model in decorate({"U", "O"}):
            self.assertEqual({SYMBOL[z] for z in model.z}, {"U", "O"})
            lo, hi = model.lengths()
            self.assertGreater(lo, 0)
            self.assertLessEqual(hi, 16)

    def test_supports_and_novel_elements(self):
        from pxrd.prototypes.complete import jobs, supports

        all_elements = frozenset(["Na", "Cl", "Cu", "O"])
        parent = frozenset(["Na", "Cl", "O"])
        missing = frozenset(["Cu"])
        sets = supports(all_elements, [parent], frozenset(["Cu", "Cl"]))
        self.assertEqual(sets, [missing, missing | {"Cl"}, missing | {"O"}])
        self.assertTrue(all(s | parent == all_elements for s in sets))
        tasks = list(
            jobs(dict(rows=[7, 1], drop=[5, 50], shifted=1), {7: parent, 1: missing}, all_elements)
        )
        self.assertEqual(tasks[0], ((), all_elements))
        self.assertEqual(tasks[1], ((7,), missing))
        self.assertFalse(supports(all_elements | {"Ag"}, [], frozenset()))

    def test_complete_unknown_parent_residual(self):
        from pymatgen.core import Structure

        from pxrd.prototypes.complete import choose, encode
        from pxrd.prototypes.cubic import decorate, search
        from pxrd.refit.fit import Scan
        from pxrd.refit.profile import Shape, render

        h = Shape(True, 0.080)
        salt = next(m for m in decorate({"K", "Cl"}) if m.motif.identifier == "AB_cF8_225_a_b")
        metal = next(m for m in decorate({"Al"}) if m.motif.identifier == "A_cF4_225_a")
        known = metal.pattern(4.053)
        y = 0.04 + render(known, h) + 0.12 * render(salt.pattern(6.32), h)
        scan = Scan(y, None)
        scan.peaks[17] = known
        scan.counts = 10000
        item = encode(*search(scan, (17,), h, {"K", "Cl"}), (17,))
        actual = Structure.from_str(item["cif"], fmt="cif")
        self.assertEqual(set(actual.symbol_set), {"K", "Cl"})
        self.assertAlmostEqual(actual.lattice.a, 6.32, places=4)
        self.assertEqual(item["parents"], (17,))
        self.assertEqual(list(scan.peaks), [17])
        self.assertTrue(choose(dict(dev=15000, model=item), 0.9))
        self.assertFalse(choose(dict(dev=14200, model={"dev": 9900}), 0.9))
        self.assertTrue(choose(dict(dev=14200, model={"dev": 9900}), 0.6))
        self.assertFalse(choose(dict(dev=9200, model=None), 0.6))
        with self.assertRaises(ValueError):
            choose(dict(dev=9200, model=None), 1.1)


@unittest.skipUnless(
    importlib.util.find_spec("pxrd_cpu") and importlib.util.find_spec("pxrd_response"),
    "requires the native PXRD build",
)
class TestAxial(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import pxrd_cpu

        from pxrd.expand.precompute import init

        if not hasattr(pxrd_cpu, "reciprocal"):
            raise unittest.SkipTest("rebuild pxrd_cpu with the reciprocal-vector extension")
        init()

    def test_two_axis_indexing(self):
        from pxrd.prototypes.axial import decorate, search
        from pxrd.refit.fit import Scan
        from pxrd.refit.profile import Shape, render

        for label, symbols, lengths, split in (
            ("A_hP2_194_c", ["Mg"], (3.21, 5.21), False),
            ("AB_hP4_186_b_b", ["Zn", "O"], (3.24, 5.20), True),
            ("AB_tP2_123_a_d", ["Cu", "Au"], (2.83, 3.67), True),
        ):
            model = next(m for m in decorate(symbols) if m.motif.identifier == label)
            h = Shape(split, 0.071 if split else 0.14)
            scan = Scan(0.03 + render(model.powder(lengths), h), None)
            scan.counts = 2000
            result, alternative, best = search(scan, (), h, symbols)
            self.assertLess(result.dev, 0.01)
            self.assertEqual(label, alternative.motif.identifier)
            np.testing.assert_allclose(best, lengths, atol=5e-6)
            self.assertFalse(scan.peaks)

    def test_dependent_ring_indices(self):
        from pxrd.prototypes.axial import decorate, lengths, plausible

        parent = next(m for m in decorate(["Mg"]) if m.motif.identifier == "A_hP2_194_c")
        lines = np.array([[1, 0, 1.0], [4, 0, 0.2]])
        q = np.array([0.1, 0.4])
        self.assertEqual(lengths(q, lines, parent).shape, (0, 2))
        self.assertFalse(plausible(parent, [0.4, 0.6]))


@unittest.skipUnless(
    importlib.util.find_spec("pxrd_cpu") and importlib.util.find_spec("pxrd_response"),
    "requires compiled PXRD extensions",
)
class TestFrozenCell(unittest.TestCase):
    @staticmethod
    def proposal():
        from pymatgen.core import Lattice, Structure

        metal = Structure(Lattice.cubic(3.47), ["Ni"], [[0, 0, 0]])
        trial = dict(dev=8550, parents=[], elements=["Ni"], cif=metal.to(fmt="cif"))
        return dict(original=[8], dev=13900, model=trial)

    def test_common_baseline_and_cif(self):
        from pxrd.prototypes.freeze import merge, selection

        cell = self.proposal()
        original = dict(cell, model=None)
        self.assertIs(merge([original, cell]), cell)
        self.assertEqual(selection(original, 0.9), ([8], None))
        self.assertEqual(selection(cell, 0.9), ([], cell["model"]))
        with self.assertRaises(ValueError):
            merge([cell, dict(cell, dev=13901)])
        with self.assertRaises(ValueError):
            merge([cell, dict(cell, original=[0])])
        for changes in (dict(elements=["Cr"]), dict(parents=[8]), dict(parents=[1])):
            with self.assertRaises(ValueError):
                selection(dict(cell, model=dict(cell["model"], **changes)), 0.9)

    def test_fallback_only_from_retained_sets(self):
        import json
        import tempfile
        from pathlib import Path

        from pxrd.prototypes.freeze import alternatives

        with tempfile.TemporaryDirectory() as folder:
            files = [Path(folder) / name for name in ("fits", "choices")]
            files[0].write_text(json.dumps(["a", dict(shortlist=[[[8], [13]]])]))
            records = {"a": self.proposal()}
            for old, choice in (([8], [13]), ([5], [13]), ([8], [27]), ([8], [8, 13])):
                files[1].write_text(json.dumps(["a", dict(original=old, w=choice)]))
                if old == [8] and choice == [13]:
                    self.assertEqual(alternatives(records, *files, "w"), {"a": [13]})
                else:
                    with self.assertRaises(ValueError):
                        alternatives(records, *files, "w")


class TestAggregate(unittest.TestCase):
    def test_pairing_and_validation(self):
        from pxrd.prototypes.report import summary

        def fixture(one, two):
            by = {str(i): dict(total=int(i <= 2), correct=0) for i in range(1, 5)}
            by["1"]["correct"], by["2"]["correct"] = int(one), int(two)
            return dict(
                total=2, correct=int(one) + int(two), samples=dict(x=one, y=two), by_phase_count=by
            )

        counts = {"x": 1, "y": 2}
        rows = {
            "A": dict(x=["file"], y=["file"]),
            "B": dict(x=["q"], y=["q", "cifs/indexed_0.cif"]),
        }
        scores = {"A": fixture(True, False), "B": fixture(False, True)}
        out = summary(counts, rows, scores)
        self.assertEqual(out["A"]["all"]["under"], 1)
        self.assertEqual(out["B"]["all"]["indexed_gain_A"], 1)
        self.assertEqual(out["B"]["1"]["wrong_structure"], 1)
        self.assertEqual(out["B"]["all"]["loss_A"], 1)
        self.assertEqual(out["B"]["all"]["p_A"], 1.0)
        scores["A"] = fixture(False, True)
        with self.assertRaises(ValueError):
            summary(counts, rows, scores)


class TestDiagnosis(unittest.TestCase):
    def test_attribute_all_cases_without_counting_rescues_twice(self):
        from collections import Counter

        from pxrd.prototypes.outcome import stage, transition

        flags = dict(absent=1, lost=0, before_correct=0, before_rank=0, before_count=0)
        self.assertEqual(stage(flags), "absent")
        with self.assertRaises(ValueError):
            stage(dict(flags, lost=1))
        totals = Counter(absent=2, correct=3, lost=1)
        transition(totals, "absent", True)
        transition(totals, "lost", False)
        transition(totals, "correct", False)
        transition(totals, "correct", True)
        self.assertEqual(
            totals,
            Counter(absent=1, correct=3, lost=1, rescued_absent=1, replacement_loss=1, indexed=4),
        )
