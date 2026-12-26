"""Artificial mixtures only. No development references in tests."""

import importlib.util
import json
import unittest


def record(*values):
    return dict(amplitudes=list(values), drops=[dict(delta=300.0, outside=120.0) for _ in values])


@unittest.skipUnless(
    all(importlib.util.find_spec("pxrd_" + name) for name in ("cpu", "response", "rings")),
    "requires CPU diffraction kernels",
)
class ReferenceEvidence(unittest.TestCase):
    def test_boundary_and_shared(self):
        from pxrd.refit.reference_evidence import strata

        fit = record(1.0, 0.1, 0.09, 0.05)
        fit["drops"][2] = dict(delta=-1, outside=-30)
        phases, sample = strata(fit, [{"Fe", "O"}, {"Si", "O"}, {"O"}, {"Cl"}])
        self.assertIn("other", phases[1])
        self.assertIn("spread", phases[1])
        self.assertIn("high", phases[1])
        self.assertIn("weak_shared", phases[2])
        self.assertIn("weak_distinct", phases[3])
        self.assertIn("nonpositive", phases[2])
        self.assertIn("low", phases[2])
        self.assertIn("local", phases[2])
        self.assertIn("weak", sample)
        self.assertIn("n4_weak", sample)
        self.assertEqual(len(sample), len(set(sample)))

    def test_undefined_ratios_and_invalid_evidence(self):
        from pxrd.refit.reference_evidence import strata

        phases, sample = strata(record(1e-6, 0), [{"Fe"}, {"O"}])
        self.assertIn("unresolved", sample)
        self.assertNotIn("weak", phases[1])
        self.assertIn("inactive", sample)
        self.assertIn("single", strata(record(0), [{"O"}])[1])
        for r in (record(-1), record(float("nan")), record(1, 2)):
            with self.assertRaises(ValueError):
                strata(r, [{"O"}])

    def test_aggregate_assignment_and_multiplicity(self):
        from pymatgen.core import Lattice, Structure

        from pxrd.refit.reference_evidence import assign, start

        start()
        text = Structure(Lattice.cubic(3.6), ["Ni"], [[0, 0, 0]]).to(fmt="cif")
        _, certain, ambiguous = assign(
            [text, text], {"two": [text, text], "one": [text]}, {"two": True, "one": False}
        )
        self.assertEqual(certain, {"two": {0, 1}, "one": set()})
        self.assertEqual(ambiguous, {"two": set(), "one": {0, 1}})
        with self.assertRaisesRegex(ValueError, "verdict"):
            assign([text], {"one": [text]}, {"one": False})

    def test_paired_changes_are_not_sample_tags(self):
        from pxrd.refit.reference_evidence import missed, outcome

        tags = [["weak"], ["other"]]
        self.assertEqual(missed(tags, {1}, set()), "weak_only")
        self.assertEqual(missed(tags, {0}, set()), "other_only")
        self.assertEqual(missed(tags, set(), set()), "both")
        self.assertEqual(missed(tags, {0, 1}, set()), "excess")
        self.assertEqual(missed(tags, set(), {0, 1}), "ambiguous")
        row = outcome({"A": False, "B": True}, [("B", "A")])
        self.assertEqual((row["+ B / A"], row["- B / A"]), (1, 0))

    def test_compare_fit(self):
        from pxrd.refit.reference_evidence import compare_fit

        self.assertEqual(compare_fit(2, 2.0000001)["tie"], 1)
        self.assertEqual(compare_fit(2, 2.02)["large_reference"], 1)
        self.assertEqual(compare_fit(3, 2.995)["submission"], 1)
        for x in (-1, float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                compare_fit(1, x)

    def test_profile_roundtrip_has_only_aggregate_keys(self):
        import numpy as np
        import pxrd_cpu
        from pymatgen.core import Lattice, Structure

        from pxrd.refit.profile import Shape, render
        from pxrd.refit.reference_evidence import BANDS, PAIRS, one, start

        start()
        cells = [
            Structure(Lattice.cubic(d), [z], [[0, 0, 0]]) for d, z in [(3.6, "Ni"), (4.3, "Cu")]
        ]
        texts = [c.to(fmt="cif") for c in cells]

        def profile(c):
            raw = pxrd_cpu.bragg(
                bytes(c.atomic_numbers),
                c.frac_coords.astype("<f8").tobytes(),
                c.lattice.matrix.astype("<f8").tobytes(),
                0.0,
            )
            return render(raw, Shape(True, 0.1))

        y = np.asarray(0.01 + profile(cells[0]) + 0.03 * profile(cells[1]))
        guesses = {k: texts for pair in PAIRS for k in pair}
        guesses[BANDS] = texts[::-1]
        guesses["B40"] = texts[:1]
        score = {k: len(q) == 2 for k, q in guesses.items()}
        result = one((y, {"Ni", "Cu"}, texts, guesses, score, BANDS))
        self.assertEqual(result["phase", "weak"]["B40"], 0)
        self.assertEqual(result["sample", "weak"][BANDS], 1)
        self.assertEqual(result["flip", "- B40 / A"]["weak_only"], 1)
        self.assertEqual(result["deviance", "correct_all"]["tie"], 1)
        self.assertNotIn("Ni", json.dumps(list(result.items())))
        self.assertNotIn("Cu", json.dumps(list(result.items())))
