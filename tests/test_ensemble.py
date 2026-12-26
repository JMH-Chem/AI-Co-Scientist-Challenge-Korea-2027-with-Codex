"""Couple a generated phase to exactly its witnessed co-phases."""

import copy
import unittest
from unittest.mock import patch

from pymatgen.core import Lattice, Structure

from pxrd.prototypes import ensemble


class EnsembleTests(unittest.TestCase):
    def setUp(self):
        self.log = dict(
            levels=[dict(rows=[6]), dict(rows=[5, 3], dev=18000)],
            shortlist=[[[6]], [[3, 5], [3, 6]]],
        )
        self.base = dict(original=[5, 3], dev=18000, model=None)

    def changed(self, name, dev, cost=0):
        public = name == "witness"
        model = dict(
            parents=[6] if public else [3],
            dev=9200,
            penalty=cost,
            elements=["Fe"],
            cif=name,
        )
        report = dict(old=16200, new=dev, penalty=cost, stressed=1000, outside=290)
        item = dict(
            self.base,
            model=model,
            confirmation=report,
            two_bands={"confirmation": 245},
        )
        good = dict(delta=300, outside=120)
        if public:
            model["witness"] = [6]
            item["removals"] = [dict(good, position=i) for i in (0, 1)]
        else:
            old = dict(position=0, delta=1, outside=0, amplitude=0.002, raw_dev=15400)
            item["ablation"] = dict(old=old, new=good)
        return item

    def test_ceiling_does_not_veto_and_order_is_fixed(self):
        a = self.changed("replace", 9500, 100)
        b = self.changed("tilt", 9560)
        c = self.changed("witness", 9520, 40)
        choices = {"witness": c, "tilt": b, "replace": a}
        name, result, n = ensemble.choose(self.log, self.base, choices)
        self.assertEqual((name, n), ("tilt", 3))
        self.assertIs(result, b)
        a["confirmation"]["new"] -= 40
        self.assertEqual(ensemble.choose(self.log, self.base, choices), ("replace", a, 3))
        c["confirmation"]["new"] -= 1
        self.assertEqual(ensemble.choose(self.log, self.base, choices), ("witness", c, 3))

    def test_preserve_generated_and_protected_public_rows(self):
        old = self.changed("replace", 8500)
        for base in (self.base, old):
            arms = dict(tilt=base, replace=base)
            self.assertEqual(ensemble.choose(self.log, base, arms), ("bands", base, 0))
            arms["replace"] = self.changed("replace", 9400)
            with self.assertRaises(ValueError):
                ensemble.choose(self.log, base, arms, protected=True)
        for methods in ({"tilt"}, {"wide", "tilt"}):
            with self.assertRaises(ValueError):
                ensemble.choose(self.log, self.base, dict.fromkeys(methods, old))

    def test_recheck_losing_hypotheses(self):
        valid = self.changed("replace", 8500)
        other = self.changed("witness", 9500)
        for key, field, value in (
            ("confirmation", "old", 15900),
            ("two_bands", "confirmation", 40),
            ("two_bands", "confirmation", 300),
            ("model", "witness", [7]),
            ("model", "parents", [5]),
        ):
            bad = copy.deepcopy(other)
            bad[key][field] = value
            with self.assertRaises(ValueError):
                ensemble.choose(self.log, self.base, dict(replace=valid, witness=bad))
        for key, value in (("position", 0), ("delta", 299), ("outside", float("inf"))):
            bad = copy.deepcopy(other)
            bad["removals"][1][key] = value
            with self.assertRaises(ValueError):
                ensemble.choose(self.log, self.base, dict(tilt=valid, witness=bad))
        with self.assertRaises(ValueError):
            ensemble.choose(self.log, self.base, dict(tilt=valid, replace=other))

    def test_fallback_alignment_and_cif_union(self):
        item = self.changed("witness", 9500)
        item["model"]["cif"] = Structure(Lattice.cubic(3), ["Fe"], [[0, 0, 0]]).to(fmt="cif")
        parent = Structure(Lattice.cubic(4), ["Ni"], [[0, 0, 0]])
        samples = [{"sample_id": "x", "elements": ["Fe", "Ni"]}]
        baseline = {"x": self.base}
        arms = dict(witness={"x": item}, tilt=baseline)
        args = ({"x": self.log}, baseline, arms, None)
        with patch.object(ensemble, "get_structure", return_value=parent) as fetch:
            records, totals = ensemble.combine(samples, *args)
            fetch.assert_called_once_with(None, 7)
            self.assertIs(records["x"], item)
            self.assertEqual(totals, {"witness": 1, "multiple": 0, "proposals": 1})
            with self.assertRaises(ValueError):
                ensemble.combine(samples * 2, *args)
            fallback = {"x": dict(original=[5, 3], balanced=[6, 3])}
            with self.assertRaisesRegex(ValueError, "fallback"):
                ensemble.combine(samples, *args, fallback=fallback)
            samples[0]["elements"].append("O")
            with self.assertRaisesRegex(ValueError, "observed elements"):
                ensemble.combine(samples, *args)
            item["model"]["elements"] = ["O", "Fe"]
            with self.assertRaisesRegex(ValueError, "invalid generated CIF"):
                ensemble.combine(samples, *args)
