"""Recheck the distinct inputs of both candidate paths and their paired effects."""

import copy
import unittest
from unittest.mock import patch

from pymatgen.core import Lattice, Structure

from pxrd.prototypes import adequacy, branches, ensemble, routed


class BranchesTests(unittest.TestCase):
    def setUp(self):
        self.log = dict(levels=[dict(rows=[6], dev=18000)])
        self.public = dict(original=[6], dev=18000, model=None)
        cif = Structure(Lattice.cubic(3), ["Fe"], [[0, 0, 0]]).to(fmt="cif")
        model = dict(parents=[], dev=9000, penalty=10, elements=["Fe"], cif=cif)
        self.base = dict(self.public, model=model)
        proof = dict(old=17900, new=8500, penalty=10, stressed=8400, outside=8200)
        new = dict(self.public, model=dict(model, dev=8500), confirmation=proof)
        self.fine = dict(
            new,
            replacement=dict(proof, old=9000, stressed=400, outside=300),
            two_bands=dict(confirmation=7100, replacement=200),
        )
        self.ensemble = dict(
            new,
            ablation=dict(
                old=dict(position=0, delta=1, outside=0, amplitude=0.01, raw_dev=15400),
                new=dict(delta=500, outside=350),
            ),
            two_bands=dict(confirmation=7100),
        )

    def test_only_corresponding_proposer_can_edit(self):
        for base, name, item in (
            (self.base, "fine", self.fine),
            (self.public, "ensemble", self.ensemble),
        ):
            options = dict.fromkeys(branches.ARMS, base)
            self.assertEqual(branches.choose(self.log, base, options), ("bands", base, 0))
            options[name] = item
            src, actual, n = branches.choose(self.log, base, options)
            self.assertEqual((src, n), (name, 1))
            self.assertIs(actual, item)
            with self.assertRaises(ValueError):
                branches.choose(self.log, base, dict.fromkeys(branches.ARMS, item))
            with self.assertRaises(ValueError):
                branches.choose(self.log, base, {name: item})
            broken = copy.deepcopy(options)
            broken[name]["two_bands"]["confirmation"] = 50
            with self.assertRaises(ValueError):
                branches.choose(self.log, base, broken)

    def test_protection_and_changed_elements(self):
        options = dict(fine=self.public, ensemble=self.ensemble)
        with self.assertRaisesRegex(ValueError, "fallback"):
            branches.choose(self.log, self.public, options, protected=True)
        self.fine["model"]["elements"] = ["Zn"]
        with self.assertRaisesRegex(ValueError, "elements"):
            branches.choose(self.log, self.base, dict(fine=self.fine, ensemble=self.base))

    def test_input_alignment_and_cif_recheck(self):
        sample = [dict(sample_id="b", elements=["Fe"]), dict(sample_id="a", elements=["Fe"])]
        logs = dict.fromkeys("ba", self.log)
        base = dict(b=self.public, a=self.base)
        arms = dict(
            fine=dict(b=self.public, a=self.fine), ensemble=dict(b=self.ensemble, a=self.base)
        )
        with patch.object(ensemble, "check_elements", wraps=ensemble.check_elements) as check:
            result, count = ensemble.combine(
                sample, logs, base, arms, None, selector=branches.choose
            )
            self.assertEqual(check.call_count, 2)
            self.assertEqual(result, dict(b=self.ensemble, a=self.fine))
            self.assertEqual(count, dict(ensemble=1, fine=1, proposals=2, multiple=0))
        sample[0]["elements"].append("O")
        with self.assertRaisesRegex(ValueError, "observed elements"):
            ensemble.combine(sample, logs, base, arms, None, selector=branches.choose)
        with self.assertRaisesRegex(ValueError, "reordered"):
            ensemble.combine(sample[::-1], logs, base, arms, None, selector=branches.choose)

    def test_routed_preserves_both_previous_regimes(self):
        for base, name, proposal in (
            (self.public, "ensemble", self.ensemble),
            (self.base, "fine", self.fine),
        ):
            options = dict(branches=proposal, symprec=base)
            label, item, count = routed.choose(self.log, base, options)
            self.assertEqual((label, count), (name, 1))
            self.assertIs(item, proposal)
            with self.assertRaisesRegex(ValueError, "outside"):
                routed.choose(self.log, base, dict(branches=base, symprec=proposal))
            with self.assertRaisesRegex(ValueError, "overlap"):
                routed.choose(self.log, base, dict.fromkeys(routed.ARMS, proposal))
        with self.assertRaisesRegex(ValueError, "fallback"):
            routed.choose(
                self.log,
                self.public,
                dict(branches=self.ensemble, symprec=self.public),
                protected=True,
            )

    def test_routed_rechecks_restored_provenance_and_residuals(self):
        base = copy.deepcopy(self.base)
        base["model"]["dev"] = 11000
        new = copy.deepcopy(self.fine)
        new["replacement"]["old"] = 11000
        options = dict(branches=base, symprec=new)
        for ident in ("symprec-000000", "refined-symprec-031999"):
            new["model"]["identifier"] = ident
            self.assertEqual(routed.choose(self.log, base, options), ("symprec", new, 1))
        for ident in ("symprec-032000", "wyckoff-000001", "symprec-1", "invalid"):
            new["model"]["identifier"] = ident
            with self.assertRaisesRegex(ValueError, "library"):
                routed.choose(self.log, base, options)
        new["model"]["identifier"] = "symprec-012345"
        new["replacement"]["old"] = adequacy.LIMIT
        with self.assertRaisesRegex(ValueError, "comparison"):
            routed.choose(self.log, base, options)
        new["replacement"]["old"] = 11000
        new["two_bands"]["replacement"] = 10
        with self.assertRaisesRegex(ValueError, "two intervals"):
            routed.choose(self.log, base, options)

    def test_routed_ceiling_and_missing_inputs(self):
        base = copy.deepcopy(self.base)
        base["model"]["dev"] = adequacy.LIMIT - base["model"]["penalty"]
        with self.assertRaisesRegex(ValueError, "expected BRANCHES"):
            routed.choose(self.log, base, {"branches": base})
        options = dict(branches=self.fine, symprec=base)
        self.assertEqual(routed.choose(self.log, base, options)[0], "fine")
        base["model"]["dev"] += 0.01
        with self.assertRaisesRegex(ValueError, "poorly fitted"):
            routed.choose(self.log, base, options)
        self.assertEqual(
            routed.choose(self.log, base, dict.fromkeys(routed.ARMS, base)),
            ("bands", base, 0),
        )

    def test_additive_score_audit(self):
        def group(changed, gain, loss):
            row = dict(
                n=12,
                previous_ok=9 - gain + loss,
                pooled_ok=9,
                changed=changed,
                gain=gain,
                loss=loss,
                added=0,
                removed=0,
            )
            out = {key: row.copy() for key in "1234"}
            out["all"] = {key: 4 * x for key, x in row.items()}
            return out

        comparisons = group(6, 3, 1), group(4, 2, 1), group(2, 1, 0)
        branches.verify(*comparisons)
        for field in ("gain", "previous_ok", "changed", "added", "pooled_ok"):
            bad = copy.deepcopy(comparisons)
            bad[1]["1"][field] += 1
            with self.assertRaises(ValueError):
                branches.verify(*bad)
        with self.assertRaisesRegex(ValueError, "not disjoint"):
            branches.verify(group(6, 2, 0), *comparisons[1:])
