"""Evidence and chemistry safeguards on public co-phase changes."""

import unittest
from types import SimpleNamespace
from unittest.mock import patch

from pxrd.prototypes import co_phases, witness
from pxrd.refit.flexible import Response


class WitnessTests(unittest.TestCase):
    def test_exclusion_precedes_ranking_and_only_logged_sets_remain(self):
        log = {
            "levels": [{"rows": [2]}, {"rows": [2, 3]}, {"rows": [2, 3, 4]}],
            "shortlist": [[[5]], [[2, 5]], [[2, 3, 5]]],
        }
        symbols = {2: {"Na"}, 3: {"Cl"}, 4: {"Ti"}, 5: {"O"}}

        def order(scan, shape, opts):
            self.assertEqual(set(opts), {(2, 5), (3, 5)})
            return [((2, 5), frozenset({"Cl", "Ti"}))]

        with patch.object(co_phases, "rank_partners", side_effect=order):
            options = list(
                co_phases.plan(
                    None,
                    None,
                    log,
                    set().union(*symbols.values()),
                    symbols,
                    set(),
                    changed_from=[2, 3, 4],
                )
            )
        self.assertEqual(options, [((2, 5), frozenset({"Cl", "Ti"}), (2, 5))])

    def test_slot_order_and_individual_removal_checks(self):
        old = [3, 4, 8, 9]
        parents = [4, 10, 11]
        strong = dict(delta=300.0, outside=120.0)
        weak = dict(delta=301.0, outside=119.99)
        fit = SimpleNamespace(active=True, rows=(-1, *parents))
        with patch.object(witness.ablation, "measure", return_value=strong) as measured:
            proof = witness.supported(None, fit, old, parents)
            self.assertEqual([v["position"] for v in proof], [0, 2, 3])
            self.assertEqual([call.args[-1] for call in measured.call_args_list], [0, 2, 3])
            measured.side_effect = [strong, strong, weak]
            self.assertIsNone(witness.supported(None, fit, old, parents))
            measured.side_effect = [dict(strong, delta=float("nan"))]
            with self.assertRaisesRegex(ValueError, "evidence"):
                witness.supported(None, fit, old, parents)
        for invalid in ([3, 4, 8], [1], [10, 4, 4], [-2, 3, 4]):
            with self.assertRaises(ValueError):
                witness.changed_positions(old, invalid)

    def test_same_count_and_new_parent_required(self):
        base = dict(original=[2, 3], dev=30000, model=None)
        log = dict(
            levels=[{"rows": [5]}, {"rows": [2, 3], "dev": 30000}],
            shortlist=[[[5]], [[2, 5]]],
        )
        model = dict(dev=9800, parents=[5], witness=[5], elements=["Cu"])
        new = dict(
            base,
            model=model,
            confirmation=dict(old=30000, new=9800, stressed=300, outside=160, penalty=0),
        )
        fit = SimpleNamespace(dev=30000, shape=Response(True, 0.08))
        accepted = SimpleNamespace(active=True, rows=(-1, 5))
        args = None, None, log, {"Cu", "O"}, base
        with (
            patch.object(witness.confirm, "setup"),
            patch.object(witness.confirm, "incumbent", return_value=fit),
            patch.object(witness, "Spectrum"),
            patch.object(co_phases, "plan", return_value=[((5,), frozenset(["Cu"]), (5,))]),
            patch.object(witness.joint, "profiles", return_value=[(1, 2, 3)]),
            patch.object(witness.joint, "challengers", side_effect=lambda it, _: list(it)),
            patch.object(witness.window, "propose", return_value=(new, {})) as select,
            patch.object(witness.bands, "wide_check", return_value=100.0) as broad,
            patch.object(witness.confirm, "indexed", return_value=accepted),
            patch.object(witness.ablation, "measure", return_value=dict(delta=500, outside=200)),
        ):
            decision, stats = witness.propose(*args, generator=range(6))
            self.assertEqual(len(decision["removals"]), 2)
            self.assertEqual(stats["changed_public"], 1)
            self.assertEqual(stats["trials"], 6)
            broad.return_value = None
            self.assertIs(witness.propose(*args, generator=range(6))[0], base)
            self.assertEqual(select.call_count, 2)
            model["elements"] = ["C"]
            with self.assertRaisesRegex(ValueError, "unwitnessed"):
                witness.propose(*args, generator=range(6))

    def test_single_and_generated_are_protected(self):
        original = {"original": [1], "dev": 30000, "model": None}
        log = {"levels": [{"rows": [1], "dev": 30000}]}
        generated = dict(original, model=dict(parents=[], dev=9300))
        for decision in (original, generated):
            result, stats = witness.propose(None, None, log, set(), decision, generator=())
            self.assertIs(result, decision)
            self.assertEqual(stats["preserved"], 1)
