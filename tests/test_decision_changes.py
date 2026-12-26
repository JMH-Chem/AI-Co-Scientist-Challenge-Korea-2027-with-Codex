"""Artificial single-replacement audits, including disagreements and withheld arms."""

import copy
import unittest

from pxrd.refit import decision_changes as audit


def sample(a, ok, b="common"):
    return (tuple(sorted([a, b])), ok)


def cohort(*rows):
    return dict(enumerate(rows))


def candidate(method, n):
    return dict(
        action="same" if n == 0 else "withhold" if n == 1 else "score",
        total=2000,
        stem="j" + method.lower(),
        name="j" + method.lower(),
        sha256="a" * 64,
        changed=n,
    )


class DecisionChanges(unittest.TestCase):
    def test_exclusive_outcomes_even_with_duplicate_structure(self):
        old = cohort(
            sample("a", False),
            sample("b", True),
            sample("b", True),
            sample("d", False),
            sample("common", False),
        )
        new = cohort(
            sample("b", True),
            sample("c", False),
            sample("c", True),
            sample("d", False),
            sample("d", False),
        )
        report, changed = audit.effects(old, new)
        self.assertEqual(report["changed"], 4)
        self.assertEqual(report["shifts"], dict(gain=1, loss=1, kept=1, miss=1))
        self.assertEqual(report["by_submitted_count"][2], report["shifts"])
        self.assertEqual(
            audit.shared(changed, {0: "loss", 1: "loss", 3: "miss"}),
            dict(both_changed=2, both_gained=0, both_lost=1, opposite=1),
        )

    def test_same_export_and_count_guards(self):
        old = sample("common", True)
        with self.assertRaisesRegex(ValueError, "identical"):
            audit.transition(old, sample("common", False))
        with self.assertRaisesRegex(ValueError, "count"):
            audit.transition(old, (("common",), True))
        with self.assertRaisesRegex(ValueError, "more than one"):
            audit.transition(old, sample("a", True, "b"))
        with self.assertRaisesRegex(ValueError, "different observation"):
            audit.effects({0: old}, {1: old})

    def test_ensemble_conflicts_are_counted_without_substitution(self):
        x, a, b = (sample("x", False), sample("a", True), sample("b", False))
        table = dict(
            BANDS=cohort(x, x, x, x, x, x),
            REPLACE=cohort(x, a, x, a, a, a),
            TILT=cohort(x, x, b, b, b, a),
            ENSEMBLE=cohort(x, a, b, b, a, a),
        )
        result = audit.decomposition(table, "ENSEMBLE")
        self.assertEqual(result["only_REPLACE"]["gain"], 1)
        self.assertEqual(result["only_TILT"]["miss"], 1)
        self.assertEqual(result["identical"]["gain"], 1)
        self.assertEqual(result["chose_TILT"]["alternative_only"], 1)
        self.assertEqual(result["chose_REPLACE"]["chosen_only"], 1)
        table["ENSEMBLE"][3] = sample("a", False)
        with self.assertRaisesRegex(ValueError, "unmatched"):
            audit.decomposition(table, "ENSEMBLE")

    def test_later_combinations_never_overlap(self):
        x, a, b = (sample("x", False), sample("a", True), sample("b", False))
        for name in ("BRANCHES", "ROUTED"):
            first, second = audit.PARTS[name]
            table = {
                "BANDS": cohort(x, x, x),
                first: cohort(a, x, x),
                second: cohort(x, b, x),
                name: cohort(a, b, x),
            }
            self.assertEqual(audit.decomposition(table, name)["only_" + first]["gain"], 1)
            table[second][0] = b
            with self.assertRaisesRegex(ValueError, "not disjoint"):
                audit.decomposition(table, name)
            table[second][0] = x
            table[name][2] = a
            with self.assertRaisesRegex(ValueError, "no component"):
                audit.decomposition(table, name)

    def test_registry_allows_only_officially_scored_methods(self):
        choices = {
            "j-REPLACE": candidate("replace", 5),
            "j-FINE": candidate("fine", 1),
            "j-CONTACT": candidate("contact", 0),
        }
        plan = dict(registry=dict(order=list(choices), count=114, sha256=audit.EARLIER), **choices)
        result = audit.registered(plan, ["J · REPLACE"])
        self.assertEqual(list(result["j"]), ["BANDS", "REPLACE"])
        self.assertEqual(list(result["n"]), ["BANDS"])
        with self.assertRaisesRegex(ValueError, "missing"):
            audit.registered(plan, [])
        with self.assertRaisesRegex(ValueError, "unexpected"):
            audit.registered(plan, ["J · REPLACE", "J · CONTACT"])
        invalid = copy.deepcopy(plan)
        invalid["j-FINE"]["action"] = "score"
        with self.assertRaisesRegex(ValueError, "proposal"):
            audit.registered(invalid, ["J · REPLACE", "J · FINE"])


if __name__ == "__main__":
    unittest.main()
