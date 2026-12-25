import json
import tempfile
import unittest
from pathlib import Path

from pxrd.refit.report import GROUPS, TOTAL, read, render, score, summary


def official(first):
    data = {
        str(i): {"total": size, "correct": 0, "accuracy_percent": 0.0}
        for i, size in enumerate(GROUPS, 1)
    }
    data["1"].update(correct=2, accuracy_percent=0.2)
    return dict(
        correct=2,
        total=TOTAL,
        by_phase_count=data,
        samples={f"private-{i}": i in (first, first + 1) for i in range(TOTAL)},
    )


class TestReport(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.a, self.b, self.errors = [Path(temp.name) / x for x in ("a", "b", "errors")]
        self.a.write_text(json.dumps(official(0)))
        self.b.write_text(json.dumps(official(1)))
        self.arms = [("baseline", self.a), ("</script>", self.b)]
        self.errors.write_text(
            json.dumps(
                {
                    k: {"total": n}
                    for k, n in zip(
                        ["correct", "absent", "lost", "count", "rank"], [2, TOTAL - 5, 1, 1, 1]
                    )
                }
            )
        )

    def test_equal_totals_can_hide_losses_and_no_identifier_leaves_the_report(self):
        model = summary(self.arms, [("baseline", self.errors)])
        self.assertEqual(model["gained"], [[0, 1], [1, 0]])
        self.assertEqual(model["breakdown"], {0: [TOTAL - 5, 1, 1, 1]})
        html = render(model)
        self.assertNotIn("private-", html)
        self.assertNotIn("@@AGGREGATES@@", html)
        self.assertIn(r"\u003c/script>", html)

    def test_refuses_duplicate_keys_wrong_partition_or_non_boolean(self):
        self.a.write_text('{"x": 0, "x": 1}')
        with self.assertRaises(ValueError):
            read(self.a)
        data = official(0)
        data["by_phase_count"]["1"]["correct"] = 1
        with self.assertRaises(ValueError):
            score(data)
        data = official(0)
        data["samples"]["private-0"] = 1
        with self.assertRaises(ValueError):
            score(data)

    def test_mismatched_ids_or_breakdown(self):
        with self.assertRaises(ValueError):
            summary(self.arms, [("baseline", self.errors), ("baseline", self.errors)])
        wrong = read(self.errors)
        wrong["absent"]["total"] -= 1
        self.errors.write_text(json.dumps(wrong))
        with self.assertRaises(ValueError):
            summary(self.arms, [("baseline", self.errors)])
        data = official(1)
        data["samples"]["other"] = data["samples"].pop("private-0")
        self.b.write_text(json.dumps(data))
        with self.assertRaises(ValueError):
            summary(self.arms, [])
