import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from pxrd.refit.report import GROUP_NAMES, GROUPS, TOTAL, read, render, score, summary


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

    def test_replacement_loss_distinct_from_public_ranking_errors(self):
        audit = read(self.errors)
        audit["rank"] = {}
        audit["replacement_loss"] = {"total": 1}
        self.errors.write_text(json.dumps(audit))
        model = summary(self.arms, [("baseline", self.errors)])
        self.assertEqual(model["breakdown"][0], [TOTAL - 5, 1, 1, 0, 1])
        audit["replacement_loss"]["total"] = -1
        self.errors.write_text(json.dumps(audit))
        with self.assertRaises(ValueError):
            summary(self.arms, [("baseline", self.errors)])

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

    def test_review_is_aggregate_and_must_match_the_official_score(self):
        groups = {k: dict(n=0, errors=0, wrong_count=0) for k in GROUP_NAMES}
        groups["weak"].update(n=TOTAL, errors=TOTAL - 2)
        matrix = [[0] * 4 for _ in range(4)]
        for i, size in enumerate(GROUPS):
            matrix[i][i] = size
        data = dict(
            groups=groups,
            confusion=matrix,
            official_sha256=hashlib.sha256(self.a.read_bytes()).hexdigest(),
            unused="private-value",
        )
        self.errors.write_text(json.dumps(data))
        model = summary(self.arms, [], [("baseline", self.errors)])
        self.assertNotIn("private-", render(model))
        self.assertEqual(model["review"][0]["bins"][2], [TOTAL, TOTAL - 2, 0])
        with self.assertRaises(ValueError):
            summary(self.arms, [], [("</script>", self.errors)])
        groups["weak"]["wrong_count"] = 1
        self.errors.write_text(json.dumps(data))
        with self.assertRaises(ValueError):
            summary(self.arms, [], [("baseline", self.errors)])
        matrix[0] = [0, GROUPS[0], 0, 0]
        self.errors.write_text(json.dumps(data))
        with self.assertRaises(ValueError):
            summary(self.arms, [], [("baseline", self.errors)])
