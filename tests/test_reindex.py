"""Re-indexing never reopens public fallbacks or unconditionally changes a phase."""

import unittest
from types import SimpleNamespace
from unittest.mock import patch

from pxrd.prototypes import joint
from pxrd.refit.flexible import Response


class ReindexTests(unittest.TestCase):
    def setUp(self):
        self.log = {"levels": [{"rows": [2], "dev": 20000}]}
        self.public = {"original": [2], "dev": 20000, "model": None, "trials": 7}
        self.model = dict(parents=[], elements=["Cu", "O"], dev=11000)
        self.base = dict(self.public, model=self.model)

    def predict(self, base):
        return joint.reindex(None, None, self.log, {"Cu", "O"}, base, generator=("axial", "ortho"))

    def test_filtering_before_proposals(self):
        with patch.object(joint.confirm, "setup") as setup:
            self.assertIs(self.predict(self.public)[0], self.public)
            good = dict(self.base, model=dict(self.model, dev=8750))
            self.assertIs(self.predict(good)[0], good)
            with self.assertRaisesRegex(ValueError, "support"):
                self.predict(dict(self.base, model=dict(self.model, elements=["Au"])))
            setup.assert_not_called()

    def test_immutable_support(self):
        joint.assert_same_support(self.model, dict(self.model, elements=["O", "Cu"]))
        for change in [dict(parents=[3]), dict(witness=[2]), dict(elements=["Cu"])]:
            with self.assertRaisesRegex(ValueError, "co-phases"):
                joint.assert_same_support(self.model, dict(self.model, **change))

    def test_compare_two_metrics_and_keep_only_doubly_verified_replacements(self):
        shape = Response(True, 0.075)
        before = SimpleNamespace(active=True, dev=10000, shape=shape)
        approval = dict(old=20000, new=8600, stressed=900, outside=500, penalty=0)
        option = dict(self.model, dev=8600)
        new = dict(self.public, model=option, confirmation=approval)
        with (
            patch.object(joint.confirm, "setup", return_value="scan"),
            patch.object(joint.confirm, "indexed", return_value=before),
            patch.object(joint, "Spectrum"),
            patch.object(joint, "profiles", return_value=[("fit", "model", "cell")]) as trials,
            patch.object(joint, "challengers", side_effect=lambda it, _: list(it)),
            patch.object(joint.window, "propose", return_value=(new, {})),
            patch.object(joint.window, "evidence", return_value=None) as verify,
        ):
            result, counts = self.predict(self.base)
            self.assertIs(result, self.base)
            self.assertEqual(counts["tested"], 2)
            self.assertEqual([c.args[-1] for c in trials.call_args_list], ["axial", "ortho"])
            verify.assert_called_once_with("scan", "scan", before, option)
            verify.return_value = {"old": 10000, "new": 8600}
            result, counts = self.predict(self.base)
            self.assertEqual(counts["replaced"], 1)
            self.assertIs(result["replacement"], verify.return_value)
            self.assertIs(result["model"], option)
            self.assertNotIn("replacement", new)
            approval["new"] = 9600
            self.assertIs(self.predict(self.base)[0], self.base)
            before.dev = 9200
            self.assertIs(self.predict(self.base)[0], self.base)
            self.assertEqual(verify.call_count, 2)
