"""A public fit must fail twice before indexing. Both spatial checks must pass."""

import unittest
from types import SimpleNamespace
from unittest.mock import patch

from pxrd.prototypes import joint
from pxrd.refit.flexible import Response


class ResidualTests(unittest.TestCase):
    def setUp(self):
        self.log = {"levels": [{"rows": [8], "dev": 20000}], "initial": [False, 0.07, 0.1]}
        self.base = {"original": [8], "dev": 20000, "model": None, "trials": 5}
        self.before = SimpleNamespace(dev=19900, shape=Response(False, 0.075))
        self.report = dict(old=19900, new=8700, stressed=500, outside=240, penalty=0)
        self.proposal = dict(
            self.base,
            model=dict(parents=[], elements=["Na", "Cl"], dev=8900),
            confirmation=self.report,
        )

    def predict(self, base):
        return joint.residual(None, None, self.log, {"Na", "Cl"}, base, generator=("a", "o"))

    def test_preserve_generated_and_adequate_public_fits(self):
        with patch.object(joint.confirm, "setup") as setup:
            self.assertIs(self.predict(self.proposal)[0], self.proposal)
            with self.assertRaisesRegex(ValueError, "different public"):
                self.predict(dict(self.base, dev=19000))
            self.base["dev"] = self.log["levels"][0]["dev"] = joint.adequacy.LIMIT
            self.assertIs(self.predict(self.base)[0], self.base)
            setup.assert_not_called()

    def test_refit_can_stop_indexing(self):
        self.before.dev = 8700
        with (
            patch.object(joint.confirm, "setup"),
            patch.object(joint.confirm, "incumbent", return_value=self.before),
            patch.object(joint, "requests") as requests,
        ):
            result, counts = self.predict(self.base)
            self.assertIs(result, self.base)
            self.assertEqual(counts, {"flagged": 1})
            requests.assert_not_called()

    def test_two_families_and_both_instrument_states_must_pass_spatial_check(self):
        with (
            patch.object(joint.confirm, "setup", return_value="scan"),
            patch.object(joint.confirm, "incumbent", return_value=self.before),
            patch.object(joint, "Spectrum"),
            patch.object(joint, "requests", return_value=[((), {"Na", "Cl"}, None)]),
            patch.object(joint, "profiles", return_value=[("fit", "model", "cell")]) as trials,
            patch.object(joint, "challengers", side_effect=lambda it, _: list(it)),
            patch.object(joint.window, "propose", return_value=(self.proposal, {})),
            patch.object(joint.window, "evidence", return_value=None) as verify,
        ):
            result, counts = self.predict(self.base)
            self.assertIs(result, self.base)
            self.assertEqual(counts["tested"], 4)
            self.assertEqual([c.args[-1] for c in trials.call_args_list], ["a", "a", "o", "o"])
            self.assertEqual(
                [(c.args[2].split, c.args[2].width) for c in trials.call_args_list],
                [(False, 0.075), (True, 0.1)] * 2,
            )
            verify.assert_called_once_with(
                "scan", "scan", self.before, self.proposal["model"], spread=True
            )
            verify.return_value = dict(self.report, outside=140)
            result, counts = self.predict(self.base)
            self.assertEqual(result["two_windows"]["outside"], 140)
            self.assertEqual(counts["added"], 1)
            self.assertNotIn("two_windows", self.proposal)
            self.report["new"] = 9600
            self.assertIs(self.predict(self.base)[0], self.base)
            self.assertEqual(verify.call_count, 2)
