"""Check the three screening caps while preserving the BANDS controls."""

import unittest
from types import SimpleNamespace
from unittest.mock import Mock, patch

from pxrd.prototypes import bands, joint
from pxrd.refit.flexible import Response


class WideTest(unittest.TestCase):
    def test_first_and_second_screen(self):
        def candidates(co, support, bank, *, limit=12):
            self.assertEqual(bank, "library")
            return [(i, "cell") for i in range(limit)]

        family = SimpleNamespace(proposals=Mock(side_effect=candidates), library="library")
        scan = SimpleNamespace(
            fit=lambda *args: SimpleNamespace(active=True), refine=lambda *args: 0, peaks={}
        )
        with (
            patch.object(joint, "Conditional"),
            patch.object(joint.decorate, "align", side_effect=lambda co, m, c: (m, m, c, 0)),
        ):
            default = list(joint.profiles(scan, (), 0, {"O"}, family))
            wide = list(joint.profiles(scan, (), 0, {"O"}, family, wide=True))
        self.assertEqual([m for _, m, _ in default], list(range(11, 6, -1)))
        self.assertEqual([m for _, m, _ in wide], list(range(47, 35, -1)))
        self.assertEqual(scan.peaks, {})

    def test_overall_cap_follows_deduplication(self):
        def trial(i, dev):
            motif = SimpleNamespace(identifier=str(i))
            model = SimpleNamespace(motif=motif, z=(8,))
            return SimpleNamespace(dev=dev), model, "cell", (3,), None

        values = [trial(i, 8900 + i) for i in reversed(range(25))]
        values.extend([trial(0, 8850), trial(8, 8880), trial(-1, 19999)])
        for wide, expected in ((False, 6), (True, 18)):
            ranked = joint.shortlist(values, {"dev": 20000}, wide=wide)
            self.assertEqual(len(ranked), expected)
            self.assertEqual([item[0].dev for item in ranked[:2]], [8850, 8880])
            self.assertEqual(len({x[1].motif.identifier for x in ranked}), expected)

    def test_decisions_still_require_both_competitors(self):
        log = {"levels": [{"rows": [2], "dev": 20000}]}
        model = dict(parents=[], elements=["Cu", "O"], dev=11000)
        base = dict(original=[2], dev=20000, trials=7, model=model)
        data = None, None, log, {"Cu", "O"}, base
        libs = tuple(range(6))
        for families, proof in [(libs, False), (libs[:-1], True)]:
            with self.assertRaisesRegex(ValueError, "six motif"):
                joint.reindex(*data, generator=families, wide=True, test_bands=proof)
        fit = SimpleNamespace(active=True, dev=10000, shape=Response(True, 0.075))
        with (
            patch.object(joint.confirm, "setup"),
            patch.object(joint.confirm, "indexed", return_value=fit),
            patch.object(joint, "Spectrum"),
            patch.object(joint, "profiles", return_value=[("fit", "model", "cell")]) as trials,
            patch.object(joint, "challengers", side_effect=lambda it, _, **kw: list(it)) as pick,
            patch.object(joint.window, "propose", return_value=("proposed", {})),
            patch.object(joint.adequacy, "decision", return_value=("rejected", base)),
            patch.object(bands, "decide", return_value=(base, {})) as checked,
        ):
            result, _ = joint.reindex(*data, generator=libs, wide=True, test_bands=True)
        self.assertIs(result, base)
        self.assertEqual([c.args[-1] for c in trials.call_args_list], list(libs))
        self.assertTrue(all(c.kwargs == {"wide": True} for c in trials.call_args_list))
        self.assertTrue(pick.call_args.kwargs["wide"])
        checked.assert_called_once()
        self.assertIs(checked.call_args.args[1], fit)
        self.assertIs(checked.call_args.args[4], base)
