"""Pair switches in exact retrieval with switches after physics ranking."""

import unittest
from collections import Counter
from unittest.mock import patch

from pxrd.search import feature_audit as study


class AuditTest(unittest.TestCase):
    def test_strata_and_discordant_bounds(self):
        data = {k: Counter(n=20) for k in range(1, 5)}
        self.assertEqual(study.strata_interval(data), [0.0, 0.0])
        for row in data.values():
            row["D40-D0_loss"] = 20
        self.assertEqual(study.strata_interval(data), [-100.0, -100.0])
        data[1]["D40-D0_gain"] = 1
        with self.assertRaisesRegex(ValueError, "frequencies"):
            study.strata_interval(data)
        data[1]["D40-D0_loss"] = 4
        self.assertEqual(study.strata_interval(data), study.strata_interval(data))

    def test_gain_at_search_or_at_final_ranking(self):
        names = ("A", "D40", "D0")
        pairs = (study.PRIMARY,)
        chosen = {"A": (0,), "D40": (3,), "D0": (0,)}
        hits = {"A": False, "D40": True, "D0": False}
        levels = {"A": [(0,)], "D40": [(3,)], "D0": [(0,)]}
        case = (["ref.cif"], levels, chosen, hits)

        def works(rows):
            return rows == [4]

        with patch.object(study.paired_audit, "row_matcher", return_value=works):
            k, first = study.diagnose(case, names=names, pairs=pairs)
            self.assertEqual(k, 1)
            levels["D0"].append((3,))
            _, second = study.diagnose(case, names=names, pairs=pairs)
        result = study.summary(first + second, names=names, pairs=pairs)
        self.assertEqual(result["D0"]["search"], 1)
        self.assertEqual(result["D0"]["rank"], 1)
        pair = result["paired"]["D40-D0"]
        self.assertEqual(pair["gain"], 2)
        self.assertEqual(pair["newly_retained_hit"], 1)
        self.assertEqual(pair["keep_gain"], 1)
        self.assertEqual(pair["loss"], 0)
        self.assertEqual(pair["mcnemar_p_unadjusted"], 0.5)
        first["D40-D0_keep_gain"] = 0
        with self.assertRaisesRegex(ValueError, "retention"):
            study.summary(first, names=names, pairs=pairs)
