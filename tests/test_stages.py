import unittest
from collections import Counter

from pxrd.lattice.stages import COLUMNS, collect, location
from pxrd.library import masks


def stage(name, entry, folder="one"):
    return dict(
        entry_id=entry,
        mainfile=f"example/{folder}/vasprun.xml.{name}",
        results=dict(
            material=dict(elements_exclusive="Na Cl"),
            properties=dict(
                structures=dict(
                    structure_original=dict(lattice_parameters=dict.fromkeys(COLUMNS, 1.0))
                )
            ),
        ),
        optimade=dict(nsites=2),
    )


class Stages(unittest.TestCase):
    def test_only_orphaned_and_usable(self):
        rows = [
            stage("relax1", "a"),
            stage("relax2", "b"),
            stage("static", "c"),
            stage("relax1", "d", "two"),
            stage("static", "e", "two"),
            stage("bands", "f", "two"),
            stage("relax2", "g", "two"),
            stage("static", "h", "two"),
        ]
        rows[6]["optimade"]["nsites"] = 0
        for order in [rows, rows[::-1]]:
            stats, labels, folders = Counter(), {}, {}
            collect(order, masks([["Na", "Cl"]]), labels, folders, stats)
            self.assertEqual(labels, {"example/two": (1, "e")})
            self.assertEqual(folders, {"example/one": 11, "example/two": 14})
            self.assertEqual(stats["eligible_relax2"], 1)
            self.assertEqual(stats["repeated_static"], 1)

    def test_bad_rows(self):
        self.assertIsNone(location("vasprun.xml.relax1"))
        self.assertIsNone(location("ab/vasprun.xml.test"))
        rows = [stage("bands", "a"), stage("static", "b"), {}, stage("unknown", "q")]
        labels, folders, stats = {}, {}, Counter()
        collect(rows, masks([["Na"], ["Cl"]]), labels, folders, stats)
        self.assertEqual((len(labels), len(folders), stats["unknown"]), (0, 0, 2))
