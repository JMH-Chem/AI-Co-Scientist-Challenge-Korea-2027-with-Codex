import importlib.util
import unittest
from collections import Counter


@unittest.skipUnless(
    importlib.util.find_spec("pyarrow")
    and importlib.util.find_spec("pxrd_lattice")
    and importlib.util.find_spec("pxrd_cpu")
    and importlib.util.find_spec("pxrd_response"),
    "requires the structural search environment",
)
class TestExperimental(unittest.TestCase):
    def test_exact_sites(self):
        from pxrd.lattice.experimental import formula

        self.assertEqual(formula("- Na4 Cl4 -"), {"Cl": 4, "Na": 4})
        self.assertEqual(formula("- Cu1.0 O2 Cu -"), {"Cu": 2, "O": 2})
        for s in ("- Co0.2 Fe0.8 -", "(Na K)2", "- -", "Xy2", "0", "Na0 Cl"):
            self.assertIsNone(formula(s))

    def test_row_order_and_truncation(self):
        from pxrd.lattice.cod_cells import parse

        data = dict(file=1000001, cif_text="data_1000001\n_formula Fe", cellformula="Fe")
        entry = dict(row_idx=51, row=data, truncated_cells=[])
        self.assertEqual(parse(dict(rows=[entry]), 51, "1000001")["file"], "1000001")
        entry["truncated_cells"] = ["cif_text"]
        self.assertIsNone(parse(dict(rows=[entry]), 51, "1000001"))
        with self.assertRaises(ValueError):
            parse(dict(rows=[entry]), 52, "1000001")

    def test_order_and_composition_check(self):
        from pymatgen.core import Lattice, Structure

        from pxrd.expand.experimental import decode

        observations = Counter()
        s = Structure(Lattice.cubic(3.21), ["Na", "Cl"], [[0, 0, 0], [0.5, 0.5, 0.5]])
        key = "1000002"
        data = dict(file=key, cif_text=s.to(fmt="cif"), cellformula="- Na Cl -")
        row = decode(key, data, observations)
        self.assertEqual(set(row[1]), {11, 17})
        self.assertIsNone(decode(key, dict(data, cellformula="- Na2 Cl -"), observations))
        s.replace(0, {"Na": 0.5, "K": 0.5})
        self.assertIsNone(decode(key, dict(data, cif_text=s.to(fmt="cif")), observations))
        self.assertEqual(observations, dict(different_cell=1, disorder=1))

    def test_verify_same_revision(self):
        from pxrd.lattice.cod_cells import verify_public

        raw = "#$Revision: 321 $\ndata_1000123\n"
        self.assertEqual(verify_public(raw, "1000123", 321, "Mg")["cif_text"], raw)
        self.assertIsNone(verify_public(raw, "1000123", 320, "Mg"))
        self.assertIsNone(verify_public("", "1000123", 321, "Mg"))
        with self.assertRaises(ValueError):
            verify_public(raw, "1000124", 321, "Mg")

    def test_bulk_jarvis25(self):
        import io

        from pxrd.expand.import_db import jarvis_rows

        buf = io.BytesIO(b'[{"jid": "JVASP-1", "gap": NaN}, {"jid": "JVASP-2"}]')
        self.assertEqual([v["jid"] for v in jarvis_rows(buf, "jarvis25")], ["JVASP-1", "JVASP-2"])
