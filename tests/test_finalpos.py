"""Validate final structures in public VASP XML with a hand-made unit cell."""

import unittest

import numpy as np

from pxrd.lattice.finalpos import get, parse

RAW = b"""<modeling><atominfo><array name="atoms"><set>
<rc><c> Na </c><c>1</c></rc><rc><c> Cl </c><c>2</c></rc>
</set></array></atominfo>
<structure name="initialpos"/>
<structure name="finalpos">
<crystal><varray name="basis"><v>5 0 0</v><v>0 4 0</v><v>0 0 3</v></varray></crystal>
<varray name="positions"><v>0 1 0</v><v>0.5 0.5 -0.5</v></varray>
</structure></modeling>"""


class FinalPositionsTest(unittest.TestCase):
    def test_cell_record(self):
        z, f, cell = parse(RAW, [17, 11], np.diag([25, 16, 9]))
        self.assertEqual(z, bytes([11, 17]))
        np.testing.assert_allclose(np.frombuffer(f, "<f8"), [0, 0, 0, 0.5, 0.5, 0.5])
        np.testing.assert_allclose(np.frombuffer(cell, "<f8").reshape(3, 3), np.diag([5, 4, 3]))

    def test_wrong_data(self):
        gram = np.diag([25, 16, 9])
        for xml, atoms, target in [
            (RAW, [11, 35], gram),
            (RAW, [11, 17], np.eye(3)),
            (RAW.replace(b"finalpos", b"initialpos"), [11, 17], gram),
            (RAW.replace(b"0.5 0.5", b"nan 0.5"), [11, 17], gram),
            (b"<!DOCTYPE x>" + RAW, [11, 17], gram),
        ]:
            with self.assertRaises(ValueError):
                parse(xml, atoms, target)
        with self.assertRaises(ValueError):
            get(None, "../anything")
