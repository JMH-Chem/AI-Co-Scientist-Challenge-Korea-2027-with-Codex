"""Verify public prototype ordering, cell checks and disjoint transfer."""

import importlib.util
import unittest

import numpy as np

from pxrd.lattice.transfer import COLUMNS_DTYPE, composition, prototype


def fixtures():
    data = np.zeros(5, dtype=COLUMNS_DTYPE)
    data["z"][:, :2] = [17, 11]
    data["counts"][:, :2] = 1
    data["prototype"] = [2, 2, 2, 2, 3]
    data["sg"] = [10, 2, 10, 10, 10]
    data["lengths_angles"][:, :3] = 4e-10
    data["lengths_angles"][:, 3:] = np.pi / 2
    return data


class Metadata(unittest.TestCase):
    def test_assign_species(self):
        material = dict(chemical_formula_reduced="Na2Cl", elements_exclusive="Na Cl")
        self.assertEqual(composition(material, 6), ([17, 11], [2, 4]))
        with self.assertRaises(ValueError):
            composition(material, 8)
        material["chemical_formula_reduced"] = "Na2Cl+"
        with self.assertRaises(ValueError):
            composition(material, 6)

    def test_prototype_keeps_permutation(self):
        common = "aflowlib_data/LIB3_LIB/ArBeCl/"
        for name in ["T001.BAC", "AFLOWDATA_X_PAW_PBE_T001.BAC"]:
            self.assertEqual(prototype(common + name + "/vasprun.xml.relax2"), (3, "T001.BAC"))
        self.assertEqual(prototype("LIB2_LIB/AFLOWDATA_X_ICSD_541/x"), (2, "ICSD_541"))


@unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "build native modules")
class Surrogate(unittest.TestCase):
    def test_chemical_folds_and_neighbors(self):
        from pxrd.lattice.surrogate import fold, neighbors

        data = fixtures()
        data["lengths_angles"][0, 0] *= 1.05
        data["lengths_angles"][2, :3] *= 1.2
        data["counts"][3, 0] = 2
        self.assertEqual(fold(data[3]), fold(data[4]))
        self.assertEqual(neighbors(data, [0, 1], [2, 3, 4]).tolist(), [0, -1, -1])
        self.assertEqual(neighbors(data, [0, 1], [2], False).tolist(), [1])
        self.assertEqual(neighbors(data, [1], [2]).tolist(), [1])
        self.assertEqual(neighbors(data, [], [2]).tolist(), [-1])

    def test_archive_order_and_cell(self):
        from pxrd.expand.precompute import init
        from pxrd.lattice.surrogate import assignment, atoms, similarity

        init()
        row = fixtures()[0]
        meta = dict(
            mainfile="x/vasprun.xml.relax2",
            optimade=dict(
                species_at_sites=["Na", "Cl"],
                lattice_vectors=np.eye(3) * 4,
                cartesian_site_positions=[[2, 0, 2], [0, 2, 0]],
            ),
        )
        entry = dict(archive=dict(metadata=meta))
        f = assignment(row, entry)
        expected = np.array([[0.0, 0.5, 0.0], [0.5, 0.0, 0.5]])
        self.assertEqual(f, expected.tobytes())
        self.assertAlmostEqual(similarity(atoms(row).tobytes(), f, f, (4 * np.eye(3)).tobytes()), 1)
        meta["optimade"]["lattice_vectors"][0, 0] += 1
        with self.assertRaises(ValueError):
            assignment(row, entry)
        meta["optimade"]["species_at_sites"] = ["Na", "F"]
        with self.assertRaises(ValueError):
            assignment(row, entry)


class PublicLinks(unittest.TestCase):
    def test_metric_and_composition(self):
        from pxrd.lattice.link import metrics, public_index, query
        from pxrd.lattice.public import basis

        data = fixtures()
        data["lengths_angles"][2, 0] *= 1.00001
        data["lengths_angles"][3, 0] *= 1.1
        data["counts"][1, 0] = 2
        data["z"][4, 0] = 35
        data["lengths_angles"][:, 3] = np.deg2rad(70.0)
        labels, target = public_index(data)
        other = metrics(basis(data["lengths_angles"]) @ np.eye(3)[::-1])
        np.testing.assert_allclose(other, target, atol=1e-12)
        pos, dist = query(labels, labels[:1], target, other[:1], 3e-5)
        np.testing.assert_array_equal(pos, [0, -1, 0, -1, -1])
        self.assertAlmostEqual(dist[2], np.log(1.00001))
        with self.assertRaises(ValueError):
            query(labels, labels[:1], target, other[:1], 1.0)
