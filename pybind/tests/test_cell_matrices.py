"""The cell and rotation matrices that cross the binding, on cells whose matrices are NOT symmetric.

A Matrix3D read with the wrong base (1 for 0) or with rows and columns swapped compiles and answers with wrong numbers, and a cubic
primitive cell (a symmetric matrix) hides the swap.  So: a triclinic and a hexagonal cell, against vectors and rotations written out here.

    ctest -R Pybind          (a -DQCHEM_PYBIND=ON tree with qchem_py built)
    PYTHONPATH=build/Release/pybind python3 pybind/tests/test_cell_matrices.py
"""
import json
import math
import unittest

import qchem_py

TRICLINIC = [[5.0, 0.3, 0.7], [1.1, 6.0, 0.2], [0.4, 1.3, 7.0]]                 # nine different numbers: rows a, b, c
A_HEX, C_HEX = 5.0, 8.0
HEXAGONAL = [[A_HEX, 0.0, 0.0], [-A_HEX/2, A_HEX*math.sqrt(3)/2, 0.0], [0.0, 0.0, C_HEX]]   # gamma = 120 degrees

IDENTITY = (1, 0, 0,  0, 1, 0,  0, 0, 1)
INVERSION = (-1, 0, 0,  0, -1, 0,  0, 0, -1)
#: the 60 degree turn about c: a -> a+b, b -> -a, the images being the COLUMNS.  Its transpose is no symmetry of the 120 degree cell.
SIXFOLD = (1, -1, 0,  1, 0, 0,  0, 0, 1)


def materials(**request):
    answer = json.loads(qchem_py.materials(json.dumps(request)))
    if "error" in answer:
        raise RuntimeError(answer["error"])
    return answer


def operations(lattice, species, frac):
    """space_group's answer, and its linear parts as integer 9-tuples (row-major)."""
    g = qchem_py.space_group([x for row in lattice for x in row], species, frac)
    W = g["W"]
    assert all(x == round(x) for x in W), f"a rotation in lattice coordinates is an integer matrix, not {W}"
    return g, [tuple(round(x) for x in W[k:k + 9]) for k in range(0, len(W), 9)]


def product(p, q):
    return tuple(sum(p[3*i + k]*q[3*k + j] for k in range(3)) for i in range(3) for j in range(3))


def generated_by(*generators):
    """The group the generators make, by closure."""
    group = {IDENTITY}
    while True:
        larger = group | {product(g, h) for g in group for h in generators}
        if larger == group:
            return group
        group = larger


class TheLatticeRows(unittest.TestCase):
    """LatticeRows, through qchem_py.materials: lattice_bohr's rows are a, b, c."""

    def rows_are(self, lattice):
        entry = {"comment": "a test cell", "lattice": {"vectors_bohr": lattice}, "atoms": [{"el": "Si", "frac": [0, 0, 0]}]}
        got = materials(op="cell", entry=entry)["lattice_bohr"]
        self.assertEqual([len(r) for r in got], [3, 3, 3])
        for i in range(3):
            for x in range(3):
                self.assertAlmostEqual(got[i][x], lattice[i][x], places=12, msg=f"vector {'abc'[i]}, component {'xyz'[x]}")

    def test_a_triclinic_cell_comes_back_as_it_was_stated(self):
        self.rows_are(TRICLINIC)

    def test_a_hexagonal_cell_comes_back_as_it_was_stated(self):
        self.rows_are(HEXAGONAL)


class TheSpaceGroupRotations(unittest.TestCase):
    """qcb_space_group's W: row-major, in lattice coordinates, acting on column vectors."""

    def test_one_atom_in_a_triclinic_cell_has_the_identity_and_the_inversion(self):
        g, W = operations(TRICLINIC, [14], [0.0, 0.0, 0.0])
        self.assertEqual(g["order"], 2)
        self.assertEqual(set(W), {IDENTITY, INVERSION})

    def test_one_atom_in_a_hexagonal_cell_has_the_24_rotations_of_6_mmm(self):
        g, W = operations(HEXAGONAL, [12], [0.0, 0.0, 0.0])
        mirror_ab = (0, 1, 0,  1, 0, 0,  0, 0, 1)                               # a <-> b
        expected = generated_by(SIXFOLD, mirror_ab, INVERSION)
        self.assertEqual(len(expected), 24)
        self.assertEqual(g["order"], 24)
        self.assertEqual(set(W), expected)
        self.assertIn(SIXFOLD, W)
        self.assertNotIn(tuple(SIXFOLD[3*j + i] for i in range(3) for j in range(3)), W, "W is row-major, not its transpose")


if __name__ == "__main__":
    unittest.main()
