"""The cell matrices that cross the binding, on cells whose matrices are NOT symmetric.

A Matrix3D read with the wrong base (1 for 0) or with rows and columns swapped compiles and answers with wrong numbers, and a cubic
primitive cell (a symmetric matrix) hides the swap.  So: a triclinic and a hexagonal cell, against vectors and crystal classes written
out here.  Read by columns, the hexagonal rows are a monoclinic cell.

    ctest -R Pybind          (a -DQCHEM_PYBIND=ON tree with qchem_py built)
    PYTHONPATH=build/Release/pybind python3 pybind/tests/test_cell_matrices.py
"""
import json
import math
import pathlib
import tempfile
import unittest

import qchem_py

TRICLINIC = [[5.0, 0.3, 0.7], [1.1, 6.0, 0.2], [0.4, 1.3, 7.0]]                 # nine different numbers: rows a, b, c
A_HEX, C_HEX = 5.0, 8.0
HEXAGONAL = [[A_HEX, 0.0, 0.0], [-A_HEX/2, A_HEX*math.sqrt(3)/2, 0.0], [0.0, 0.0, C_HEX]]   # gamma = 120 degrees
HCP = [0, 0, 0, 1/3, 2/3, 1/2]                                                   # two atoms, the first at the origin
#: rocksalt with one oxygen 0.02 angstrom off its place: it keeps one mirror, which the file states
NACL_OFF = """data_off
_cell_length_a 4.2112
_cell_length_b 4.2112
_cell_length_c 4.2112
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'P 1 1 m'
loop_
_symmetry_equiv_pos_as_xyz
x,y,z
x,y,-z
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Mg1 Mg2+ 0 0 0
Mg2 Mg2+ 0 0.5 0.5
Mg3 Mg2+ 0.5 0 0.5
Mg4 Mg2+ 0.5 0.5 0
O1 O2- 0.504 0.502 0.5
O2 O2- 0.5 0 0
O3 O2- 0 0.5 0
O4 O2- 0 0 0.5
"""


def materials(**request):
    answer = json.loads(qchem_py.materials(json.dumps(request)))
    if "error" in answer:
        raise RuntimeError(answer["error"])
    return answer


def space_group(lattice, species, frac, **kw):
    return qchem_py.space_group([x for row in lattice for x in row], species, frac, **kw)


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


class TheSpaceGroup(unittest.TestCase):
    """qcb_space_group: the lattice rows and the fractional positions, read as they were stated."""

    def is_group(self, g, symbol, order, symmorphic):
        self.assertEqual((g["symbol"], g["order"], g["symmorphic"]), (symbol, order, symmorphic))

    def test_one_atom_in_a_triclinic_cell(self):
        self.is_group(space_group(TRICLINIC, [14], [0, 0, 0]), "Ci", 2, True)

    def test_one_atom_in_a_hexagonal_cell(self):
        self.is_group(space_group(HEXAGONAL, [12], [0, 0, 0]), "D6h", 24, True)

    def test_the_rows_read_as_columns_would_be_another_class(self):
        swapped = [list(column) for column in zip(*HEXAGONAL)]
        self.is_group(space_group(swapped, [12], [0, 0, 0]), "C2h", 4, True)

    def test_hcp_is_not_symmorphic(self):
        self.is_group(space_group(HEXAGONAL, [12, 12], HCP), "D6h", 24, False)

    def test_opposite_moments_keep_half_of_the_hcp_operations(self):
        self.is_group(space_group(HEXAGONAL, [27, 27], HCP, moments=[1, 1]), "D6h", 24, False)
        self.is_group(space_group(HEXAGONAL, [27, 27], HCP, moments=[1, -1]), "D3h", 12, True)

    def test_a_cell_that_is_not_primitive_counts_its_inner_translation(self):
        cube, bcc = [[5.0, 0, 0], [0, 5.0, 0], [0, 0, 5.0]], [0, 0, 0, 0.5, 0.5, 0.5]
        self.is_group(space_group(cube, [26, 26], bcc), "Oh", 96, False)
        self.is_group(space_group(cube, [26, 26], bcc, moments=[1, -1]), "Oh", 48, True)

    def test_the_tolerance_is_a_length_in_bohr(self):
        off = [0, 0, 0, 0.5, 0.5, 0.5 + 1e-3]                                    # 5e-3 bohr
        cube = [[5.0, 0, 0], [0, 5.0, 0], [0, 0, 5.0]]
        self.assertEqual(space_group(cube, [11, 17], off, tol=2e-2)["symbol"], "Oh")
        self.assertEqual(space_group(cube, [11, 17], off, tol=2e-3)["symbol"], "C4v")

    def test_moments_are_checked(self):
        for bad in ([1], [1, 2]):
            with self.assertRaises(ValueError):
                space_group(HEXAGONAL, [27, 27], HCP, moments=bad)


class ThePointGroup(unittest.TestCase):
    def test_a_linear_molecule_has_no_order(self):
        co2 = qchem_py.point_group([6, 8, 8], [0, 0, 0, 0, 0, 2.2, 0, 0, -2.2])
        self.assertEqual((co2["symbol"], co2["abelian"], co2["order"]), ("D∞h", "D2h", 0))
        co = qchem_py.point_group([6, 8], [0, 0, 0, 0, 0, 2.1])
        self.assertEqual((co["symbol"], co["abelian"], co["order"]), ("C∞v", "C2v", 0))

    def test_the_default_tolerance_is_a_run_s(self):
        def water(off):                                                          # one hydrogen `off` bohr from its mirror image
            return [8, 1, 1], [0, 0, 0, 1.43, 1.11, 0, -1.43, 1.11 + off, 0]
        self.assertEqual(qchem_py.point_group(*water(5e-4))["symbol"], "Cs", "1e-4 bohr, not the 1e-3 of an older binding")
        self.assertEqual(qchem_py.point_group(*water(5e-4), tol=1e-3)["symbol"], "C2v")
        self.assertEqual(qchem_py.point_group(*water(2e-5))["symbol"], "C2v")

    def test_ammonia(self):
        h = [(1.77*math.cos(2*math.pi*k/3), 1.77*math.sin(2*math.pi*k/3), -0.5) for k in range(3)]
        nh3 = qchem_py.point_group([7, 1, 1, 1], [0, 0, 0.2] + [x for r in h for x in r])
        self.assertEqual((nh3["symbol"], nh3["abelian"], nh3["order"]), ("C3v", "Cs", 6))

    def test_methane_sorts_by_c2v(self):
        t = 1.19
        ch4 = qchem_py.point_group([6, 1, 1, 1, 1], [0, 0, 0, t, t, t, t, -t, -t, -t, t, -t, -t, -t, t])
        self.assertEqual((ch4["symbol"], ch4["abelian"], ch4["order"]), ("Td", "C2v", 24), "C2v before D2, both of order 4")

    def test_a_molecule_without_symmetry(self):
        m = qchem_py.point_group([6, 1, 9, 17, 35], [0, 0, 0, 1.2, 1.2, 1.2, 1.4, -1.5, -1.3, -1.9, 2.0, -1.8, -2.1, -2.2, 2.0])
        self.assertEqual((m["symbol"], m["abelian"], m["order"]), ("C1", "C1", 1))


class TheImportTolerance(unittest.TestCase):
    def test_the_library_states_its_default(self):
        self.assertEqual(materials(op="importOptions"), {"symmetryToleranceAngstrom": 0.01})

    def test_the_stated_tolerance_reaches_the_library(self):
        with tempfile.TemporaryDirectory() as d:
            path = pathlib.Path(d) / "off.cif"
            path.write_text(NACL_OFF)
            self.assertEqual(materials(op="import", path=str(path))["warnings"], [], "the file states the mirror it has")
            loose = materials(op="import", path=str(path), symmetryToleranceAngstrom=0.05)["warnings"]
            self.assertEqual(len(loose), 1)
            self.assertIn("detects MORE symmetry than 'P 1 1 m'", loose[0])
            with self.assertRaisesRegex(RuntimeError, "must be positive"):
                materials(op="import", path=str(path), symmetryToleranceAngstrom=0.0)


if __name__ == "__main__":
    unittest.main()
