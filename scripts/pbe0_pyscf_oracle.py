#!/usr/bin/env python3
"""pbe0_pyscf_oracle -- the PySCF oracle for the molecular PBE0 gates (IntegrationTests/M_GGA.C, lane S 2026-11-29).

THE SAME MODEL as our MoleculeCalculation with model PBE0 and coulomb.route Exact:
  * PBE0 = 0.25 K_HF + 0.75 E_x^PBE + E_c^PBE (libxc GGA_X_PBE 101 + GGA_C_PBE 130, the ids ours uses), stated as a sum, not through
    PySCF's "PBE0" alias, so both codes build the same parts;
  * exact four-centre J and K (no density fit on either side), so the only residual is the XC grids';
  * basis DZVP (DGauss), CARTESIAN d shells, read from OUR BasisSetData/dzvp.bsd; geometries in bohr from src/Structure/Data/molecules.json
    (H2O, SF6) and IntegrationTests/M_GGA.C (O2);
  * unrestricted for an open shell (ours: spin-native);
  * two XC grid rungs per atom, unpruned, so PySCF's own grid residual is printed beside the number.

Run it with the PySCF venv:
    ~/Code/pyscf-env/bin/python scripts/pbe0_pyscf_oracle.py [H2O O2 SF6]
"""
import json
import os
import sys
from pyscf import gto, dft

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "BasisSetData")
MOLS = os.path.join(HERE, "..", "src", "Structure", "Data", "molecules.json")
L_OF = {"S": 0, "P": 1, "D": 2, "F": 3, "G": 4}


def read_g94(path, el):
    """One element's block of our Gaussian94 file as a PySCF basis (an SP shell becomes s + p on the same exponents)."""
    lines = open(path).read().splitlines()
    i = next(k for k, ln in enumerate(lines) if ln.split()[:2] == [el.upper(), "0"])
    out, k = [], i + 1
    while lines[k].strip() != "****":
        tok = lines[k].split()
        kind, n = tok[0].upper(), int(tok[1])
        rows = [[float(x.replace("D", "E")) for x in lines[k + 1 + j].split()] for j in range(n)]
        if kind == "SP":
            out.append([0] + [[r[0], r[1]] for r in rows])
            out.append([1] + [[r[0], r[2]] for r in rows])
        else:
            out.append([L_OF[kind]] + [[r[0], r[1]] for r in rows])
        k += 1 + n
    return out


def from_json(name):
    return [(a["el"], tuple(a["xyz"])) for a in json.load(open(MOLS))[name]["atoms"]]


MOLECULES = {
    "H2O": (from_json("H2O"), 0),
    "O2":  ([("O", (0, 0, 1.141)), ("O", (0, 0, -1.141))], 2),   # triplet
    "SF6": (from_json("SF6"), 0),
}
XC = "0.25*HF + 0.75*GGA_X_PBE, GGA_C_PBE"
GRIDS = [(150, 590), (250, 974)]
GRIDS_OF = {"SF6": [(300, 1202), (400, 1454)]}   # S-F: the (250, 974) rung is 2.5e-5 off the (150, 590) one


def energy(atoms, spin, grid):
    els = sorted({a[0] for a in atoms})
    mol = gto.M(atom=atoms, unit="Bohr", basis={e: read_g94(os.path.join(DATA, "dzvp.bsd"), e) for e in els}, cart=True, spin=spin,
                verbose=0)
    mf = dft.UKS(mol) if spin else dft.RKS(mol)
    mf.xc = XC
    mf.grids.atom_grid = grid
    mf.grids.prune = None
    mf.conv_tol = 1e-11
    mf.direct_scf_tol = 1e-14
    mf.max_cycle = 200
    e = mf.kernel()
    if not mf.converged:
        raise RuntimeError(f"PySCF did not converge: {atoms} {grid}")
    return e


if __name__ == "__main__":
    for name in sys.argv[1:] or list(MOLECULES):
        atoms, spin = MOLECULES[name]
        grids = GRIDS_OF.get(name, GRIDS)
        es = [energy(atoms, spin, g) for g in grids]
        print(f"{name:4s} PBE0  " + "  ".join(f"{g}: {e:.10f}" for g, e in zip(grids, es)) + f"  rung diff {es[1]-es[0]:.2e}", flush=True)
