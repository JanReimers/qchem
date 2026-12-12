#!/usr/bin/env python3
# The independent route for the RADIAL PSEUDO-ATOM under HARTREE-FOCK (pin 10; OpenWork "A pseudo-atom has no HF route", lane G 2026-12-12).
# PySCF RHF/UHF on a one-atom molecule with the SAME GTH-PADE entry our gth-lda-valence set resolves (the smallest q) and the SAME
# uncontracted Gaussians the radial atom builds from its stated exponents (atom.type Gaussian, exponentsByL: r^l exp(-a r^2) per occupied
# l, normalized), exact J and K.  Spherical states only, so PySCF's integer state is the radial atom's: closed shells (Ne q8 2s2 2p6,
# Mg q2 3s2) and the high-spin half-filled shell (N q5 2s2 2p3, quartet).  Our PP terms are on the piloted radial mesh, so the two agree
# to the run's eps, not to roundoff.
#
#     ~/Code/pyscf-env/bin/python -I scripts/pyscf_hf_pp_atom_oracle.py
from pyscf import gto, scf

ES = [0.04 * 2.2**k for k in range(12)]          # IntegrationTests/A_PP.C kHFPPExponents: 0.04 .. 230, ratio 2.2

def atom(el, q, ls, spin=0):
    basis = {el: [[l, [a, 1.0]] for l in ls for a in ES]}
    m = gto.M(atom=[[el, (0, 0, 0)]], unit='Bohr', basis=basis, spin=spin, pseudo={el: f'gth-pade-q{q}'}, verbose=0)
    mf = scf.UHF(m) if spin else scf.RHF(m)
    mf.conv_tol = 1e-12; mf.max_cycle = 500
    E = mf.kernel()
    return E if mf.converged else float('nan')

print('Ne q8 RHF  s,p  %.10f' % atom('Ne', 8, [0, 1]))
print('Mg q2 RHF  s    %.10f' % atom('Mg', 2, [0]))
print('N  q5 UHF  s,p  %.10f   (quartet)' % atom('N', 5, [0, 1], spin=3))
