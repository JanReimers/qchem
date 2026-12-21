#!/usr/bin/env python3
# The independent route for HARTREE-FOCK UNDER A GTH PSEUDOPOTENTIAL on molecules (pin 10; OpenWork "HF with a pseudopotential on
# molecules", lane G 2026-12-11).  PySCF RHF/UHF with the SAME GTH-PADE entries our gth-lda-valence set resolves (the smallest q per
# element), the SAME basis file our facade reads, EXACT J and K: no grid anywhere, so both codes are analytic and should agree to the
# SCF's own convergence.  The LDA row checks the import against the banked LDA+PP anchor (LOWQVB_F2.LDA_MatchesPySCF).
#
#     ~/Code/pyscf-env/bin/python scripts/pyscf_hf_pp_oracle.py
import os, re
from pyscf import gto, scf, dft

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'BasisSetData')
L = {'S': 0, 'P': 1, 'D': 2, 'F': 3}

def g94(name, el):
    """One element's block of a Gaussian94 .bsd file as a PySCF basis (as scripts/pyscf_molecule_oracle.py reads it)."""
    txt = open(os.path.join(DATA, name)).read()
    m = re.search(r'\n %s +0\n(.*?)\n ?\*\*\*\*' % el.upper(), txt, re.S)
    lines, out, i = m.group(1).split('\n'), [], 0
    while i < len(lines):
        t = lines[i].split()
        if not t: i += 1; continue
        n = int(t[1])
        prims = [list(map(float, lines[i+1+k].replace('D', 'E').split())) for k in range(n)]
        if t[0] == 'SP':
            out.append([0] + [[p[0], p[1]] for p in prims]); out.append([1] + [[p[0], p[2]] for p in prims])
        else:
            out.append([L[t[0]]] + [[p[0], p[1]] for p in prims])
        i += n + 1
    return out

def mol(atoms, basis, spin=0, charge=0, pseudo=None, cart=True):
    els = sorted({a[0] for a in atoms})
    return gto.M(atom=atoms, unit='Bohr', basis={e: g94(basis, e) for e in els}, spin=spin, charge=charge, cart=cart,
                 pseudo=pseudo, verbose=0)

def ks(m, xc):
    mf = dft.UKS(m) if m.spin else dft.RKS(m)
    mf.xc = xc; mf.grids.atom_grid = (200, 590); mf.conv_tol = 1e-11; mf.max_cycle = 300
    E = mf.kernel()
    return E if mf.converged else float('nan')

F2    = [['F', (0, 0, -1.3343)], ['F', (0, 0, 1.3343)]]                 # M_DFT MakeF2
O2    = [['O', (0, 0, 1.141)], ['O', (0, 0, -1.141)]]                   # M_DFT MakeO2
OH    = [['O', (0, 0, 0)], ['H', (0, 0, 1.8330)]]                       # M_DFT MakeHydroxide
WATER = [['O', (0, 0, 0)], ['H', (0, 1.431, 1.107)], ['H', (0, -1.431, 1.107)]]   # molecules.json H2O

def run(mf):
    mf.conv_tol = 1e-12; mf.max_cycle = 300
    E = mf.kernel()
    return E if mf.converged else float('nan')

f2  = mol(F2, 'valence_lowq_vb.bsd', pseudo={'F': 'gth-pade-q7'})
o2  = mol(O2, 'valence_lowq_vb.bsd', spin=2, pseudo={'O': 'gth-pade-q6'})
oh  = mol(OH, 'dzvp_molopt_gth.bsd', charge=-1, pseudo={'O': 'gth-pade-q6', 'H': 'gth-pade-q1'})
h2o = mol(WATER, 'dzvp_molopt_gth.bsd', pseudo={'O': 'gth-pade-q6', 'H': 'gth-pade-q1'})
ohs = mol(OH, 'dzvp_molopt_gth.bsd', charge=-1, pseudo={'O': 'gth-pade-q6', 'H': 'gth-pade-q1'}, cart=False)
h2os= mol(WATER, 'dzvp_molopt_gth.bsd', pseudo={'O': 'gth-pade-q6', 'H': 'gth-pade-q1'}, cart=False)
print('F2   LDA  GTH q7  valence_lowq_vb cart   %.10f   (ours LOWQVB_F2.LDA_MatchesPySCF -48.2005468142, import check)' % ks(f2, 'lda,vwn'))
print('F2   RHF  GTH q7  valence_lowq_vb cart   %.10f' % run(scf.RHF(f2)))
# The O2 triplet's plain UHF answer (-31.3099453627) is an internal SADDLE (found by our minimum check's step, MinimumCheckPlan M4,
# 2026-12-20): PySCF's own stability analysis agrees, and following it lands on -31.3101801842, ours to 1e-10.  The oracle is that minimum.
def run_stable(mf):
    E = run(mf)
    for _ in range(4):
        mo, _, stable, _ = mf.stability(internal=True, external=False, return_status=True)
        if stable: return E
        E = mf.kernel(mf.make_rdm1(mo, mf.mo_occ))
    return float('nan')
print('O2   UHF  GTH q6  valence_lowq_vb cart   %.10f   (triplet, internally STABLE: the stability step followed)' % run_stable(scf.UHF(o2)))
print('OH-  RHF  GTH q6/q1 dzvp_molopt_gth cart %.10f' % run(scf.RHF(oh)))
print('H2O  RHF  GTH q6/q1 dzvp_molopt_gth cart %.10f' % run(scf.RHF(h2o)))
# Spherical MOLOPT (the only d shells here; valence_lowq_vb has none): ours agrees to 1e-10 on both (MOLOPT_Hydroxide / MOLOPT_H2O
# .Sph_HF_MatchesPySCF, short since the spherical ERI4 group blocks, lane G 2026-12-12).
print('OH-  RHF  GTH q6/q1 dzvp_molopt_gth sph  %.10f' % run(scf.RHF(ohs)))
print('H2O  RHF  GTH q6/q1 dzvp_molopt_gth sph  %.10f' % run(scf.RHF(h2os)))
