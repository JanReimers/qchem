#!/usr/bin/env python3
# PySCF oracle for the O2 triplet under GTH-PADE-q6 on valence_lowq_vb / valence_lowq_sph (lane A 2026-12-22, OpenWork row 401):
# UKS lda,vwn, exact J, (200, 590) grid, the same .bsd our facade reads.  Gates: IntegrationTests/M_DFT.C LOWQVB_O2.LDA_M3_MatchesPySCF.
#     ~/Code/pyscf-env/bin/python scripts/pyscf_lowq_o2_oracle.py
import sys, numpy as np
import os; HERE = os.path.dirname(os.path.abspath(__file__))
import importlib.util
spec = importlib.util.spec_from_file_location("orc", os.path.join(HERE, "pyscf_molecule_oracle.py"))
src = open(spec.origin).read().split("w, o2 = mol(WATER")[0]   # the helpers only, not the oracle's own runs
ns = {'__file__': spec.origin}; exec(src, ns)
from pyscf import dft
O2 = [['O', (0, 0, -1.1415)], ['O', (0, 0, 1.1415)]]
for basis in ['valence_lowq_vb.bsd', 'valence_lowq_sph.bsd']:
    for cart in [True, False]:
        m = ns['mol'](O2, basis, spin=2, pseudo={'O': 'gth-pade-q6'}, cart=cart)
        s = np.linalg.eigvalsh(m.intor('int1e_ovlp'))
        mf = dft.UKS(m); mf.xc = 'lda,vwn'; mf.grids.atom_grid = (200, 590); mf.conv_tol = 1e-10; mf.max_cycle = 300
        E = mf.kernel()
        print('%-22s cart=%d nao=%3d  minS=%.2e  E=%.8f conv=%s' % (basis, cart, m.nao, s.min(), E, mf.converged), flush=True)
