#!/usr/bin/env python3
# scripts/m5_external_stability.py -- the ORACLE for doc/MinimumCheckPlan.md M5 (external instabilities of a closed-shell RHF / RKS).
#
# The external orbital Hessians of a converged closed shell, built DENSE from PySCF's own response (mf.gen_response), in the scaled
# variables y = sqrt(2) kappa of scripts/m2_h2o_orbital_hessian.py:
#   * real -> complex: kappa = i k, dm = i A with A antisymmetric; the response of an anti-Hermitian dm (hermi=2) is J-free and
#     XC-free (delta rho = 0), so only exact exchange acts: (H y)_ai = (e_a - e_i) y_ai + sqrt(2) [C_v^T vind(A) C_o]_ai, A = C_v Y C_o^T - h.c.
#   * RHF -> UHF: the triplet operator (singlet=False), as in M2.
# and PySCF's own stability.rhf_external / rks_external as the second route (it prints 4 x the real->complex roots? see below).
#
# Run with the PySCF venv:   ~/Code/pyscf-env/bin/python scripts/m5_external_stability.py
from pyscf import gto, scf, dft
import numpy as np, sys

def hessians(mf):
    e,C,occ=mf.mo_energy,mf.mo_coeff,mf.mo_occ
    o=occ>0; Co,Cv=C[:,o],C[:,~o]; no,nv=Co.shape[1],Cv.shape[1]
    de=(e[~o][:,None]-e[o][None,:]).ravel(); n=nv*no
    out={}
    for name,singlet,hermi,sign in [('real2complex',None,2,-1.0),('triplet',False,1,1.0)]:
        vind=mf.gen_response(singlet=singlet, hermi=hermi)
        H=np.zeros((n,n))
        for k in range(n):
            y=np.zeros(n); y[k]=1.0; y=y.reshape(nv,no)
            dm=np.einsum('ai,pa,qi->pq', np.sqrt(2)*y, Cv, Co); dm=dm+sign*dm.T
            H[:,k]=de*y.ravel()+np.sqrt(2)*np.einsum('pq,pa,qi->ai', vind(dm), Cv, Co).ravel()
        out[name]=(np.linalg.eigvalsh(0.5*(H+H.T)), np.abs(H-H.T).max())
    return out

def run(label, mol, xc=None):
    mf=(scf.RHF(mol) if xc is None else dft.RKS(mol, xc=xc)); mf.conv_tol=1e-12
    if xc is not None: mf.grids.level=5
    E=mf.kernel()
    h=hessians(mf)
    for k,(w,asym) in h.items(): print('%-28s E=%.10f %-12s asym %.1e lowest %s'%(label, E, k, asym, ' '.join('%.10f'%x for x in w[:3])))
    sys.stdout.flush()

h2o=gto.M(atom=[('O',(0,0,0)),('H',(0,1.431,1.107)),('H',(0,-1.431,1.107))], unit='Bohr', basis='dzvp', cart=True, verbose=0)
run('H2O HF dzvp', h2o)
run('H2O PBE0 dzvp', h2o, 'pbe0')
for R in (1.4, 2.5, 4.0):
    h2=gto.M(atom=[('H',(0,0,0)),('H',(0,0,R))], unit='Bohr', basis='dzvp', cart=True, verbose=0)
    run('H2 HF dzvp R=%.1f'%R, h2)
