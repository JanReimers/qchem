#!/usr/bin/env python3
# scripts/m2_h2o_orbital_hessian.py -- the ORACLE for doc/MinimumCheckPlan.md M2 (UTResponse OrbitalHessian.*).
#
# The orbital Hessian of H2O in OUR geometry and basis (dzvp, Cartesian; scripts/r1_h2o_polarizability.py's mol), built DENSE from
# PySCF's own response (mf.gen_response): in the scaled variables y = sqrt(2) kappa of a closed shell,
#     (H y)_ai = (e_a - e_i) y_ai + sqrt(2) [C_v^T vind(dm) C_o]_ai,   dm = C_v (sqrt(2) y) C_o^T + h.c.,
# which is the singlet stability matrix A + B (singlet=None) or the triplet (RHF -> UHF) one (singlet=False).  PySCF's
# stability.rhf_internal reports 4 x the singlet eigenvalues (its unscaled metric); rhf_external reports the triplet ones as here.
#
# Run with the PySCF venv:   ~/Code/pyscf-env/bin/python scripts/m2_h2o_orbital_hessian.py
#
# BANKED 2026-12-20 (PySCF 2.14.0; PySCF's own SCF moves the 10th digit by ~3e-9 run to run):
#   HF   E = -76.0229031959   singlet 0.3693164687 0.4263282128 0.4590934557 0.5398737104
#   HF   triplet (RHF -> UHF)         0.2894759026 0.3213904178 0.3639885948 0.3703545029
#   PBE0 E = -76.3491523005   singlet 0.3297608074 0.3917282716 0.4157135260 0.5003257423   (grid level 5)
from pyscf import gto, scf, dft
import numpy as np
mol=gto.M(atom=[('O',(0,0,0)),('H',(0,1.431,1.107)),('H',(0,-1.431,1.107))],
          unit='Bohr', basis='dzvp', cart=True, verbose=0)
def hessian(mf, singlet=None):
    e,C,occ=mf.mo_energy,mf.mo_coeff,mf.mo_occ
    o=occ>0; Co,Cv=C[:,o],C[:,~o]; no,nv=Co.shape[1],Cv.shape[1]
    vind=mf.gen_response(singlet=singlet, hermi=1)
    de=(e[~o][:,None]-e[o][None,:]).ravel()
    n=nv*no; H=np.zeros((n,n))
    for k in range(n):
        y=np.zeros(n); y[k]=1.0; y=y.reshape(nv,no)
        dm=np.einsum('ai,pa,qi->pq', np.sqrt(2)*y, Cv, Co); dm=dm+dm.T
        H[:,k]=de*y.ravel()+np.sqrt(2)*np.einsum('pq,pa,qi->ai', vind(dm), Cv, Co).ravel()
    asym=np.abs(H-H.T).max()
    w=np.linalg.eigvalsh(0.5*(H+H.T))
    return w, asym, n
for name,make in [('HF',lambda: scf.RHF(mol)),('PBE0',lambda: dft.RKS(mol,xc='pbe0'))]:
    mf=make(); mf.conv_tol=1e-12
    if name!='HF': mf.grids.level=5
    E=mf.kernel()
    w,asym,n=hessian(mf)
    print(name, 'E=%.10f'%E, 'dim',n,'asym %.2e'%asym, 'lowest', ' '.join('%.10f'%x for x in w[:4]))
    if name=='HF':
        w,asym,n=hessian(mf, singlet=False)
        print(name, 'TRIPLET (RHF->UHF) lowest', ' '.join('%.10f'%x for x in w[:4]))
