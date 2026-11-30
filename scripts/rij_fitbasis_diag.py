#!/usr/bin/env python3
# RI-J DIAGNOSTIC (lane S 2026-11-29; OpenWork §3 "The Gaussian RI-J fit misses eps by 0.1-10 mHa", next action (1)): is today's miss the FIT BASIS
# or our FIT MACHINERY?  At one fixed density D, the Coulomb-metric RI-J energy E_RI = 1/2 b^T M^-1 b (b_P = (P|rho), M_PQ = (P|Q)) against the
# exact E_H = 1/2 Tr(D J[D]), for
#   - A2_coul (our default auxiliary basis, BasisSetData/A2_coul.bsd, Cartesian as our code reads it), unconstrained and charge-constrained;
#   - def2-universal-jkfit (Weigend 2008, PySCF's built-in, run Cartesian) -- a modern tabulated set, for the size of the miss a good set leaves.
# E_RI <= E_H always (the Coulomb-metric fit is variational from below), so the gap is the fit's own error.
#   H2O AE: OUR converged D (the Q2 exact-arm state, ~/Code/qchem6-runs/Q2/xcheck/h2o_exact.h5), so our Q2 fixed-D Delta E_H (auxNone
#           -9.48e-5, auxQ -9.48e-5) is directly comparable: equal => the machinery is right and the miss is A2's.
#   SF6 AE, H2O AE: PySCF's own LDA D in the same dzvp.bsd (no saved state of ours; the fit error is first order in nothing, so a slightly
#           different converged D moves it negligibly).
#
#     ~/Code/pyscf-env/bin/python scripts/rij_fitbasis_diag.py
import os, sys, numpy as np, h5py, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('q2', os.path.join(HERE, 'q2_hartree_pyscf.py')); q2 = importlib.util.module_from_spec(spec)
exec(compile(open(spec.origin).read().split("\nif __name__")[0], spec.origin, 'exec'), q2.__dict__)
from pyscf import gto, dft, scf, df

def orbital_mol(name):
    at = q2.atoms(name); els = sorted({a[0] for a in at})
    return gto.M(atom=at, unit='Bohr', basis={e: q2.g94('dzvp.bsd', e) for e in els}, cart=True, verbose=0)

def aux_mol(mol, which):
    els = sorted({mol.atom_symbol(i) for i in range(mol.natm)})
    if which == 'A2_coul':
        return df.make_auxmol(mol, {e: q2.g94('A2_coul.bsd', e) for e in els}), True
    return df.make_auxmol(mol, which), True   # Cartesian too: PySCF's int3c2e cannot pair Cartesian orbitals with a spherical fit (more functions, never a worse fit)

def rij(mol, D, which):
    aux, cart = aux_mol(mol, which); aux.cart = cart; aux.build(False, False)
    b = np.einsum('ijP,ij->P', df.incore.aux_e2(mol, aux, 'int3c2e'), D)
    M = aux.intor('int2c2e')
    w, U = np.linalg.eigh(M); keep = w > 1e-12*w.max()
    Minv_b = U[:, keep] @ ((U[:, keep].T @ b)/w[keep])
    E_free = 0.5*b @ Minv_b
    # the CHARGE-CONSTRAINED fit (Dunlap's, our auxQ): minimise |rho - rho~|_C subject to sum_P c_P n_P = N, n_P = integral of P
    n = integrals(aux)
    N = np.einsum('ij,ji', D, mol.intor('int1e_ovlp'))
    Minv_n = U[:, keep] @ ((U[:, keep].T @ n)/w[keep])
    lam = (n @ Minv_b - N)/(n @ Minv_n)
    c = Minv_b - lam*Minv_n
    E_q = b @ c - 0.5*c @ M @ c
    return E_free, E_q, aux.nao, M.shape[0]-keep.sum(), w.min()/w.max()

def integrals(aux):
    """n_P = the integral of fit function P over all space, as its overlap with a constant: a very diffuse s function (exponent 1e-8)
    divided by its own value at the origin (zero for l > 0; a Cartesian d's s part kept)."""
    eps = 1e-8
    one = gto.M(atom=[['X', (0, 0, 0)]], basis={'X': [[0, [eps, 1.0]]]}, unit='Bohr', verbose=0)
    S = gto.intor_cross('int1e_ovlp', aux, one).ravel()
    phi0 = one.eval_gto('GTOval', np.zeros((1, 3)))[0, 0]
    return S/phi0

def exact_EH(mol, D):
    mol.direct_scf_tol = 1e-14
    J = scf.hf.get_jk(mol, D, with_k=False)[0]
    return 0.5*np.einsum('ij,ji', D, J)

def our_h2o_D(mol):
    """Our converged D (the Q2 exact-arm state) moved onto PySCF's AO order: the signed scaled permutation from the two overlaps (jcheck.py)."""
    f = h5py.File(os.path.expanduser('~/Code/qchem6-runs/Q2/xcheck/h2o_exact.h5')); So = f['blocks/0/S'][()]; Do = f['blocks/0/D'][()]
    Sp = mol.intor('int1e_ovlp'); n = len(So)
    co = So/np.sqrt(np.outer(np.diag(So), np.diag(So))); cp = Sp/np.sqrt(np.outer(np.diag(Sp), np.diag(Sp)))
    key = lambda c, i: np.sort(np.abs(c[i]))
    perm, used = [-1]*n, set()
    for i in range(n):
        cand = [j for j in range(n) if j not in used and np.allclose(key(co, i), key(cp, j), atol=1e-8)]
        perm[i] = cand[0]; used.add(cand[0])
    P = np.zeros((n, n))
    for i, j in enumerate(perm): P[i, j] = 1
    cpp = P @ cp @ P.T
    s = np.ones(n)
    for i in range(1, n):
        j = int(np.argmax(np.abs(co[i, :i])))
        if abs(co[i, j]) > 1e-8: s[i] = s[j]*np.sign(co[i, j]/cpp[i, j])
    assert np.abs(np.outer(s, s)*cpp - co).max() < 1e-9
    T = (s*np.sqrt(np.diag(So)/np.diag(P @ Sp @ P.T)))[:, None]*P
    return T.T @ Do @ T

def pyscf_lda_D(mol):
    mf = dft.RKS(mol); mf.xc = 'lda,vwn'; mf.grids.atom_grid = (200, 590); mf.conv_tol = 1e-11; mf.kernel()
    return mf.make_rdm1()

if __name__ == '__main__':
    print(f'{"case":<16} {"aux":<22} {"naux":>5} {"E_H exact":>18} {"free - exact":>13} {"charged - exact":>15} {"drop":>4} {"cond^-1":>9}')
    for case, name, getD in [('H2O AE ourD', 'H2O', our_h2o_D), ('H2O AE pyscfD', 'H2O', pyscf_lda_D), ('SF6 AE pyscfD', 'SF6', pyscf_lda_D)]:
        mol = orbital_mol(name); D = getD(mol); EH = exact_EH(mol, D)
        for which in ('A2_coul', 'def2-universal-jkfit'):
            Ef, Eq, naux, drop, rc = rij(mol, D, which)
            print(f'{case:<16} {which:<22} {naux:>5} {EH:18.10f} {Ef-EH:13.3e} {Eq-EH:15.3e} {drop:>4} {rc:9.1e}', flush=True)
