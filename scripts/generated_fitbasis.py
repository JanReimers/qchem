#!/usr/bin/env python3
# GENERATED COULOMB FIT BASES, measured (lane H 2026-12-26; step (2) of the OpenWork §3 row "The Gaussian RI-J fit misses eps"; the record is
# doc/Records/GeneratedFitBasis.md).  Step 1's instrument (rij_fitbasis_diag.py, imported here) extended from the tabulated sets to sets made
# FROM THE ORBITAL BASIS, on the Q2 molecules at one fixed density D each.  For each set: E_RI - E_H exact (Coulomb-metric, unconstrained: always
# <= 0), split into the one-centre and two-centre parts of rho; the function count; l_max; the metric's condition number.
#
# THE GENERATORS (papers in ~/Code/reprints/AutoAux):
#   autoaux(s)   Stoychev, Auer, Neese, JCTC 13, 554 (2017): even-tempered per l over the product exponents' range.  s scales ln(beta): s=1 is the
#                paper's (PySCF's df.autoaux, checked equal), s<1 a denser progression.  prim=True lifts the upper limit to the PRIMITIVE products'.
#   aCD(tau)     Aquilante, Gagliardi, Pedersen, Lindh, JCP 130, 154107 (2009): pivoted Cholesky of one atom's (mu nu|la si) over the CONTRACTED
#                AOs, every chosen shell pair kept whole: a Cartesian shell of degree l1+l2 (it carries L = l1+l2, l1+l2-2, ...), radial product as is.
#                unc=True: the same over the basis's PRIMITIVES.
#   acCD(tau)    the same, each contracted product re-expanded on a pruned exponent list (their eq. 6-7, primitive threshold tau/10).
#   pCD(tau)     Lehtola, JCTC 17, 6886 (2021), "full" variant: per L the primitive product exponents a_i+a_j as r^L Y_L functions, thinned by
#                pivoted Cholesky of the normalized Coulomb metric, S_ab = (2 sqrt(ab)/(a+b))^(L+1/2).
#   aCD+P(L)     OURS: aCD(tau) plus POLARIZATION shells for the two-centre products, which no one-centre set spans: candidates are the element's
#                primitive product exponents a_i+a_j <= CAP * their smallest, at every l up to L (above the element's own 2 l_max: its highest-l
#                exponents), added worst-described first until the normalized Coulomb residual is <= TAUP.  Each L starts from the L-1 set: nested.
#   ladder       OURS: one ladder nested in both axes, rungs LADDER = (tau, L); also with an l cap.
#   parent       --parent: aCD of a polarized PARENT (the deck's basis + the higher-l shells of def2-TZVPP / -QZVPP), beside the ladder.
#   copied       --copy: the same with the parent's extra shells COPIED from the deck's own highest-l exponents, no table (see copied()).
#
#   --gate: write tools/oracle/generated_fitbasis.json, what src/BasisSet/Gaussian/tests/M_AtomicCholeskyFit.C checks our C++ generator
#   ("copy shells+1", l <= 4) against: every Q2 element's sets, and two molecules' D with the fixed-D errors.
#
#     OMP_NUM_THREADS=2 ~/Code/pyscf-env/bin/python scripts/generated_fitbasis.py H2O_AE [H2O_PP CH4_PP SF6_AE TeF6_PP TeF6_AE]
import os, sys, json, math, time, itertools, importlib.util, numpy as np, scipy.linalg as sl
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rij_fitbasis_diag as r1
from pyscf import gto, dft, scf, df, lib
pa = importlib.import_module('pyscf.df.autoaux')
q2 = r1.q2
OUT = os.path.expanduser('~/Code/qchem6-runs/Q2/fitbasis')

# ---------------------------------------------------------------- molecules and densities
# THE SURVEY'S CASES (record §11): structure, all-electron basis (a name PySCF ships, or a Gaussian94 file of ours), charge.  X_PP and X_AE need no entry.
JORGE = os.path.expanduser('~/Code/qchem6-runs/TeF6/jorge-dzp.bsd')
SURVEY = {'OH_AUG': ('OH', 'aug-cc-pvdz', -1), 'I2_JORGE': ('I2', JORGE, 0), 'H2O_TZ': ('H2O', 'cc-pvtz', 0)}
def u_pade():
    """PySCF ships no uranium potential: GTH-PADE-q14 from our own table"""
    from pyscf.gto.basis import parse_cp2k_pp
    t = open(os.path.join(HERE, '..', 'BasisSetData', 'GTH_POTENTIALS.txt')).read(); i = t.index('\nU GTH-PADE-q14 ')+1; return parse_cp2k_pp.parse(t[i:t.index('\n#', i)])

def build(case):
    name, table, charge = SURVEY.get(case, (case.split('_')[0], 'dzvp.bsd', 0)); at = q2.atoms(name); els = sorted({a[0] for a in at}); pp = case.endswith('_PP')
    bas = {e: q2.g94(q2.PPBASIS[e] if pp else table, e) if pp or table.endswith('.bsd') else gto.basis.load(table, e) for e in els}
    mol = gto.M(atom=at, unit='Bohr', basis=bas, cart=True, verbose=0, max_memory=4000, charge=charge,
                pseudo=({e: u_pade() if e == 'U' else q2.PPNAME.get(e, 'gth-pade') for e in els} if pp else None))
    return mol, bas, pp

def density(case, mol):
    f = f'{OUT}/{case}.D.npy'
    if os.path.exists(f): return np.load(f)
    if case == 'H2O_AE': D = r1.our_h2o_D(mol)            # OUR converged D (the Q2 exact arm), as step 1
    else:
        # PySCF has no Cartesian integrals for a GTH channel with 2+ projectors (it only WARNS, and the SCF converges 5 Ha off on TeF6):
        # such a molecule's SCF runs over spherical functions, and D goes back to the Cartesian ones
        sph = any(len(ch) > 2 and ch[1] > 1 for pp in mol._pseudo.values() for ch in pp[5:])
        m = mol.copy(); m.cart = not sph; m.build(False, False)
        mf = dft.RKS(m); mf.xc = 'lda,vwn'; mf.grids.atom_grid = (100, 434); mf.conv_tol = 1e-9; mf.max_cycle = 200; mf.kernel()
        assert mf.converged, case
        D = mf.make_rdm1()
        if sph:
            c = mol.cart2sph_coeff(); J = 0.5*np.vdot(mf.get_j(dm=D), D); D = c @ D @ c.T
            assert abs(0.5*np.vdot(scf.hf.get_jk(mol, D, with_k=False)[0], D)-J) < 1e-7, 'D -> Cartesian changed E_H'
        print(f'{case}: E {mf.e_tot:.6f}{" (spherical)" if sph else ""}')
    np.save(f, D); return D

# ---------------------------------------------------------------- the RI-J error of one set
def one_centre(mol, D):
    D1 = np.zeros_like(D)
    for _, _, p0, p1 in mol.aoslice_by_atom(): D1[p0:p1, p0:p1] = D[p0:p1, p0:p1]
    return D1

def rij(mol, Ds, basis, sph):
    """E_RI cross matrix over the densities Ds, the metric's size, dropped directions, and condition number (functions Coulomb-normalized)."""
    aux = df.make_auxmol(mol, basis); aux.cart = True; aux.build(False, False)
    n = mol.nao; il = np.tril_indices(n)
    pk = np.array([(D+D.T)[il]*np.where(il[0] == il[1], 0.5, 1.0) for D in Ds])
    loc = aux.ao_loc_nr(cart=True); B = np.zeros((len(Ds), aux.nao)); k0 = 0
    while k0 < aux.nbas:
        k1 = k0+1
        while k1 < aux.nbas and (loc[k1+1]-loc[k0])*pk.shape[1]*8 < 4e8: k1 += 1
        B[:, loc[k0]:loc[k1]] = pk @ df.incore.aux_e2(mol, aux, 'int3c2e', aosym='s2ij', shls_slice=(0, mol.nbas, 0, mol.nbas, k0, k1))
        k0 = k1
    M = aux.intor('int2c2e')
    if sph: c = aux.cart2sph_coeff(); M = c.T @ M @ c; B = B @ c
    d = 1/np.sqrt(np.diag(M)); M = M*d*d[:, None]; B = B*d
    w, U = np.linalg.eigh(M); keep = w > 1e-13*w.max()
    y = (B @ U[:, keep])/np.sqrt(w[keep])
    return 0.5*y @ y.T, len(w), int((~keep).sum()), w.max()/max(w.min(), 1e-17)

TAUS = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8]
# ---------------------------------------------------------------- shells of an element
def shells(basis):
    """[(l, exponents, coefficients of NORMALIZED primitives, the contraction normalized)]; a general contraction gives one shell per column"""
    out = []
    for b, k in ((b, k) for b in basis for k in range(1, len(b[1]))):
        l = b[0]; e = np.array([p[0] for p in b[1:]]); c = np.array([p[k] for p in b[1:]])
        n = gto.gto_norm(l, e); S = gto.gaussian_int(2*l+2, e[:, None]+e)*n*n[:, None]
        out.append((l, e, c/math.sqrt(c @ S @ c)))
    return out
def primitives(basis):
    return [(l, np.array([e]), np.array([1.0])) for l, e in sorted({(b[0], p[0]) for b in basis for p in b[1:]}, key=lambda x: (x[0], -x[1]))]

def atom_mol(shs):
    return gto.M(atom=[['He', (0, 0, 0)]], basis={'He': [[l]+[[a, c] for a, c in zip(e, k)] for l, e, k in shs]}, cart=True, verbose=0, spin=None)

class AtomCD:
    """One pivoted Cholesky of an atom's (mu nu|la si), run once to the tightest tau: a looser tau is a PREFIX, so the rungs are nested.
       lcap: products of a higher degree are never offered as pivots (cutting them AFTER the selection loses what they stood in for)."""
    def __init__(self, shs, taumin, lcap=99):
        self.shs = shs; m = atom_mol(shs); n = m.nao
        order = [int(m.bas_atom(i)) for i in range(m.nbas)]
        # PySCF sorts shells by l: rebuild the shell list in its order
        self.shs = [(m.bas_angular(i), m.bas_exp(i), m._libcint_ctr_coeff(i)[:, 0]/gto.gto_norm(m.bas_angular(i), m.bas_exp(i))) for i in range(m.nbas)]
        assert all(m.bas_nctr(i) == 1 for i in range(m.nbas))
        ao2sh = np.repeat(np.arange(m.nbas), np.diff(m.ao_loc_nr()))
        s = 1/np.sqrt(np.diag(m.intor('int1e_ovlp'))); il = np.tril_indices(n); nrm = s[il[0]]*s[il[1]]
        V = m.intor('int2e', aosym='s4'); V *= nrm; V *= nrm[:, None]
        ang = np.array([self.shs[i][0] for i in ao2sh]); high = ang[il[0]]+ang[il[1]] > lcap
        d = np.diag(V).copy(); d[high] = 0; L = []; self.piv = []; self.il = il; self.nrm = nrm; self.res = {}; want = list(TAUS)
        while d.max() > taumin and len(L) < len(d):
            while want and d.max() <= want[0]: self.res[want.pop(0)] = d.copy()
            p = int(np.argmax(d)); v = V[:, p].copy()
            if L: A = np.array(L); v -= A.T @ A[:, p]
            self.piv.append((float(d[p]), tuple(sorted((int(ao2sh[il[0][p]]), int(ao2sh[il[1][p]]))))))
            v /= math.sqrt(d[p]); L.append(v); d -= v*v; d[p] = 0.0; d[high] = 0
        for t in want: self.res[t] = np.maximum(d, 0)
        # Two pairs can give ONE function (s*d and p*p on single primitives): keep the first, or the metric is exactly singular
        first = {}; self.rep = {}
        for p in dict.fromkeys(p for _, p in self.piv):
            n, e, raw = product_shell(self.shs[p[0]], self.shs[p[1]]); c = raw/gto.gto_norm(n, e); c = c/c[np.argmax(abs(c))]
            self.rep[p] = first.setdefault((n, tuple(np.round(np.log(e), 10)), tuple(np.round(c, 10)+0.0)), p)
    def pairs(self, tau): return sorted({self.rep[p] for d, p in self.piv if d > tau})

def product_shell(A, B):
    """The Cartesian shell of degree l1+l2 that IS the product of two one-centre contracted shells: (degree, exponents, RAW coefficients)."""
    (la, ea, ca), (lb, eb, cb) = A, B; acc = {}
    for a, x in zip(ea, ca*gto.gto_norm(la, ea)):
        for b, y in zip(eb, cb*gto.gto_norm(lb, eb)): acc[float(f'{a+b:.12g}')] = acc.get(float(f'{a+b:.12g}'), 0.0)+x*y
    e = np.array(sorted(acc, reverse=True)); return la+lb, e, np.array([acc[x] for x in e])
def to_pyscf(n, e, raw): return [int(n)]+[[float(a), float(c)] for a, c in zip(e, raw/gto.gto_norm(n, e))]

def aCD(cd, tau): return [to_pyscf(*product_shell(cd.shs[i], cd.shs[j])) for i, j in cd.pairs(tau)]

def acCD(cd, tau):
    out = []
    byn = {}
    for i, j in cd.pairs(tau): byn.setdefault(cd.shs[i][0]+cd.shs[j][0], []).append((i, j))
    for n, prs in byn.items():
        cand = {}     # exponent -> the largest product of the two NORMALIZED primitives' constants (T's scale)
        for i, j in prs:
            (la, ea, _), (lb, eb, _) = cd.shs[i], cd.shs[j]
            for a, b in itertools.product(ea, eb):
                k = float(f'{a+b:.12g}'); cand[k] = max(cand.get(k, 0.0), float(gto.gto_norm(la, a)*gto.gto_norm(lb, b)))
        e = np.array(sorted(cand, reverse=True)); m = atom_mol([(n, np.array([x]), np.array([1.0])) for x in e])
        nc = (n+1)*(n+2)//2; M = m.intor('int2c2e').reshape(len(e), nc, len(e), nc)
        G = np.einsum('aibi->ab', M)/np.outer(gto.gto_norm(n, e), gto.gto_norm(n, e))      # raw r^n e^{-a r^2}, summed over components
        g = 1/np.sqrt(np.diag(G)); Gn = G*np.outer(g, g)      # normalized: the raw diagonal spans 16 decades on Te, and lstsq's cut would drop the tight ones
        s = np.array([cand[x] for x in e]); T = np.einsum('aibj->ab', np.abs(M))/np.outer(gto.gto_norm(n, e), gto.gto_norm(n, e))*np.outer(s, s)
        keep = pivots(T, tau/10); keep = sorted(keep)
        for i, j in prs:
            _, ex, raw = product_shell(cd.shs[i], cd.shs[j]); v = np.zeros(len(e)); v[[int(np.argmin(abs(e-x))) for x in ex]] = raw
            c = g[keep]*np.linalg.lstsq(Gn[np.ix_(keep, keep)], Gn[keep] @ (v/g), rcond=1e-14)[0]
            out.append(to_pyscf(n, e[keep], c))
    return out

def pivots(S, tau, order=None):
    S = S.copy(); d = np.diag(S).copy(); L = np.zeros((0, len(d))); piv = []
    seq = list(order) if order is not None else None
    while len(piv) < len(d):
        p = seq[0] if seq is not None and not piv else int(np.argmax(d))
        if d[p] <= tau: break
        v = (S[:, p]-L.T @ L[:, p])/math.sqrt(d[p]); L = np.vstack([L, v]); d = d-v*v; d[piv+[p]] = 0.0; piv.append(p)
    return piv

def product_pool(basis, Lmax=None):
    """{L: the primitive product exponents a_i+a_j of the shell pairs that couple to L}; above 2 l_max the highest l's"""
    sh = {}
    for b in basis: sh.setdefault(b[0], set()).update(p[0] for p in b[1:])
    lm = max(sh); pool = {}
    for la in sh:
        for lb in sh:
            if lb < la: continue
            for L in range(abs(la-lb), la+lb+1, 2):
                pool.setdefault(L, set()).update(float(f'{a+b:.12g}') for a in sh[la] for b in sh[lb])
    for L in range(2*lm+1, (Lmax or 0)+1): pool[L] = {float(f'{a+b:.12g}') for a in sh[lm] for b in sh[lm]}
    return {L: np.array(sorted(es)) for L, es in sorted(pool.items()) if Lmax is None or L <= Lmax}

def pCD(basis, tau):
    out = []
    for L, e in product_pool(basis).items():
        S = (2*np.sqrt(np.outer(e, e))/(e[:, None]+e))**(L+0.5)
        for p in pivots(S, tau, np.argsort(S.sum(1))): out.append([L, [float(e[p]), 1.0]])
    return out

CAP, TAUP = 40, 0.1
def polarize(base, basis, Lmax):
    """base + the product-pool shells (l <= Lmax, exponents <= CAP x the smallest) the base does not span to TAUP, worst first."""
    cand = [[L, [float(x), 1.0]] for L, e in product_pool(basis, Lmax).items() for x in e if x <= CAP*e.min()]
    allb = base+cand; order = sorted(range(len(allb)), key=lambda i: allb[i][0])       # PySCF sorts the shells by l (stable)
    m = gto.M(atom=[['He', (0, 0, 0)]], basis={'He': allb}, cart=True, verbose=0, spin=None); loc = m.ao_loc_nr()
    pos = {o: range(loc[k], loc[k+1]) for k, o in enumerate(order)}; assert all(m.bas_angular(k) == allb[o][0] for k, o in enumerate(order))
    M = m.intor('int2c2e'); d = 1/np.sqrt(np.diag(M)); M = M*d*d[:, None]
    def eliminate(i):
        for p in pos[i]:
            if M[p, p] > 1e-10: v = M[:, p]/math.sqrt(M[p, p]); M[:] = M-np.outer(v, v)
    for i in range(len(base)): eliminate(i)
    out, left = list(base), list(range(len(base), len(allb)))
    while left:
        r = [max(M[p, p] for p in pos[i]) for i in left]; k = int(np.argmax(r))
        if r[k] <= TAUP: break
        i = left.pop(k); eliminate(i); out.append(allb[i])
    return out

LADDER = [(1e-3, 0), (1e-4, 0), (1e-5, 2), (1e-6, 4), (1e-7, 6)]     # rung -> (tau, the polarization's l)
def ladder(cd, basis, lcap=99):
    """OURS: one ladder over both axes, NESTED by construction: rung r+1 = rung r + the new shells of aCD(tau) + the new polarization shells"""
    rung, have, out = [], set(), []
    for tau, L in LADDER:
        for q in cd.pairs(tau):
            if q not in have:
                have.add(q)
                if cd.shs[q[0]][0]+cd.shs[q[1]][0] <= lcap: rung = rung+[to_pyscf(*product_shell(cd.shs[q[0]], cd.shs[q[1]]))]
        if L: rung = polarize(rung, basis, min(L, lcap))
        out.append(rung)
    return out

COPY = ['copy last+1', 'copy last+2', 'copy shells+1', 'copy shells+2', 'copy all+1', 'copy all+2']
def copied(basis, rule):
    """The deck's own basis + shells at l+1 .. l+n (l its highest) that REUSE the exponents of its highest-l shells (user 2026-12-26: "copy the highest l
       exponents we know"; no table).  rule = "copy WHICH+n":
         last    the single most diffuse exponent, one primitive;  shells  every highest-l shell as it stands, its contraction included;
         all     every distinct exponent, uncontracted."""
    if rule == 'copy none': return list(basis)
    which, n = rule.split()[1].split('+'); lm = max(b[0] for b in basis); top = [b for b in basis if b[0] == lm]; ex = sorted({p[0] for b in top for p in b[1:]})
    new = {'last': [[[ex[0], 1.0]]], 'shells': [[list(p) for p in b[1:]] for b in top], 'all': [[[x, 1.0]] for x in ex]}[which]
    return list(basis)+[[lm+k]+c for k in range(1, int(n)+1) for c in new]

def parent(basis, el, table):
    """The deck's own basis + the shells of higher l that TABLE has for the element: polarization only, so the same rule serves AE and GTH decks,
       and the deck's one-centre products stay in the span (the record's bound still holds)."""
    lm = max(b[0] for b in basis); return list(basis)+[b for b in gto.basis.load(table, el) if b[0] > lm]

def lval(el, pp):
    """The highest occupied l: the paper disregards the electrons a potential replaces (Te q6: 5s2 5p4 -> 1)."""
    Z = gto.charge(el)
    return (0 if Z <= 2 else 1) if pp else (0 if Z <= 2 else 1 if Z <= 20 else 2 if Z <= 56 else 3)

def autoaux(el, basis, pp, s=1.0, prim=False, k=0):
    """Stoychev et al.'s recipe, PySCF's reading of it (min(f a_eff, a_prim)), with its knobs exposed.  k: extra l above the paper's cut."""
    amax, amin, aeff = pa._primitive_emin_emax(basis); Z = gto.charge(el); lm = len(amax)-1; lv = lval(el, pp)
    lcut = min(max(2*lv, lm+(2 if Z > 18 else 1)), 2*lm)+k
    F = np.append(pa.F_LAUX, [2.0]*4); Bb = np.append(pa.BETA_BIG, [3.0]*4); out = []
    for L in range(lcut+1):
        ok = [(a, b) for a in range(lm+1) for b in range(lm+1) if abs(a-b) <= L <= a+b] or [(lm, lm)]
        lo = min(amin[a]+amin[b] for a, b in ok); hp = max(amax[a]+amax[b] for a, b in ok); he = max(aeff[a]+aeff[b] for a, b in ok)
        hi = hp if prim else (min(F[L]*he, hp) if L <= 2*lv else he)
        beta = (1.8 if L <= 2*lv else Bb[L])**s
        n = int(math.ceil(math.log(hi/lo)/math.log(beta)))+1
        out += [[L, [float(lo*beta**i), 1.0]] for i in range(max(n, 1))]
    return out

# ---------------------------------------------------------------- the study
def residual_bound(mol, D, cds, tau):
    """1/2 (sum over one-centre pairs |D_mn| sqrt(Delta_mn))^2, Delta the atomic Cholesky's residual diagonal at tau (the record's eq. (3))"""
    t = 0.0
    for ia, (_, _, p0, p1) in enumerate(mol.aoslice_by_atom()):
        cd = cds[mol.atom_symbol(ia)]; i, j = cd.il
        t += float((np.abs(D[p0:p1, p0:p1][i, j])*np.where(i == j, 1, 2)/cd.nrm*np.sqrt(np.maximum(cd.res[tau], 0))).sum())
    return 0.5*t*t

def study(case, parents=False, copies=False):
    """copies: the same for the copied-exponent parents at l <= 4, into <case>.copy.json; parents: only the polarized-parent aCD sets beside our ladder, into <case>.parent.json"""
    t0 = time.time(); mol, bas, pp = build(case); D = density(case, mol); els = sorted(bas)
    D1 = one_centre(mol, D); D2 = D-D1; mol.direct_scf_tol = 1e-15
    J = scf.hf.get_jk(mol, np.array([D1, D2]), hermi=1, with_k=False)[0]
    X = 0.5*np.array([[np.vdot(a, j) for j in J] for a in (D1, D2)]); EH = X.sum()
    nrm = np.sqrt(np.diag(mol.intor('int1e_ovlp'))); S1 = float((np.abs(D1)*nrm*nrm[:, None]).sum())
    print(f'\n#### {case}: nao {mol.nao}, E_H {EH:.10f}, S1 = sum |D_mn| one-centre = {S1:.3f}  (D ready {time.time()-t0:.0f} s)', flush=True)
    print(f'{"set":<20}{"n_sph":>6}{"n_cart":>7}{"lmax":>5} | {"dE":>10}{"1c":>10}{"2c":>10} | {"cart dE":>10}{"cond sph":>9}{"cond cart":>9} | {"dE f-cut":>10}{"bound(2)":>9}{"bound(3)":>9}', flush=True)
    rows = []
    def go(tag, basis, nativeCart, tau=None):
        """nativeCart: the set's functions ARE Cartesian shells (aCD); the others are r^L Y_L, and the Cartesian column is what our PG_Cart fit would add."""
        t = time.time(); lm = max(b[0] for v in basis.values() for b in v)
        cnt = lambda f: sum(f(b[0])*(len(b[1])-1) for i in range(mol.natm) for b in basis[mol.atom_symbol(i)])
        ns, nc = cnt(lambda l: 2*l+1), cnt(lambda l: (l+1)*(l+2)//2)
        EC, _, dc, kc = rij(mol, (D1, D2), basis, False); dC = EC-X
        if nativeCart: dS, ks, ds = dC, float('nan'), dc
        else: ES, _, ds, ks = rij(mol, (D1, D2), basis, True); dS = ES-X
        fcut = float('nan')
        if lm > 3:
            fb = {e: [b for b in v if b[0] <= 3] for e, v in basis.items()}; fcut = float((rij(mol, (D1, D2), fb, not nativeCart)[0]-X).sum())
        r = dict(case=case, set=tag, tau=tau, n_sph=ns, n_cart=nc, lmax=lm, dE=float(dS.sum()), dE1=float(dS[0, 0]), dE2=float(dS[1, 1]), dEcart=float(dC.sum()),
                 cond_sph=float(ks), cond_cart=float(kc), drop=ds, dropc=dc, dE_fcut=fcut, S1=S1, bound1=(0.5*S1*S1*tau if tau else None), bound2=(residual_bound(mol, D, cds, tau) if tau else None), nao=mol.nao, EH=float(EH), t=time.time()-t)
        rows.append(r); json.dump(rows, open(f'{OUT}/{case}{".parent" if parents else ".copy" if copies else ""}.json', 'w'), indent=1)
        print(f'{tag:<20}{ns if not nativeCart else 0:>6}{nc:>7}{lm:>5} | {r["dE"]:10.2e}{r["dE1"]:10.2e}{r["dE2"]:10.2e} | {r["dEcart"]:10.2e}{ks:9.1e}{kc:9.1e} | {fcut:10.2e}'
              f'{r["bound1"] or float("nan"):9.1e}{r["bound2"] or float("nan"):9.1e}  drop {ds}/{dc}  {r["t"]:.0f}s', flush=True)
    if copies:
        for rule in ['def2-TZVPP']+COPY:
            t1 = time.time(); par = {e: parent(bas[e], e, rule) if 'def2' in rule else copied(bas[e], rule) for e in els}
            cdp = {e: AtomCD(shells(par[e]), 5e-8, 4) for e in els}
            for t in (1e-5, 1e-6, 1e-7): go(f'{rule} {t:.0e}', {e: aCD(cdp[e], t) for e in els}, True)
            print(f'  adds', {e: [(b[0], [round(x[0], 3) for x in b[1:]]) for b in par[e][len(bas[e]):]] for e in els}, f'{time.time()-t1:.0f} s', flush=True)
        return
    if parents:
        cds = {e: AtomCD(shells(bas[e]), 1e-9) for e in els}
        for cap in (99, 4):
            rs = {e: ladder(cds[e], bas[e], cap) for e in els}
            for r in (2, 3, 4): go(f'ladder l<={cap} r{r+1}', {e: rs[e][r] for e in els}, True)
        for table in ('def2-TZVPP', 'def2-QZVPP'):
            t1 = time.time(); par = {e: parent(bas[e], e, table) for e in els}
            print(f'parent {table} adds', {e: [(b[0], [round(x[0], 3) for x in b[1:]]) for b in par[e][len(bas[e]):]] for e in els}, flush=True)
            for cap in (99, 4):
                cdp = {e: AtomCD(shells(par[e]), 5e-8, cap) for e in els}
                for t in (1e-4, 1e-5, 1e-6, 1e-7): go(f'{table[5:]} l<={cap} {t:.0e}', {e: aCD(cdp[e], t) for e in els}, True)
            print(f'  {time.time()-t1:.0f} s', flush=True)
        return
    tab = 'A1_coul' if 'Te' in els else 'A2_coul'
    go(tab, {e: q2.g94(tab+'.bsd', e) for e in els}, False)
    go('jkfit', {e: gto.basis.load('def2-universal-jkfit', e) for e in els}, False)
    if not pp:       # our autoaux() is PySCF's at the paper's knobs
        for e in els:
            a = sorted((b[0], round(b[1][0], 6)) for b in gto.expand_etbs(pa._auto_aux_element(gto.charge(e), mol._basis[e]))); b = sorted((b[0], round(b[1][0], 6)) for b in autoaux(e, mol._basis[e], pp))
            assert len(a) == len(b) and np.allclose(np.array(a), np.array(b), rtol=1e-6), (e, a, b)
    for s in (1.0, 0.75, 0.5, 0.35): go(f'autoaux s={s}', {e: autoaux(e, mol._basis[e], pp, s) for e in els}, False)
    go('autoaux s=.5 prim', {e: autoaux(e, mol._basis[e], pp, .5, True) for e in els}, False)
    go('autoaux s=.5 prim l+2', {e: autoaux(e, mol._basis[e], pp, .5, True, 2) for e in els}, False)
    cds = {e: AtomCD(shells(bas[e]), 1e-9) for e in els}
    for t in TAUS: go(f'aCD {t:.0e}', {e: aCD(cds[e], t) for e in els}, True, t)
    for t in TAUS[:-1]: go(f'acCD {t:.0e}', {e: acCD(cds[e], t) for e in els}, True, t)
    for t in TAUS[:-1]: go(f'pCD {t:.0e}', {e: pCD(bas[e], t) for e in els}, False)
    for t in (1e-5, 1e-6):
        b = {e: aCD(cds[e], t) for e in els}
        for L in (2, 3, 4, 5, 6): b = {e: polarize(b[e], bas[e], L) for e in els}; go(f'aCD {t:.0e} +P{L}', b, True, t)
    for cap in (99, 4, 3):     # uncapped; then what our integrals would allow with LMAX 4, and allow today
        rs = {e: ladder(cds[e], bas[e], cap) for e in els}
        for r, (t, L) in enumerate(LADDER): go(f'ladder{"" if cap == 99 else f" l<={cap}"} r{r+1}', {e: rs[e][r] for e in els}, True, t if cap == 99 else None)
    if case != 'TeF6_AE':      # the contraction's own limit: the same over the primitives
        cdu = {e: AtomCD(primitives(bas[e]), 1e-7) for e in els}
        for t in (1e-3, 1e-4, 1e-5, 1e-6): go(f'aCD-unc {t:.0e}', {e: aCD(cdu[e], t) for e in els}, True)

GATE_TAUS = (1e-5, 1e-6)
def gate():
    out = dict(generator='scripts/generated_fitbasis.py --gate: aCD of "copy shells+1", l <= 4', elements=[], elementsOtherL=[], molecules=[])
    sets = {}
    def fits(el, f):
        if (el, f) not in sets:
            cd = AtomCD(shells(copied(q2.g94(f, el), 'copy shells+1')), 5e-8, 4); sets[el, f] = {t: aCD(cd, t) for t in GATE_TAUS}
            for t in GATE_TAUS:
                out['elements'].append(dict(Z=int(gto.charge(el)), basis=f, tau=t, lMax=4, addedL=1, shells=[dict(l=b[0], exponents=[x[0] for x in b[1:]]) for b in sets[el, f][t]]))
        return sets[el, f]
    for f, els in (('dzvp.bsd', 'H O F S Te'), *((q2.PPBASIS[e], e) for e in q2.PPBASIS)):
        for el in els.split():
            fits(el, f)
            # U: orbitals to g and occupied f, so the set to l = 6 is the one that matters, at the ruled addedL 1
            for n, lcap in ((1, 6),) if el == 'U' else ((0, 4), (2, 4), (2, 6)):      # the expert knob away from its default, at one tau: the sets are nested in tau
                if el != 'U' and lcap > 4 and (el == 'Te' or f != 'dzvp.bsd' and el != 'H'): continue      # cost of the test; the others carry l = 5, 6
                s = aCD(AtomCD(shells(copied(q2.g94(f, el), f'copy shells+{n}' if n else 'copy none')), 1e-6, lcap), 1e-6)
                out['elementsOtherL'].append(dict(Z=int(gto.charge(el)), basis=f, tau=1e-6, lMax=lcap, addedL=n, shells=[dict(l=b[0], exponents=[x[0] for x in b[1:]]) for b in s]))
    for case in ('H2O_AE', 'H2O_PP'):
        mol, bas, pp = build(case); D = density(case, mol); mol.direct_scf_tol = 1e-15
        n = np.sqrt(np.diag(mol.intor('int1e_ovlp'))); D = 0.5*(D+D.T); X = 0.5*np.vdot(scf.hf.get_jk(mol, D, with_k=False)[0], D)
        lab, seen = [], {}         # each AO as (atom, which of the atom's contractions of that l in file order, powers): no AO order is assumed
        for i in range(mol.nbas):
            a, l = mol.bas_atom(i), mol.bas_angular(i)
            for c in range(mol.bas_nctr(i)):
                k = seen[a, l] = seen.get((a, l), -1)+1
                lab += [[int(a), int(k), x, y, l-x-y] for x in range(l, -1, -1) for y in range(l-x, -1, -1)]
        res = []
        for t in GATE_TAUS:
            b = {e: fits(e, q2.PPBASIS[e] if pp else 'dzvp.bsd')[t] for e in bas}; E, nf, drop, cond = rij(mol, [D], b, False); assert drop == 0
            res.append(dict(tau=t, n=nf, dE=float(E[0, 0]-X))); print(case, res[-1], f'cond {cond:.1e}')
        out['molecules'].append(dict(case=case, atoms=[dict(Z=int(mol.atom_charge(i)) if not pp else int(gto.charge(mol.atom_symbol(i))), R=[float(x) for x in mol.atom_coord(i)],
                                     basis=q2.PPBASIS[mol.atom_symbol(i)] if pp else 'dzvp.bsd') for i in range(mol.natm)],
                                     functions=lab, D=(D*n*n[:, None]).tolist(), EH=float(X), fits=res))     # D over functions of unit self-overlap
    f = os.path.join(HERE, '..', 'tools', 'oracle', 'generated_fitbasis.json'); json.dump(out, open(f, 'w')); print('wrote', os.path.normpath(f), os.path.getsize(f))

if __name__ == '__main__':
    if '--gate' in sys.argv: gate(); sys.exit()
    for c in [a for a in sys.argv[1:] if a[0] != '-'] or ['H2O_AE']: study(c, '--parent' in sys.argv, '--copy' in sys.argv)
