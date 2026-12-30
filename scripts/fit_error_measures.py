#!/usr/bin/env python3
# HOW FAR IS A COULOMB FIT OFF?  Candidate error measures for the generated sets (lane H 2026-12-29; OpenWork §3 RI-J row, step 4d), and the missing
# eps -> tau cells (added l 1, 2; fit l <= 4, 5, 6; tau 1e-5, 1e-6, 1e-7).  Record: doc/Records/GeneratedFitBasis.md §6, §8.
#
# The truth at one fixed D: deltaE = E_H - E_RI = 1/2 (drho|drho) >= 0, drho = rho - its fit.  Every candidate below estimates that number:
#   pairs    upper bound  1/2 (sum_AB ||drho_AB||)^2, rho cut into atom pairs AB; needs the fit and only the (AB|AB) four-centre integrals
#   diag     estimate     1/2 sum_AB ||drho_AB||^2 (the same without the cross terms: may err either way)
#   AO       upper bound  1/2 (sum_mn |D_mn| sqrt(Delta_mn))^2 over ALL AO pairs (the record's eq. (3), carried to two centres)
#   mesh     estimate     1/2 int drho V[drho]: drho sampled on an atom-centred mesh, its potential by the multicentre radial Poisson solve
#   mesh(1)  estimate     E_H from the mesh Poisson of the WHOLE rho, minus E_RI: what CoulombFitResidual does today
#   rung     lower bound  E_RI(a larger set) - E_RI: from the table, no extra column
#
#   --survey: the wider set of molecules (record §11), the exact error only.
#   --loose:  the cheap end (record §15): eps 1e-4 and 1e-3, all fifteen molecules, added l 0 and 1, fit l <= 2, 3, 4, tau 1e-1 .. 1e-5, beside A2 / A1.
#   --loose-table: from its JSON, the cheapest setting per target, and the settings that meet a target on every molecule.
#     OMP_NUM_THREADS=4 ~/Code/pyscf-env/bin/python scripts/fit_error_measures.py H2O_AE [H2O_PP CH4_PP SF6_AE TeF6_PP TeF6_AE]
import sys, os, json, math, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import generated_fitbasis as g
from pyscf import gto, scf, df, dft
from pyscf.symm import sph
from scipy.interpolate import CubicSpline
OUT = os.path.expanduser('~/Code/qchem6-runs/Q2/fitbasis')
MESHES = [(50, 194, 8), (80, 434, 14)]     # radial points, Lebedev points, the Poisson solve's l
TAUS = (1e-5, 1e-6, 1e-7)
SURVEY = ['OH_AUG', 'H2O_TZ', 'P4_AE', 'TiCl4_AE', 'I2_JORGE', 'WF6_PP', 'UF6_PP', 'C5H12_AE', 'C10H22_AE']      # record §11

class Fit:
    """One fit set's metric, and the fitted quantities at the densities asked for."""
    def __init__(self, mol, basis):
        self.mol = mol; aux = self.aux = df.make_auxmol(mol, basis); aux.cart = True; aux.build(False, False)
        M = aux.intor('int2c2e'); self.d = 1/np.sqrt(np.diag(M)); w, U = np.linalg.eigh(M*self.d*self.d[:, None])
        keep = w > 1e-13*w.max(); self.X = U[:, keep]/np.sqrt(w[keep]); self.n = len(w); self.drop = int((~keep).sum()); self.cond = w.max()/max(w.min(), 1e-17)
        try: np.linalg.cholesky(M*self.d*self.d[:, None]); self.chol = True
        except np.linalg.LinAlgError: self.chol = False
    def blocks(self):
        aux, mol = self.aux, self.mol; loc = aux.ao_loc_nr(cart=True); np_ = mol.nao*(mol.nao+1)//2; k0 = 0
        while k0 < aux.nbas:
            k1 = k0+1
            while k1 < aux.nbas and (loc[k1+1]-loc[k0])*np_*8 < 3e8: k1 += 1
            yield loc[k0], loc[k1], df.incore.aux_e2(mol, aux, 'int3c2e', aosym='s2ij', shls_slice=(0, mol.nbas, 0, mol.nbas, k0, k1)); k0 = k1
    def fitted(self, pk):
        """y = L^-1 (k|rho) per density (rows of pk, packed), and the fitted part of every AO pair's self-repulsion"""
        B = np.zeros((len(pk), self.n)); T = np.zeros((pk.shape[1], self.X.shape[1]))
        for a, b, v in self.blocks(): B[:, a:b] = pk @ v; T += (v*self.d[a:b]) @ self.X[a:b]
        return (B*self.d) @ self.X, np.einsum('ij,ij->i', T, T)

def pack(D):
    il = np.tril_indices(len(D)); return (D+D.T)[il]*np.where(il[0] == il[1], 0.5, 1.0)

def self_repulsion(mol):
    """(mn|mn) for every packed AO pair"""
    loc = mol.ao_loc_nr(); n = mol.nao; out = np.zeros((n, n))
    for i in range(mol.nbas):
        for j in range(i+1):
            v = mol.intor('int2e', shls_slice=(i, i+1, j, j+1, i, i+1, j, j+1)); ni, nj = v.shape[:2]
            out[loc[i]:loc[i+1], loc[j]:loc[j+1]] = np.einsum('ijij->ij', v)
    return out[np.tril_indices(n)]

class Mesh:
    """A Becke-partitioned atom-centred mesh with its multicentre radial Poisson solve"""
    def __init__(self, mol, nr, nang, lmax):
        self.mol, self.nr, self.nang, self.lmax = mol, nr, nang, lmax; tab = {}; self.r = {}
        self.ang = dft.gen_grid.MakeAngularGrid(nang); self.Y = np.vstack(sph.real_sph_vec(self.ang[:, :3], lmax, True))      # (lm, ang)
        self.theta = np.arange(1, nr+1)*math.pi/(nr+1)
        for a in {mol.atom_symbol(i) for i in range(mol.natm)}:
            # Treutler-Ahlrichs M4: r falls as theta rises
            r, dr = self.radius(math.pi-self.theta, a); w = r*r*dr*math.pi/(nr+1); self.r[a] = r; tab[a] = ((r[:, None, None]*self.ang[None, :, :3]).reshape(-1, 3), np.outer(w, 4*math.pi*self.ang[:, 3]).ravel())
            assert abs(np.sum(w*np.exp(-r*r))-math.sqrt(math.pi)/4) < 1e-6
        self.tab = tab
        self.xyz, self.w = dft.gen_grid.get_partition(mol, tab, radii_adjust=dft.radi.treutler_atomic_radii_adjust, atomic_radii=dft.radi.BRAGG_RADII)
    @staticmethod
    def radius(u, a):
        """r and dr/du at u = pi - theta (r rises with u)"""
        x = -np.cos(u); xi = {'H': .8, 'C': 1.1, 'O': .9, 'F': .9, 'S': 1.0, 'Te': 1.1}[a]/math.log(2)
        return xi*(1+x)**.6*np.log(2/(1-x)), xi*(1+x)**.6*(.6/(1+x)*np.log(2/(1-x))+1/(1-x))*np.sin(u)
    def rho(self, m, pkOrC, fit=False):
        out = np.zeros(len(self.w))
        for k in range(0, len(out), 6000):
            ao = m.eval_gto('GTOval_cart', self.xyz[k:k+6000])
            out[k:k+6000] = ao @ pkOrC if fit else np.einsum('gi,gi->g', ao @ pkOrC, ao)
        return out
    def energy(self, rho):
        """1/2 int rho V[rho]"""
        mol, nr, na, L = self.mol, self.nr, self.nang, self.lmax; V = np.zeros(len(rho)); k = 0; ls = np.repeat(np.arange(L+1), 2*np.arange(L+1)+1)
        for i in range(mol.natm):
            a = mol.atom_symbol(i); r = self.r[a]; vol = self.tab[a][1]; s = slice(k, k+nr*na); k += nr*na
            share = np.where(vol > 0, self.w[s]/np.where(vol > 0, vol, 1), 0)
            f = (rho[s]*share).reshape(nr, na) @ (self.Y*self.ang[:, 3]*4*math.pi).T                                          # (rad, lm)
            f = f[::-1]; R = r[::-1]; u = math.pi-self.theta[::-1]                                                              # u rises with r
            # V_lm(R) = 4 pi/(2l+1) [ int_0^R rho s^2 (s/R)^l/R ds + int_R^inf rho s (R/s)^l ds ], carried interval by interval in ratios s/R <= 1
            q, wq = np.polynomial.legendre.leggauss(5); h = np.diff(u); uq = (u[:-1, None]+0.5*h[:, None]*(q+1)).ravel(); sq, dsq = self.radius(uq, a)
            fq = CubicSpline(u, f)(uq)*(sq*sq*dsq*(0.5*h[:, None]*wq).ravel())[:, None]; hi = np.repeat(R[1:], 5); lo = np.repeat(R[:-1], 5)
            I = np.add.reduceat(fq*(sq/hi)[:, None]**ls/hi[:, None], np.arange(0, len(uq), 5)); O = np.add.reduceat(fq*(lo/sq)[:, None]**ls/sq[:, None], np.arange(0, len(uq), 5))
            U = np.zeros_like(f); acc = f[0]*R[0]**2/(ls+3); U[0] += acc                                                        # the ball inside the first point
            for k1 in range(1, nr): acc = acc*(R[k1-1]/R[k1])**(ls+1)+I[k1-1]; U[k1] += acc
            acc = np.zeros(f.shape[1])
            for k1 in range(nr-2, -1, -1): acc = acc*(R[k1]/R[k1+1])**ls+O[k1]; U[k1] += acc
            U *= 4*math.pi/(2*ls+1); sp = CubicSpline(u, U)
            d = self.xyz-mol.atom_coord(i); rr = np.linalg.norm(d, axis=1); lo, hi = R[0], R[-1]; self.ends = lo, hi
            # invert r(theta) by interpolation of theta in log r, polished by the spline's own error level
            th = CubicSpline(np.log(R), u)(np.log(np.clip(rr, lo, hi)))
            for q in range(0, len(rr), 6000):
                z = slice(q, q+6000); Yp = np.vstack(sph.real_sph_vec(d[z]/np.maximum(rr[z], 1e-300)[:, None], L, True)); val = sp(th[z])
                far = rr[z] > hi; near = rr[z] < lo
                if far.any(): val[far] = U[-1]*(hi/rr[z][far])[:, None]**(ls+1)
                if near.any(): val[near] = U[0]*(rr[z][near]/lo)[:, None]**ls
                V[z] += np.einsum('gm,mg->g', val, Yp)
        return 0.5*float(np.sum(self.w*rho*V))

def study(case, mesh=True):
    t0 = time.time(); mol, bas, pp = g.build(case); D = g.density(case, mol); D = 0.5*(D+D.T); els = sorted(bas); mol.direct_scf_tol = 1e-15
    sl = [(p0, p1) for _, _, p0, p1 in mol.aoslice_by_atom()]; prs = [(a, b) for a in range(mol.natm) for b in range(a+1)]; Ds = []
    for a, b in prs:
        X = np.zeros_like(D); X[sl[a][0]:sl[a][1], sl[b][0]:sl[b][1]] = D[sl[a][0]:sl[a][1], sl[b][0]:sl[b][1]]; Ds.append(X if a == b else X+X.T)
    Ds = np.array(Ds); one = np.array([a == b for a, b in prs]); t = time.time()
    J = scf.hf.get_jk(mol, Ds, hermi=1, with_k=False)[0]; X = np.einsum('aij,bij->ab', Ds, J); EH = 0.5*X.sum(); t = time.time()-t
    t1 = time.time(); scf.hf.get_jk(mol, D, hermi=1, with_k=False); t1 = time.time()-t1
    pk = np.array([pack(d) for d in Ds]); absD = abs(pack(D)); srep = self_repulsion(mol)
    print(f'\n#### {case}: nao {mol.nao}, E_H {EH:.10f}, exact J once {t1:.1f} s', flush=True)
    grids = []
    if mesh:
        for m in MESHES:
            G = Mesh(mol, *m); rho = G.rho(mol, D); grids.append((m, G, rho, G.energy(rho))); print(f'  mesh {m}: N {np.sum(G.w*rho):.8f}, mesh E_H - exact {grids[-1][3]-EH:.2e}  {time.time()-t0:.0f} s', flush=True)
    print(f'{"set":<18}{"n":>5}{"cond":>9}{"":>2} | {"exact dE":>10}{"1c":>10}{"2c":>10} | {"pairs":>9}{"diag":>9}{"AO":>9} |' + ''.join(f'{"mesh"+str(m[0]):>10}{"mesh(1)":>10}' for m, *_ in grids), flush=True)
    rows = []
    def go(tag, basis, **key):
        t = time.time(); F = Fit(mol, basis); y, fitted = F.fitted(pk); R = X-y@y.T; dE = 0.5*R.sum(); dg = np.maximum(np.diag(R), 0)
        r = dict(case=case, set=tag, n=F.n, cond=float(F.cond), drop=F.drop, chol=F.chol, dE=float(dE), dE1=float(0.5*R[np.ix_(one, one)].sum()), dE2=float(0.5*R[np.ix_(~one, ~one)].sum()),
                 pairs=float(0.5*np.sqrt(dg).sum()**2), diag=float(0.5*dg.sum()), AO=float(0.5*(absD*np.sqrt(np.maximum(srep-fitted, 0))).sum()**2), EH=float(EH), nao=mol.nao, tJ=t1, **key)
        c = F.d*(F.X @ y.sum(0)); r['mesh'] = []
        for m, G, rho, Em in grids: r['mesh'].append((m, G.energy(rho-G.rho(F.aux, c, True)), Em-EH+dE))
        rows.append(r); json.dump(rows, open(f'{OUT}/{case}.measures.json', 'w'), indent=1)
        print(f'{tag:<18}{F.n:>5}{F.cond:9.1e}{"" if F.chol else "!":>2} | {dE:10.2e}{r["dE1"]:10.2e}{r["dE2"]:10.2e} | {r["pairs"]:9.1e}{r["diag"]:9.1e}{r["AO"]:9.1e} |'
              + ''.join(f'{a:10.2e}{b:10.2e}' for _, a, b in r['mesh']) + f'  drop {F.drop}  {time.time()-t:.0f}s', flush=True)
    tab = 'A1_coul' if 'Te' in els else 'A2_coul'; go(tab, {e: g.q2.g94(tab+'.bsd', e) for e in els})
    for n in (1, 2):
        for cap in (4, 5, 6):
            cd = {e: g.AtomCD(g.shells(g.copied(bas[e], f'copy shells+{n}')), 5e-8, cap) for e in els}
            for tau in TAUS: go(f'+{n} l<={cap} {tau:.0e}', {e: g.aCD(cd[e], tau) for e in els}, tau=tau, addedL=n, lMax=cap)

def survey(case):
    """The ruled rule only (added l 1), l <= 4, 5, 6 and tau 1e-5 .. 1e-7, solved as our library solves: a Cholesky factor, refused when a pivot is not above
    n eps G_kk.  No atom-pair densities and no mesh, so a long chain fits; the same rows, into the same <case>.measures.json"""
    import scipy.linalg as sl
    t0 = time.time(); mol, bas, pp = g.build(case); D = g.density(case, mol); D = 0.5*(D+D.T); els = sorted(bas); mol.direct_scf_tol = 1e-15; D1 = g.one_centre(mol, D); Ds = np.array([D1, D-D1])
    X = 0.5*np.einsum('aij,bij->ab', Ds, scf.hf.get_jk(mol, Ds, hermi=1, with_k=False)[0]); EH = X.sum(); pk = np.array([pack(d) for d in Ds]); rows = []
    ov = np.linalg.eigvalsh(mol.intor('int1e_ovlp')); ne = float(np.vdot(D, mol.intor('int1e_ovlp'))); assert abs(ne-mol.nelectron) < 1e-6
    print(f'\n#### {case}: atoms {mol.natm}, electrons {mol.nelectron}, nao {mol.nao}, E_H {EH:.8f}, smallest overlap eigenvalue {ov[0]:.1e}  ({time.time()-t0:.0f} s)', flush=True)
    for cap in (4, 5, 6):
        t = time.time(); cd = {e: g.AtomCD(g.shells(g.copied(bas[e], 'copy shells+1')), 5e-8, cap) for e in els}; tg = time.time()-t
        for tau in TAUS:
            t = time.time(); fb = {e: g.aCD(cd[e], tau) for e in els}; aux = df.make_auxmol(mol, fb); aux.cart = True; aux.build(False, False); F = Fit.__new__(Fit); F.aux, F.mol = aux, mol
            M = aux.intor('int2c2e'); d = 1/np.sqrt(np.diag(M)); M = M*d*d[:, None]; n = len(d); w = np.linalg.eigvalsh(M); cond = w[-1]/max(w[0], 1e-17); B = np.zeros((2, n))
            for a, b, v in F.blocks(): B[:, a:b] = pk @ v
            floor = n*2.2e-16
            try: L = np.linalg.cholesky(M); piv = float((np.diag(L)**2).min()); y = sl.solve_triangular(L, (B*d).T, lower=True).T; R = X-0.5*y@y.T
            except np.linalg.LinAlgError: piv = 0.0; R = np.full((2, 2), np.nan)
            r = dict(case=case, set=f'+1 l<={cap} {tau:.0e}', n=n, cond=float(cond), drop=0, dE=float(R.sum()), dE1=float(R[0, 0]), dE2=float(R[1, 1]), EH=float(EH), nao=mol.nao, tau=tau, addedL=1, lMax=cap,
                     pivot=piv, floor=floor, dEchol=float(R.sum()), perElement={e: sum((b[0]+1)*(b[0]+2)//2 for b in fb[e]) for e in els})
            rows.append(r); json.dump(rows, open(f'{OUT}/{case}.measures.json', 'w'), indent=1)
            print(f'{r["set"]:<16}{n:>5} {r["perElement"]}  cond {cond:.1e}  dE {r["dE"]:.2e} (1c {r["dE1"]:.1e}, 2c {r["dE2"]:.1e})  per atom {r["dE"]/mol.natm:.1e}{"  REFUSED" if piv <= floor else ""}  pivot {piv:.1e}'
                  f'  {tg:.0f}+{time.time()-t:.0f} s', flush=True)

LOOSE_TAUS, LOOSE_EPS = (1e-1, 1e-2, 1e-3, 1e-4, 1e-5), (1e-4, 1e-3)
FIFTEEN = ['H2O_AE', 'H2O_PP', 'CH4_PP', 'SF6_AE', 'TeF6_PP', 'TeF6_AE']+SURVEY
def loose(case):
    """the cheap end of the ladder: the added l 0 and 1, l caps 2 to 4, loose tau; the solve is the survey's (a Cholesky factor, refused on a small pivot)"""
    import scipy.linalg as sl
    t0 = time.time(); mol, bas, pp = g.build(case); D = g.density(case, mol); D = 0.5*(D+D.T); els = sorted(bas); mol.direct_scf_tol = 1e-15; D1 = g.one_centre(mol, D); Ds = np.array([D1, D-D1])
    X = 0.5*np.einsum('aij,bij->ab', Ds, scf.hf.get_jk(mol, Ds, hermi=1, with_k=False)[0]); pk = np.array([pack(d) for d in Ds]); rows = []
    print(f'\n#### {case}: atoms {mol.natm}, nao {mol.nao}, E_H {X.sum():.8f}  ({time.time()-t0:.0f} s)', flush=True)
    def go(tag, basis, **key):
        t = time.time(); aux = df.make_auxmol(mol, basis); aux.cart = True; aux.build(False, False); F = Fit.__new__(Fit); F.aux, F.mol = aux, mol
        M = aux.intor('int2c2e'); d = 1/np.sqrt(np.diag(M)); M = M*d*d[:, None]; n = len(d); B = np.zeros((2, n)); floor = n*2.2e-16
        for a, b, v in F.blocks(): B[:, a:b] = pk @ v
        try: L = np.linalg.cholesky(M); piv = float((np.diag(L)**2).min()); y = sl.solve_triangular(L, (B*d).T, lower=True).T; R = X-0.5*y@y.T
        except np.linalg.LinAlgError: piv = 0.0; R = np.full((2, 2), np.nan)
        prims = sum((b[0]+1)*(b[0]+2)//2*(len(b)-1) for i in range(mol.natm) for b in basis[mol.atom_symbol(i)])
        r = dict(case=case, set=tag, n=n, prims=prims, dE=float(R.sum()), dE1=float(R[0, 0]), dE2=float(R[1, 1]), atoms=mol.natm, nao=mol.nao, pivot=piv, floor=floor,
                 lmax=max(b[0] for v in basis.values() for b in v), **key)
        rows.append(r); json.dump(rows, open(f'{OUT}/{case}.loose.json', 'w'), indent=1)
        print(f'{tag:<16}{n:>5}{prims:>6}  dE {r["dE"]:.2e} (1c {r["dE1"]:.1e}, 2c {r["dE2"]:.1e})  per atom {r["dE"]/mol.natm:.1e}{"  REFUSED" if piv <= floor else ""}  pivot {piv:.1e}  {time.time()-t:.0f} s', flush=True)
    for tab in ('A2_coul', 'A1_coul'):
        try: b = {e: g.q2.g94(tab+'.bsd', e) for e in els}
        except SystemExit as x: print(f"{tab}: not covered ({x})", flush=True); continue      # how g94 says an element is missing
        go(tab, b)
    for n in (0, 1):
        for cap in (2, 3, 4):
            cd = {e: g.AtomCD(g.shells(g.copied(bas[e], f'copy shells+{n}' if n else 'copy none')), 5e-6, cap) for e in els}
            for tau in LOOSE_TAUS: go(f'+{n} l<={cap} {tau:.0e}', {e: g.aCD(cd[e], tau) for e in els}, tau=tau, addedL=n, lMax=cap)

def looseTable():
    R = {c: json.load(open(f'{OUT}/{c}.loose.json')) for c in FIFTEEN if os.path.exists(f'{OUT}/{c}.loose.json')}; print(len(R), 'molecules')
    err = lambda r: r['dE']/r['atoms'] if r['pivot'] > r['floor'] else float('inf')
    for eps in LOOSE_EPS:
        print(f'\n== eps {eps:.0e} per atom: the cheapest setting that meets it, by added l;  tabulated set')
        for c, rows in R.items():
            out = f'{c:<10} nao {rows[0]["nao"]:>4}'
            for n in (0, 1):
                ok = [r for r in rows if r.get('addedL') == n and err(r) <= eps]; m = min(ok, key=lambda r: (r['n'], err(r)), default=None)
                out += f' | {m["set"]} {m["n"]:>4} fn {err(m):.1e}' if m else ' | none'
            print(out+' | '+', '.join(f'{r["set"]} {r["n"]} fn {err(r):.1e}{"" if err(r) <= eps else " misses"}' for r in rows if 'tau' not in r))
    print('\n== one setting for all: molecules met, worst error per atom, functions summed')
    for n in (0, 1):
        for cap in (2, 3, 4):
            for tau in LOOSE_TAUS:
                rs = {c: next(r for r in rows if r.get('tau') == tau and r['addedL'] == n and r['lMax'] == cap) for c, rows in R.items()}; w = max(rs, key=lambda c: err(rs[c]))
                print(f'+{n} l<={cap} {tau:.0e}: {sum(r["n"] for r in rs.values()):>6} fn, worst {err(rs[w]):.1e} ({w})' + ''.join(f'; {eps:.0e}: {sum(err(r) <= eps for r in rs.values())} met, misses {[c for c in rs if err(rs[c]) > eps]}' for eps in LOOSE_EPS))

def pivots(case):
    """our library's metric solve on every set: a plain Cholesky factor, refused when a pivot is not above n eps G_kk (CoulombMetricSolver).  dE there keeps the
    directions `Fit` cuts at 1e-13, so it is the smaller of the two"""
    import scipy.linalg as sl
    mol, bas, pp = g.build(case); D = g.density(case, mol); D = .5*(D+D.T); pk = pack(D); f = f'{OUT}/{case}.measures.json'; R = json.load(open(f)); cds = {}
    for r in R:
        if 'tau' not in r: continue
        k = (r['addedL'], r['lMax'])
        if k not in cds: cds[k] = {e: g.AtomCD(g.shells(g.copied(bas[e], f'copy shells+{k[0]}')), 5e-8, k[1]) for e in bas}
        F = Fit(mol, {e: g.aCD(cds[k][e], r['tau']) for e in bas}); M = F.aux.intor('int2c2e')*F.d*F.d[:, None]; b = np.zeros(F.n)
        for a, z, v in F.blocks(): b[a:z] = pk@v
        b *= F.d; Lc = np.linalg.cholesky(M); y = sl.solve_triangular(Lc, b, lower=True); yk = b@F.X; piv = float((np.diag(Lc)**2/np.diag(M)).min())
        r.update(pivot=piv, floor=F.n*2.2e-16, dEchol=r['dE']-float(.5*y@y-.5*yk@yk))
        if piv < 1e-9: print(f'{case} {r["set"]}: n {F.n} cond {F.cond:.1e} pivot {piv:.1e} floor {r["floor"]:.1e} dE {r["dE"]:.3e} -> {r["dEchol"]:.3e}{"  REFUSED" if piv <= r["floor"] else ""}', flush=True)
    json.dump(R, open(f, 'w')); print(case, 'done', flush=True)

def table():
    """every measured point, one line each, with candidate predictors of tau / added l / the l cap: what a regression would start from (not fitted yet)"""
    import csv, density_multipoles as dm
    head = 'molecule,theory,atoms,electrons,Zmax,nao,orbital_lmax,S1,tail_l4,tail_l6,cell_l_1e-6,tau,addedL,lMax,dE,dE_1c,dE_2c,functions,cond,dropped,dE_cholesky,smallest_pivot,solve'.split(',')
    f = os.path.join(g.HERE, '..', 'doc', 'Records', 'GeneratedFitBasis-points.csv')
    with open(f, 'w', newline='') as o:
        w = csv.writer(o, lineterminator='\n'); w.writerow(head)
        for c in list(dm.CASES)+[c for c in SURVEY if os.path.exists(f'{OUT}/{c}.measures.json')]:
            mol, bas, pp = g.build(c); D = g.density(c, mol); D1 = g.one_centre(mol, D); n = np.sqrt(np.diag(mol.intor('int1e_ovlp'))); S1 = float((abs(D1)*n*n[:, None]).sum())
            v = dm.total(c, 'w rho', 'U') if c in dm.CASES else None      # the survey has no multipole spectra: those columns stay empty
            pre = [c, 'PP' if pp else 'AE', mol.natm, mol.nelectron, max(g.gto.charge(mol.atom_symbol(i)) for i in range(mol.natm)), mol.nao, max(b[0] for e in bas for b in bas[e]), f'{S1:.4g}',
                   *((f'{v[5:].sum():.3e}', f'{v[7:].sum():.3e}', dm.below(v, 1e-6)) if v is not None else ('', '', ''))]
            for r in json.load(open(f'{OUT}/{c}.measures.json')):
                if 'tau' in r: w.writerow(pre+[f'{r["tau"]:.0e}', r['addedL'], r['lMax'], f'{r["dE"]:.4e}', f'{r["dE1"]:.4e}', f'{r["dE2"]:.4e}', r['n'], f'{r["cond"]:.2e}', r['drop'], f'{r["dEchol"]:.4e}', f'{r["pivot"]:.1e}', 'refused' if r['pivot'] <= r['floor'] else 'ok'])
    print('wrote', os.path.normpath(f))

if __name__ == '__main__':
    if '--table' in sys.argv: table(); sys.exit()
    if '--loose-table' in sys.argv: looseTable(); sys.exit()
    if '--loose' in sys.argv: [loose(c) for c in [a for a in sys.argv[1:] if a[0] != '-'] or FIFTEEN]; sys.exit()
    if '--survey' in sys.argv: [survey(c) for c in [a for a in sys.argv[1:] if a[0] != '-'] or SURVEY]; sys.exit()
    if '--pivots' in sys.argv: [pivots(c) for c in sys.argv[1:] if c[0] != '-']; sys.exit()
    for c in [a for a in sys.argv[1:] if a[0] != '-'] or ['H2O_AE']: study(c, '--nomesh' not in sys.argv)
