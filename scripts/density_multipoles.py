#!/usr/bin/env python3
# THE MULTIPOLE SPECTRUM OF A MOLECULE'S DENSITY about its atoms (user 2026-12-29: "is it possible to do some sort of multi-pole analysis on rho (like
# they did for the cosmic background) showing how l modes drop off"; lane H).  Record: doc/Records/GeneratedFitBasis.md §9.
#
# About atom A, f(r, Omega) = sum_lm f_lm(r) Y_lm, and per l:
#   P_l = sum_m int |f_lm|^2 r^2 dr                                  the power
#   U_l = 1/2 (f_l|f_l), the l-part's Coulomb self-repulsion         the metric a Coulomb fit's error is measured in; parts of different l about ONE
#                                                                    centre do not interact, so sum_l U_l = 1/2 (f|f)
# for f = rho; w_A rho (Becke's cell function: what our angular grids integrate); and the residual rho - fit, whole and times w_A.
# Angular quadrature: Gauss-Legendre x uniform phi with NT rings, exact to degree 2 NT - 1.
#
#     OMP_NUM_THREADS=4 ~/Code/pyscf-env/bin/python scripts/density_multipoles.py H2O_AE [...]     -> <case>.multipoles.json;  --plot draws the figure
import sys, os, json, math, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import generated_fitbasis as g, fit_error_measures as fm
from scipy.interpolate import CubicSpline
from pyscf import dft
OUT = fm.OUT; L, NR = 40, 200
CASES = ['H2O_AE', 'H2O_PP', 'CH4_PP', 'SF6_AE', 'TeF6_PP', 'TeF6_AE']

def legendre(x, L):
    """N_lm P_lm(x), orthonormal with e^{im phi}: [m][l-m, x]"""
    out = []; s = np.sqrt(1-x*x); pmm = np.full_like(x, math.sqrt(1/(4*math.pi)))
    for m in range(L+1):
        if m: pmm = -math.sqrt((2*m+1)/(2*m))*s*pmm
        P = [pmm]
        if m < L: P.append(math.sqrt(2*m+3)*x*pmm)
        for l in range(m+2, L+1):
            a = math.sqrt((4*l*l-1)/(l*l-m*m)); b = math.sqrt(((l-1)**2-m*m)/(4*(l-1)**2-1)); P.append(a*(x*P[-1]-b*P[-2]))
        out.append(np.array(P))
    return out

def cell(mol, xyz, ia):
    """Becke's cell function of atom ia, three iterations, Treutler's size adjustment (as fit_error_measures' mesh)"""
    R = mol.atom_coords(); d = np.array([np.linalg.norm(xyz-c, axis=1) for c in R]); P = np.ones((mol.natm, len(xyz)))
    rad = np.sqrt(np.array([dft.radi.BRAGG_RADII[g.gto.charge(mol.atom_symbol(i))] for i in range(mol.natm)]))
    for i in range(mol.natm):
        for j in range(i):
            mu = (d[i]-d[j])/np.linalg.norm(R[i]-R[j]); chi = rad[i]/rad[j]; a = np.clip(.25*(chi-1/chi), -.5, .5); mu = mu+a*(1-mu*mu)
            for _ in range(3): mu = (3-mu*mu)*mu*.5
            P[i] *= .5*(1-mu); P[j] *= .5*(1+mu)
    return P[ia]/P.sum(0)

def spectrum(f, r, dr, u, w, Pl, elem):
    """(P_l, U_l) of f on (radial, theta, phi)"""
    nr, nt, nphi = f.shape; F = np.fft.rfft(f, axis=2)*(2*math.pi/nphi); Pw, Uw = np.zeros(L+1), np.zeros(L+1)
    q, wq = np.polynomial.legendre.leggauss(5); h = np.diff(u); uq = (u[:-1, None]+.5*h[:, None]*(q+1)).ravel(); sq, dsq = fm.Mesh.radius(uq, elem)
    wsq = sq*sq*dsq*(.5*h[:, None]*wq).ravel(); hi, lo = np.repeat(r[1:], 5), np.repeat(r[:-1], 5); ix = np.arange(0, len(uq), 5); wr = r*r*dr*math.pi/(nr+1)
    for m in range(L+1):
        c = np.einsum('rt,t,lt->rl', F[:, :, m], w, Pl[m]); ls = np.arange(m, L+1); k = 1 if m == 0 else 2
        Pw[ls] += k*np.einsum('r,rl->l', wr, abs(c)**2)
        cq = CubicSpline(u, c)(uq)*wsq[:, None]; I = np.add.reduceat(cq*(sq/hi)[:, None]**ls/hi[:, None], ix); acc = c[0]*r[0]**2/(ls+3); V = [acc]
        for j in range(1, nr): acc = acc*(r[j-1]/r[j])**(ls+1)+I[j-1]; V.append(acc)
        # (f|f) = 2 x the inner half: int rho(R) [int_0^R ...] counts each pair of radii once
        Uw[ls] += k*4*math.pi/(2*ls+1)*np.einsum('r,rl,rl->l', wr, c.conj(), np.array(V)).real
    return Pw, Uw

def study(case, NT):
    t0 = time.time(); mol, bas, pp = g.build(case); D = g.density(case, mol); D = .5*(D+D.T); els = sorted(bas); res = {}
    x, w = np.polynomial.legendre.leggauss(NT); Pl = legendre(x, L); phi = np.arange(2*NT)*math.pi/NT; st = np.sqrt(1-x*x)
    om = np.stack([np.outer(st, np.cos(phi)), np.outer(st, np.sin(phi)), np.outer(x, np.ones_like(phi))], -1).reshape(-1, 3)
    # the axes are turned off the molecule's, so that no neighbour sits on a pole
    Q, _ = np.linalg.qr(np.array([[1., .3, .2], [-.4, 1., .5], [.1, -.6, 1.]])); om = om @ Q.T
    fits = {}
    pk = fm.pack(D)[None]
    for tag, n, cap, tau in (('ruled', 1, 4, 1e-6), ('best', 2, 6, 1e-7)):
        cds = {e: g.AtomCD(g.shells(g.copied(bas[e], f'copy shells+{n}')), 5e-8, cap) for e in els}; F = fm.Fit(mol, {e: g.aCD(cds[e], tau) for e in els})
        y, _ = F.fitted(pk); fits[tag] = (F.aux, F.d*(F.X @ y[0]))
    print(f'#### {case}: fits ready {time.time()-t0:.0f} s', flush=True)
    for ia in [next(i for i in range(mol.natm) if mol.atom_symbol(i) == e) for e in els]:
        e = mol.atom_symbol(ia); u = np.arange(1, NR+1)*math.pi/(NR+1); r, dr = fm.Mesh.radius(u, e); xyz = (r[:, None, None]*om).reshape(-1, 3)+mol.atom_coord(ia)
        f = {k: np.zeros(len(xyz)) for k in ('rho', *fits)}; wA = np.zeros(len(xyz))
        for k in range(0, len(xyz), 6000):
            z = slice(k, k+6000); ao = mol.eval_gto('GTOval_cart', xyz[z]); f['rho'][z] = np.einsum('gi,gi->g', ao @ D, ao); wA[z] = cell(mol, xyz[z], ia)
            for t, (aux, c) in fits.items(): f[t][z] = f['rho'][z]-aux.eval_gto('GTOval_cart', xyz[z]) @ c
        res[e] = {}
        for k, v in f.items():
            for part, val in ((k, v), ('w '+k, v*wA)):
                P, U = spectrum(val.reshape(NR, NT, 2*NT), r, dr, u, w, Pl, e); res[e][part] = dict(P=P.tolist(), U=U.tolist())
        s = res[e]; print(f'  {e}: sum U rho {sum(s["rho"]["U"]):.6f}, w rho {sum(s["w rho"]["U"]):.6f}, residuals {sum(s["ruled"]["U"]):.3e} {sum(s["best"]["U"]):.3e}  {time.time()-t0:.0f} s', flush=True)
        for k in ('rho', 'w rho', 'w ruled', 'w best'): print(f'    {k:<8}', ' '.join(f'{v:.0e}' for v in s[k]['U'][:25:2]), '| odd', ' '.join(f'{v:.0e}' for v in s[k]['U'][1:14:2]), flush=True)
    json.dump(dict(case=case, NT=NT, L=L, NR=NR, atoms=res), open(f'{OUT}/{case}.multipoles{"" if NT == 64 else NT}.json', 'w'))

def total(case, part, what):
    """the sum over all atoms of the molecule: one line per molecule, and no gap where one atom's site symmetry forbids an l"""
    j = json.load(open(f'{OUT}/{case}.multipoles.json')); mol = g.build(case)[0]
    return sum(np.array(j['atoms'][mol.atom_symbol(i)][part][what]) for i in range(mol.natm))

def below(v, eps):
    """the smallest l whose tail above it is below eps"""
    t = np.cumsum(v[::-1])[::-1]; k = np.nonzero(t < eps)[0]; return int(k[0])-1 if len(k) else None

def plot():
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 9, 'svg.fonttype': 'none', 'axes.edgecolor': '#b5b5b5', 'text.color': '#191919', 'axes.labelcolor': '#191919', 'xtick.color': '#666666', 'ytick.color': '#666666'})
    col = dict(zip(CASES, ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17'])); name = lambda c: c.replace('H2O', 'H₂O').replace('CH4', 'CH₄').replace('F6', 'F₆').replace('_', ' ')
    mark = dict(zip(CASES, 'osD^vP'))
    fig, ax = plt.subplots(2, 3, figsize=(12, 7.6), sharex=True, sharey='row')
    for j, (part, title) in enumerate((('rho', 'ρ about each atom'), ('w rho', 'ρ cut into atomic cells (what the grids see)'), ('w ruled', 'ρ − fit, in the same cells'))):
        for i, what in enumerate('PU'):
            a = ax[i, j]
            for c in CASES:
                v = total(c, part, what)[:31]; a.semilogy(np.arange(31), v, color=col[c], lw=2, marker=mark[c], ms=4, mew=0, label=name(c), ls='-' if c.endswith('AE') else (0, (4, 1.5)))
            a.grid(True, color='#ececec', lw=.8); a.set_axisbelow(True); [a.spines[k].set_visible(False) for k in ('top', 'right')]
            if part == 'w ruled': a.axvline(4.5, color='#666666', lw=1); a.text(4.8, .96, 'the fit stops at l = 4', transform=a.get_xaxis_transform(), color='#666666', va='top')
            if i == 0: a.set_title(title, fontsize=10, loc='left')
            if i == 1: a.set_xlabel('l')
    ax[0, 0].set_ylabel('power  Σₘ ∫|ρₗₘ|² r² dr'); ax[1, 0].set_ylabel('Coulomb self-repulsion of the l part (Ha)'); ax[0, 0].set_ylim(1e-17, 1e6); ax[1, 0].set_ylim(1e-17, 1e6)
    h, n = ax[0, 0].get_legend_handles_labels(); fig.legend(h, n, ncol=6, loc='lower center', frameon=False); fig.tight_layout(rect=(0, .04, 1, 1))
    f = os.path.join(g.HERE, '..', 'doc', 'diagrams', 'DensityMultipoles'); fig.savefig(f+'.svg'); fig.savefig(OUT+'/density_multipoles.png', dpi=110)
    print('| molecule | w rho: l for tail < 1e-5, 1e-6, 1e-7 | drop per l (l 5-15) | residual: share at l > 4, largest l |')
    for c in CASES:
        v = total(c, 'w rho', 'U'); r = total(c, 'w ruled', 'U'); print(f'| {c} | {[below(v, e) for e in (1e-5, 1e-6, 1e-7)]} | {(v[5]/v[15])**.1:.1f} | {r[5:].sum()/r.sum():.2f}, l = {int(np.argmax(r))} | tail>4 of w rho {v[5:].sum():.1e} >6 {v[7:].sum():.1e}', 'raw rho l<1e-3:', below(total(c, 'rho', 'U'), 1e-3))

if __name__ == '__main__':
    if '--plot' in sys.argv: plot(); sys.exit()
    nt = next((int(a[5:]) for a in sys.argv if a.startswith('--nt=')), 64)
    for c in [a for a in sys.argv[1:] if a[0] != '-'] or ['H2O_AE']: study(c, nt)
