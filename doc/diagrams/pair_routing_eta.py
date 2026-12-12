"""Pair-routing eta regression plots (lane A eps_route campaign, 2026-12-11/12).

eta = delivered error / eps_route at a FIXED converged D: the energy error max|dE| / (eps N_atoms) and the matrix-element error
max|dH_ij| / eps, each against every pair on the finest level (pairRoutingEps 1e-300), over eps_route 1e-3 .. 1e-9.  The rule built on
round 2 (user 2026-12-12) uses the dashed ENVELOPES: eta_E/atom <= 0.072 alpha_max^0.83, eta_H <= 0.45 alpha_max^1.06
(the max over the 13 cases, 0.0710 at LiF and 0.4419 at MnO2 dD, rounded UP so the envelope bounds every point).

Inputs beside this script: pair_routing_eta_round1.json (rows: case, atoms, -, -, -, alpha_max, lambda_min(S), shell pairs, etaE, etaH, ...)
and pair_routing_eta_round2.json (records).  Run:  python3 -I doc/diagrams/pair_routing_eta.py   (needs matplotlib + numpy)
Writes pair_routing_eta_round1.png and pair_routing_eta_round2.png beside itself.
"""
import json, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.ticker
import numpy as np

C = os.path.dirname(os.path.abspath(__file__))
ink, sec, mut, surf, blue = '#0b0b0b', '#52514e', '#898781', '#fcfcfb', '#2a78d6'
ENVELOPE = {'etaE': (0.072, 0.83), 'etaH': (0.45, 1.06)}   # the rule's calibration (kPairRoutingEta*): eta <= a alpha_max^b


def style(ax, xl, yl, logx=True):
    ax.set_facecolor(surf)
    if logx: ax.set_xscale('log')
    ax.set_yscale('log'); ax.set_xlabel(xl, color=sec); ax.set_ylabel(yl, color=sec, fontsize=9)
    ax.grid(True, which='major', color='#e8e7e3', linewidth=0.8, zorder=0)
    for s in ax.spines.values(): s.set_color('#d6d5d0')
    ax.tick_params(colors=mut, labelsize=8)
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())


def scatter(ax, pts):
    ax.scatter([p[0] for p in pts], [p[1] for p in pts], s=46, color=blue, edgecolor=surf, linewidth=2, zorder=3)
    for x, y, n in pts: ax.annotate(n, (x, y), xytext=(5, 4), textcoords='offset points', fontsize=8.5, color=sec)


def round1():
    rows = json.load(open(C + '/pair_routing_eta_round1.json'))
    names = {'al': 'Al', 'h2o': 'H2O box', 'li': 'Li', 'mno2_dD': 'MnO2 dD', 'mno2_r015': 'MnO2 r015', 'mno_uni': 'MnO k222', 'naf': 'NaF',
             'nio': 'NiO', 'o2box': 'O2 box', 'si': 'Si'}
    X = {'alpha_max (bohr^-2)': lambda r: r[5], 'shell pairs per atom': lambda r: r[7] / r[1], 'lambda_min(S)': lambda r: r[6]}
    panels = [('alpha_max (bohr^-2)', 8, 'eta_E per atom = max |dE| / (eps N_atoms)'), ('shell pairs per atom', 8, 'eta_E per atom'),
              ('shell pairs per atom', 9, 'eta_H = max |dH_ij| / eps'), ('lambda_min(S)', 9, 'eta_H')]
    fig, axs = plt.subplots(2, 2, figsize=(11, 8.5), facecolor=surf)
    for ax, (xl, col, yl) in zip(axs.flat, panels):
        scatter(ax, [(X[xl](r), r[col], names[r[0]]) for r in rows]); style(ax, xl, yl)
    fig.suptitle('Pair routing: delivered / bound vs candidate X, round 1  (fixed D, eps 1e-3..1e-9 vs every pair on the finest level; '
                 '2026-12-11)', color=ink, fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.96)); fig.savefig(C + '/pair_routing_eta_round1.png', dpi=130, facecolor=surf)


def round2():
    r2 = {x['case']: x for x in json.load(open(C + '/pair_routing_eta_round2.json'))}
    NOM = {'mno_uni': 2.0, 'nio': 2.0, 'mno2_r015': 16 / 6, 'mno2_dD': 16 / 6}   # nominal |q| per atom for the restored cases
    for r in json.load(open(C + '/pair_routing_eta_round1.json')):   # round-1 rows with no round-2 record: their eta, ionicity nominal, no gap
        if r[0] not in r2: r2[r[0]] = dict(case=r[0], etaE=r[8], etaH=r[9], alpha_max=r[5], ionicity=NOM.get(r[0], 0.0), gap=None)
    names = {'si': 'Si', 'si16': 'Si16', 'li': 'Li', 'al': 'Al', 'h2o': 'H2O', 'o2box': 'O2', 'naf': 'NaF', 'lif': 'LiF', 'tio2': 'TiO2',
             'mno_uni': 'MnO', 'nio': 'NiO', 'mno2_r015': 'MnO2 r015', 'mno2_dD': 'MnO2 dD'}
    rows = [r2[k] for k in names if k in r2]
    panels = [('alpha_max', 'etaE', True, 'alpha_max (bohr^-2)', 'eta_E per atom'), ('alpha_max', 'etaH', True, 'alpha_max (bohr^-2)', 'eta_H'),
              ('ionicity', 'etaE', False, 'nominal |q| per atom', 'eta_E per atom'), ('gap', 'etaH', False, 'trace gap (Ha; metals 0)', 'eta_H')]
    fig, axs = plt.subplots(2, 2, figsize=(11, 8.5), facecolor=surf)
    for ax, (xk, yk, logx, xl, yl) in zip(axs.flat, panels):
        pts = [(r[xk], r[yk], names[r['case']]) for r in rows if r.get(xk) is not None]
        xs = np.array([p[0] for p in pts], float); ys = np.array([p[1] for p in pts], float)
        scatter(ax, pts)
        lx = np.log10(xs) if logx else xs; ly = np.log10(ys); p = np.polyfit(lx, ly, 1); res = ly - np.polyval(p, lx)
        g = np.linspace(lx.min(), lx.max(), 50); gx = 10 ** g if logx else g
        ax.plot(gx, 10 ** np.polyval(p, g), color=mut, linewidth=1.2, zorder=2, label='least-squares fit')
        if xk == 'alpha_max':
            a, b = ENVELOPE[yk]
            ax.plot(gx, a * gx ** b, color=ink, linewidth=1.2, linestyle='--', zorder=2, label=f'envelope {a} alpha_max^{b}')
            ax.legend(fontsize=8, frameon=False, labelcolor=sec)
        ax.set_title(f'n {len(xs)}  rms {res.std():.2f} dex  r {np.corrcoef(lx, ly)[0, 1]:.2f}', fontsize=9, color=sec)
        style(ax, xl, yl, logx)
        if logx: ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}")); ax.set_xticks([2, 4, 10, 20, 40])
    fig.suptitle('Pair routing eta vs candidate X, round 2 (fixed D; eps 1e-3..1e-9 vs every pair on the finest level; 2026-12-12)',
                 color=ink, fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.96)); fig.savefig(C + '/pair_routing_eta_round2.png', dpi=130, facecolor=surf)


round1(); round2()
