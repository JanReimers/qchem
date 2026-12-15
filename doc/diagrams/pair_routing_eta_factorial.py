"""Pair-routing eta: the 2^3 factorial (lane A eps_route round 3, 2026-12-13).

Per material (TiO2, MnO2 r015/dD), at a FIXED D: cutoffFactor C 2/4 x raster x 0/16 (density, V_long and XC level 0 alike) x basis
standard/dense-d (same alpha_max, more tight d-d pairs).  eta as rounds 1-2 (pair_routing_eta.py), against every pair on the finest level.
Effects are on log10 eta in coded units (-1/+1), effect = 2 x coefficient (Yates); the 3-way term is the residual.  Two statistics over
eps_route 1e-3..1e-9: the MAX (what the envelope rule bounds; solid bars) and the MEDIAN (hollow markers; robust to one jumpy eps).

Input beside this script: pair_routing_eta_factorial.json.  Run:  python3 -I doc/diagrams/pair_routing_eta_factorial.py
Writes pair_routing_eta_factorial.png beside itself.
"""
import json, os, itertools
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.ticker
import numpy as np

C = os.path.dirname(os.path.abspath(__file__))
ink, sec, mut, surf, grid = '#0b0b0b', '#52514e', '#898781', '#fcfcfb', '#e8e7e3'
MAT = {'tio2': ('TiO2', '#2a78d6'), 'mno2': ('MnO2', '#d4762c')}
rows = json.load(open(f'{C}/pair_routing_eta_factorial.json'))
TERMS = ['C', 'x', 'basis', 'C*x', 'C*basis', 'x*basis']


def effects(mat, yk, stat):
    arms = [r for r in rows if r['material'] == mat]
    code = lambda r: {'C': 1 if r['cutoffFactor'] == 4 else -1, 'x': 1 if r['rasterX'] == 16 else -1, 'basis': 1 if r['basis'] == 'dD' else -1}
    cols = {k: [code(r)[k] for r in arms] for k in ['C', 'x', 'basis']}
    for a, b in itertools.combinations(['C', 'x', 'basis'], 2): cols[f'{a}*{b}'] = [p * q for p, q in zip(cols[a], cols[b])]
    X = np.column_stack([np.ones(len(arms))] + [np.array(cols[t], float) for t in TERMS])
    y = np.log10([stat(r[yk]) for r in arms])
    return 2 * np.linalg.lstsq(X, y, rcond=None)[0][1:]


def style(ax):
    ax.set_facecolor(surf); ax.grid(True, axis='y', color=grid, linewidth=0.8, zorder=0)
    for s in ax.spines.values(): s.set_color('#d6d5d0')
    ax.tick_params(colors=mut, labelsize=8)


fig, axs = plt.subplots(2, 2, figsize=(11.5, 8.5), facecolor=surf)
for ax, (yk, yl) in zip(axs[0], [('etaH', 'effect on log10 eta_H (dex)'), ('etaE', 'effect on log10 eta_E/atom (dex)')]):
    style(ax); w = 0.36; xs = np.arange(len(TERMS))
    for i, (mat, (nm, col)) in enumerate(MAT.items()):
        off = (i - 0.5) * (w + 0.04)
        e_max = effects(mat, yk, np.max); e_med = effects(mat, yk, np.median)
        ax.bar(xs + off, e_max, w, color=col, edgecolor=surf, linewidth=2, zorder=3, label=f'{nm}, max over eps')
        ax.scatter(xs + off, e_med, s=46, facecolor=surf, edgecolor=col, linewidth=2, zorder=4, label=f'{nm}, median over eps')
    ax.axhline(0, color=mut, linewidth=1, zorder=2)
    ax.set_xticks(xs, ['C\n2->4', 'raster x\n0->16', 'basis\nstd->dense-d', 'C*x', 'C*basis', 'x*basis'], fontsize=8, color=sec)
    ax.set_ylabel(yl, color=sec, fontsize=9); ax.legend(fontsize=7.5, frameon=False, labelcolor=sec)
for ax, mat in zip(axs[1], MAT):
    style(ax); ax.set_yscale('log'); ax.set_xscale('log'); ax.invert_xaxis()
    nm, col = MAT[mat]
    for r in [r for r in rows if r['material'] == mat]:
        ls = '-' if r['basis'] == 'dD' else ':'; lw = 2 if r['cutoffFactor'] == 2 else 1
        ax.plot(r['eps'], r['etaH'], ls, color=col if r['rasterX'] == 0 else mut, linewidth=lw, marker='o' if r['rasterX'] == 0 else None,
                markersize=4, zorder=3, label=f"{r['basis']} C{r['cutoffFactor']} x{r['rasterX']}")
    ax.set_xlabel('eps_route', color=sec); ax.set_ylabel(f'{nm}: eta_H at each eps', color=sec, fontsize=9)
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.legend(fontsize=7, frameon=False, labelcolor=sec, ncol=2)
fig.suptitle('Pair routing eta, 2^3 factorial at fixed D: cutoffFactor x raster x x basis (2026-12-13)\n'
             'Top: effects (bars max, rings median).  Bottom: eta_H per eps (solid dense-d, dotted std; thick C2; grey x16)', color=ink, fontsize=10.5)
fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(f'{C}/pair_routing_eta_factorial.png', dpi=130, facecolor=surf)
