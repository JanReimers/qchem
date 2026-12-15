"""The V_long eta study (lane A, 2026-12-14): eta_vlong = delivered error / vlocEps at a FIXED D, the V_long raster STATED (x 16) in run
and references, pair routing 1e-7, the run at vlocEps 1e-11.  r_H = max|dH_ij|/vlocEps, r_E = |dE|/(vlocEps N); eta = max over vlocEps
1e-3..1e-9 of the points >= 10x the run-vs-reference floor (|dH|, |dE| at 1e-9); a case with none is CENSORED (an upper bound, down
triangle).  Left: eta_H vs the hardest species' Z_ion, with the fit (grey) and the envelope 1.5 x (fit + largest positive residual)
(dashed).  Right: eta_E, no X carries it: the dashed line is 1.5 x its largest point.  Hollow = molecule in a box.

Input beside this script: vlong_eta.json (the analysis output).  Run:  python3 -I doc/diagrams/vlong_eta.py   Writes vlong_eta.png."""
import json, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.ticker
import numpy as np
C = os.path.dirname(os.path.abspath(__file__))
ink, sec, mut, surf, grid = '#0b0b0b', '#52514e', '#898781', '#fcfcfb', '#e8e7e3'
KCOL = {0: '#2a78d6', 1: '#d4762c'}   # k mesh / Gamma only
NAME = {'si': 'Si', 'si16': 'Si16', 'li': 'Li', 'al': 'Al', 'h2o': 'H2O (molecule)', 'o2box': 'O2 (molecule)', 'tio2': 'TiO2',
        'mno_uni': 'MnO', 'mno2_r015': 'MnO2 r015', 'mno2_dD': 'MnO2 dD', 'naf': 'NaF', 'lif': 'LiF', 'nio': 'NiO'}
OFF = {'si': (-6, 4), 'si16': (6, 4), 'lif': (6, -10), 'naf': (6, 4), 'mno_uni': (-6, -11), 'mno2_r015': (6, 4), 'mno2_dD': (6, -10),
       'h2o': (8, -12), ('nio', 'etaE'): (6, 3), ('mno_uni', 'etaE'): (-6, -4), ('tio2', 'etaH'): (6, 6), ('tio2', 'etaE'): (6, 6)}
d = json.load(open(f'{C}/vlong_eta.json')); rows = d['rows']
fig, axs = plt.subplots(1, 2, figsize=(12, 5.2), facecolor=surf)
for ax, yk, yl in [(axs[0], 'etaH', 'eta_vlong,H = max|dH| / vlocEps'), (axs[1], 'etaE', 'eta_vlong,E = |dE| / (vlocEps N)')]:
    ax.set_facecolor(surf); ax.set_xscale('log'); ax.set_yscale('log')
    ax.grid(True, which='major', color=grid, linewidth=0.8, zorder=0)
    for s in ax.spines.values(): s.set_color('#d6d5d0')
    ax.tick_params(colors=mut, labelsize=8)
    seen = set()
    for i, r in enumerate(rows):
        col = KCOL[r['gamma']]; cens = r['cens' + yk[-1]]
        lab = ('Gamma only' if r['gamma'] else 'k mesh') if r['gamma'] not in seen else None; seen.add(r['gamma'])
        x = r['zion'] * (1 + 0.035 * ((i % 3) - 1))   # a small jitter: several cases share a Z_ion
        ax.scatter([x], [r[yk]], s=56, marker='v' if cens else 'o', facecolor=surf if r['molecule'] else col, edgecolor=col if r['molecule'] else surf,
                   linewidth=2, zorder=3, label=lab)
        dx, dy = OFF.get((r['case'], yk), OFF.get(r['case'], (5, 3)))
        ax.annotate(NAME[r['case']] + (' (bound)' if cens else ''), (x, r[yk]), xytext=(dx, dy), textcoords='offset points', fontsize=7.5, color=sec,
                    ha='right' if dx < 0 else 'left')
    g = np.logspace(0, 1, 50)
    if yk == 'etaH':
        f = d['fits']['etaH~log Zion']; c, s = f['b']; m = f['maxres']
        ax.plot(g, 10 ** c * g ** s, color=mut, linewidth=1.2, zorder=2, label=f'fit 10^{c:.2f} Z^{s:.2f}, R2 {f["r2"]:.2f}')
        ax.plot(g, 1.5 * 10 ** (c + m) * g ** s, '--', color=ink, linewidth=1.2, zorder=2, label=f'envelope {1.5 * 10 ** (c + m):.2f} Z^{s:.2f}')
    else:
        top = max(r['etaE'] for r in rows if not r['censE'])
        ax.axhline(1.5 * top, linestyle='--', color=ink, linewidth=1.2, zorder=2, label=f'1.5 x largest = {1.5 * top:.2f} (no X carries it)')
    ax.set_xlabel('Z_ion of the hardest species', color=sec); ax.set_ylabel(yl, color=sec, fontsize=9)
    ax.set_xticks([1, 2, 3, 4, 6, 7, 10]); ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter()); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.legend(fontsize=7.5, frameon=False, labelcolor=sec, loc='center left' if yk == 'etaH' else 'lower left')
fig.suptitle('V_long eta at a fixed D: raster stated x16, pair routing 1e-7, vlocEps 1e-3..1e-9 vs 1e-11 (13 cases, 2026-12-14)\n'
             'hollow = molecule in a box; triangle = censored (no point above 10x the run-vs-reference floor)', color=ink, fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.9)); fig.savefig(f'{C}/vlong_eta.png', dpi=130, facecolor=surf)
