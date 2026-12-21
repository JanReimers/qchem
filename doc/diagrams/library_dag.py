#!/usr/bin/env python3
"""Draw doc/diagrams/library_dag.svg: the link DAG of qchem's project modules (the qc* libraries).

Usage (from the repo root, with a configured build tree):
    cmake --graphviz=/tmp/qchem.dot build/Release >/dev/null
    python3 -I doc/diagrams/library_dag.py /tmp/qchem.dot doc/diagrams/library_dag.svg

The edges are CMake's direct target_link_libraries edges between qc* targets (plus the qchem target, which holds Calculation
and SCFIterator).  The picture draws the TRANSITIVE REDUCTION: an edge A -> B is left out when A reaches B through another
drawn path, so every line is a dependency nothing else implies.  Layers are the longest path down to a library with no
qc* dependency; a library sits as low as its dependencies allow.  No graphviz needed (none on this box): plain SVG.
"""
import re, sys, html

def load(dot):
    s = open(dot).read()
    lab = {m.group(1): m.group(2) for m in re.finditer(r'"(node\d+)" \[ label = "([^"]+)"', s)}
    ours = lambda n: re.fullmatch(r'qc[A-Z]\w*|qchem', n) is not None
    nodes = sorted(v for v in set(lab.values()) if ours(v))
    edges = sorted({(lab[a], lab[b]) for a, b in re.findall(r'"(node\d+)" -> "(node\d+)"', s)
                    if ours(lab[a]) and ours(lab[b]) and lab[a] != lab[b]})
    return nodes, edges

SUPPORT = {'qcGPW_Harness': 'IntegrationTests', 'qcPW_Harness': 'IntegrationTests', 'qcPW_TestFields': 'unit-test fields',
           'qcFrontEnd': 'CLIapps'}
GROUP = {  # colour class per library: what kind of layer it is
    'qcMath': 'base', 'qcCommon': 'base', 'qcAD': 'base', 'qcSymmetry': 'base', 'qcOptimize': 'base', 'qcMesh': 'base',
    'qcStructure': 'base', 'qcElConfig': 'base', 'qcLASolver': 'base',
    'qcBasisSet': 'basis', 'qcGaussian_BS': 'basis', 'qcRadial_BS': 'basis', 'qcPlaneWave_BS': 'basis', 'qcLattice_BS': 'basis',
    'qcFactory': 'basis', 'qcPseudopotential': 'basis',
    'qcFitting': 'phys', 'qcChargeDensity': 'phys', 'qcOrbitals': 'phys', 'qcHamiltonian': 'phys', 'qcWaveFunction': 'phys',
    'qcSCFAccelerator': 'phys', 'qcResponse': 'phys',
    'qchem': 'top', 'qcUmbrella': 'top'}
SUB = {'qchem': 'Calculation + SCFIterator', 'qcUmbrella': 'import qchem'}

def main(dot, out):
    nodes, edges = load(dot)
    dep = {n: set() for n in nodes}
    for a, b in edges: dep[a].add(b)
    def reach(n):
        seen, st = set(), list(dep[n])
        while st:
            m = st.pop()
            if m not in seen: seen.add(m); st += dep[m]
        return seen
    R = {n: reach(n) for n in nodes}
    assert all(n not in R[n] for n in nodes), 'cycle'
    red = [(a, b) for a, b in edges if not any(b in R[c] for c in dep[a] if c != b)]
    level = {}
    def lev(n):
        if n not in level: level[n] = 0 if not dep[n] else 1 + max(lev(m) for m in dep[n])
        return level[n]
    for n in nodes: lev(n)
    L = max(level.values())
    rows = [[n for n in nodes if level[n] == k] for k in range(L + 1)]
    up = {n: [a for a, b in red if b == n] for n in nodes}
    down = {n: [b for a, b in red if a == n] for n in nodes}
    for _ in range(24):  # barycentre sweeps, down then up
        for k in range(1, L + 1):
            pos = {n: i for i, n in enumerate(rows[k - 1])}
            rows[k].sort(key=lambda n: sum(pos[m] for m in down[n] if m in pos) / max(1, sum(m in pos for m in down[n])) if any(m in pos for m in down[n]) else 1e9)
        for k in range(L - 1, -1, -1):
            pos = {n: i for i, n in enumerate(rows[k + 1])}
            rows[k].sort(key=lambda n: sum(pos[m] for m in up[n] if m in pos) / max(1, sum(m in pos for m in up[n])) if any(m in pos for m in up[n]) else -1)
    W, H, dy, top = 1180, 0, 104, 92
    wid = {n: max(len(n), len(SUB.get(n, '')) * 0.78) * 8.2 + 26 for n in nodes}
    xy = {}
    for k, row in enumerate(rows):
        y = top + (L - k) * dy
        tot = sum(wid[n] for n in row); gap = (W - 40 - tot) / (len(row) + 1)
        x = 20 + gap
        for n in row:
            xy[n] = (x + wid[n] / 2, y); x += wid[n] + gap
    H = top + L * dy + 120
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" font-family="system-ui, -apple-system, Segoe UI, sans-serif">',
         '<title>qchem project-module DAG</title>',
         '<style>',
         ':root{--bg:#ffffff;--fg:#1d1d1f;--mut:#6e6e73;--edge:#8e8e93;--base:#e8f0fe;--basis:#e6f4ea;--phys:#fef3e0;--top:#f3e8fd;'
         '--sup:#f5f5f7;--sk:#3c3c43}',
         '@media (prefers-color-scheme: dark){:root{--bg:#1c1c1e;--fg:#f2f2f7;--mut:#aeaeb2;--edge:#8e8e93;--base:#1e3050;'
         '--basis:#1d3b2a;--phys:#45331a;--top:#3a2650;--sup:#2c2c2e;--sk:#d1d1d6}}',
         '.n rect{stroke:var(--sk);stroke-width:1.2}.n text{fill:var(--fg);font-size:14px;text-anchor:middle}',
         '.n .s{fill:var(--mut);font-size:11px}.e{stroke:var(--edge);stroke-width:1.3;fill:none;marker-end:url(#a)}',
         '.sup rect{stroke-dasharray:5 3}.t{fill:var(--fg)}.m{fill:var(--mut);font-size:12px}',
         '</style>',
         '<defs><marker id="a" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto">'
         '<path d="M0,0 L10,5 L0,10 z" fill="var(--edge)"/></marker></defs>',
         f'<rect width="{W}" height="{H}" fill="var(--bg)"/>',
         f'<text x="20" y="34" class="t" font-size="20" font-weight="600">qchem project modules: link DAG</text>',
         f'<text x="20" y="58" class="m">Arrow A → B: A links B (CMake target_link_libraries).  Transitive reduction: {len(red)} of {len(edges)} '
         'direct edges drawn; the rest are implied by a drawn path.  Higher rows depend on lower rows.</text>']
    for a, b in red:
        (x1, y1), (x2, y2) = xy[a], xy[b]
        y1 += 17; y2 -= 19; c = (y2 - y1) * 0.45
        o.append(f'<path class="e" d="M{x1:.1f},{y1:.1f} C{x1:.1f},{y1 + c:.1f} {x2:.1f},{y2 - c:.1f} {x2:.1f},{y2:.1f}"/>')
    for n in nodes:
        x, y = xy[n]; w = wid[n]; g = GROUP.get(n, 'sup'); sub = SUB.get(n) or SUPPORT.get(n)
        h = 36 if sub else 30
        cls = 'n sup' if n in SUPPORT else 'n'
        o.append(f'<g class="{cls}"><rect x="{x - w / 2:.1f}" y="{y - h / 2:.1f}" width="{w:.1f}" height="{h}" rx="7" fill="var(--{g})"/>')
        if sub:
            o.append(f'<text x="{x:.1f}" y="{y - 1:.1f}">{html.escape(n)}</text><text class="s" x="{x:.1f}" y="{y + 13:.1f}">{html.escape(sub)}</text></g>')
        else:
            o.append(f'<text x="{x:.1f}" y="{y + 5:.1f}">{html.escape(n)}</text></g>')
    ly = H - 30; lx = 20
    for g, t in [('base', 'foundation'), ('basis', 'basis sets'), ('phys', 'physics'), ('top', 'facades / umbrella'), ('sup', 'test / CLI support (dashed)')]:
        o.append(f'<rect x="{lx}" y="{ly - 12}" width="16" height="16" rx="3" fill="var(--{g})" stroke="var(--sk)"/>'
                 f'<text x="{lx + 22}" y="{ly + 1}" class="m">{t}</text>')
        lx += 40 + len(t) * 7.2
    o.append('</svg>')
    open(out, 'w').write('\n'.join(o) + '\n')
    print(f'{len(nodes)} libraries, {len(edges)} edges, {len(red)} drawn, {L + 1} layers')

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
