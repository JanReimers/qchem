#!/usr/bin/env python3
"""THE MODULE REVIEW'S STEP-8 PLOTS (doc/ModuleReviewPlan.md): two static SVGs for one library.
  <out>_main_sequence.svg  Martin's A against I per module, beside the main sequence A + I = 1 (the library's modules and, faint,
                           a comparison library's).  A module with no non-value class has no A (importtable prints a dash): listed
                           under the plot, not drawn.
  <out>_volatility.svg     per module, interface-unit landings in the window times its importer FILES: the rebuild blast.  Each bar is
                           split by what the landing did to the exported declarations (scripts/interface-stability): added only,
                           changed/removed, or none at all (a comment or body edit: rebuild with no API change).
Literal colours (an image viewer ignores CSS variables; doc/diagrams/library_dag.svg's lesson) with a class-level dark override.
  --files TSV: "module<TAB>count" per line overrides the importer-file count (e.g. the TUs a module REACHES through re-export
  chains, which is what an interface edit rebuilds when a widely imported module re-exports it; the table counts direct importers).
  --before RECORD.md: step 8b.  The baseline's table in the library's review record (| module | files | libs | Ca | Ce | I | A | D |) is drawn as
  hollow dots, with the modules that left the library since listed under the table.
  STABILITY.txt may be - : no volatility plot (8b right after a review would measure the review's own edits).
Usage: doc/diagrams/module_review_plots.py TABLE.md STABILITY.txt LIB OUT_PREFIX [--compare LIB2] [--title TEXT] [--files TSV] [--before RECORD.md [--before-name TEXT]] [--running]"""
import re, sys, html
a=sys.argv[1:]
table, stab, lib, out = a[:4]
cmp_lib = a[a.index('--compare')+1] if '--compare' in a else None
running = '  Not counted: tests, samples, factory implementations.' if '--running' in a else ''   # the TABLE must come from importtable --running
before_name = a[a.index('--before-name')+1] if '--before-name' in a else 'at the start of the review (step 8a)'
rows={}
for l in open(table):
    c=[x.strip() for x in l.split('|')]
    if len(c)>10 and c[1].startswith('`'):
        m=c[1].strip('`')
        f=lambda s: None if s in ('—','') else float(s)
        rows[m]=dict(lib=c[2], files=int(c[3]), I=f(c[7]), A=f(c[8]))
if '--files' in a:
    for l in open(a[a.index('--files')+1]):
        m,n=l.split()
        if m in rows: rows[m]['files']=int(n)
before={}   # module (no qchem.) -> (I, A) at the baseline, A defined only
if '--before' in a:
    for l in open(a[a.index('--before')+1]):
        c=[x.strip() for x in l.split('|')]
        if len(c)==10 and c[2].isdigit() and c[7]!='--' and c[1] not in before: before[c[1]]=(float(c[6]),float(c[7]))
st={}
for l in (open(stab) if stab!='-' else ()):
    p=l.split()
    if not p: continue
    st[p[0]]={k:int(v) for k,v in re.findall(r'(\w+)=\s*(\d+)',l)}
CSS='''<style>
 .bg{fill:#ffffff} .ink{fill:#191919} .ink2{fill:#666666} .grid{stroke:#e7e7e7} .axis{stroke:#c2c2c2} .seq{stroke:#9c9c9c}
 .s1{fill:#257de0} .s2{fill:#f47230} .s3{fill:#00b894} .s1l{stroke:#ffffff} .b0{stroke:#f47230}
 @media (prefers-color-scheme: dark){ .bg{fill:#191919} .ink{fill:#efefef} .ink2{fill:#9c9c9c} .grid{stroke:#303030}
   .axis{stroke:#474747} .seq{stroke:#666666} .s1{fill:#338ced} .s2{fill:#e76624} .s3{fill:#00a888} .s1l{stroke:#191919} .b0{stroke:#e76624} }
 text{font-family:system-ui,-apple-system,Segoe UI,sans-serif}
</style>'''
def esc(s): return html.escape(s)
# ---- main sequence
W,H,L,T,P=900,600,70,60,440
x=lambda I: L+I*P; y=lambda A: T+(1-A)*P
o=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',CSS,f'<rect class="bg" width="{W}" height="{H}"/>',
   f'<text class="ink" x="{L}" y="28" font-size="17" font-weight="600">{esc(lib)}: abstractness A against instability I (Martin)</text>',
   f'<text class="ink2" x="{L}" y="46" font-size="12">One dot per module with a defined A.  Dashed: the main sequence A + I = 1; distance D = |A + I − 1|.{running}</text>']
for t in (0,.25,.5,.75,1):
    o.append(f'<line class="grid" x1="{x(t)}" y1="{T}" x2="{x(t)}" y2="{T+P}"/><line class="grid" x1="{L}" y1="{y(t)}" x2="{L+P}" y2="{y(t)}"/>')
    o.append(f'<text class="ink2" x="{x(t)}" y="{T+P+16}" font-size="11" text-anchor="middle">{t:g}</text><text class="ink2" x="{L-8}" y="{y(t)+4}" font-size="11" text-anchor="end">{t:g}</text>')
o.append(f'<line class="axis" x1="{L}" y1="{T+P}" x2="{L+P}" y2="{T+P}"/><line class="axis" x1="{L}" y1="{T}" x2="{L}" y2="{T+P}"/>')
o.append(f'<line class="seq" x1="{x(0)}" y1="{y(1)}" x2="{x(1)}" y2="{y(0)}" stroke-dasharray="6 5" stroke-width="2"/>')
o.append(f'<text class="ink2" x="{L+P/2}" y="{T+P+36}" font-size="12" text-anchor="middle">I = Ce / (Ca + Ce)   (0 = everyone depends on it)</text>')
o.append(f'<text class="ink2" transform="translate(22 {T+P/2}) rotate(-90)" font-size="12" text-anchor="middle">A = abstract / non-value classes</text>')
o.append(f'<text class="ink2" x="{x(0.03)}" y="{y(0.04)-6}" font-size="11">zone of pain</text><text class="ink2" x="{x(0.97)}" y="{y(0.97)+14}" font-size="11" text-anchor="end">zone of uselessness</text>')
def groups(L_):
    g={}
    for m,r in rows.items():
        if r['lib']==L_ and r['A'] is not None: g.setdefault((r['I'],r['A']),[]).append(m.replace('qchem.',''))
    return g
undefined=sorted(m.replace('qchem.','') for m,r in rows.items() if r['lib']==lib and r['A'] is None)
if cmp_lib:
    for (I,A),ms in groups(cmp_lib).items():
        o.append(f'<circle class="s2" cx="{x(I)}" cy="{y(A)}" r="5" fill-opacity="0.55"><title>{esc(cmp_lib)}: {esc(", ".join(ms))} (I={I}, A={A})</title></circle>')
for (I,A) in sorted(set(before.values())):
    ms=[m for m in before if before[m]==(I,A)]
    o.append(f'<circle class="b0" cx="{x(I)}" cy="{y(A)}" r="9" stroke-width="2" fill="none"><title>at the start: {esc(", ".join(ms))} (I={I}, A={A})</title></circle>')
lab=[]
for (I,A),ms in sorted(groups(lib).items()):
    o.append(f'<circle class="s1 s1l" cx="{x(I)}" cy="{y(A)}" r="6" stroke-width="2"><title>{esc(", ".join(ms))} (I={I}, A={A})</title></circle>')
    lab.append((x(I),y(A),ms))
# the modules pile up near I = 0 (the bottom of the DAG), so direct labels would collide: a table beside the plot instead
tx=L+P+30
o.append(f'<text class="ink" x="{tx}" y="{T+4}" font-size="12" font-weight="600">{esc(lib)} module</text><text class="ink" x="{tx+230}" y="{T+4}" font-size="12" font-weight="600" text-anchor="end">I</text><text class="ink" x="{tx+270}" y="{T+4}" font-size="12" font-weight="600" text-anchor="end">A</text><text class="ink" x="{tx+310}" y="{T+4}" font-size="12" font-weight="600" text-anchor="end">D</text>')
rowsd=sorted(((abs(A+I-1),m,I,A) for (I,A),ms in groups(lib).items() for m in ms),reverse=True)
for k,(D,m,I,A) in enumerate(rowsd):
    yy=T+24+16*k
    o.append(f'<text class="ink" x="{tx}" y="{yy}" font-size="12">{esc(m)}</text><text class="ink2" x="{tx+230}" y="{yy}" font-size="12" text-anchor="end">{I:.2f}</text><text class="ink2" x="{tx+270}" y="{yy}" font-size="12" text-anchor="end">{A:.2f}</text><text class="ink" x="{tx+310}" y="{yy}" font-size="12" text-anchor="end">{D:.2f}</text>')
gone=sorted(m for m in before if 'qchem.'+m not in rows or rows['qchem.'+m]['lib']!=lib)
if gone:
    yy=T+24+16*len(rowsd)+18
    o.append(f'<text class="ink" x="{tx}" y="{yy}" font-size="12" font-weight="600">left {esc(lib)} (values at the start)</text>')
    for k,m in enumerate(gone):
        I,A=before[m]; yk=yy+20+16*k
        o.append(f'<text class="ink2" x="{tx}" y="{yk}" font-size="12">{esc(m)}</text><text class="ink2" x="{tx+230}" y="{yk}" font-size="12" text-anchor="end">{I:.2f}</text><text class="ink2" x="{tx+270}" y="{yk}" font-size="12" text-anchor="end">{A:.2f}</text><text class="ink2" x="{tx+310}" y="{yk}" font-size="12" text-anchor="end">{abs(A+I-1):.2f}</text>')
ly=T+P+58
o.append(f'<circle class="s1" cx="{L+6}" cy="{ly-4}" r="6"/><text class="ink" x="{L+18}" y="{ly}" font-size="12">{esc(lib)}</text>')
if cmp_lib: o.append(f'<circle class="s2" cx="{L+130}" cy="{ly-4}" r="5" fill-opacity="0.55"/><text class="ink" x="{L+142}" y="{ly}" font-size="12">{esc(cmp_lib)} (for comparison)</text>')
if before: o.append(f'<circle class="b0" cx="{L+136}" cy="{ly-4}" r="8" stroke-width="2" fill="none"/><text class="ink" x="{L+150}" y="{ly}" font-size="12">{esc(before_name)}</text>')
und=', '.join(undefined); wrap=[]; cur=''
for w in und.split(', '):
    if len(cur)+len(w)>110: wrap.append(cur); cur=''
    cur=(cur+', ' if cur else '')+w
wrap.append(cur)
if len(wrap)>2: o=[s.replace(f'{H}"',f'{H+14*(len(wrap)-2)}"') if k in (0,2) else s for k,s in enumerate(o)]   # room for the list under the plot
for k,s in enumerate(['No A (no non-value class): '+wrap[0]]+wrap[1:]): o.append(f'<text class="ink2" x="{L}" y="{ly+20+14*k}" font-size="11">{esc(s)}</text>')
o.append('</svg>'); open(out+'_main_sequence.svg','w').write('\n'.join(o)+'\n')
if stab=='-': print('wrote',out+'_main_sequence.svg'); sys.exit(0)
# ---- volatility
mods=[m for m in rows if rows[m]['lib']==lib and m in st and st[m].get('commits',0)>0]
val=lambda m: st[m]['commits']*rows[m]['files']
mods.sort(key=val,reverse=True)
W2,L2,R2,bh,gap=860,150,110,18,8; T2=70; H2=T2+len(mods)*(bh+gap)+80
vmax=max(val(m) for m in mods); sx=lambda v:(W2-L2-R2)*v/vmax
o=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W2} {H2}" width="{W2}" height="{H2}">',CSS,f'<rect class="bg" width="{W2}" height="{H2}"/>',
   f'<text class="ink" x="20" y="28" font-size="17" font-weight="600">{esc(lib)}: rebuild blast = interface landings × '+('files reached' if '--files' in a else 'importer files')+'</text>',
   f'<text class="ink2" x="20" y="46" font-size="12">First-parent landings on main that touched the module\'s interface unit, split by what they did to its exported declarations.</text>']
for i,m in enumerate(mods):
    yy=T2+i*(bh+gap); f=rows[m]['files']; xx=L2
    o.append(f'<text class="ink" x="{L2-8}" y="{yy+bh-5}" font-size="12" text-anchor="end">{esc(m.replace("qchem.",""))}</text>')
    for k,cls,name in (('BREAKING','s2','changed/removed'),('ADDED','s1','added only'),('NODECL','s3','no declaration change')):
        n=st[m].get(k,0)
        if not n: continue
        w=sx(n*f)
        o.append(f'<rect class="{cls}" x="{xx:.1f}" y="{yy}" width="{max(w-2,1):.1f}" height="{bh}" rx="3"><title>{esc(m)}: {n} {name} × {f} files = {n*f}</title></rect>')
        xx+=w
    o.append(f'<text class="ink2" x="{xx+6:.1f}" y="{yy+bh-5}" font-size="11">{st[m]["commits"]} × {f} = {val(m)}</text>')
ly=T2+len(mods)*(bh+gap)+24
for k,(cls,name) in enumerate((('s2','changed or removed a declaration'),('s1','only added declarations'),('s3','no declaration change (comment / body)'))):
    lx=L2+(0,250,450)[k]; o.append(f'<rect class="{cls}" x="{lx}" y="{ly-11}" width="12" height="12" rx="2"/><text class="ink" x="{lx+18}" y="{ly}" font-size="12">{name}</text>')
o.append('</svg>'); open(out+'_volatility.svg','w').write('\n'.join(o)+'\n')
print('wrote',out+'_main_sequence.svg',out+'_volatility.svg')
