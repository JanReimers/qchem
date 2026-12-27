#!/usr/bin/env python3
"""THE MODULE REVIEW'S DEPENDENCY PICTURE (doc/ModuleReviewPlan.md, step 8b): which module of one library imports which, as an SVG.

  solid arrow   A -> B: A's INTERFACE imports B (a change to B's interface recompiles A's importers too)
  dashed arrow  only A's Imp/ units import B
Under each name: the files that import the module, and the files a change to its interface recompiles (scripts/import-blast: through
every chain of imports).  Imports of modules outside the library are not drawn; a library at the bottom of the DAG has none.
Text and lines have literal colours and the page is white: a document diagram stays light everywhere (library_dag.py's lesson).

Usage (from the repo root; needs graphviz's dot):
    scripts/importstatic build/Release imports.tsv; scripts/importtable build/Release imports.tsv table.md; scripts/import-blast --top 1000 > blast.txt
    python3 -I doc/diagrams/module_review_deps.py imports.tsv table.md blast.txt LIB OUT.svg"""
import re, subprocess, sys
imports, table, blast, lib, out = sys.argv[1:6]
files={}
for l in open(table):
    c=[x.strip() for x in l.split('|')]
    if len(c)>10 and c[1].startswith('`') and c[2]==lib: files[c[1].strip('`')]=int(c[3])
reach={}; total=None
for l in open(blast):
    m=re.search(r'(\d+) TUs in',l)
    if m: total=int(m.group(1))
    p=l.split()
    if len(p)==5 and p[4] in files: reach[p[4]]=int(p[0])
edges={}
for l in open(imports):
    f,unit,mod,imp,verdict,_=l.split('\t')
    if mod in files and imp in files and mod!=imp and unit in ('iface','impl'):
        edges[mod,imp]='iface' if unit=='iface' or edges.get((mod,imp))=='iface' else 'impl'
short=lambda m: m.replace('qchem.','',1)
tied={m for e in edges for m in e}
alone=sorted(set(files)-tied, key=lambda m:-reach[m])
def node(m):
    return (f'"{m}" [label=<<b>{short(m)}</b><br/><font point-size="10" color="#555555">{files[m]} importing files<br/>a change recompiles {reach[m]}</font>>];')
g=['digraph G {','rankdir=TB; bgcolor="#ffffff"; nodesep=0.35; ranksep=0.55; fontname="Helvetica"; fontcolor="#191919"; labelloc=t; labeljust=l;',
   f'label=<<font point-size="16"><b>{lib}: who imports whom</b></font><br align="left"/><font point-size="6"> </font><br align="left"/><font point-size="11" color="#555555">Solid: an interface imports it.  Dashed: '
   f'only the implementation does.  {total} files in the build.</font><br align="left"/>>;',
   'node [shape=box, style="rounded,filled", fillcolor="#eef4fc", color="#257de0", fontname="Helvetica", fontsize=13, fontcolor="#191919", margin="0.12,0.07"];',
   'edge [color="#444444", arrowsize=0.8];']
g+=[node(m) for m in sorted(tied)]
for (a,b),k in sorted(edges.items()): g.append(f'"{a}" -> "{b}" [style={"solid" if k=="iface" else "dashed"}];')
if alone:
    g.append('subgraph cluster_alone { label=<<font point-size="11" color="#555555">import no other module of the library, and none imports them</font>>; color="#c2c2c2"; style=dashed;')
    g+=[node(m) for m in alone]; g.append('}')
g.append('}')
svg=subprocess.run(['dot','-Tsvg'],input='\n'.join(g),capture_output=True,text=True,check=True).stdout
open(out,'w').write(svg)
print('wrote',out,len(files),'modules',len(edges),'edges')
