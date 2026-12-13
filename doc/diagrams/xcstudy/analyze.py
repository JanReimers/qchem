#!/usr/bin/env python3
"""XC methodology study (lane S, 2026-12-13; controller / user: "RAM consumption versus eps ... If RAM (or runtime with no Phi store)
grows like 1/eps then we have a problem").  Reads the cloud deck job's records (one LiCoO2 PBE k222 run per eps x XC route) and CP2K's
fixed-density probes, writes xcstudy.csv, and draws ram_vs_eps.svg and time_vs_eps.svg (no matplotlib on the box: a small SVG writer).

usage: analyze.py <deck-job dir>[,<deck-job dir>...] [<cp2k probe dir>]
  a job dir whose deck.conf runs more than one deck at once (deck-j > 1) marks its walls SHARED: two runs on one box share its memory
  bandwidth, so those walls are slightly inflated (hollow markers on the time plot).
  route (c), Becke with NO stored tables, is ESTIMATED from route (a)'s own census: its RAM is (a)'s run footprint less the tables, its
  time (a)'s wall plus the tables' build time paid on every pass that reads them (sampling + H_xc assembly, per SCF iteration).
"""
import json, sys, os, re, math, glob

def rows(x, name, out):
    if isinstance(x, dict):
        if x.get("name")==name: out.append(x)
        for v in x.values(): rows(v, name, out)
    elif isinstance(x, list):
        for v in x: rows(v, name, out)
    return out

def phase_split(timing):
    pil=non=0.0
    for k, v in timing.items():
        if not isinstance(v, dict): continue
        for p, pv in v.get("phases", {}).items():
            if isinstance(pv, dict):
                if p.startswith("pilot"): pil+=pv.get("seconds", 0.0)
                else: non+=pv.get("seconds", 0.0)
    return pil, non

def bucket(timing, name):
    v=timing.get(name)
    return v if isinstance(v, dict) else {}

def read_run(path):
    j=json.load(open(path))
    deck=j["run"] if isinstance(j.get("run"), dict) else j["deck"]   # the record's resolved run (the deck section holds only provenance)
    rep=j["results"]["report"]; t=rep.get("timing", {})
    acc=deck.get("accuracy", 1e-5); eps=acc.get("eps", 1e-5) if isinstance(acc, dict) else acc
    mesh=deck.get("mesh", {}) or {}; route="uniform" if (mesh.get("cellKind") if isinstance(mesh, dict) else "")=="Uniform" else "becke"   # a GGA takes Becke when unstated
    tables=rows(rep, "XCOrbitalTables", [])
    own_tables=max((r["detail"].get("densePeakBytes", 0.0) if r["detail"].get("autoPick")=="dense" else r["detail"].get("imagesPeakBytes", 0.0)) for r in tables) if tables else 0.0
    rr=rows(rep, "RunRasterMemory", [])
    # THE IMAGES ROUTE (PhiRealization::Images, controller 2026-12-13): every run's XCOrbitalTables row estimates BOTH realizations on its
    # own settled mesh, so the third route's RAM is read here without running it (stating it would ask 60-150 GB on these decks)
    images_peak=max((r["detail"].get("imagesPeakBytes", 0.0) for r in tables), default=0.0)
    images_avg =max((r["detail"].get("imagesAverageBytes", 0.0) for r in tables), default=0.0)
    points     =max((r["detail"].get("points", 0) for r in tables), default=0)
    own_est=max((r["detail"].get("estimateBytes", 0.0) for r in rr), default=0.0)   # filed only when the run does NOT fit comfortably
    own_est=max(own_est, own_tables)                                                 # else the run's own tables dominate it (rasters ~MB)
    blocks=max((r["detail"].get("realBlocks", 0)+r["detail"].get("complexBlocks", 0) for r in tables), default=1) or 1
    pil, non=phase_split(t)
    gp=rep.get("gridPilot", {})
    restate=json.dumps(gp.get("restate", gp.get("restates", "")))[:300]
    iters=sum(1 for _ in [])  # not used
    phi=bucket(t, "setup: XC-mesh Phi tables"); gphi=bucket(t, "setup: XC-mesh grad-Phi tables")
    hxc=bucket(t, "scf: XC-mesh quadrature H_xc (all iterations)"); hxcg=bucket(t, "scf: XC-mesh quadrature H_xc gradient part (all iterations)")
    samp=bucket(t, "scf: XC-mesh grad-rho sampling (all iterations)")
    return dict(eps=eps, route=route, E=j["results"].get("energy"), wall=t.get("WALL (s)", 0.0), pilot_s=pil, run_s=non,
                peak_mb=t.get("PEAK RSS (MB, process high-water)", 0.0), own_tables_gb=own_tables/2**30, own_est_gb=own_est/2**30,
                phi_first=phi.get("first", 0.0), gphi_first=gphi.get("first", 0.0), sampling_calls=samp.get("calls", 0),
                hxc_calls=hxc.get("calls", 0), blocks=blocks, images_peak_gb=images_peak/2**30, images_avg_gb=images_avg/2**30, points=points,
                settled=gp.get("settled"), restate=restate)

def fit(xs, ys):
    pts=[(math.log10(1/x), math.log10(y)) for x, y in zip(xs, ys) if x and y and y>0]
    if len(pts)<2: return float("nan")
    n=len(pts); mx=sum(p[0] for p in pts)/n; my=sum(p[1] for p in pts)/n
    sxx=sum((p[0]-mx)**2 for p in pts); sxy=sum((p[0]-mx)*(p[1]-my) for p in pts)
    return sxy/sxx if sxx else float("nan")

def svg_plot(fname, title, ylabel, series, points=(), hollows=frozenset(), notes=()):
    W,H,L,R,T,B=820,540,80,240,40,120
    series=[s for s in series if any(x>0 and y>0 for x,y in s[2])]   # a route with no completed run is named in the notes, not the legend
    xs=[x for s in series for x,_ in s[2]]+[p[1] for p in points]; ys=[y for s in series for _,y in s[2]]+[p[2] for p in points]
    xs=[x for x in xs if x>0]; ys=[y for y in ys if y>0]
    x0,x1=math.floor(math.log10(min(xs))),math.ceil(math.log10(max(xs))); y0,y1=math.floor(math.log10(min(ys))),math.ceil(math.log10(max(ys)))
    if x0==x1: x1+=1
    if y0==y1: y1+=1
    X=lambda x: L+(W-L-R)*(x1-math.log10(x))/(x1-x0)          # eps DEcreasing to the right: tighter accuracy to the right
    Y=lambda y: H-B-(H-T-B)*(math.log10(y)-y0)/(y1-y0)
    o=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" font-family="sans-serif" font-size="12">',
       f'<rect width="{W}" height="{H}" fill="white"/>', f'<text x="{L}" y="22" font-size="14">{title}</text>']
    for e in range(x0,x1+1):
        xx=X(10**e); o.append(f'<line x1="{xx}" y1="{T}" x2="{xx}" y2="{H-B}" stroke="#ddd"/><text x="{xx}" y="{H-B+18}" text-anchor="middle">1e{e}</text>')
    for e in range(y0,y1+1):
        yy=Y(10**e); o.append(f'<line x1="{L}" y1="{yy}" x2="{W-R}" y2="{yy}" stroke="#ddd"/><text x="{L-6}" y="{yy+4}" text-anchor="end">1e{e}</text>')
    o.append(f'<text x="{(L+W-R)/2}" y="{H-B+42}" text-anchor="middle">accuracy target eps (Ha/atom), tighter to the right</text>')
    o.append(f'<text x="18" y="{(T+H-B)/2}" transform="rotate(-90 18 {(T+H-B)/2})" text-anchor="middle">{ylabel}</text>')
    for i,(name,color,pts) in enumerate(series):
        pts=[(x,y) for x,y in sorted(pts) if x>0 and y>0]
        if pts: o.append('<polyline fill="none" stroke="%s" stroke-width="2" points="%s"/>'%(color," ".join(f"{X(x):.1f},{Y(y):.1f}" for x,y in pts)))
        for x,y in pts:
            hollow = (x,y) in hollows
            o.append(f'<circle cx="{X(x):.1f}" cy="{Y(y):.1f}" r="4" fill="{"white" if hollow else color}" stroke="{color}" stroke-width="2"/>')
        o.append(f'<rect x="{W-R+12}" y="{T+18*i}" width="12" height="12" fill="{color}"/><text x="{W-R+30}" y="{T+18*i+11}">{name}</text>')
    for j,(name,x,y,color) in enumerate(points):
        o.append(f'<path d="M{X(x)-6:.1f},{Y(y):.1f} l6,-6 l6,6 l-6,6 z" fill="{color}"/><text x="{X(x)+8:.1f}" y="{Y(y)-6:.1f}">{name}</text>')
    for k,n in enumerate(notes): o.append(f'<text x="{L-60}" y="{H-B+66+15*k}" font-size="11" fill="#444">{n}</text>')
    o.append("</svg>")
    open(fname,"w").write("\n".join(o))

def main():
    job=sys.argv[1]; cp2k=sys.argv[2] if len(sys.argv)>2 else None
    runs=[]
    for jd in job.split(","):
        shared=False
        try:   # deck.conf: decks / threads / deck-j / deck-mem, one per line (runq's deck tier)
            conf=open(os.path.join(jd, "deck.conf")).read().split("\n"); shared=int(conf[2])>1
        except Exception: pass
        for p in sorted(glob.glob(os.path.join(jd, "deck", "*", "*.r0*.json"))):
            try: r=read_run(p)
            except KeyError:   # a run stopped before it filed results (the uniform route at 1e-2 diverged and 1e-3 limit-cycled; 1e-4 / 1e-5 dropped)
                print(f"skipped (no results, the run was stopped): {p}"); continue
            r["shared"]=shared; runs.append(r)
    here=os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "xcstudy.csv"), "w") as f:
        keys=["route","eps","shared","E","wall","pilot_s","run_s","peak_mb","own_tables_gb","own_est_gb","phi_first","gphi_first","sampling_calls","hxc_calls","blocks","points","images_peak_gb","images_avg_gb","settled","restate"]
        f.write(",".join(keys)+"\n")
        for r in sorted(runs, key=lambda r:(r["route"], -r["eps"])): f.write(",".join(json.dumps(r[k]) for k in keys)+"\n")
    print(open(os.path.join(here, "xcstudy.csv")).read())
    A=[r for r in runs if r["route"]=="becke"]; U=[r for r in runs if r["route"]=="uniform"]
    # route (c): no stored tables -- (a)'s run footprint less its tables; its time pays the tables' build on each read pass
    C=[dict(eps=r["eps"], own_est_gb=max(r["own_est_gb"]-r["own_tables_gb"], 0.0),
            wall=r["wall"]+(r["phi_first"]+r["gphi_first"])*(r["sampling_calls"]+r["hxc_calls"])/r["blocks"]) for r in A]
    # (c)'s model: every pass that reads the tables (rho / grad-rho sampling, H_xc assembly; per-block calls / blocks) rebuilds them on the
    # fly at the cost of their first build on the run's mesh (phi_first + gphi_first, all blocks) -- the reference meshes' passes are counted
    # at the run mesh's cost, an UNDER-estimate for the larger references
    for name, sel in [("Becke stored (a): run's own", [(r["eps"], r["own_est_gb"]) for r in A]),
                      ("Becke stored (a): peak RSS", [(r["eps"], r["peak_mb"]/1024) for r in A]),
                      ("uniform raster (b): peak RSS", [(r["eps"], r["peak_mb"]/1024) for r in U]),
                      ("Becke Images (est., peak)", [(r["eps"], r["images_peak_gb"]) for r in A])]:
        print(f"RAM exponent p ({name}): {fit([x for x,_ in sel],[y for _,y in sel]):.2f}")
    for r in C: print(f"(c) no stored tables, eps {r['eps']:g}: estimated wall {r['wall']:.0f} s (RAM: the mesh + rasters only, the tables' {[a['own_tables_gb'] for a in A if a['eps']==r['eps']][0]:.2f} GB gone)")
    for name, sel in [("(a) wall", [(r["eps"], r["wall"]) for r in A]), ("(b) wall", [(r["eps"], r["wall"]) for r in U]),
                      ("(c) wall est.", [(r["eps"], r["wall"]) for r in C])]:
        print(f"time exponent p ({name}): {fit([x for x,_ in sel],[y for _,y in sel]):.2f}")
    cp=[]
    if cp2k:   # CP2K's prod/tight placed at the eps their fixed-density energy error equals (|dE| / 4 atoms) -- tight is the reference, so
        cp=[("CP2K prod (dE 2.8e-5)", 2.78e-5/4, 0.46, "#000"), ("CP2K tight (ref)", 1e-7, 1.2, "#555")]   # full-SCF RSS, GB; tight at ~0
    # THE UNIFORM ROUTE AT A STATED GRID (Run 2, controller/user 2026-12-13): the pilot bypassed, CP2K tight's grids (800 Ry / REL 80) under
    # cp2kCompat, SERIAL -- ~/Code/qchem6-runs/LiCoO2/lane-s-retime/s_U0_tight.log: E -185.073169638, |dE| 1.23e-5 Ha vs CP2K tight
    # (-185.0731819) = 3.1e-6 Ha/atom, so it meets eps 1e-5 (4e-5 Ha on 4 atoms); placed AT 1e-5.  Its L0 raster 90^3 + 4 coarse levels
    # = 0.89 M points, 7.1 MB per real field: the grids are ~0.1 GB of its 1.75 GB peak.
    ustated=("uniform, stated grid (serial)", 1e-5, 1.75, "#d62728")
    ustated_t=("uniform, stated grid (serial)", 1e-5, 1140.8, "#d62728")
    notes=("uniform via the pilot: eps 1e-2 too coarse (L0 20.8 Ha, E 1.8 Ha off); eps 1e-3 = the pilot's restart step 1.0, uncapped (OpenWork)",
           "CP2K prod placed at its fixed-D |dE| vs tight / 4 atoms; tight is the reference (its own error unmeasured)",
           "Becke 'peak RSS' includes the pilot's references; 'run's own' is the run's Phi + 3 grad-Phi tables (dense)")
    svg_plot(os.path.join(here, "ram_vs_eps.svg"), "LiCoO2 PBE k222: RAM vs eps", "GB",
             [("Becke stored, run's own", "#1f77b4", [(r["eps"], r["own_est_gb"]) for r in A]),
              ("Becke stored, peak RSS", "#aec7e8", [(r["eps"], r["peak_mb"]/1024) for r in A]),
              ("uniform raster, peak RSS", "#d62728", [(r["eps"], r["peak_mb"]/1024) for r in U]),
              ("Becke Images (est., peak)", "#9467bd", [(r["eps"], r["images_peak_gb"]) for r in A])], cp+[ustated], notes=notes)
    svg_plot(os.path.join(here, "time_vs_eps.svg"), "LiCoO2 PBE k222 (T8 wall): time vs eps", "s",
             [("Becke stored", "#1f77b4", [(r["eps"], r["wall"]) for r in A]), ("uniform raster", "#d62728", [(r["eps"], r["wall"]) for r in U]),
              ("Becke no tables (est.)", "#2ca02c", [(r["eps"], r["wall"]) for r in C])],
             ([("CP2K prod (serial)", 2.78e-5/4, 228.0, "#000"), ("CP2K tight (serial)", 1e-7, 1131.0, "#555")] if cp2k else [])+[ustated_t],
             hollows=frozenset((r["eps"], r["wall"]) for r in runs if r.get("shared")),
             notes=(notes[0], "hollow: two runs shared the box (memory bandwidth); T8 walls vs CP2K serial; the stated-grid uniform point is SERIAL (threading-limited: one-group pair scatter, single-thread FFT)",
                    "no-tables (c): estimated from (a)'s census -- each read pass rebuilds the tables at the run mesh's first-build cost"))   # hollow: two runs shared the box's memory bandwidth

if __name__=="__main__": main()
