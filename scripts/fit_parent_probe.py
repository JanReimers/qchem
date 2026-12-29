# A trial, not the ruled rule (record §11): the charge the ruled set misses on P4 and I2 is p x p between atoms, so also copy the OUTERMOST p (or s,p) exponent up in l.
#     OMP_NUM_THREADS=3 ~/Code/pyscf-env/bin/python scripts/fit_parent_probe.py P4_AE I2_JORGE
import sys,time; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, generated_fitbasis as g, fit_error_measures as f, scipy.linalg as sl
from pyscf import scf
def outer(b,k,upto,ls=(0,1)):   # the k most diffuse exponents of s,p each, as primitives of every l from that l+1 to upto, where not already there
    out=list(b); have={(s[0],round(np.log(x[0]),2)) for s in b for x in s[1:]}
    for l in ls:
        ex=sorted({x[0] for s in b if s[0]==l for x in s[1:]})[:k]
        for e in ex:
            for L in range(l+1,upto+1):
                if (L,round(np.log(e),2)) not in have: have.add((L,round(np.log(e),2))); out.append([L,[e,1.0]])
    return out
for case in sys.argv[1:]:
    mol,bas,pp=g.build(case); D=g.density(case,mol); D=.5*(D+D.T); mol.direct_scf_tol=1e-15; EH=.5*np.vdot(D,scf.hf.get_jk(mol,D,with_k=False)[0]); pk=f.pack(D)[None]
    print(case,{e:{l:['%.3g'%min(x[0] for x in s[1:]) for s in bas[e] if s[0]==l] for l in range(4)} for e in bas},'smallest exponent of each function',flush=True)
    r=lambda b:g.copied(b,'copy shells+1')
    for nm,par,tau,cap in [(n,p,1e-6,c) for c in (4,6) for n,p in (('ruled +1',r),('+1 & outer p as d',lambda b:outer(r(b),1,2,(1,))),('+1 & outer p as d,f',lambda b:outer(r(b),1,3,(1,))),('+1 & outer s,p as p,d',lambda b:outer(r(b),1,2)))]:
        t=time.time(); cd={e:g.AtomCD(g.shells(par(bas[e])),5e-8,cap) for e in bas}
        F=f.Fit(mol,{e:g.aCD(cd[e],tau) for e in bas}); B=np.zeros((1,F.n))
        for a,b,v in F.blocks(): B[:,a:b]=pk@v
        M=F.aux.intor('int2c2e')*F.d*F.d[:,None]
        try: L=np.linalg.cholesky(M); y=sl.solve_triangular(L,(B*F.d)[0],lower=True); piv=(np.diag(L)**2).min()
        except Exception: y=(B*F.d)[0]@F.X; piv=0
        R=EH-.5*y@y; print(f'  {nm} l<={cap} {tau:.0e}: n {F.n} dE {R:.2e} per atom {R/mol.natm:.1e} pivot {piv:.1e} floor {F.n*2.2e-16:.1e}  {time.time()-t:.0f} s',flush=True)
