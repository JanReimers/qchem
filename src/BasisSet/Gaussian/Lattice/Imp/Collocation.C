// File: BasisSet/Gaussian/Lattice/Imp/Collocation.C  The pair loops between a Gaussian basis and the GPW rasters.
module;
#include <cassert>
// The loops thread under QCHEM_OPENMP (our own macro, set by CMake with the OpenMP flags).  They use pragmas alone, no <omp.h>.
module qchem.BasisSet.Gaussian.Lattice.Collocation;
import std.compat;
import qchem.Constants;   // π
import qchem.Factorials;   // DoubleFactorial
import qchem.NanMax;   // NanMax: the D-aware screen must not drop a NaN |D| (D-NAN-SWALLOW-PROD)
import qchem.Diagnostics;                     // the ONE diagnostics registry (D-ENV)
import qchem.Blaze;
import qchem.Reporting;                                            // fold the task-list geometry into grids.boxTasks
import qchem.BasisSet.FoldReport;                                  // EmitFold: the pair terms announce their fold
import qchem.Timing;      // the timing ledger
import qchem.LatticePoints;   // LatticePointsInSphere (the image counts of the lattice-sum report)

namespace qchem::BasisSet::Gaussian
{

void Collocation::BindTolerances(const GPWTolerances& t)
{
    if (ScreenEps(t)==ScreenEps(itsPGTol) && t.fieldSharp==itsPGTol.fieldSharp
     && t.relCutoff==itsPGTol.relCutoff && DensityEps(t)==DensityEps(itsPGTol) && t.relCutoffSafety==itsPGTol.relCutoffSafety
     && t.pairRoutingEps==itsPGTol.pairRoutingEps && t.cp2kTaskList==itsPGTol.cp2kTaskList) return;
    // GUARD: two GPW_Evaluators sharing this basis with DIFFERENT tolerances would silently invalidate each other's caches.
    // A built task list / memo means integrals were already computed at the old values: that is a broken invariant, not an input.
    if (!itsBoxTasks.empty() || !itsIntegrateMemos.empty())
        throw std::runtime_error("Collocation::BindTolerances: tolerances changed after this basis computed collocation work "
                                 "(old: "+itsPGTol.Describe()+" ; new: "+t.Describe()+") -- one molecular basis cannot serve two tolerance settings");
    itsPGTol=t; itsRouteReach=ReachPerExponent(itsPGTol);
    itsBoxTasks.clear(); itsBoxTaskOrder.clear(); itsSetPairGroups={}; itsCP2KRadii={}; itsIntegrateMemos.clear(); itsFieldHistory.clear();
}

void Collocation::EmitLatticeSumReport(const UnitCell& A) const
{
    const double aMin=MinExponent(), aMax=MaxExponent();
    const double reachS =2.0*std::sqrt(-std::log(kScreenEps ())/aMin);   // analytic 1E/V_local enumeration
    const double reachD =2.0*std::sqrt(-std::log(kDensityEps())/aMin);   // collocation offset enumeration
    const long   cellsS =(long)LatticePointsInSphere(A, reachS).size();
    const long   cellsD =(long)LatticePointsInSphere(A, reachD).size();
    std::cout<<"[lattice sums] alpha_min="<<aMin<<" alpha_max="<<aMax
             <<"  analytic 1E/V_local: eps="<<kScreenEps()<<" (screenEps) pair reach="<<reachS
             <<" au = "<<cellsS<<" cells;  collocation offsets: eps="<<kDensityEps()
             <<" (densityEps) pair reach="<<reachD<<" au = "<<cellsD
             <<" cells (kept counts on the [collocation] line)"<<std::endl;
    // Cursor-relative: the caller (EmitGpwGrids, inside the point's `grids` section) set the context (CleanCode D-EMITAT-BOOL).
    qchem::report::Set("latticeSums", {
        {"alphaMin",aMin}, {"alphaMax",aMax},
        {"screenEps",kScreenEps()},  {"pairReach1E",reachS},   {"cells1E",cellsS},
        {"densityEps",kDensityEps()},{"pairReachColl",reachD}, {"cellsColl",cellsD}});
}

double Collocation::MaxExponent() const
{
    double amax=0.0;
    for (const GaussianRF* r : radials) for (double e : r->GetExponents()) if (e>amax) amax=e;
    return amax;
}

double Collocation::MinExponent() const
{
    double amin=radials[0]->GetExponents()[0];
    for (const GaussianRF* r : radials) for (double e : r->GetExponents()) if (e<amin) amin=e;
    return amin;
}

int Collocation::PairThreads()
{
#ifdef QCHEM_OPENMP
    return qchem::InnerThreads();      // QCHEM_OPENMP_THREADS (qchem.Parallel), or 1 inside an OUTER-loop item (KAxisPlan P1)
#else
    return 1;
#endif
}

double Collocation::MaxExponent(size_t i) const
{
    double a=radials[i]->GetExponents()[0];
    for (double e:radials[i]->GetExponents()) a=std::max(a,e);
    return a;
}

const std::vector<int>& Collocation::RoutingDegrees() const
{
    const std::vector<LMultiplet>& lm=LMultiplets();             // each lazy takes its OWN lock: before ours
    const std::vector<std::vector<size_t>>& X=ExponentSets();
    std::lock_guard<std::mutex> lock(itsRoutingDegreesLock.m);
    if (!itsRoutingDegrees.empty() || size()==0) return itsRoutingDegrees;
    std::vector<int> d(size(), 0);
    for (const std::vector<size_t>& set : X)
    {
        int top=0;
        for (size_t m : set) top=std::max(top, pols[lm[m].begin].GetTotalL());
        for (size_t m : set) for (size_t f=lm[m].begin; f<lm[m].end; f++) d[f]=top;
    }
    itsRoutingDegrees=std::move(d);
    return itsRoutingDegrees;
}

size_t Collocation::PairLevel(size_t i, size_t j, const std::vector<double>& ecut_L, double absRelCutoff,
                 double fieldSharpness, double relFieldSharp) const
{
    // ecut_L[0] is the RESOLUTION REFERENCE (the charge-calibrated density grid); appending a finer completion rung (doc/GPWPlan
    // 0b') must not stiffen any pair's requirement.  Selection is order-free: the COARSEST level satisfying req, else the FINEST
    // present (the completion rung when the ladder is complete; the reference grid when it is not).
    // GRID-MATCHING OVERRIDE (doc/GPWPlan §0e; verification instrument): relCutoff > 0 forces CP2K's absolute kappa rule for EVERY
    // assignment (density side included); a positive absRelCutoff is the local-PP sweep's own kappa.
    return LevelForExponent(MaxExponent(i)+MaxExponent(j), PairDegree(i,j), ecut_L, absRelCutoff, fieldSharpness, relFieldSharp);
}

size_t Collocation::LevelForExponent(double p, int deg, const std::vector<double>& ecut_L, double absRelCutoff,
                        double fieldSharpness, double relFieldSharp) const
{
    const double kappa = itsPGTol.relCutoff>0.0 ? itsPGTol.relCutoff : absRelCutoff;
    // THE PAIR'S OWN BOUND (GPWTolerances SpectralReach, its derivation there): the cutoff that keeps this pair's spectral tail
    // below pairRoutingEps, absolute in p.  It replaced the relative s ecut_0 p/(2 alpha_max) on 2026-11-24, which went lean
    // whenever the reference was coarse against alpha_max (NaF's seed stage, TiO2's mid pairs: e^{-1/4} .. e^{-8} tails).
    //
    // THE FIELD FLOOR (doc/GPWPlan1.md 4b), a separate piece: the gathered integrand is chi_i V chi_j, so the grid must also resolve
    // the FIELD.  V_H is smooth, but V_xc ~ rho^{1/3} carries the core sharpness ~ (2/3) alpha_max (\c GPWTolerances::fieldSharp).  When
    // V_xc rides the raster (RasterFields::HartreeXC, relFieldSharp < 0) the floor seats every pair at the resolution that field
    // needs, s ecut_0 beta/(2 alpha_max) -- i.e. on the reference or finer.  relFieldSharp >= 0 is the caller's explicit beta;
    // 0 (RasterFields::HartreeOnly, the Becke-XC partner: the raster serves only the smoothing Poisson solve) is no floor at all.
    // MAX not ADD: a diffuse pair times a sharp field is as sharp as the FIELD alone.
    const double floor = RoutingFieldFloor(ecut_L[0], RoutingFieldBeta(relFieldSharp, itsPGTol.fieldSharp, MaxExponent()), MaxExponent(),
                                           kRelSafety());
    const double req = kappa>0.0
        ? kappa*std::max(p, fieldSharpness)
        : std::max(itsRouteReach(p, deg), floor);   // = SpectralReach(p, deg, PairRoutingEps(itsPGTol))
    size_t L=0;
    for (size_t l=1; l<ecut_L.size(); l++) if (ecut_L[l]>ecut_L[L]) L=l;          // fallback: finest present
    bool sat=false;
    for (size_t l=0; l<ecut_L.size(); l++)
        if (ecut_L[l]>=req && (!sat || ecut_L[l]<ecut_L[L])) { L=l; sat=true; }   // coarsest satisfying
    return L;
}

size_t Collocation::RouteLevel(const LevelRoute& r, double p, int deg) const
{
    return r.staticField ? StaticLevelForExponent(p, deg, *r.ecut, *r.staticField)
                         : LevelForExponent(p, deg, *r.ecut, r.absRelCutoff, r.fieldSharpness, r.relFieldSharp);
}

size_t Collocation::PrimitivePairLevel(const LevelRoute& r, size_t contractionPairLevel, double ai, double aj, int deg) const
{
    const size_t L=RouteLevel(r, ai+aj, deg);
    assert((*r.ecut)[L]<=(*r.ecut)[contractionPairLevel] && "a primitive pair must never need a finer level than its contraction pair");
    return L;
}

size_t Collocation::StaticLevelForExponent(double p, int deg, const std::vector<double>& ecut_L, const StaticFieldRoute& f) const
{
    assert(f.beta>0.0 && f.lnEps>0.0);
    size_t Lf=0;                                                       // finest present (the fallback)
    for (size_t l=1; l<ecut_L.size(); l++) if (ecut_L[l]>ecut_L[Lf]) Lf=l;
    // The static-field truncation is the pair against the field's Gaussian: its summand is the pair's degree-deg polynomial times
    // e^{-G^2(1/4p+1/4beta)}, i.e. the SPECTRAL REACH of the harmonic exponent p beta/(p+beta) at e^{-lnEps} (deg 0: 2 lnEps p beta/(p+beta)).
    const double req=std::max(itsRouteReach(p, deg),                                             // the pair's own quadrature (SpectralReach)
                              SpectralReach(p*f.beta/(p+f.beta), deg, std::exp(-f.lnEps)));    // static-field truncation
    size_t L=Lf;
    bool sat=false;
    for (size_t l=0; l<ecut_L.size(); l++)
        if (ecut_L[l]>=req && (!sat || ecut_L[l]<ecut_L[L])) { L=l; sat=true; }
    return L;
}

std::vector<size_t> Collocation::DensityPairLevels(const std::vector<double>& ecut_L, double relFieldSharp) const
{
    const size_t n=size();
    std::vector<size_t> lv(n*n, 0);
    for (auto i:indices()) for (auto j:indices(i)) lv[i*n+j]=lv[j*n+i]=PairLevel(i,j,ecut_L,0.0,0.0,relFieldSharp);
    return lv;
}

void Collocation::PowerTable(double x, int L, double* pw)
{
    pw[0]=1.0;
    if (L<1) return;
    if (x==0.0) { for (int k=1;k<=L;k++) pw[k]=0.0; return; }   // uintpow's x==0 early-out (+0.0, never -0.0)
    pw[1]=x;
    if (L>=2) pw[2]=x*x;
    if (L>=3) pw[3]=x*x*x;
    if (L>=4) pw[4]=(x*x)*(x*x);
    for (int k=5;k<=L;k++) pw[k]=uintpow(x,(unsigned)k);        // the binary-powering tail, unchanged
}

Collocation::BoxGeom Collocation::MakeBoxGeom(size_t i0, size_t j0, const rvec3_t& Roff,
                    const UnitCell& A, const ivec3_t& N, double epsEff) const
{
    const rvec_t ei=radials[i0]->GetExponents();
    const rvec_t ej=radials[j0]->GetExponents();
    double aMinI=ei[0]; for (double e:ei) aMinI=std::min(aMinI,e);
    double aMinJ=ej[0]; for (double e:ej) aMinJ=std::min(aMinJ,e);
    return MakeBoxGeomFor(aMinI, radials[i0]->GetCenter(), aMinJ, radials[j0]->GetCenter()+Roff, A, N, epsEff);
}

Collocation::BoxGeom Collocation::MakeBoxGeomFor(double aMinI, const rvec3_t& Ri, double aMinJ, const rvec3_t& Rj,
                       const UnitCell& A, const ivec3_t& N, double epsEff) const
{
    BoxGeom g;
    g.pMin=aMinI+aMinJ;
    g.P=(aMinI*Ri+aMinJ*Rj)/g.pMin;
    const double lnE=-std::log(epsEff);
    const rvec3_t dij=Ri-Rj;
    g.pfExp=(aMinI*aMinJ/g.pMin)*(dij.x*dij.x+dij.y*dij.y+dij.z*dij.z);
    if (g.pfExp>=lnE) return g;                          // live stays false
    g.reach=std::sqrt((lnE-g.pfExp)/g.pMin)+1.0;
    const rvec3_t fP=A.ToFractional(g.P);
    const rvec3_t fex=A.ToFractional(rvec3_t(1,0,0)), fey=A.ToFractional(rvec3_t(0,1,0)), fez=A.ToFractional(rvec3_t(0,0,1));
    const double rbx=std::sqrt(fex.x*fex.x+fey.x*fey.x+fez.x*fez.x);
    const double rby=std::sqrt(fex.y*fex.y+fey.y*fey.y+fez.y*fez.y);
    const double rbz=std::sqrt(fex.z*fex.z+fey.z*fey.z+fez.z*fez.z);
    g.hw[0]=int(std::ceil(g.reach*rbx*N.x))+1;
    g.hw[1]=int(std::ceil(g.reach*rby*N.y))+1;
    g.hw[2]=int(std::ceil(g.reach*rbz*N.z))+1;
    g.c0[0]=std::lround(fP.x*N.x); g.c0[1]=std::lround(fP.y*N.y); g.c0[2]=std::lround(fP.z*N.z);
    g.fc[0]=fP.x*N.x;              g.fc[1]=fP.y*N.y;              g.fc[2]=fP.z*N.z;
    g.lnCut = std::min(lnE+12.0, g.pMin*g.reach*g.reach+g.pfExp);   // the spherical log-cut (its rectangular-hull A/B, never set, went 2026-11-23)
    g.sx=A.ToCartesian(rvec3_t(1.0/N.x,0,0));
    g.sy=A.ToCartesian(rvec3_t(0,1.0/N.y,0));
    g.sz=A.ToCartesian(rvec3_t(0,0,1.0/N.z));
    g.r00=A.ToCartesian(rvec3_t(double(g.c0[0]-g.hw[0])/N.x, double(g.c0[1]-g.hw[1])/N.y,
                                double(g.c0[2]-g.hw[2])/N.z));
    g.Rq=((g.lnCut-g.pfExp)/g.pMin)*(1.0+1e-12)+1e-12;
    g.Csz=g.sz.x*g.sz.x+g.sz.y*g.sz.y+g.sz.z*g.sz.z;
    g.live=true;
    return g;
}

double Collocation::CP2K_ExpRadius(int l, double alpha, double t, double g, double epsabs, double rlow)
{
    const double a=std::fabs(alpha), d=std::fabs(g);
    t=std::fabs(t);
    double radius=rlow;
    if (d==0.0) return radius;
    auto val=[&](double r){ return d*double(std::exp(float(-a*r*r)))*std::pow(r,double(l)); };
    double r=std::max(std::sqrt(0.5*double(l)/a), radius);
    double g1=d;
    if (l!=0) g1=val(r);
    if (g1<t) return radius;                                   // early exit
    radius=r*2.0+1.0;
    int i=0;
    for (; i<5000; i++)
    {
        if (val(radius)<t) break;
        r=radius; radius=r*2.0+1.0;
    }
    double dr=0.0;
    for (; i<5000; i++)
    {
        const double rd=radius-r;
        if (rd<epsabs || rd==dr) return radius;
        const double s[2]={r+rd*0.38, r+rd*0.62};
        for (int j=0;j<2;j++)
        {
            if (val(s[j])<t) { radius=s[j]; break; }
            r=s[j];
        }
        dr=rd;
    }
    throw std::runtime_error("CP2K_ExpRadius: the maximum number of iterations was reached");
}

double Collocation::CP2K_ExpRadiusVeryExtended(int laMax, int lbMax, const rvec3_t& A, const rvec3_t& B, const rvec3_t& P,
                                         double p, double eps, double prefactor)
{
    const double radA=norm(A-P), radB=norm(B-P);
    double polycoef[2*kMaxPoly+2]={0.0};
    for (int lxa=0; lxa<=laMax; lxa++)
        for (int lxb=0; lxb<=lbMax; lxb++)
        {
            double coef[2*kMaxPoly+2]={0.0};
            double bini=1.0, s1=1.0;
            for (int i=0; i<=lxa; i++)
            {
                double binj=1.0, s2=1.0;
                for (int j=0; j<=lxb; j++)
                {
                    coef[lxa+lxb-i-j]+=bini*binj*s1*s2;
                    binj=(binj*(lxb-j))/(j+1);
                    s2*=radB;
                }
                bini=(bini*(lxa-i))/(i+1);
                s1*=radA;
            }
            for (int i=0; i<=lxa+lxb; i++) polycoef[i]=std::max(polycoef[i], coef[i]);
        }
    double radius=0.0;
    for (int i=0; i<=laMax+lbMax; i++)
        radius=std::max(radius, CP2K_ExpRadius(i, p, eps, polycoef[i]*prefactor, 1e-2, radius));
    return radius;
}

Collocation::BoxGeom Collocation::MakeBoxGeomRadius(double ai, const rvec3_t& Ri, double aj, const rvec3_t& Rj, const UnitCell& A, const ivec3_t& N, double radius) const
{
    BoxGeom g;
    if (!(radius>0.0)) return g;
    g.pMin=ai+aj;
    g.P=(ai*Ri+aj*Rj)/g.pMin;
    const rvec3_t dij=Ri-Rj;
    g.pfExp=(ai*aj/g.pMin)*(dij.x*dij.x+dij.y*dij.y+dij.z*dij.z);
    g.reach=radius;
    const rvec3_t fP=A.ToFractional(g.P);
    const rvec3_t fex=A.ToFractional(rvec3_t(1,0,0)), fey=A.ToFractional(rvec3_t(0,1,0)), fez=A.ToFractional(rvec3_t(0,0,1));
    const double rbx=std::sqrt(fex.x*fex.x+fey.x*fey.x+fez.x*fez.x);
    const double rby=std::sqrt(fex.y*fex.y+fey.y*fey.y+fez.y*fez.y);
    const double rbz=std::sqrt(fex.z*fex.z+fey.z*fey.z+fez.z*fez.z);
    g.hw[0]=int(std::ceil(g.reach*rbx*N.x))+1;
    g.hw[1]=int(std::ceil(g.reach*rby*N.y))+1;
    g.hw[2]=int(std::ceil(g.reach*rbz*N.z))+1;
    g.c0[0]=std::lround(fP.x*N.x); g.c0[1]=std::lround(fP.y*N.y); g.c0[2]=std::lround(fP.z*N.z);
    g.fc[0]=fP.x*N.x;              g.fc[1]=fP.y*N.y;              g.fc[2]=fP.z*N.z;
    g.lnCut=g.pMin*g.reach*g.reach+g.pfExp;                    // the chord bound below is then exactly |r-P| <= radius
    g.sx=A.ToCartesian(rvec3_t(1.0/N.x,0,0));
    g.sy=A.ToCartesian(rvec3_t(0,1.0/N.y,0));
    g.sz=A.ToCartesian(rvec3_t(0,0,1.0/N.z));
    g.r00=A.ToCartesian(rvec3_t(double(g.c0[0]-g.hw[0])/N.x, double(g.c0[1]-g.hw[1])/N.y, double(g.c0[2]-g.hw[2])/N.z));
    g.Rq=((g.lnCut-g.pfExp)/g.pMin)*(1.0+1e-12)+1e-12;
    g.Csz=g.sz.x*g.sz.x+g.sz.y*g.sz.y+g.sz.z*g.sz.z;
    g.live=true;
    return g;
}

const Collocation::CP2KRadii& Collocation::CP2KTaskListRadii() const
{
    const std::vector<std::vector<size_t>>& X=ExponentSets();   // each takes its own lock: before ours
    const std::vector<LMultiplet>& sh=LMultiplets();
    std::lock_guard<std::mutex> lock(itsCP2KRadiiLock.m);
    CP2KRadii& R=itsCP2KRadii;
    if (!R.rpgf.empty() || X.empty()) return R;
    const double eps=itsPGTol.cp2kTaskList.epsPgfOrb;
    const double c2p=std::pow(2.0/π,0.75);
    R.setOfLMultiplet.assign(sh.size(),0);
    for (size_t s=0;s<X.size();s++)
    {
        const rvec_t zeta=radials[sh[X[s].front()].begin]->GetExponents();
        rvec_t r(zeta.size()); for (size_t k=0;k<r.size();k++) r[k]=0.0;
        int lmin=100, lmax=0;
        for (size_t m : X[s])
        {
            R.setOfLMultiplet[m]=s;
            const GaussianRF& rf=*radials[sh[m].begin];
            const rvec_t& c=rf.GetCoeffs();
            const int L=rf.GetL();
            const double dfL=DoubleFactorial(2*L-1);
            std::set<int> ls;
            for (size_t f=sh[m].begin; f<sh[m].end; f++) ls.insert(pols[f].GetTotalL());
            for (int l : ls)
            {
                lmin=std::min(lmin,l); lmax=std::max(lmax,l);
                for (size_t k=0;k<zeta.size();k++)
                {
                    const double Ncp2k=c2p*std::pow(2.0,l)*std::pow(zeta[k],0.25*(2*l+3));
                    const double Nours=c2p*std::pow(2.0,L)*std::pow(zeta[k],0.25*(2*L+3))/std::sqrt(dfL);
                    // the file's coefficient: our folded one over our primitive norm; a one-primitive radial is built unnormalised (coefficient 1)
                    const double cFile = zeta.size()==1 ? c[k] : c[k]/Nours;
                    r[k]=std::max(r[k], CP2K_ExpRadius(l, zeta[k], eps, cFile*Ncp2k, 1e-12, r[k]));
                }
            }
        }
        double sr=0.0; for (size_t k=0;k<r.size();k++) sr=std::max(sr,r[k]);
        R.rpgf.push_back(r); R.setRadius.push_back(sr); R.lMin.push_back(lmin); R.lMax.push_back(lmax);
    }
    R.kindRadius.assign(X.size(),0.0);
    for (size_t s=0;s<X.size();s++)
        for (size_t t=0;t<X.size();t++)
        {
            const rvec3_t a=radials[sh[X[s].front()].begin]->GetCenter(), b=radials[sh[X[t].front()].begin]->GetCenter();
            if (a.x==b.x && a.y==b.y && a.z==b.z) R.kindRadius[s]=std::max(R.kindRadius[s], R.setRadius[t]);
        }
    return R;
}

Collocation::BoxGeom Collocation::CP2KPairBox(const CP2KList& c, size_t sA, size_t sB, double ai, const rvec3_t& Ri, double aj, const rvec3_t& Rj,
                    const UnitCell& A, const ivec3_t& N) const
{
    const double p=ai+aj;
    const rvec3_t P=(ai*Ri+aj*Rj)/p, dij=Ri-Rj;
    const double pf=std::exp(-ai*aj/p*(dij.x*dij.x+dij.y*dij.y+dij.z*dij.z));
    const double radius=CP2K_ExpRadiusVeryExtended(c.R.lMax[sA], c.R.lMax[sB], Ri, Rj, P, p, c.epsRho, pf);
    return MakeBoxGeomRadius(ai, Ri, aj, Rj, A, N, radius);
}

void Collocation::Binom1D(int na, int nb, double pa, double pb, double* alpha)
{
    for (int t=0;t<=na+nb;t++) alpha[t]=0.0;
    for (int k=0;k<=na;k++)
    {
        const double ca=Choose(na,k)*IntPow(pa,na-k);
        for (int l=0;l<=nb;l++) alpha[k+l]+=ca*Choose(nb,l)*IntPow(pb,nb-l);
    }
}

Collocation::PairPoly Collocation::MakePairPoly(size_t i0, size_t nI, size_t j0, size_t nJ, const rvec3_t& Roff,
                      const double* w) const
{
    if (radials[i0]->GetExponents().size()!=1 || radials[j0]->GetExponents().size()!=1) return PairPoly{};   // contracted: not this kernel
    return MakePrimPairPoly(i0,nI,j0,nJ,Roff,w,0,0);
}

Collocation::PairPoly Collocation::MakePrimPairPoly(size_t i0, size_t nI, size_t j0, size_t nJ, const rvec3_t& Roff,
                          const double* w, size_t ip, size_t jp) const
{
    PairPoly q;
    const rvec_t ei=radials[i0]->GetExponents(), gi=radials[i0]->GetCoeffs();
    const rvec_t ej=radials[j0]->GetExponents(), gj=radials[j0]->GetCoeffs();
    int lp=0;
    for (size_t a=0;a<nI;a++) lp=std::max(lp, pols[i0+a].GetTotalL());
    int lpj=0;
    for (size_t b=0;b<nJ;b++) lpj=std::max(lpj, pols[j0+b].GetTotalL());
    q.lp=lp+lpj;
    if (q.lp>=kMaxPoly) return q;                         // beyond the tensor extent: fall back
    for (int a=0;a<=q.lp;a++)
        for (int b=0;a+b<=q.lp;b++)
            for (int cc=0;a+b+cc<=q.lp;cc++) q.c[a][b][cc]=0.0;
    // THE GAUSSIAN PRODUCT THEOREM comes from the SHARED GaussProduct, not from a second copy of the
    // same algebra here (user, 2026-08-27).  The contraction coefficients are folded in on top: Omega
    // is a PRIMITIVE-pair object and its Eij carries no g_i g_j.
    const GaussProduct gp(ei[ip], radials[i0]->GetCenter(), ej[jp], radials[j0]->GetCenter()+Roff);
    q.p=gp.p;
    q.P=gp.P;
    q.Eij=gi[ip]*gj[jp]*gp.Eij;
    q.PA=gp.PA; q.PB=gp.PB;
    q.live=true;
    if (w) AddMemberPoly(q,i0,nI,j0,nJ,w,1.0);            // else the Gaussian part only (the gather)
    return q;
}

Collocation::PairPoly Collocation::PrimPairGaussian(double ai, const rvec3_t& Ri, double aj, const rvec3_t& Rj, int lp)
{
    PairPoly q;
    q.lp=lp;
    for (int a=0;a<=lp;a++)
        for (int b=0;a+b<=lp;b++)
            for (int cc=0;a+b+cc<=lp;cc++) q.c[a][b][cc]=0.0;
    const GaussProduct gp(ai, Ri, aj, Rj);
    q.p=gp.p; q.P=gp.P; q.Eij=gp.Eij; q.PA=gp.PA; q.PB=gp.PB;
    q.live=true;
    return q;
}

void Collocation::AddMemberPoly(PairPoly& q, size_t i0, size_t nI, size_t j0, size_t nJ, const double* w, double g) const
{
    const rvec3_t PA=q.PA, PB=q.PB;
    double ax[kMaxPoly], ay[kMaxPoly], az[kMaxPoly];
    for (size_t a=0;a<nI;a++)
        for (size_t b=0;b<nJ;b++)
        {
            const double wt=w[a*nJ+b]*ns[i0+a]*ns[j0+b]*g;
            if (wt==0.0) continue;
            const Polarization& pi=pols[i0+a];
            const Polarization& pj=pols[j0+b];
            Binom1D(pi.n,pj.n,PA.x,PB.x,ax);
            Binom1D(pi.l,pj.l,PA.y,PB.y,ay);
            Binom1D(pi.m,pj.m,PA.z,PB.z,az);
            for (int sx=0;sx<=pi.n+pj.n;sx++)
                for (int sy=0;sy<=pi.l+pj.l;sy++)
                {
                    const double axy=wt*ax[sx]*ay[sy];
                    if (axy==0.0) continue;
                    for (int sz=0;sz<=pi.m+pj.m;sz++) q.c[sx][sy][sz]+=axy*az[sz];
                }
        }
}

Collocation::GridPoly Collocation::ToGridPoly(const PairPoly& q, const BoxGeom& g)
{
    const double Lx[3]={g.sx.x,g.sy.x,g.sz.x};
    const double Ly[3]={g.sx.y,g.sy.y,g.sz.y};
    const double Lz[3]={g.sx.z,g.sy.z,g.sz.z};
    GridPoly out; out.Zero(q.lp);
    GridPoly t;
    for (int sx=0;sx<=q.lp;sx++)
        for (int sy=0;sy+sx<=q.lp;sy++)
            for (int sz=0;sz+sy+sx<=q.lp;sz++)
            {
                const double cf=q.c[sx][sy][sz];
                if (cf==0.0) continue;
                t.Zero(sx+sy+sz); t.q[0][0][0]=cf;
                int deg=0;
                for (int r=0;r<sx;r++) { t.MulLinear(Lx,deg); deg++; }
                for (int r=0;r<sy;r++) { t.MulLinear(Ly,deg); deg++; }
                for (int r=0;r<sz;r++) { t.MulLinear(Lz,deg); deg++; }
                for (int a=0;a<=deg;a++)
                    for (int b=0;a+b<=deg;b++)
                        for (int c=0;a+b+c<=deg;c++) out.q[a][b][c]+=t.q[a][b][c];
            }
    return out;
}

void Collocation::ExpRow(double base, double step, int n, double* out)
{
    if (step<=0.0)                                   // decreasing in t: t=0 is the largest
    {
        double v=std::exp(base); const double m=std::exp(step);
        for (int t=0;t<n;t++) { out[t]=v; v*=m; }
    }
    else                                             // increasing in t: t=n-1 is the largest
    {
        double v=std::exp(base+double(n-1)*step); const double m=std::exp(-step);
        for (int t=n-1;t>=0;t--) { out[t]=v; v*=m; }
    }
}

void Collocation::BuildCubeTables(const BoxGeom& g, double p, int lp, const int n[3], const double h[3][3],
                     rvec_t& T12, rvec_t& T23, rvec_t& T31, rvec_t& E1) const
{
    T12.resize(size_t(n[0])*n[1]); T23.resize(size_t(n[1])*n[2]); T31.resize(size_t(n[2])*n[0]);
    E1.resize(size_t(lp+1)*n[0]);
    auto eOf=[&](int a, int t){ return double(g.c0[a]-g.hw[a]+t)-g.fc[a]; };
    if (UseExpRecurrence())
    {
        // The inner index steps e_b by exactly 1, so the exponent steps by the constant -2 p e_a h_ab.
        for (int i=0;i<n[0];i++)
        { const double e1=eOf(0,i);
          ExpRow(-p*(e1*e1*h[0][0]+2*e1*eOf(1,0)*h[0][1]), -2.0*p*e1*h[0][1], n[1], &T12[size_t(i)*n[1]]); }
        for (int j=0;j<n[1];j++)
        { const double e2=eOf(1,j);
          ExpRow(-p*(e2*e2*h[1][1]+2*e2*eOf(2,0)*h[1][2]), -2.0*p*e2*h[1][2], n[2], &T23[size_t(j)*n[2]]); }
        for (int k=0;k<n[2];k++)
        { const double e3=eOf(2,k);
          ExpRow(-p*(e3*e3*h[2][2]+2*e3*eOf(0,0)*h[2][0]), -2.0*p*e3*h[2][0], n[0], &T31[size_t(k)*n[0]]); }
    }
    else
    {
        for (int i=0;i<n[0];i++) for (int j=0;j<n[1];j++)
        { const double e1=eOf(0,i), e2=eOf(1,j); T12[size_t(i)*n[1]+j]=std::exp(-p*(e1*e1*h[0][0]+2*e1*e2*h[0][1])); }
        for (int j=0;j<n[1];j++) for (int k=0;k<n[2];k++)
        { const double e2=eOf(1,j), e3=eOf(2,k); T23[size_t(j)*n[2]+k]=std::exp(-p*(e2*e2*h[1][1]+2*e2*e3*h[1][2])); }
        for (int k=0;k<n[2];k++) for (int i=0;i<n[0];i++)
        { const double e3=eOf(2,k), e1=eOf(0,i); T31[size_t(k)*n[0]+i]=std::exp(-p*(e3*e3*h[2][2]+2*e3*e1*h[2][0])); }
    }
    for (int i=0;i<n[0];i++) { double e=1.0; const double e1=eOf(0,i);
                               for (int a=0;a<=lp;a++) { E1[size_t(a)*n[0]+i]=e; e*=e1; } }
}

void Collocation::ContractCube(const BoxGeom& g, const PairPoly& q, const ivec3_t& N, rvec_t& dst) const
{
    switch (q.lp)
    {
        case 0: ContractCubeN<0>(g,q,N,dst); return;
        case 1: ContractCubeN<1>(g,q,N,dst); return;
        case 2: ContractCubeN<2>(g,q,N,dst); return;
        case 3: ContractCubeN<3>(g,q,N,dst); return;
        case 4: ContractCubeN<4>(g,q,N,dst); return;
        case 5: ContractCubeN<5>(g,q,N,dst); return;
        case 6: ContractCubeN<6>(g,q,N,dst); return;
        case 7: ContractCubeN<7>(g,q,N,dst); return;
        case 8: ContractCubeN<8>(g,q,N,dst); return;
    }
    assert(false && "lp outside [0,kMaxPoly) -- MakePairPoly should have declined this pair");
}

void Collocation::GatherCube(const BoxGeom& g, const PairPoly& q, const ivec3_t& N, const rvec_t& V,
                GridPoly& W) const
{
    switch (q.lp)
    {
        case 0: GatherCubeN<0>(g,q,N,V,W); return;
        case 1: GatherCubeN<1>(g,q,N,V,W); return;
        case 2: GatherCubeN<2>(g,q,N,V,W); return;
        case 3: GatherCubeN<3>(g,q,N,V,W); return;
        case 4: GatherCubeN<4>(g,q,N,V,W); return;
        case 5: GatherCubeN<5>(g,q,N,V,W); return;
        case 6: GatherCubeN<6>(g,q,N,V,W); return;
        case 7: GatherCubeN<7>(g,q,N,V,W); return;
        case 8: GatherCubeN<8>(g,q,N,V,W); return;
    }
    assert(false && "lp outside [0,kMaxPoly) -- MakePairPoly should have declined this pair");
}

void Collocation::MomentTable(const BoxGeom& g, const PairPoly& q, const GridPoly& W, int deg, MomentCube& M) const
{
    const double Lx[3]={g.sx.x,g.sy.x,g.sz.x};
    const double Ly[3]={g.sx.y,g.sy.y,g.sz.y};
    const double Lz[3]={g.sx.z,g.sy.z,g.sz.z};
    // M[sx][sy][sz] = Eij * <grid-index polynomial of u^s , W>
    GridPoly t;
    for (int sx=0;sx<=deg;sx++)
        for (int sy=0;sy+sx<=deg;sy++)
            for (int sz=0;sz+sy+sx<=deg;sz++)
            {
                t.Zero(sx+sy+sz); t.q[0][0][0]=1.0;
                int d=0;
                for (int r=0;r<sx;r++) { t.MulLinear(Lx,d); d++; }
                for (int r=0;r<sy;r++) { t.MulLinear(Ly,d); d++; }
                for (int r=0;r<sz;r++) { t.MulLinear(Lz,d); d++; }
                double v=0.0;
                for (int a=0;a<=d;a++)
                    for (int b=0;a+b<=d;b++)
                        for (int c=0;a+b+c<=d;c++) v+=t.q[a][b][c]*W.q[a][b][c];
                M[sx][sy][sz]=q.Eij*v;
            }
}

void Collocation::MomentsToPairs(const BoxGeom& g, const PairPoly& q, const GridPoly& W,
                    size_t i0, size_t nI, size_t j0, size_t nJ, double* bOut) const
{
    static thread_local MomentCube M;   // per-thread scratch, rebuilt per cube (CLAUDE.md, mutable statics)
    MomentTable(g,q,W,q.lp,M);
    PairsFromMoments(M,q,i0,nI,j0,nJ,1.0,bOut);
}

void Collocation::PairsFromMoments(const MomentCube& M, const PairPoly& q, size_t i0, size_t nI, size_t j0, size_t nJ, double scale, double* bOut) const
{
    const rvec3_t PA=q.PA, PB=q.PB;                       // carried on the PairPoly, image offset included
    double ax[kMaxPoly], ay[kMaxPoly], az[kMaxPoly];
    for (size_t a=0;a<nI;a++)
        for (size_t b=0;b<nJ;b++)
        {
            const Polarization& pi=pols[i0+a];
            const Polarization& pj=pols[j0+b];
            Binom1D(pi.n,pj.n,PA.x,PB.x,ax);
            Binom1D(pi.l,pj.l,PA.y,PB.y,ay);
            Binom1D(pi.m,pj.m,PA.z,PB.z,az);
            double v=0.0;
            for (int sx=0;sx<=pi.n+pj.n;sx++)
                for (int sy=0;sy<=pi.l+pj.l;sy++)
                {
                    const double axy=ax[sx]*ay[sy];
                    if (axy==0.0) continue;
                    for (int sz=0;sz<=pi.m+pj.m;sz++) v+=axy*az[sz]*M[sx][sy][sz];
                }
            bOut[a*nJ+b]=ns[i0+a]*ns[j0+b]*v*scale;
        }
}

bool Collocation::ContractPrimitivePairs(size_t i0, size_t nI, size_t j0, size_t nJ, const rvec3_t& Roff, const UnitCell& A,
                            const std::vector<ivec3_t>& N_L, const LevelRoute& route, size_t contractionPairLevel, double eps, const double* w,
                            std::vector<rvec_t>& dst, LevelCensus* census) const
{
    if (!MakePrimPairPoly(i0,nI,j0,nJ,Roff,nullptr,0,0).live) return false;   // lp is an LMultiplet property
    const rvec_t ei=radials[i0]->GetExponents(), ej=radials[j0]->GetExponents();
    const rvec3_t Ri=radials[i0]->GetCenter(), Rj=radials[j0]->GetCenter()+Roff;
    for (size_t ip=0;ip<ei.size();ip++)
        for (size_t jp=0;jp<ej.size();jp++)
        {
            const size_t L=PrimitivePairLevel(route, contractionPairLevel, ei[ip], ej[jp], PairDegree(i0,j0));
            const BoxGeom bg=MakeBoxGeomFor(ei[ip], Ri, ej[jp], Rj, A, N_L[L], eps);
            if (!bg.live) continue;
            ContractCube(bg, MakePrimPairPoly(i0,nI,j0,nJ,Roff,w,ip,jp), N_L[L], dst[L]);
            if (census)   // the level its own exponent asks for, by the rule itself (not PrimitivePairLevel): what the cube SHOULD be on
            {
                const size_t own=RouteLevel(route, ei[ip]+ej[jp], PairDegree(i0,j0));
                census->Walked(L, (*route.ecut)[L]>(*route.ecut)[own], BoxPoints(bg));
            }
        }
    return true;
}

double Collocation::LevelWeightRatio(const std::vector<size_t>& sizes, size_t L, size_t contractionPairLevel)
{
    if (L>=sizes.size() || sizes[L]==0)
        throw std::logic_error("GPW gather: a primitive pair routes to level "+std::to_string(L)+", which the field does not carry");
    return L==contractionPairLevel ? 1.0 : double(sizes[contractionPairLevel])/double(sizes[L]);
}

bool Collocation::GatherPrimitivePairs(size_t i0, size_t nI, size_t j0, size_t nJ, const rvec3_t& Roff, const UnitCell& A,
                          const std::vector<ivec3_t>& N_L, const LevelRoute& route, size_t contractionPairLevel, double eps,
                          const std::vector<rvec_t>& V_L, const std::vector<size_t>& sizes, double* bOut,
                          LevelCensus* census) const
{
    if (!MakePrimPairPoly(i0,nI,j0,nJ,Roff,nullptr,0,0).live) return false;
    for (size_t t=0;t<nI*nJ;t++) bOut[t]=0.0;
    const rvec_t ei=radials[i0]->GetExponents(), ej=radials[j0]->GetExponents();
    const rvec3_t Ri=radials[i0]->GetCenter(), Rj=radials[j0]->GetCenter()+Roff;
    double bp[kMaxLMultiplet*kMaxLMultiplet];
    for (size_t ip=0;ip<ei.size();ip++)
        for (size_t jp=0;jp<ej.size();jp++)
        {
            const size_t L=PrimitivePairLevel(route, contractionPairLevel, ei[ip], ej[jp], PairDegree(i0,j0));
            const BoxGeom bg=MakeBoxGeomFor(ei[ip], Ri, ej[jp], Rj, A, N_L[L], eps);
            if (!bg.live) continue;
            const double wr=LevelWeightRatio(sizes, L, contractionPairLevel);
            if (census) census->Walked(L, (*route.ecut)[L]>(*route.ecut)[RouteLevel(route,ei[ip]+ej[jp],PairDegree(i0,j0))], BoxPoints(bg));
            const PairPoly pq=MakePrimPairPoly(i0,nI,j0,nJ,Roff,nullptr,ip,jp);
            GridPoly W;
            GatherCube(bg,pq,N_L[L],V_L[L],W);
            MomentsToPairs(bg,pq,W,i0,nI,j0,nJ,bp);
            for (size_t t=0;t<nI*nJ;t++) bOut[t]+=wr*bp[t];
        }
    return true;
}

double Collocation::ShiftedPair(const MomentCube& M, const PairPoly& q, const int pi[3], const int pj[3]) const
{
    for (int x=0;x<3;x++) if (pi[x]<0 || pj[x]<0) return 0.0;
    double ax[kMaxPoly], ay[kMaxPoly], az[kMaxPoly];
    Binom1D(pi[0],pj[0],q.PA.x,q.PB.x,ax);
    Binom1D(pi[1],pj[1],q.PA.y,q.PB.y,ay);
    Binom1D(pi[2],pj[2],q.PA.z,q.PB.z,az);
    double v=0.0;
    for (int sx=0;sx<=pi[0]+pj[0];sx++)
        for (int sy=0;sy<=pi[1]+pj[1];sy++)
        {
            const double axy=ax[sx]*ay[sy];
            if (axy==0.0) continue;
            for (int sz=0;sz<=pi[2]+pj[2];sz++) v+=axy*az[sz]*M[sx][sy][sz];
        }
    return v;
}

bool Collocation::CubeJets(size_t i0, size_t j0, const rvec3_t& Roff, const UnitCell& A, const std::vector<ivec3_t>& N_L, const LevelRoute& route,
              size_t contractionPairLevel, double eps, const std::vector<rvec_t>& V_L, const std::vector<size_t>& sizes,
              const std::vector<size_t>& ia, const std::vector<size_t>& jb, bool virial, double* acc,
              LevelCensus* census) const
{
    const int extra = virial ? 2 : 1;
    int lp=0, lpj=0;
    for (size_t a=0;a<ia.size();a++) lp =std::max(lp , pols[i0+ia[a]].GetTotalL());
    for (size_t b=0;b<jb.size();b++) lpj=std::max(lpj, pols[j0+jb[b]].GetTotalL());
    if (lp+lpj+extra>=kMaxPoly) return false;
    const rvec_t ei=radials[i0]->GetExponents(), ej=radials[j0]->GetExponents();
    const rvec3_t Ri=radials[i0]->GetCenter(), Rj=radials[j0]->GetCenter()+Roff;
    const bool contracted=IsContracted(i0,j0);
    const size_t stride = virial ? 10 : 6;
    static thread_local MomentCube M;   // per-thread scratch, rebuilt per cube (CLAUDE.md, mutable statics)
    for (size_t ip=0;ip<ei.size();ip++)
        for (size_t jp=0;jp<ej.size();jp++)
        {
            const size_t L = contracted ? PrimitivePairLevel(route, contractionPairLevel, ei[ip], ej[jp], PairDegree(i0,j0)) : contractionPairLevel;
            const ivec3_t& N=N_L[L];
            const BoxGeom bg = contracted ? MakeBoxGeomFor(ei[ip], Ri, ej[jp], Rj, A, N, eps) : MakeBoxGeom(i0,j0,Roff,A,N,eps);
            if (!bg.live) continue;
            const double wr=LevelWeightRatio(sizes, L, contractionPairLevel);   // the caller's weight is the LMultiplet pair level's
            if (census) census->Walked(L, contracted && (*route.ecut)[L]>(*route.ecut)[RouteLevel(route,ei[ip]+ej[jp],PairDegree(i0,j0))], BoxPoints(bg));
            PairPoly pq=MakePrimPairPoly(i0,1,j0,1,Roff,nullptr,ip,jp);
            pq.lp=lp+lpj+extra;
            GridPoly W;
            GatherCube(bg,pq,N,V_L[L],W);
            MomentTable(bg,pq,W,pq.lp,M);
            const double aI=ei[ip], aJ=ej[jp];
            for (size_t k=0;k<ia.size();k++)
            {
                const Polarization& Pi=pols[i0+ia[k]];
                const Polarization& Pj=pols[j0+jb[k]];
                const int pi[3]={Pi.n,Pi.l,Pi.m}, pj[3]={Pj.n,Pj.l,Pj.m};
                const double nrm=wr*ns[i0+ia[k]]*ns[j0+jb[k]];
                double* o=acc+stride*k;
                // the i-side and j-side jets, optionally weighted by one more power along y (the strain's d_y)
                auto jetI=[&](int x, int y)
                {
                    int lo[3]={pi[0],pi[1],pi[2]}, hi[3]={pi[0],pi[1],pi[2]};
                    lo[x]-=1; hi[x]+=1;
                    if (y>=0) { lo[y]+=1; hi[y]+=1; }
                    return (pi[x]>0 ? double(pi[x])*ShiftedPair(M,pq,lo,pj) : 0.0) - 2.0*aI*ShiftedPair(M,pq,hi,pj);
                };
                auto jetJ=[&](int x, int y)
                {
                    int lo[3]={pj[0],pj[1],pj[2]}, hi[3]={pj[0],pj[1],pj[2]};
                    lo[x]-=1; hi[x]+=1;
                    if (y>=0) { lo[y]+=1; hi[y]+=1; }
                    return (pj[x]>0 ? double(pj[x])*ShiftedPair(M,pq,pi,lo) : 0.0) - 2.0*aJ*ShiftedPair(M,pq,pi,hi);
                };
                if (!virial)
                    for (int x=0;x<3;x++) { o[x]+=nrm*jetI(x,-1); o[3+x]+=nrm*jetJ(x,-1); }
                else
                {
                    for (int x=0;x<3;x++) for (int y=0;y<3;y++) o[3*x+y]+=nrm*(jetI(x,y)+jetJ(x,y));
                    o[9]+=nrm*ShiftedPair(M,pq,pi,pj);
                }
            }
        }
    return true;
}

double Collocation::PairPrefactorExp(size_t i0, size_t j0, const rvec3_t& Roff) const
{
    const rvec_t ei=radials[i0]->GetExponents(), ej=radials[j0]->GetExponents();
    double aMinI=ei[0]; for (double e:ei) aMinI=std::min(aMinI,e);
    double aMinJ=ej[0]; for (double e:ej) aMinJ=std::min(aMinJ,e);
    const rvec3_t dij=radials[i0]->GetCenter()-(radials[j0]->GetCenter()+Roff);
    return (aMinI*aMinJ/(aMinI+aMinJ))*(dij.x*dij.x+dij.y*dij.y+dij.z*dij.z);
}

const std::vector<Collocation::LMultipletPairTasks>& Collocation::BoxTasks(const UnitCell& A) const
{
    std::lock_guard<std::mutex> lock(itsBoxTasksLock.m);   // lazy (KAxisPlan P1); LMultiplets() below takes its OWN lock
    if (!itsBoxTasks.empty()) return itsBoxTasks;
    qchem::report::Timed timer("setup: box task list");
    const std::vector<LMultiplet>& lMultiplets=LMultiplets();
    const double lnE=-std::log(kDensityEps());
    // CP2K's TASK LIST (GPWTolerances::CP2KTaskList): an image of an atom pair is kept when d_AB <= the two KIND radii
    // (qs_neighbor_lists.F pair_radius_setup); the prefactor screen below is qchem's.  The radii take their own lock (not this one).
    const CP2KRadii* cp2k = CP2KTaskListOn() ? &CP2KTaskListRadii() : nullptr;
    size_t nTasks=0;
    for (size_t a=0;a<lMultiplets.size();a++)
        for (size_t b=a;b<lMultiplets.size();b++)
        {
            itsBoxTasks.emplace_back();
            std::vector<BoxTask>& t=itsBoxTasks.back().tasks;
            if (cp2k)
            {
                const size_t i0=lMultiplets[a].begin, j0=lMultiplets[b].begin;
                const double rk=cp2k->kindRadius[cp2k->setOfLMultiplet[a]]+cp2k->kindRadius[cp2k->setOfLMultiplet[b]];
                Gaussian::ForEachImage(A, radials[i0]->GetCenter()-radials[j0]->GetCenter(), rk, [&](const ivec3_t& n, const rvec3_t& Roff)
                    { t.push_back({n,Roff,PairPrefactorExp(i0,j0,Roff)}); });
            }
            else
            ForImageOffsets(lMultiplets[a].begin,lMultiplets[b].begin,A,[&](const ivec3_t& n, const rvec3_t& Roff)
            {
                const double pf=PairPrefactorExp(lMultiplets[a].begin,lMultiplets[b].begin,Roff);
                if (pf<lnE) t.push_back({n,Roff,pf});   // else the whole box is sub-eps for EVERY D
            });
            nTasks+=t.size();
        }
    // PROVENANCE, unconditionally (doc/Benchmark.md's standing rule): a timing row is not reproducible
    // unless it says WHICH collocation kernel produced it.  Printed from the kernel's own side rather
    // than from the run banner, so there is no second copy of the default rule to drift (it is NOT a
    // CP2K deviation -- CP2K collocates exactly this way -- so it does not belong on that table).
    std::cout<<"[collocation] kernel="<<(UseContractCube() ? "separable contraction"
                                                          : "reference box walk (CollocationRoute::contractCube false)")
             <<";  task list: "<<itsBoxTasks.size()<<" LMultiplet pairs, "<<nTasks<<" (pair, offset) tasks, "
             <<(double(nTasks*sizeof(BoxTask))/1048576.0)<<" MB"<<std::endl;
    if (qchem::report::Depth() > 0)
    {
        qchem::report::json s;
        s["kernel"]     = UseContractCube() ? "contract" : "walk";
        s["shellPairs"] = (long)itsBoxTasks.size();
        s["tasks"]      = (long)nTasks;
        s["bytes"]      = (long)(nTasks*sizeof(BoxTask));
        s["eps"]        = kDensityEps();
        qchem::report::Set("boxTasks", s);   // a work statistic, one level into the scope of whoever first collocates (no root anchor)
    }
    return itsBoxTasks;
}

const std::vector<size_t>& Collocation::BoxTaskOrder(const UnitCell& A) const
{
    if (!itsBoxTaskOrder.empty()) return itsBoxTaskOrder;
    const std::vector<LMultipletPairTasks>& tl=BoxTasks(A);
    itsBoxTaskOrder.resize(tl.size());
    for (size_t i=0;i<tl.size();i++) itsBoxTaskOrder[i]=i;
    std::stable_sort(itsBoxTaskOrder.begin(),itsBoxTaskOrder.end(),
                     [&tl](size_t p, size_t q){return tl[p].tasks.size()>tl[q].tasks.size();});
    return itsBoxTaskOrder;
}

const Collocation::SetPairGroups& Collocation::SetPairTaskGroups(const UnitCell& A) const
{
    const std::vector<LMultipletPairTasks>& tl=BoxTasks(A);       // each lazy below takes its OWN lock: before ours
    const std::vector<std::vector<size_t>>& X=ExponentSets();
    const size_t nm=LMultiplets().size();
    std::lock_guard<std::mutex> lock(itsSetPairLock.m);
    SetPairGroups& G=itsSetPairGroups;
    if (!G.members.empty() || tl.empty()) return G;
    std::vector<size_t> setOf(nm, 0);
    for (size_t s=0;s<X.size();s++) for (size_t m : X[s]) setOf[m]=s;
    std::map<std::pair<size_t,size_t>,size_t> index;
    size_t sp=0;
    for (size_t a=0;a<nm;a++)
        for (size_t b=a;b<nm;b++,sp++)
        {
            const auto [it,fresh]=index.try_emplace({setOf[a],setOf[b]}, G.members.size());
            if (fresh) G.members.emplace_back();
            G.members[it->second].push_back(sp);
        }
    if (sp!=tl.size()) throw std::logic_error("SetPairTaskGroups: the LMultiplet-pair enumeration disagrees with the box task list");
    for (const std::vector<size_t>& g : G.members)
    {
        const std::vector<BoxTask>& t0=tl[g.front()].tasks;
        for (size_t m : g)
        {
            const std::vector<BoxTask>& t=tl[m].tasks;
            bool same=t.size()==t0.size();
            for (size_t k=0;same && k<t.size();k++) same = t[k].n.x==t0[k].n.x && t[k].n.y==t0[k].n.y && t[k].n.z==t0[k].n.z;
            if (!same) throw std::logic_error("SetPairTaskGroups: two LMultiplet pairs of one set pair have different box tasks "
                                              "(the tasks must read only the exponents and the centres)");
        }
    }
    G.order.resize(G.members.size());
    for (size_t g=0;g<G.order.size();g++) G.order[g]=g;
    auto work=[&](size_t g){ return tl[G.members[g].front()].tasks.size()*G.members[g].size(); };
    std::stable_sort(G.order.begin(), G.order.end(), [&](size_t p, size_t q){ return work(p)>work(q); });
    return G;
}

ivec3_t Collocation::IntApply(const Matrix3D<double>& W, const ivec3_t& v)
{
    return ivec3_t(int(std::lround(W(0,0)*v.x+W(0,1)*v.y+W(0,2)*v.z)),
                   int(std::lround(W(1,0)*v.x+W(1,1)*v.y+W(1,2)*v.z)),
                   int(std::lround(W(2,0)*v.x+W(2,1)*v.y+W(2,2)*v.z)));
}

bool Collocation::CartSignedPerm(const UnitCell& A, const Matrix3D<double>& W, int q[3], int s[3]) const
{
    for (int a=0;a<3;a++)
    {
        const rvec3_t e(a==0?1.0:0.0, a==1?1.0:0.0, a==2?1.0:0.0);
        const rvec3_t col=A.ToCartesian(W*A.ToFractional(e));            // column a of R
        const double c[3]={col.x,col.y,col.z};
        int nz=-1;
        for (int b=0;b<3;b++)
            if (std::fabs(c[b])>1e-9)
            {
                if (nz>=0 || std::fabs(std::fabs(c[b])-1.0)>1e-9) return false;
                nz=b;
            }
        if (nz<0) return false;
        q[a]=nz; s[a]=c[nz]>0?1:-1;
    }
    return q[0]!=q[1] && q[1]!=q[2] && q[0]!=q[2];
}

std::shared_ptr<const StreamFold> Collocation::MakeStreamFold(const std::vector<Symmetry::SymOp>& ops, const UnitCell& A,
                                                 const rvec3_t& kFrac) const
{
    // PURE (V-SYMOPS-ON-BASIS): the fold is built and RETURNED; nothing here changes.  The box task list is the eps-superset of every
    // (LMultiplet pair, offset) term and the fold is a PER-ITERATION filter on top of it, so the same list serves a folded and a free block.
    if (ops.empty()) return nullptr;
    auto sf=std::make_unique<StreamFold>();
    sf->srcOps=ops;
    sf->kF=kFrac;
    const bool kZero = kFrac.x==0.0 && kFrac.y==0.0 && kFrac.z==0.0;
    const double twoPi=8.0*std::atan(1.0);
    const size_t nn=size();
    std::vector<rvec3_t> fc(nn);                                         // fractional centres
    for (auto i:indices()) fc[i]=A.ToFractional(radials[i]->GetCenter());
    auto sameRadial=[&](size_t a, size_t b)->bool
    {
        const rvec_t &ea=radials[a]->GetExponents(), &eb=radials[b]->GetExponents();
        const rvec_t &ga=radials[a]->GetCoeffs(),    &gb=radials[b]->GetCoeffs();
        if (ea.size()!=eb.size() || ga.size()!=gb.size()) return false;
        for (size_t p=0;p<ea.size();p++) if (std::fabs(ea[p]-eb[p])>1e-10*(1.0+std::fabs(ea[p]))) return false;
        for (size_t p=0;p<ga.size();p++) if (std::fabs(ga[p]-gb[p])>1e-10*(1.0+std::fabs(ga[p]))) return false;
        return true;
    };
    for (const auto& op : ops)
    {
        if (op.sigma!=Symmetry::SpinAction::None) continue;              // it relates the two spins' streams, not the terms of one
        if (!kZero)                                                      // little-group guard (T3.4):
        {                                                                //   (W^{-1})^T k must == k (mod 1)
            const rvec3_t uk=Transpose(Invert(op.W))*kFrac;
            const rvec3_t dk(uk.x-kFrac.x, uk.y-kFrac.y, uk.z-kFrac.z);
            if (std::fabs(dk.x-std::round(dk.x))>1e-9 || std::fabs(dk.y-std::round(dk.y))>1e-9
                                                      || std::fabs(dk.z-std::round(dk.z))>1e-9) continue;
        }
        int q[3], sax[3];
        if (!CartSignedPerm(A,op.W,q,sax)) continue;                     // LMultiplet-mixing op: dropped
        OpMap m; m.W=op.W; m.to.resize(nn); m.sgn.resize(nn); m.L.resize(nn);
        bool ok=true;
        for (size_t i=0;i<nn && ok;i++)
        {
            const rvec3_t ft=op.W*fc[i]+op.tau;                          // image centre (fractional)
            Polarization pm;                                             // permuted monomial + sign
            int sg=1;
            for (int a=0;a<3;a++)
            {
                pm[q[a]]=pols[i][a];
                if (sax[a]<0 && (pols[i][a]&1)) sg=-sg;
            }
            ok=false;
            for (size_t j=0;j<nn;j++)
            {
                if (pols[j]!=pm) continue;
                const rvec3_t d=ft-fc[j];
                const double Lx=std::round(d.x), Ly=std::round(d.y), Lz=std::round(d.z);
                if (std::fabs(d.x-Lx)>1e-6 || std::fabs(d.y-Ly)>1e-6 || std::fabs(d.z-Lz)>1e-6) continue;
                if (!sameRadial(i,j)) continue;
                m.to[i]=unsigned(j); m.sgn[i]=(signed char)sg; m.L[i]=ivec3_t(int(Lx),int(Ly),int(Lz));
                ok=true; break;
            }
        }
        if (ok) sf->maps.push_back(std::move(m));                       // op maps the basis onto itself
    }
    if (sf->maps.empty()) return nullptr;
    // Pair fold: process canonical slots ascending -- the first unassigned slot of an orbit IS its rep
    // (orbits are closed under the accepted op set, one application each covers the orbit).
    sf->pairs.assign(nn*nn,{});
    sf->stab.assign(nn*nn,{});
    for (auto i:indices()) for (auto j:indices(i))
    {
        const size_t s0=i*nn+j;
        if (sf->pairs[s0].rep>=0) continue;
        sf->pairs[s0]={int(s0),dcmplx(1.0),false,false,1};
        bool dead=false;
        std::vector<size_t> members{s0};
        for (const auto& m : sf->maps)
        {
            unsigned x=m.to[i], y=m.to[j];
            const int sg=int(m.sgn[i])*int(m.sgn[j]);
            const ivec3_t d(m.L[j].x-m.L[i].x, m.L[j].y-m.L[i].y, m.L[j].z-m.L[i].z);
            // The edge factor zeta = sigma e^{2πi k.(L_j-L_i)} (§6b/T3.4): D^k_{i'j'} = zeta D^k_ij.
            const dcmplx zeta = kZero ? dcmplx(double(sg))
                                      : double(sg)*std::polar(1.0, twoPi*(kFrac.x*d.x+kFrac.y*d.y+kFrac.z*d.z));
            bool fl=false;
            if (x>y) { std::swap(x,y); fl=true; }
            const size_t s1=size_t(x)*nn+y;
            if (s1==s0)
            {
                // SELF-EDGES.  Non-flip: D_ij = zeta D_ij, so zeta != 1 kills the pair (the Γ sigma=-1
                // rule generalized); zeta == 1 folds its offsets.  Flip: the constraint is
                // conj(D_ij) = zeta D_ij -- a PHASE pin, not deadness, except at Γ where D is real
                // (then zeta=-1 does kill).  At k != Γ flip self-edges are conservatively SKIPPED
                // (no offset folding under them -- folding merely reduced, never wrong).
                if (!fl)
                {
                    if (std::abs(zeta-dcmplx(1.0))>1e-9) dead=true;
                    else sf->stab[s0].push_back({m.W,d,fl});
                }
                else if (kZero)
                {
                    if      (sg<0) dead=true;                           // Γ, real D: conj==id, zeta=-1 => D=0
                    else           sf->stab[s0].push_back({m.W,d,fl});
                }
            }
            else if (sf->pairs[s1].rep<0)
            {
                sf->pairs[s1]={int(s0),zeta,fl,false,1};
                members.push_back(s1);
            }
            else if (sf->pairs[s1].flip==fl)
            {
                // Two same-flavour edges to one image must agree; disagreement forces D = 0 (dead).
                if (std::abs(sf->pairs[s1].zeta-zeta)>1e-9) dead=true;
            }
            else if (kZero && std::abs(sf->pairs[s1].zeta-zeta)>1e-9) dead=true;
            // (k != Γ, flip vs non-flip edges to the same image: a phase pin on D, never deadness.)
        }
        if (i==j)                                                       // diagonal Hermitian twin: n ~ -n
        {
            const size_t k0=sf->stab[s0].size();
            for (size_t e=0;e<k0;e++)
            {   StabEntry t=sf->stab[s0][e]; t.neg=!t.neg; sf->stab[s0].push_back(t); }
        }
        sf->pairs[s0].pairMult=unsigned(members.size());
        if (dead) for (size_t s : members) sf->pairs[s].dead=true;
    }
    // Offset fold per representative pair: the first-ENUMERATED member of each within-pair orbit is its
    // rep (deterministic -- build, replay and the on-the-fly path share the ForImageOffsets order).
    sf->offMult.assign(nn*nn,{});
    for (auto i:indices()) for (auto j:indices(i))
    {
        const size_t s0=i*nn+j;
        const PairEdge& pe=sf->pairs[s0];
        if (pe.dead || pe.rep!=int(s0)) continue;
        auto& mm=sf->offMult[s0];
        const auto& st=sf->stab[s0];
        ForImageOffsets(i,j,A,[&](const ivec3_t& nOff, const rvec3_t&)
        {
            if (mm.count(OffKey(nOff))) return;                         // folded into an earlier orbit
            std::vector<ivec3_t> orb{nOff};
            for (const auto& e : st)
            {
                ivec3_t img=IntApply(e.W,nOff);
                img=ivec3_t(img.x+e.d.x, img.y+e.d.y, img.z+e.d.z);
                if (e.neg) img=ivec3_t(-img.x,-img.y,-img.z);
                bool seen=false;
                for (const auto& o : orb) if (o.x==img.x && o.y==img.y && o.z==img.z) { seen=true; break; }
                if (!seen) orb.push_back(img);
            }
            mm[OffKey(nOff)]=unsigned(orb.size());
            for (size_t k=1;k<orb.size();k++) mm.emplace(OffKey(orb[k]),0u);
        });
    }
    return std::shared_ptr<const StreamFold>(std::move(sf));
}

std::vector<dcmplx> Collocation::FoldProjectedD(const chmat_t& D, const StreamFold* sf) const
{
    if (!sf) return {};
    const size_t nn=size();
    std::vector<dcmplx> Dp(nn*nn, dcmplx(0.0));
    for (auto i:indices()) for (auto j:indices(i))
    {
        const PairEdge& pe=sf->pairs[i*nn+j];
        if (pe.dead) continue;
        const dcmplx d(D(i,j));
        Dp[size_t(pe.rep)] += std::conj(pe.zeta)*(pe.flip ? std::conj(d) : d);
    }
    for (auto i:indices()) for (auto j:indices(i))
    {
        const size_t s=i*nn+j;
        const PairEdge& pe=sf->pairs[s];
        if (pe.dead || pe.rep!=int(s) || pe.pairMult<2) continue;
        Dp[s]/=double(pe.pairMult);
    }
    return Dp;
}

std::vector<double> Collocation::FoldScreenMax(const chmat_t& scr, const StreamFold* sf) const
{
    if (!sf) return {};
    const size_t nn=size();
    std::vector<double> m(nn*nn, 0.0);
    for (auto i:indices()) for (auto j:indices(i))
    {
        const PairEdge& pe=sf->pairs[i*nn+j];
        if (pe.dead) continue;
        double& dst=m[size_t(pe.rep)];
        dst=NanMax(dst, std::abs(dcmplx(scr(i,j))));   // std::max dropped a NaN member and screened the orbit on the others
    }
    for (double& x : m) x=ScreenMagnitude(x);
    return m;
}

void Collocation::ReportPairFold(const StreamFold* sf) const
{
    if (itsFoldReported) return;
    itsFoldReported=true;
    const size_t nn=size();
    size_t nPairs=0, nRepPairs=0;
    for (auto i:indices()) for (auto j:indices(i))
    {
        nPairs++;
        if (!sf || (!sf->pairs[i*nn+j].dead && sf->pairs[i*nn+j].rep==int(i*nn+j))) nRepPairs++;
    }
    qchem::BasisSet::EmitFold("collocation pair terms (T3)", sf ? sf->maps.size() : 0,
                            nPairs, nRepPairs,
                            sf ? std::string() : std::string("free/multi-k run, or GPW_STREAM_FOLD=0"));
}

std::vector<rvec_t> Collocation::CollocateDensity(const chmat_t& D, const cellphase_t& phase, const UnitCell& A,
                                     const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                     const LatticeScreener& screener,
                                     double relFieldSharp, const StreamFold* fold) const
{
    return CollocateDensityFolded({{&D,&phase}}, A, N_L, ecut_L, screener, relFieldSharp, fold);
}

bool Collocation::CollocateCensusOn() {return qchem::Diagnostics::Enabled("collocate_census");}

size_t Collocation::CensusHash(size_t h, double v)
{
    unsigned long long b=0; std::memcpy(&b,&v,sizeof(b));
    for (int k=0;k<8;k++) { h^=size_t((b>>(8*k))&0xff); h*=1099511628211ull; }
    return h;
}

void Collocation::CensusTask(LevelCensus& cc, size_t i0, size_t j0, const rvec3_t& Roff, const UnitCell& A,
                const std::vector<ivec3_t>& N_L, const LevelRoute& route, size_t L, double eps) const
{
    auto lTot=[&](size_t f){ const Polarization& q=pols[f]; return int(q.n+q.l+q.m); };
    const int lp=lTot(i0)+lTot(j0);
    const rvec_t ei=radials[i0]->GetExponents(), ej=radials[j0]->GetExponents();
    const rvec3_t Ri=radials[i0]->GetCenter(), Rj=radials[j0]->GetCenter()+Roff;
    const bool contracted=IsContracted(i0,j0);
    std::lock_guard<std::mutex> lock(cc.m);
    auto one=[&](double ai, double aj, size_t Lw, bool prim)
    {
        const BoxGeom g = prim ? MakeBoxGeomFor(ai,Ri,aj,Rj,A,N_L[L],eps) : MakeBoxGeom(i0,j0,Roff,A,N_L[L],eps);
        if (!g.live) return;
        cc.contractionRouted[L].cubes++; cc.contractionRouted[L].points+=BoxPoints(g); cc.lpCubes[lp]++;
        const BoxGeom gw = prim ? MakeBoxGeomFor(ai,Ri,aj,Rj,A,N_L[Lw],eps) : g;
        size_t h=1469598103934665603ull;
        for (double v : {Ri.x,Ri.y,Ri.z,Rj.x,Rj.y,Rj.z,ai,aj}) h=CensusHash(h,v);
        auto [it,fresh]=cc.setKeys.try_emplace(h,lp);
        if (!fresh) it->second=std::max(it->second,lp);
        if (fresh) cc.setBox[h]={Lw,BoxPoints(gw)};
        // TRANSLATION-FREE and SWAP-FREE key: a lattice translation of a product is the same cube on the periodic raster, and the
        // swapped pair is its translate.  Key = (home centre, exponent) of each side and the separation, ordered.
        const rvec3_t Rih=radials[i0]->GetCenter(), Rjh=radials[j0]->GetCenter(), d=Rj-Ri;
        size_t h1=1469598103934665603ull, h2=1469598103934665603ull;
        for (double v : {Rih.x,Rih.y,Rih.z,ai,Rjh.x,Rjh.y,Rjh.z,aj, d.x,d.y,d.z}) h1=CensusHash(h1,v);
        for (double v : {Rjh.x,Rjh.y,Rjh.z,aj,Rih.x,Rih.y,Rih.z,ai,-d.x,-d.y,-d.z}) h2=CensusHash(h2,v);
        auto [tw,tfresh]=cc.twinKeys.try_emplace(std::min(h1,h2),lp);
        if (!tfresh) tw->second=std::max(tw->second,lp);
    };
    if (contracted) { for (double ai : ei) for (double aj : ej) one(ai,aj,PrimitivePairLevel(route,L,ai,aj,lp),true); }
    else
    {
        double aMinI=ei[0]; for (double e:ei) aMinI=std::min(aMinI,e);
        double aMinJ=ej[0]; for (double e:ej) aMinJ=std::min(aMinJ,e);
        one(aMinI,aMinJ,L,false);
    }
}

void Collocation::ReportGatherCensus(const LevelCensus& cc, const std::vector<ivec3_t>& N_L, const char* key) const
{
    size_t c=0; double p=0.0;
    std::cout<<"[collocate census] "<<key<<": cubes walked finer than their own level "<<cc.finerThanOwn<<";";
    qchem::report::json j;
    for (size_t l=0;l<cc.walked.size();l++)
    {
        c+=cc.walked[l].cubes; p+=cc.walked[l].points;
        j["cubesByLevel"].push_back((long)cc.walked[l].cubes); j["pointsByLevel"].push_back(cc.walked[l].points);
        if (cc.walked[l].cubes) std::cout<<"  L"<<l<<"("<<N_L[l].x<<"x"<<N_L[l].y<<"x"<<N_L[l].z<<") "<<cc.walked[l].cubes<<" cubes "<<cc.walked[l].points<<" pts";
    }
    std::cout<<"  | total "<<c<<" cubes, "<<p<<" box points"<<std::endl;
    j["finerThanOwn"]=(long)cc.finerThanOwn; j["cubes"]=(long)c; j["boxPoints"]=p;
    if (qchem::report::Depth()>0) qchem::report::Set(key, j);
}

void Collocation::ReportCollocationCensus(LevelCensus& cc, const std::vector<ivec3_t>& N_L) const
{
    for (const auto& [h,lp] : cc.setKeys) { cc.lpSetCubes[lp]++; const auto& [Lw,pts]=cc.setBox.at(h); cc.setPairs[Lw].cubes++; cc.setPairs[Lw].points+=pts; }
    auto line=[&](const char* what, const std::vector<LevelCensus::Bin>& b)
    {
        size_t c=0; double p=0.0;
        std::cout<<"[collocate census] "<<what<<":";
        for (size_t l=0;l<b.size();l++)
        {
            c+=b[l].cubes; p+=b[l].points;
            if (b[l].cubes) std::cout<<"  L"<<l<<"("<<N_L[l].x<<"x"<<N_L[l].y<<"x"<<N_L[l].z<<") "<<b[l].cubes<<" cubes "<<b[l].points<<" pts";
        }
        std::cout<<"  | total "<<c<<" cubes, "<<p<<" box points, "<<(c ? p/double(c) : 0.0)<<" pts/cube"<<std::endl;
        qchem::report::json j; j["cubes"]=(long)c; j["boxPoints"]=p;
        for (size_t l=0;l<b.size();l++) { j["cubesByLevel"].push_back((long)b[l].cubes); j["pointsByLevel"].push_back(b[l].points); }
        return j;
    };
    std::cout<<"[collocate census] tasks "<<cc.tasks<<", screened dead "<<cc.dead<<", reference-walk fallbacks "<<cc.walks
             <<", cubes walked finer than their own level "<<cc.finerThanOwn<<std::endl;
    qchem::report::json s;
    s["tasks"]=(long)cc.tasks; s["dead"]=(long)cc.dead; s["walks"]=(long)cc.walks; s["finerThanOwn"]=(long)cc.finerThanOwn;
    s["walked"]      =line("cubes as walked", cc.walked);
    s["contractionRouted"] =line("same cubes at their LMultiplet pair's level (the routing before 2026-12-07)", cc.contractionRouted);
    s["setPairCubes"]=line("distinct set-pair cubes (CP2K's task), walked level", cc.setPairs);
    auto lph=[&](const char* what, const std::map<int,size_t>& h)
    {
        std::cout<<"[collocate census] "<<what<<" by lp:";
        qchem::report::json j;
        for (const auto& [lp,n] : h) { std::cout<<"  "<<lp<<":"<<n; j[std::to_string(lp)]=(long)n; }
        std::cout<<std::endl; return j;
    };
    s["lpCubes"]=lph("cubes", cc.lpCubes);
    s["lpSetCubes"]=lph("set-pair cubes (max lp of the set)", cc.lpSetCubes);
    std::map<int,size_t> lpTwin; for (const auto& [h,lp] : cc.twinKeys) lpTwin[lp]++;
    s["lpTwinMergedCubes"]=lph("set-pair cubes, Hermitian twins merged (CP2K's symmetric neighbour list)", lpTwin);
    if (qchem::report::Depth()>0) qchem::report::Set("collocateCensus", s);
}

std::vector<rvec_t> Collocation::CollocateDensityFolded(const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms, const UnitCell& A,
                                           const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                           const LatticeScreener& screener,
                                           double relFieldSharp, const StreamFold* fold) const
{
    if (terms.empty()) throw std::logic_error("CollocateDensityFolded: no density to collocate");
    const size_t K=N_L.size();
    assert(K>0 && ecut_L.size()==K);
    // THE SUPERSET INVARIANT (see BoxTasks): the task list is screened once at kDensityEps, and a
    // screener may only RAISE a term's tolerance from there -- which can remove tasks, never add one.
    // A screener with a lower floor would want boxes the list never enumerated.
    assert(screener.Floor()>=kDensityEps() && "the box task list is a superset only at or above its floor");
    // THE per-iteration cost bucket (doc/GPWPlan1.md "fast-recompute campaign"): every SCF step
    // evaluates every (LMultiplet pair, offset) task live -- there is no value cache any more (plan step 7).
    // The TASK LIST build nested inside charges its own setup bucket, so this one reads as the pure
    // per-iteration scatter.
    qchem::report::Timed timer("scf: collocate density (pair scatter)");
    ReportPairFold(fold);
    std::vector<rvec_t> rho(K);
    for (size_t l=0; l<K; l++) rho[l]=rvec_t(size_t(N_L[l].x)*N_L[l].y*N_L[l].z, 0.0);
    // Hermitian fold: the (j,i,-R) term contributes the SAME (idx, value, weight) as (i,j,R) -- the product
    // field is the lattice-translated twin and D_ji e^{-ik(-R)} = conj(D_ij e^{-ikR}) -- so loop j>=i and
    // double the off-diagonal weight (a 2x saving over the full n^2 loop, exact).
    const size_t nn=size();
    const StreamFold* sf=fold;                              // T3 route (b): reduced scatter (§6b), null = full
    // T3.5: the reduced scatter reads the ORBIT-PROJECTED D at each representative, never the
    // representative's own element -- see FoldProjectedD.  O(n^2) per call beside an O(pairs x points)
    // scatter, and it is what makes the folded density equal the unfolded imposed one for ANY iterate.
    std::vector<std::vector<dcmplx>> Dsym;                  // per term
    for (const auto& t : terms) Dsym.push_back(FoldProjectedD(*t.first, sf));
    const size_t nT=terms.size();
    const std::vector<LMultipletPairTasks>& tl=BoxTasks(A);
    // Each term's conjugated phase, tabulated once on the task list's offset box (PhaseTable): the walk below asks it per task.
    ivec3_t nLo{0,0,0}, nHi{-1,-1,-1}; bool anyTask=false;
    for (const LMultipletPairTasks& spt : tl) for (const BoxTask& task : spt.tasks) Cover(nLo, nHi, task.n, anyTask);
    std::vector<PhaseTable> phT; phT.reserve(nT);
    for (const auto& t : terms) phT.emplace_back(*t.second, nLo, nHi, true);
    // THE LMultiplet-BLOCKED SCATTER -- now the ONLY route.  Every component pair of ONE LMultiplet pair shares
    // its box walk: offsets, level, geometry, ellipsoid pre-screen and wrap are all LMultiplet properties.
    //
    // THE D-AWARE BOX, resolved across the LMultiplet pair (the design decision, doc/GPWPlan1.md "Round 4"):
    // per component pair the tolerance is still eps/|c_ij| (its own |D| weight), but ONE box must serve
    // the whole LMultiplet pair, so the box is sized from the UNION -- the TIGHTEST eps present, i.e. the
    // LARGEST box -- and each component pair then applies its OWN |val| < eps_ij magnitude screen.  That
    // only ever ADDS sub-eps terms and never drops one, so it keeps the no-cut discipline; the price is
    // that one large-|D| component makes its siblings pay the bigger box.  (Terms a per-component box
    // would have killed WHOLE via the prefactor early-out are instead killed point-by-point -- same
    // result, a little more work.)
    const std::vector<LMultiplet>& lMultiplets=LMultiplets();
    std::vector<std::pair<size_t,size_t>> sprs;
    for (size_t a=0;a<lMultiplets.size();a++) for (size_t b=a;b<lMultiplets.size();b++) sprs.push_back({a,b});
    const bool census=CollocateCensusOn();
    LevelCensus cc(K);                                         // diagnostic only (collocate_census)
    const LevelRoute route{&ecut_L, 0.0, 0.0, relFieldSharp, nullptr}; // each primitive pair on its own level (PrimitivePairLevel)
    // THE SET-PAIR SCATTER (lane S 2026-12-08, ExponentSet note step S3; CP2K's set-pair task list).  The unit of work is a GROUP of
    // LMultiplet pairs sharing one pair of ExponentSets (\c SetPairTaskGroups): the same box tasks, the same contraction-pair level, the
    // same primitive pairs.  Per task each member is screened exactly as a lone LMultiplet pair was (its D weights, its plan, its kept
    // component pairs); then ONE cube per primitive pair carries every member, its polynomial the members' weighted polynomials
    // summed (\c AddMemberPoly, each times its g_ip g_jp) on the BARE product Gaussian.  Its box is sized at the TIGHTEST member
    // tolerance: the union rule this loop already applied across one LMultiplet pair's component pairs, extended to the set (a member with
    // a large |D| makes its set-siblings pay its box; that only ADDS sub-eps terms, never drops one).  A member the separable kernel
    // cannot take (l_p >= kMaxPoly, or the reference-walk route) still walks alone at its own tolerance.
    struct ScatterMember   // one LMultiplet pair of the group, as the per-LMultiplet-pair scatter prepared it
    {
        const LMultiplet* si=nullptr; const LMultiplet* sj=nullptr;
        size_t sp=0, nIs=0, nJs=0;
        std::vector<size_t> want;                                   // encoded i*nn+j
        rmat_t cij, cw;                                             // the screening weight and its scatter-weight twin (see below)
        std::vector<double> wd;                                     // this task's kept weights, row-major nIs x nJs (the cube's input)
        int lp=0; bool cube=false, active=false;
        rvec_t gi, gj;                                              // the two radials' (normalization-folded) contraction coefficients
    };
    const SetPairGroups& spg=SetPairTaskGroups(A);
    const std::optional<CP2KList> cp2kList = CP2KTaskListOn() ? std::optional<CP2KList>(CP2KList{CP2KTaskListRadii(), itsPGTol.cp2kTaskList.epsRhoRspace})
                                                               : std::nullopt;
    const CP2KList* cp2k = cp2kList ? &*cp2kList : nullptr;   // CP2K's task list (GPWTolerances::CP2KTaskList), else qchem's
    auto scatterGroup=[&](size_t g, size_t t0, size_t t1, std::vector<rvec_t>& dst)   // the group's box tasks [t0, t1)
    {
        const std::vector<size_t>& mem=spg.members[g];
        std::vector<ScatterMember> M(mem.size());
        size_t L=0, m0=mem.size();
        for (size_t k=0;k<mem.size();k++)
        {
            ScatterMember& m=M[k];
            m.sp=mem[k];
            m.si=&lMultiplets[sprs[m.sp].first]; m.sj=&lMultiplets[sprs[m.sp].second];
            const LMultiplet& si=*m.si; const LMultiplet& sj=*m.sj;
            // The component pairs of this LMultiplet pair with a live D and (under a fold) a representative edge.
            for (size_t i=si.begin;i<si.end;i++)
                for (size_t j=std::max(i,sj.begin);j<sj.end;j++)
                {
                    if (sf) { const PairEdge& pe=sf->pairs[i*nn+j];
                              if (pe.dead || pe.rep!=int(i*nn+j)) continue; }
                    bool live=false;                                // a pair any term carries
                    for (size_t t=0;t<nT && !live;t++) live=(sf ? Dsym[t][i*nn+j] : dcmplx((*terms[t].first)(i,j)))!=dcmplx(0.0);
                    if (!live) continue;
                    m.want.push_back(i*nn+j);
                }
            if (m.want.empty()) continue;
            // The level is an LMultiplet-pair property (PairLevel reads the shared radial's MaxExponent), and so a SET-pair property: the
            // members share their exponents.
            const size_t Lm=PairLevel(si.begin,sj.begin,ecut_L,0.0,0.0,relFieldSharp);
#ifndef NDEBUG
            for (size_t key : m.want)
                assert(Lm==PairLevel(key/nn,key%nn,ecut_L,0.0,0.0,relFieldSharp)
                       && "the pair->level assignment must be an LMultiplet-pair property");
#endif
            if (m0==mem.size()) { m0=k; L=Lm; }
            else if (Lm!=L) throw std::logic_error("CollocateDensity: two LMultiplet pairs of one set pair route to different levels");
            m.nIs=si.end-si.begin; m.nJs=sj.end-sj.begin;
            m.cij=rmat_t(m.nIs,m.nJs,0.0); m.cw=rmat_t(m.nIs,m.nJs,0.0);
            m.wd.assign(m.nIs*m.nJs,0.0);
            int li=0, lj=0;
            for (size_t a=0;a<m.nIs;a++) li=std::max(li, pols[si.begin+a].GetTotalL());
            for (size_t b=0;b<m.nJs;b++) lj=std::max(lj, pols[sj.begin+b].GetTotalL());
            m.lp=li+lj;
            m.cube=UseContractCube() && m.lp<kMaxPoly;
            m.gi=radials[si.begin]->GetCoeffs(); m.gj=radials[sj.begin]->GetCoeffs();
        }
        if (m0==mem.size()) return;
        // The shared geometry: any member's radials stand for the set pair's (same centres, same exponents).
        const size_t i0=M[m0].si->begin, j0=M[m0].sj->begin;
        const rvec_t ei=radials[i0]->GetExponents(), ej=radials[j0]->GetExponents();
        const rvec3_t Ri=radials[i0]->GetCenter(), Rj0=radials[j0]->GetCenter();
        std::vector<size_t> here, iaHere, jbHere;                   // a walking member's kept pairs (see the walk below)
        std::vector<double> cwHere;
        std::vector<dcmplx> phs(nT);                                // each term's offset phase at the task, filled per task
        ScreenPlan plan;
        const size_t sA = cp2k ? cp2k->R.setOfLMultiplet[sprs[mem[m0]].first]  : 0;   // CP2K's set radii (its task list only)
        const size_t sB = cp2k ? cp2k->R.setOfLMultiplet[sprs[mem[m0]].second] : 0;
        const std::vector<BoxTask>& tasks=tl[mem[m0]].tasks;       // every member's (SetPairTaskGroups checked it)
        for (size_t it=t0; it<std::min(t1, tasks.size()); it++)    // the hoisted geometry (see BoxTasks)
        {
            const BoxTask& task=tasks[it];
            const ivec3_t& n=task.n; const rvec3_t& Roff=task.Roff;
            const double pf=task.pf;                                 // screen (1), shared by the set pair
            // ONE phase query per TASK: the offset phase is a property of n (bit-identical to asking per component pair).
            for (size_t t=0;t<nT;t++) phs[t]=phT[t](n);
            double epsSet=0.0; int lpSet=0; bool anyCube=false;
            for (ScatterMember& m : M)
            {
                m.active=false;
                if (m.want.empty()) continue;
                const LMultiplet& si=*m.si; const LMultiplet& sj=*m.sj;
                m.cij.reset(); m.cw.reset();
                for (size_t key : m.want)
                {
                    const size_t i=key/nn, j=key%nn;
                    double wm=1.0;
                    if (sf)
                    {
                        const auto& mm=sf->offMult[key];
                        const auto it=mm.find(OffKey(n));
                        assert(it!=mm.end());
                        if (it==mm.end() || it->second==0) continue;    // member offset: its rep carries it
                        wm=double(sf->pairs[key].pairMult)*double(it->second);
                    }
                    double c=0.0;                                       // P_ij(R): the blocks' coefficients summed
                    for (size_t t=0;t<nT;t++)
                    {
                        const dcmplx Dij = sf ? Dsym[t][key] : dcmplx((*terms[t].first)(i,j));   // T3.5: the orbit-projected D
                        c+=((i==j)?1.0:2.0)*std::real(Dij*phs[t]);
                    }
                    // MEMBER rule: the SCREEN sees |c|, never |c*wm|, so the reduced box matches every orbit member's.  The scatter
                    // still gets c*wm.  (c==0 leaves the slot at 0 = "absent", which is what every screener reads it as.)
                    m.cij(i-si.begin, j-sj.begin)=c;
                    m.cw (i-si.begin, j-sj.begin)=c*wm;
                }
                // ⇦ THE SEAM (doc/OldPlans/ScreeningPlan.md).  Which tolerance sizes this box, and which terms ride it, is the
                // screener's business -- including the UNION rule.  The walk below does not know which rule answered.  CP2K's task list
                // consults no screener: every component rides, and the cubes below are sized from geometry alone.
                if (!cp2k) screener.Screen(n,pf,m.cij,plan);
                const bool dead = !cp2k && plan.Dead();
                if (census) { std::lock_guard<std::mutex> lk(cc.m); cc.tasks++; if (dead) cc.dead++; }
                if (dead) continue;
                const double epsUnion = cp2k ? cp2k->epsRho : plan.Tolerance();
                auto keeps=[&](size_t a, size_t b){ return cp2k ? true : plan.Keeps(a,b); };
                if (census) CensusTask(cc,si.begin,sj.begin,Roff,A,N_L,route,L,epsUnion);
                if (m.cube)
                {
                    // THE SEPARABLE-CONTRACTION ROUTE (doc/CollocationRewritePlan.md step 5): the member's kept weights ride the
                    // set-pair cube below.  No per-component |v|<eps_ij screen: the box is sized by the union, so that test never
                    // shrank the walk, it only declined to accumulate a value already computed (plan step 3).
                    std::fill(m.wd.begin(), m.wd.end(), 0.0);
                    bool kept=false;
                    for (size_t key : m.want)
                    {
                        const size_t a=key/nn-si.begin, b=key%nn-sj.begin;
                        if (!keeps(a,b)) continue;
                        m.wd[a*m.nJs+b]=m.cw(a,b); kept=true;
                    }
                    assert(kept && "a live plan must keep at least one term");
                    if (!kept) continue;
                    m.active=true;
                    epsSet = anyCube ? std::min(epsSet,epsUnion) : epsUnion;
                    lpSet=std::max(lpSet,m.lp); anyCube=true;
                    continue;
                }
                // THE REFERENCE WALK, this member alone at its own tolerance (l_p beyond the tensor extent, or the walk route).
                // ⛔ NO PER-COMPONENT |v| SCREEN (2026-08-27, plan step 7): dropping it is what makes the walk and the contracted cube
                // truncate IDENTICALLY, which keeps collocate/integrate an EXACT ADJOINT on either route; a component pair's own
                // tolerance survives ONLY inside the screener, as the input to the union (doc/OldPlans/ScreeningPlan.md).
                if (census) { std::lock_guard<std::mutex> lk(cc.m); cc.walks++; }
                here.clear(); cwHere.clear(); iaHere.clear(); jbHere.clear();
                for (size_t key : m.want)
                {
                    const size_t a=key/nn-si.begin, b=key%nn-sj.begin;
                    if (!keeps(a,b)) continue;
                    here.push_back(key); cwHere.push_back(m.cw(a,b));
                    iaHere.push_back(a); jbHere.push_back(b);
                }
                assert(!here.empty() && "a live plan must keep at least one term");
                ForPrimitivePairBoxes<false>(si.begin,m.nIs,sj.begin,m.nJs,Roff,A,N_L,route,L,epsUnion,
                                [&](size_t Lp, size_t idx, const double* fI, const double* fJ)
                {
                    rvec_t& rp=dst[Lp];
                    for (size_t k=0;k<here.size();k++) rp[idx]+=cwHere[k]*fI[iaHere[k]]*fJ[jbHere[k]];
                }, census ? &cc : nullptr);
            }
            if (!anyCube) continue;
            // THE SET-PAIR CUBES: one per primitive pair, on its OWN level (PrimitivePairLevel), every active member summed in.
            const int setDeg=PairDegree(M[m0].si->begin, M[m0].sj->begin);   // a set-pair property (RoutingDegrees)
            const rvec3_t Rj=Rj0+Roff;
            const double dAB=norm(Ri-Rj);
            for (size_t ip=0;ip<ei.size();ip++)
                for (size_t jp=0;jp<ej.size();jp++)
                {
                    const size_t Lp=PrimitivePairLevel(route, L, ei[ip], ej[jp], setDeg);
                    BoxGeom bg;
                    if (cp2k)   // CP2K: the pair if its primitives' radii reach (task_list_inner_loop), the cube at EPS_RHO (compute_pgf_properties)
                    {
                        if (cp2k->R.rpgf[sA][ip]+cp2k->R.rpgf[sB][jp]<dAB) continue;
                        bg=CP2KPairBox(*cp2k, sA, sB, ei[ip], Ri, ej[jp], Rj, A, N_L[Lp]);
                    }
                    else bg=MakeBoxGeomFor(ei[ip], Ri, ej[jp], Rj, A, N_L[Lp], epsSet);
                    if (!bg.live) continue;
                    PairPoly q=PrimPairGaussian(ei[ip], Ri, ej[jp], Rj, lpSet);
                    for (const ScatterMember& m : M)
                        if (m.active) AddMemberPoly(q, m.si->begin, m.nIs, m.sj->begin, m.nJs, m.wd.data(), m.gi[ip]*m.gj[jp]);
                    ContractCube(bg, q, N_L[Lp], dst[Lp]);
                    if (census)   // the level its own exponent asks for, by the rule itself (not PrimitivePairLevel)
                        cc.Walked(Lp, ecut_L[Lp]>ecut_L[RouteLevel(route, ei[ip]+ej[jp], setDeg)], BoxPoints(bg));
                }
        }
    };
    // THE FIXED PARTITION (lane S 2026-12-19, OpenWork §4 G9; it replaces the per-thread round-robin of whole set-pair groups, which
    // the census found serialising on LiCoO2 k222: a few groups, one dominant, ~4 of 12 cores).  The work unit is a CHUNK of one
    // group's box tasks (at most kScatterTasksPerUnit), the units listed in the groups' longest-first order; unit u goes to accumulator
    // BIN u % kScatterBins, a bin runs its units in list order on ONE thread (bins are handed to threads dynamically), and the bins
    // are folded into rho in INDEX order.  Neither the units nor the bins depend on the thread count, so rho is BIT-IDENTICAL at any
    // thread count, the serial run included (it walks the same bins); the price was one roundoff move against the old serial order.
    // (History: until 2026-10-30 a dynamic schedule folded per-thread accumulators in arrival order, a run-to-run change at a fixed
    // thread count; then a fixed round-robin of whole groups per thread, deterministic per count but not across counts.)
    const std::vector<ScatterUnit> units=ScatterUnits(spg, tl);
    const size_t nbin=std::min(kScatterBins, units.size());
    std::vector<std::vector<rvec_t>> bins(nbin, std::vector<rvec_t>(K));
    auto runBin=[&](size_t c)
    {
        std::vector<rvec_t>& mine=bins[c];
        for (size_t l=0;l<K;l++) mine[l]=rvec_t(rho[l].size(),0.0);
        for (size_t u=c;u<units.size();u+=nbin) scatterGroup(units[u].group, units[u].t0, units[u].t1, mine);
    };
    RunBins(nbin, runBin);
    if (census) ReportCollocationCensus(cc,N_L);
    for (size_t c=0;c<nbin;c++)
        for (size_t l=0;l<K;l++)
            for (size_t g=0, m=rho[l].size(); g<m; g++) rho[l][g]+=bins[c][l][g];
    return rho;
}

std::vector<Collocation::ScatterUnit> Collocation::ScatterUnits(const SetPairGroups& spg, const std::vector<LMultipletPairTasks>& tl)
{
    std::vector<ScatterUnit> u;
    for (size_t g : spg.order)                                    // longest first, so the round-robin bins get one of each size class
    {
        const size_t nt=tl[spg.members[g].front()].tasks.size();
        for (size_t t0=0; t0<nt; t0+=kScatterTasksPerUnit) u.push_back({g, t0, std::min(nt, t0+kScatterTasksPerUnit)});
    }
    return u;
}

template <class F> void Collocation::RunBins(size_t n, F&& f)
{
#ifdef QCHEM_OPENMP
    if (const int nthreads=PairThreads(); nthreads>1 && n>1)
    {
        std::exception_ptr firstEx;
        #pragma omp parallel for schedule(dynamic,1) num_threads(nthreads)
        for (size_t c=0;c<n;c++)
        {
            try { f(c); }
            catch (...)
            {
                #pragma omp critical (gpw_pair_throw)
                if (!firstEx) firstEx=std::current_exception();
            }
        }
        if (firstEx) std::rethrow_exception(firstEx);
        return;
    }
#endif
    for (size_t c=0;c<n;c++) f(c);
}

void Collocation::Cover(ivec3_t& lo, ivec3_t& hi, const ivec3_t& n, bool& any)
{
    if (!any) { lo=n; hi=n; any=true; return; }
    lo=ivec3_t(std::min(lo.x,n.x), std::min(lo.y,n.y), std::min(lo.z,n.z));
    hi=ivec3_t(std::max(hi.x,n.x), std::max(hi.y,n.y), std::max(hi.z,n.z));
}

bool Collocation::SameShape(const IntegrateMemo& m, const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
               double absRelCutoff, double relFieldSharp) const
{
    if (m.absRelCutoff!=absRelCutoff || m.relFieldSharp!=relFieldSharp
     || m.ecut_L!=ecut_L || m.N_L.size()!=N_L.size()) return false;
    for (size_t l=0;l<N_L.size();l++)
        if (m.N_L[l].x!=N_L[l].x || m.N_L[l].y!=N_L[l].y || m.N_L[l].z!=N_L[l].z) return false;
    return true;
}

bool Collocation::SameField(const std::vector<rvec_t>& a, const std::vector<rvec_t>& b)
{
    if (a.size()!=b.size()) return false;
    for (size_t l=0;l<a.size();l++)
    {
        if (a[l].size()!=b[l].size()) return false;
        for (size_t k=0, m=a[l].size(); k<m; k++) if (a[l][k]!=b[l][k]) return false;   // exact, not blaze equal
    }
    return true;
}

bool Collocation::IntegrateCensus() {static const bool b=qchem::Diagnostics::Enabled("integrate_census"); return b;}

size_t Collocation::BitHash(size_t h, double v)
{
    unsigned long long b=0; std::memcpy(&b,&v,sizeof(b));
    for (int k=0;k<8;k++) { h^=size_t((b>>(8*k))&0xff); h*=1099511628211ull; }
    return h;
}

size_t Collocation::FieldHash(const std::vector<rvec_t>& V_L)
{
    size_t h=1469598103934665603ull;
    for (const rvec_t& v : V_L) { h=BitHash(h,double(v.size())); for (double x : v) h=BitHash(h,x); }
    return h;
}

size_t Collocation::ScreenHash(const chmat_t* screenD) const
{
    if (!screenD) return 0;
    size_t h=1469598103934665603ull;
    for (size_t i=0;i<screenD->rows();i++)
        for (size_t j=i;j<screenD->columns();j++) h=BitHash(h,std::abs(dcmplx((*screenD)(i,j))));
    return h;
}

void Collocation::CensusIntegrateCall(const std::vector<rvec_t>& V_L, const chmat_t* screenD) const
{
    const size_t fh=FieldHash(V_L), sh=ScreenHash(screenD);
    std::lock_guard<std::mutex> lock(itsIntegrateMemosLock.m);   // a diagnostic, but reached from concurrent blocks too
    bool sameBoth=false, sameField=false;
    for (const auto& [f,c] : itsFieldHistory)
        if (f==fh) { sameField=true; if (c==sh) { sameBoth=true; break; } }
    qchem::report::Timed t(sameBoth  ? "census: h field REPEAT (V and screen seen)"
                         : sameField ? "census: h field REPEAT (V only -- screen widened)"
                                     : "census: h field NEW");
    itsFieldHistory.emplace_back(fh,sh);
    if (itsFieldHistory.size()>32) itsFieldHistory.erase(itsFieldHistory.begin());
}

chmat_t Collocation::IntegratePotential(const std::vector<rvec_t>& V_L, const cellphase_t& phase, const UnitCell& A,
                           const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                           const LatticeScreener& screener,
                           double absRelCutoff, const chmat_t* screenD,
                           double fieldSharpness,
                           double relFieldSharp,
                           const StaticFieldRoute* staticField,
                           const StreamFold* fold,
                           std::shared_ptr<const IntegrateMemo>* memoOut) const
{
    [[maybe_unused]] const size_t K=N_L.size();   // read only by the assert (NDEBUG)
    assert(K>0 && ecut_L.size()==K && V_L.size()==K);
    assert(screener.Floor()>=kDensityEps() && "the box task list is a superset only at or above its floor");
    const size_t nn=size();
    // The collocation's sibling per-iteration bucket -- charged ONLY on the density-rule path (the KS
    // field, once per k-block per iteration).  The STATIC sharp-field sweeps (local PP, \a staticField
    // or a kappa rule) stay uncharged on purpose: they already sit inside their own named setup buckets
    // (setup: local-PP LONG/SHORT, separable PP), and an exclusive child here would hollow those out.
    std::optional<qchem::report::Timed> timer;
    if (absRelCutoff==0.0 && !staticField)
    {
        timer.emplace("scf: integrate-back (pair gather)");
        if (IntegrateCensus()) CensusIntegrateCall(V_L, screenD);
    }
    chmat_t h(size());
    // T3 route (b) (§6b): the reduced gather runs only on the per-iteration density-rule path (the
    // static sharp-field sweeps and explicit-level calls keep their own machinery, incl. T1).  It
    // bypasses the memo like the screened calls: the reduced sweep is cheap by construction.
    const StreamFold* sf = (absRelCutoff==0.0 && !staticField) ? fold : nullptr;
    const bool memoize = (screenD==nullptr && !sf);
    // T3.5: under a fold the D-aware screen must be ORBIT-INVARIANT (every member of a pair orbit
    // truncated the same way, since one representative now stands for all of them) -- the orbit MAX of
    // the screen magnitude.  See FoldScreenMax for why this is NOT the signed FoldProjectedD.
    const std::vector<double> Dscreen = (sf && screenD) ? FoldScreenMax(*screenD, sf) : std::vector<double>{};
    // Memo hit: the per-offset reductions are already computed for this exact field -- contract phases only.
    // The lookup takes the lock and HOLDS the entry (shared_ptr), so a concurrent block's eviction cannot free it
    // mid-contraction (OOD V1.41 / doc/KAxisPlan.md P2: the k-blocks of one Fock loop share this basis).
    std::shared_ptr<const IntegrateMemo> hit;
    if (memoize)
    {
        std::lock_guard<std::mutex> lock(itsIntegrateMemosLock.m);
        for (const auto& m : itsIntegrateMemos)
            if (SameShape(*m,N_L,ecut_L,absRelCutoff,relFieldSharp) && SameField(m->V_L,V_L)) {hit=m; break;}
    }
    if (memoOut && !memoize) throw std::logic_error("IntegratePotential: a memo was asked of a screened or stream-folded gather (it keeps none)");
    if (hit && memoOut) { *memoOut=hit; return chmat_t(); }   // the trace contracts the memo itself
    if (hit)
    {
        // Contract phases only.  The phase is a k-dependent std::function (an exp per call); a pair's offsets repeat across
        // every pair, so tabulate it ONCE on the offsets' bounding box (lane A 2026-11-22: per (pair, offset) it cost ~0.6 s a
        // hit on NaF q9 k222, x7 per field).  Same phase values, same summation order: still bit-identical to recomputation.
        qchem::report::Timed replay("scf: integrate-back memo replay (phase contraction)");
        const IntegrateMemo& m=*hit;
        const PhaseTable at(phase, m.nLo, m.nHi, false);
        for (auto i:indices()) for (auto j:indices(i))
        {
            const PairB& pb=m.B[i*nn+j];
            const double w=A.GetCellVolume()/double(V_L[pb.level].size());
            dcmplx s(0.0);
            for (const auto& [n,b] : pb.nb) s+=at(n)*b;
            s*=w;
            h(i,j) = (i==j) ? dcmplx(std::real(s),0.0) : s;
        }
        return h;
    }
    // Miss: evaluate every (LMultiplet pair, offset) task live, recording B for the next caller.  There is
    // no value cache any more (plan step 7) -- the TASK LIST supplies the geometry and the contraction
    // kernel supplies the arithmetic, in both directions.
    const std::vector<LMultipletPairTasks>& tl=BoxTasks(A);
    // A miss builds into a PRIVATE memo, published (under the lock, evicting the oldest) only once complete -- so no
    // reader ever sees a half-built one, and a throw mid-sweep leaves nothing behind.  Two blocks missing on the same
    // field concurrently both build it (correct, duplicated work); the SCF's Fock loop avoids that by assembling its
    // first block alone (Blocked_WF::AssembleFock).
    std::shared_ptr<IntegrateMemo> built;
    IntegrateMemo* memo=nullptr;
    auto publish=[&]()
    {
        if (!built) return;
        bool any=false;                                  // the offsets' bounding box, for the hit's phase table
        for (const PairB& pb : built->B) for (const auto& nb : pb.nb) Cover(built->nLo, built->nHi, nb.first, any);
        std::lock_guard<std::mutex> lock(itsIntegrateMemosLock.m);
        if (itsIntegrateMemos.size()>=kMaxIntegrateMemos) itsIntegrateMemos.erase(itsIntegrateMemos.begin());
        itsIntegrateMemos.push_back(std::move(built));
    };
    if (memoize)
    {
        built=std::make_shared<IntegrateMemo>();
        memo=built.get();
        memo->N_L=N_L; memo->ecut_L=ecut_L; memo->absRelCutoff=absRelCutoff;
        memo->relFieldSharp=relFieldSharp; memo->V_L=V_L;
        memo->B.resize(nn*nn);
    }
    // The LMultiplet-BLOCKED gather -- the exact mirror of `scatterGroup`, and now the ONLY route.  It serves
    // both the per-iteration density path and the STATIC SHARP-FIELD sweeps (MakeLocalPP's kappa rule,
    // the static-field V_loc ball): every pair of an LMultiplet pair shares one box walk.  The D-aware
    // box resolves as the UNION of the component pairs' tolerances, exactly as on the density side, and
    // NEITHER side applies a per-component |v| screen on top of it -- which is what keeps collocate and
    // integrate on the SAME active set, hence exact adjoints (see the note in `scatterGroup`).
    // Each pair's h(i,j) and memo slot are written by the serial per-group FOLD below (the units only fill their own partial sums).
    const std::vector<LMultiplet>& lMultiplets=LMultiplets();
    std::vector<std::pair<size_t,size_t>> sprs;
    for (size_t a=0;a<lMultiplets.size();a++) for (size_t b=a;b<lMultiplets.size();b++) sprs.push_back({a,b});
    const LevelRoute route{&ecut_L, absRelCutoff, fieldSharpness, relFieldSharp, staticField};   // as the collocation's
    const std::vector<size_t> sizes=LevelSizes(V_L);
    const bool census=CollocateCensusOn();
    LevelCensus cc(N_L.size());                                          // diagnostic only (collocate_census)
    // THE SET-PAIR GATHER, the exact mirror of the set-pair scatter (\c SetPairTaskGroups; lane S 2026-12-08): per task each member is
    // screened as a lone LMultiplet pair was, then ONE cube per primitive pair is gathered on the BARE product Gaussian (degree = the active
    // members' highest l_p) and EVERY member reads its component pairs out of the one moment table (\c PairsFromMoments, times its
    // g_ip g_jp and the level weight), at the tightest member tolerance -- the scatter's box, so the two stay exact adjoints.  On the
    // KS path (no screenD) every member presents the same unit weight, so they share one tolerance and the box is each member's own:
    // the gather pullback's per-LMultiplet-pair jet walk (\c IntegratePotentialPullbackFolded) stays the derivative of this sum.
    struct GatherMember
    {
        const LMultiplet* si=nullptr; const LMultiplet* sj=nullptr;
        size_t nIs=0, nJs=0;
        std::vector<size_t> want, slotOf;                           // encoded i*nn+j; slot -> want index
        rmat_t cij, wmB;                                            // the screening MAGNITUDE and the fold multiplicities
        std::vector<size_t> here, iaHere, jbHere;                   // this task's kept pairs (want index, component-local slots)
        std::vector<double> wmHere, bHere;
        int lp=0; bool cube=false, active=false;
        rvec_t gi, gj;
        std::vector<std::vector<std::pair<ivec3_t,double>>> nb;     // this UNIT's memo rows per wanted pair, in task order (memo only)
        std::vector<std::vector<dcmplx>> terms;                     // this UNIT's terms phase(n) wm b per wanted pair, in task order
    };
    // One work unit's result (a box-task chunk of one group; see ScatterUnit): its members' partial sums and memo rows, folded into h
    // and the memo per group in unit order after the parallel region.
    struct GatherUnit { std::vector<GatherMember> M; size_t level=0; bool live=false; };
    const SetPairGroups& spg=SetPairTaskGroups(A);
    // CP2K's task list on the KS gather only (the scatter's twin, so the two stay adjoints); a static sharp-field sweep keeps qchem's
    const bool cp2kHere = CP2KTaskListOn() && absRelCutoff==0.0 && !staticField;
    const std::optional<CP2KList> cp2kList = cp2kHere ? std::optional<CP2KList>(CP2KList{CP2KTaskListRadii(), itsPGTol.cp2kTaskList.epsRhoRspace})
                                                      : std::nullopt;
    const CP2KList* cp2k = cp2kList ? &*cp2kList : nullptr;
    auto integrateGroup=[&](size_t g, size_t t0, size_t t1, GatherUnit& U)   // the group's box tasks [t0, t1), into U
    {
        const std::vector<size_t>& mem=spg.members[g];
        std::vector<GatherMember> M(mem.size());
        size_t l=0, m0=mem.size();
        for (size_t k=0;k<mem.size();k++)
        {
            GatherMember& m=M[k];
            m.si=&lMultiplets[sprs[mem[k]].first]; m.sj=&lMultiplets[sprs[mem[k]].second];
            const LMultiplet& si=*m.si; const LMultiplet& sj=*m.sj;
            for (size_t i=si.begin;i<si.end;i++)
                for (size_t j=std::max(i,sj.begin);j<sj.end;j++)
                {
                    if (sf) { const PairEdge& pe=sf->pairs[i*nn+j];
                              if (pe.dead || pe.rep!=int(i*nn+j)) continue; }
                    m.want.push_back(i*nn+j);
                }
            if (m.want.empty()) continue;
            // The contraction pair's level (its most compact primitives) under either rule: a set-pair property (shared exponents);
            // each primitive pair then takes its own (PrimitivePairLevel), weighted to this level (LevelWeightRatio).
            const size_t i0=m.want.front()/nn, j0=m.want.front()%nn;
            const size_t lm=ContractionPairLevel(route, i0, j0);
#ifndef NDEBUG
            for (size_t key : m.want)                            // every component pair must agree on it
                assert(lm==ContractionPairLevel(route, key/nn, key%nn) && "the pair->level assignment must be a contraction-pair property");
#endif
            if (m0==mem.size()) { m0=k; l=lm; }
            else if (lm!=l) throw std::logic_error("IntegratePotential: two LMultiplet pairs of one set pair route to different levels");
            m.nIs=si.end-si.begin; m.nJs=sj.end-sj.begin;
            m.terms.assign(m.want.size(), {});
            if (memo) m.nb.assign(m.want.size(), {});
            m.cij=rmat_t(m.nIs,m.nJs,0.0); m.wmB=rmat_t(m.nIs,m.nJs,0.0);
            m.slotOf.assign(m.nIs*m.nJs,0);
            for (size_t q=0;q<m.want.size();q++)
                m.slotOf[(m.want[q]/nn-si.begin)*m.nJs + (m.want[q]%nn-sj.begin)]=q;
            int li=0, lj=0;
            for (size_t a=0;a<m.nIs;a++) li=std::max(li, pols[si.begin+a].GetTotalL());
            for (size_t b=0;b<m.nJs;b++) lj=std::max(lj, pols[sj.begin+b].GetTotalL());
            m.lp=li+lj;
            m.cube=UseContractCube() && m.lp<kMaxPoly;
            m.gi=radials[si.begin]->GetCoeffs(); m.gj=radials[sj.begin]->GetCoeffs();
        }
        if (m0==mem.size()) return;
        const size_t i0=M[m0].si->begin, j0=M[m0].sj->begin;
        const size_t sA = cp2k ? cp2k->R.setOfLMultiplet[sprs[mem[m0]].first]  : 0;   // CP2K's set radii (its task list only)
        const size_t sB = cp2k ? cp2k->R.setOfLMultiplet[sprs[mem[m0]].second] : 0;
        const rvec_t ei=radials[i0]->GetExponents(), ej=radials[j0]->GetExponents();
        const rvec3_t Ri=radials[i0]->GetCenter(), Rj0=radials[j0]->GetCenter();
        ScreenPlan plan;
        MomentCube Mc;
        double bAll[kMaxLMultiplet*kMaxLMultiplet];
        // A member's task result: the memo row and its phase-weighted sum (each member writes only its own pairs).
        auto finish=[&](GatherMember& m, const ivec3_t& n)
        {
            for (size_t q=0;q<m.here.size();q++)
            {
                if (memo) m.nb[m.here[q]].emplace_back(n,m.bHere[q]);
                m.terms[m.here[q]].push_back(phase(n)*(m.wmHere[q]*m.bHere[q]));
            }
        };
        const std::vector<BoxTask>& gtasks=tl[mem[m0]].tasks;      // every member's (SetPairTaskGroups checked it)
        for (size_t it=t0; it<std::min(t1, gtasks.size()); it++)
        {
            const BoxTask& task=gtasks[it];
            const ivec3_t& n=task.n; const rvec3_t& Roff=task.Roff;
            const double pf=task.pf;                                 // screen (1), shared by the set pair
            double epsSet=0.0; int lpSet=0; bool anyCube=false;
            for (GatherMember& m : M)
            {
                m.active=false;
                if (m.want.empty()) continue;
                const LMultiplet& si=*m.si; const LMultiplet& sj=*m.sj;
                m.cij.reset(); m.wmB.reset();
                for (size_t k=0;k<m.want.size();k++)
                {
                    const size_t key=m.want[k], i=key/nn, j=key%nn;
                    double wm=1.0;
                    if (sf)
                    {
                        const auto& mm=sf->offMult[key];
                        const auto it=mm.find(OffKey(n));
                        assert(it!=mm.end());
                        if (it==mm.end() || it->second==0) continue;
                        wm=double(it->second);
                    }
                    // ⛔ THE SCREEN IS THE MAGNITUDE |D_ij|, NEVER Re[D conj(phase)]: this direction's term is phase(n)*b, whose size
                    // is |b| however the phase is oriented (the 2026-08-27 shifted-MP defect: Si 2x2x2 came out 4.1 Ha high).  See
                    // LatticeSum1E::IntegratePotential's note on why the two directions hand the screener DIFFERENT weights.  NO
                    // screenD = a UNIT weight, which every rule answers at its floor (the static sharp-field sweeps, the KS gather).
                    const double Dmag = screenD ? ((i==j)?1.0:2.0)
                                                * (Dscreen.empty() ? ScreenMagnitude(std::abs(dcmplx((*screenD)(i,j))))
                                                                   : Dscreen[key])
                                                : 1.0;
                    m.cij(i-si.begin, j-sj.begin)=Dmag;
                    m.wmB(i-si.begin, j-sj.begin)=wm;
                }
                // ⇦ THE SEAM, the gather's half (doc/OldPlans/ScreeningPlan.md): the collocation's policy object.  CP2K's task list
                // consults none (the scatter's twin).
                if (!cp2k) screener.Screen(n,pf,m.cij,plan);
                if (!cp2k && plan.Dead()) continue;
                const double epsUnion = cp2k ? cp2k->epsRho : plan.Tolerance();
                m.here.clear(); m.wmHere.clear(); m.iaHere.clear(); m.jbHere.clear();
                for (size_t a=0;a<m.nIs;a++)
                    for (size_t b=0;b<m.nJs;b++)
                    {
                        if (!cp2k && !plan.Keeps(a,b)) continue;
                        if (cp2k && m.wmB(a,b)==0.0) continue;   // a pair the fold gives to its representative (the screener's wm==0 rule)
                        m.here.push_back(m.slotOf[a*m.nJs+b]); m.wmHere.push_back(m.wmB(a,b));
                        m.iaHere.push_back(a); m.jbHere.push_back(b);
                    }
                if (cp2k && m.here.empty()) continue;                  // every pair of this member belongs to another's orbit (fold)
                assert(!m.here.empty() && "a live plan must keep at least one term");
                m.bHere.assign(m.here.size(),0.0);
                if (m.cube)
                {
                    m.active=true;
                    epsSet = anyCube ? std::min(epsSet,epsUnion) : epsUnion;
                    lpSet=std::max(lpSet,m.lp); anyCube=true;
                    continue;
                }
                // THE REFERENCE WALK, this member alone (no per-component |v| screen -- see the scatter).
                ForPrimitivePairBoxes<false>(si.begin,m.nIs,sj.begin,m.nJs,Roff,A,N_L,route,l,epsUnion,
                                [&](size_t Lp, size_t idx, const double* fI, const double* fJ)
                {
                    const double Vv=V_L[Lp][idx]*LevelWeightRatio(sizes, Lp, l);   // the LMultiplet pair level's weight is applied below
                    for (size_t q=0;q<m.here.size();q++) m.bHere[q]+=fI[m.iaHere[q]]*fJ[m.jbHere[q]]*Vv;
                }, census ? &cc : nullptr);
                finish(m,n);
            }
            if (!anyCube) continue;
            const int setDeg=PairDegree(i0, j0);   // a set-pair property (RoutingDegrees): the scatter's, so the two stay adjoint
            // THE GATHER, the exact transpose of the scatter (doc/CollocationRewritePlan.md step 6): the same cubes, the same tables,
            // the same chord -- both directions on the SAME kernel flag, or they stop being adjoints (Si's Etot moved 2.4e-7, step 5a).
            const rvec3_t Rj=Rj0+Roff;
            const double dAB=norm(Ri-Rj);
            for (size_t ip=0;ip<ei.size();ip++)
                for (size_t jp=0;jp<ej.size();jp++)
                {
                    const size_t Lp=PrimitivePairLevel(route, l, ei[ip], ej[jp], setDeg);
                    BoxGeom bg;
                    if (cp2k)   // the scatter's CP2K cubes, exactly
                    {
                        if (cp2k->R.rpgf[sA][ip]+cp2k->R.rpgf[sB][jp]<dAB) continue;
                        bg=CP2KPairBox(*cp2k, sA, sB, ei[ip], Ri, ej[jp], Rj, A, N_L[Lp]);
                    }
                    else bg=MakeBoxGeomFor(ei[ip], Ri, ej[jp], Rj, A, N_L[Lp], epsSet);
                    if (!bg.live) continue;
                    const double wr=LevelWeightRatio(sizes, Lp, l);
                    if (census) cc.Walked(Lp, (*route.ecut)[Lp]>(*route.ecut)[RouteLevel(route,ei[ip]+ej[jp],setDeg)], BoxPoints(bg));
                    const PairPoly q=PrimPairGaussian(ei[ip], Ri, ej[jp], Rj, lpSet);
                    GridPoly W;
                    GatherCube(bg,q,N_L[Lp],V_L[Lp],W);
                    MomentTable(bg,q,W,lpSet,Mc);
                    for (GatherMember& m : M)
                    {
                        if (!m.active) continue;
                        PairsFromMoments(Mc,q,m.si->begin,m.nIs,m.sj->begin,m.nJs,wr*m.gi[ip]*m.gj[jp],bAll);
                        for (size_t qq=0;qq<m.here.size();qq++) m.bHere[qq]+=bAll[m.iaHere[qq]*m.nJs+m.jbHere[qq]];
                    }
                }
            for (GatherMember& m : M) if (m.active) finish(m,n);
        }
        U.M=std::move(M); U.level=l; U.live=true;
    };
    // THE FIXED PARTITION (lane S 2026-12-19, OpenWork §4 G9; the scatter's twin, CollocateDensityFolded).  A unit is a chunk of one
    // group's box tasks; it writes only its own GatherUnit (its terms and memo rows), so the units may run on any thread in any
    // order.  The FOLD is serial and per group in unit (= task) order: h_ij = w * (the units' terms summed ONE BY ONE in task order),
    // the memo rows appended in task order -- exactly the whole-group walk's sum and rows, so h is bit-identical to it and to a memo
    // REPLAY (the same terms in the same order: a run where another block built the memo agrees bitwise, the ResponseKernel and
    // RealComplexTerms gates), at every thread count.
    const std::vector<ScatterUnit> units=ScatterUnits(spg, tl);
    std::vector<GatherUnit> res(units.size());
    RunBins(units.size(), [&](size_t u){ integrateGroup(units[u].group, units[u].t0, units[u].t1, res[u]); });
    for (size_t u0=0; u0<units.size(); )
    {
        size_t u1=u0; while (u1<units.size() && units[u1].group==units[u0].group) u1++;   // one group's units, in task order
        const GatherUnit* first=nullptr;
        for (size_t u=u0;u<u1;u++) if (res[u].live) { first=&res[u]; break; }
        if (first)
        {
            const double w=A.GetCellVolume()/double(V_L[first->level].size());
            for (size_t k=0;k<first->M.size();k++)
            {
                const GatherMember& m0k=first->M[k];
                for (size_t q=0;q<m0k.want.size();q++)
                {
                    dcmplx sum(0.0);
                    for (size_t u=u0;u<u1;u++) if (res[u].live) for (const dcmplx& t : res[u].M[k].terms[q]) sum+=t;
                    const size_t key=m0k.want[q], i=key/nn, j=key%nn;
                    const dcmplx sk=sum*w;
                    h(i,j) = (i==j) ? dcmplx(std::real(sk),0.0) : sk;
                    if (memo)
                    {
                        PairB& pb=memo->B[key];
                        pb.level=first->level;
                        for (size_t u=u0;u<u1;u++) if (res[u].live) for (const auto& e : res[u].M[k].nb[q]) pb.nb.push_back(e);
                    }
                }
            }
        }
        u0=u1;
    }
    // Reduced mode: fill the image pairs from their reps by the representation transform (Hermitian
    // flip = conjugate; at Γ everything is real).  Dead pairs get the projected value 0.
    auto fillImages=[&]()
    {
        if (!sf) return;
        for (auto i:indices()) for (auto j:indices(i))
        {
            const PairEdge& pe=sf->pairs[i*nn+j];
            if (pe.dead) { h(i,j)=dcmplx(0.0); continue; }
            if (pe.rep==int(i*nn+j)) continue;
            const size_t a=size_t(pe.rep)/nn, b=size_t(pe.rep)%nn;
            // h_{i'j'} = zeta h_{ab} (§6b/T3.4); a flipped edge stores the Hermitian twin slot, so it
            // takes the conjugate of the WHOLE product (at Γ zeta is ±1 and conj is the identity).
            dcmplx v = pe.zeta*dcmplx(h(a,b));
            if (pe.flip) v=std::conj(v);
            h(i,j) = (i==j) ? dcmplx(std::real(v),0.0) : v;
        }
    };
    fillImages();
    if (memoOut) *memoOut=built;
    publish();
    if (census) ReportGatherCensus(cc, N_L, staticField ? "staticGatherCensus" : "gatherCensus");
    return h;
}

double Collocation::IntegratePotentialTrace(const std::vector<rvec_t>& V_L, const PairWeights& w, const UnitCell& A,
                               const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                               const LatticeScreener& screener, double relFieldSharp, const StaticFieldRoute* staticField) const
{
    const size_t nn=size();
    if (w.NumFunctions()!=nn)
        throw std::invalid_argument("IntegratePotentialTrace: pair weights on "+std::to_string(w.NumFunctions())+" functions for "+std::to_string(nn));
    std::shared_ptr<const IntegrateMemo> m;
    (void)IntegratePotential(V_L, [](const ivec3_t&){return dcmplx(1.0);}, A, N_L, ecut_L, screener, 0.0, nullptr, 0.0, relFieldSharp,
                             staticField, nullptr, &m);
    if (!m) throw std::logic_error("IntegratePotentialTrace: the gather handed back no memo");
    ChunkWeights cw(w);
    double tr=0.0;
    for (const LMultiplet& si : LMultiplets())
        for (const LMultiplet& sj : LMultiplets())
        {
            if (sj.end<=si.begin) continue;   // the upper triangle only
            cw.Begin(si.begin, si.end-si.begin, sj.begin, sj.end-sj.begin);
            for (size_t i=si.begin;i<si.end;i++)
                for (size_t j=std::max(i,sj.begin);j<sj.end;j++)
                {
                    const PairB& pb=m->B[i*nn+j];
                    if (pb.nb.empty()) continue;
                    double s=0.0;
                    for (const auto& [n,b] : pb.nb) s+=cw.At(n, i-si.begin, j-sj.begin)*b;
                    tr+=(i==j ? 1.0 : 2.0)*(A.GetCellVolume()/double(V_L[pb.level].size()))*s;
                }
        }
    return tr;
}

void Collocation::CheckTerms(const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms, const char* who) const
{
    if (terms.empty()) throw std::invalid_argument(std::string(who)+": no density to pull back");
    for (const auto& t : terms)
        if (t.first->rows()!=size())
            throw std::invalid_argument(std::string(who)+": D is "+std::to_string(t.first->rows())+" square for "+std::to_string(size())+" functions");
}

rvec3vec_t Collocation::IntegratePotentialPullback(const std::vector<rvec_t>& V_L, const chmat_t& D, const cellphase_t& phase, const UnitCell& A,
                                      const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                      const LatticeScreener& screener, double relFieldSharp, const Structure* st,
                                      const StaticFieldRoute* staticField) const
{
    return IntegratePotentialPullbackFolded(V_L, {{&D,&phase}}, A, N_L, ecut_L, screener, relFieldSharp, st, staticField);
}

rvec3vec_t Collocation::IntegratePotentialPullbackFolded(const std::vector<rvec_t>& V_L, const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                            const UnitCell& A, const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                            const LatticeScreener& screener, double relFieldSharp, const Structure* st,
                                            const StaticFieldRoute* staticField) const
{
    CheckTerms(terms, "IntegratePotentialPullback");
    return IntegratePotentialPullback(V_L, PhasedTermWeights(terms), A, N_L, ecut_L, screener, relFieldSharp, st, staticField);
}

rvec3vec_t Collocation::IntegratePotentialPullback(const std::vector<rvec_t>& V_L, const PairWeights& wts,
                                      const UnitCell& A, const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                      const LatticeScreener& screener, double relFieldSharp, const Structure* st,
                                      const StaticFieldRoute* staticField) const
{
    const size_t K=N_L.size(), nn=size();
    if (K==0 || ecut_L.size()!=K || V_L.size()!=K)
        throw std::invalid_argument("IntegratePotentialPullback: the level fields, grids and cutoffs disagree in count");
    if (wts.NumFunctions()!=nn)
        throw std::invalid_argument("IntegratePotentialPullback: D is "+std::to_string(wts.NumFunctions())+" square for "+std::to_string(nn)+" functions");
    if (!st) throw std::invalid_argument("IntegratePotentialPullback: the pullback needs the structure (the atoms the functions sit on)");
    const std::vector<size_t> atom=itsData.ComponentSites(st, "IntegratePotentialPullback");
    size_t nSites=0; st->ForEachSite([&](int, const rvec3_t&, bool){ nSites++; });   // as ComponentSites counts them
    qchem::report::Timed timer("force: gather pullback (jet walk)");
    const std::vector<LMultipletPairTasks>& tl=BoxTasks(A);
    const std::vector<LMultiplet>& lMultiplets=LMultiplets();
    std::vector<std::pair<size_t,size_t>> sprs;   // enumerated exactly as BoxTasks and IntegratePotential do
    for (size_t a=0;a<lMultiplets.size();a++) for (size_t b=a;b<lMultiplets.size();b++) sprs.push_back({a,b});
    const LevelRoute route{&ecut_L, 0.0, 0.0, relFieldSharp, staticField};   // the gather's (PrimitivePairLevel)
    const std::vector<size_t> sizes=LevelSizes(V_L);
    const bool census=CollocateCensusOn();
    LevelCensus cc(N_L.size());                                          // diagnostic only (collocate_census)
    // An LMultiplet sits on ONE site (its functions share a centre), so an LMultiplet pair's pullback is two vectors: on si's site and on sj's.
    std::vector<size_t> lMultipletSite(lMultiplets.size());
    for (size_t s=0;s<lMultiplets.size();s++)
    {
        lMultipletSite[s]=atom[lMultiplets[s].begin];
        for (size_t f=lMultiplets[s].begin; f<lMultiplets[s].end; f++)
            if (atom[f]!=lMultipletSite[s])
                throw std::logic_error("IntegratePotentialPullback: LMultiplet "+std::to_string(s)+" spans sites "+std::to_string(lMultipletSite[s])
                                       +" and "+std::to_string(atom[f])+"; an LMultiplet's functions share one centre");
    }
    auto pullLMultiplet=[&](size_t sp, rvec3_t& Gi, rvec3_t& Gj)
    {
        const LMultiplet& si=lMultiplets[sprs[sp].first]; const LMultiplet& sj=lMultiplets[sprs[sp].second];
        const size_t nIs=si.end-si.begin, nJs=sj.end-sj.begin;
        const size_t l=ContractionPairLevel(route, si.begin, sj.begin);
        if (l>=K) throw std::invalid_argument("IntegratePotentialPullback: a pair's level is past the ladder");
        const rvec_t& V=V_L[l];
        const double  w=A.GetCellVolume()/double(V.size());
        rmat_t cij(nIs,nJs,0.0);   // the unit weight IntegratePotential presents with no screenD, on the pairs it gathers (j >= i)
        for (size_t a=0;a<nIs;a++) for (size_t b=0;b<nJs;b++) if (sj.begin+b>=si.begin+a) cij(a,b)=1.0;
        ScreenPlan plan;
        std::vector<size_t> ia, jb; std::vector<double> c, acc;
        std::vector<double> Wd(nIs*nJs);
        for (const BoxTask& task : tl[sp].tasks)
        {
            screener.Screen(task.n,task.pf,cij,plan);
            if (plan.Dead()) continue;
            ia.clear(); jb.clear(); c.clear();
            wts.Fill(si.begin, nIs, sj.begin, nJs, task.n, Wd.data());   // Σ_b Re[conj(D^b_ij) e^{ik_b.R}]: the density's weights
            for (size_t a=0;a<nIs;a++)
                for (size_t b=0;b<nJs;b++)
                {
                    if (cij(a,b)==0.0 || !plan.Keeps(a,b)) continue;
                    const size_t i=si.begin+a, j=sj.begin+b;
                    const double re=Wd[a*nJs+b];
                    const double cw=(i==j ? 1.0 : 2.0)*w*re;
                    if (cw==0.0) continue;
                    ia.push_back(a); jb.push_back(b); c.push_back(cw);
                }
            if (c.empty()) continue;
            acc.assign(6*c.size(),0.0);   // per kept pair: ∇ on the i side (3), on the j side (3)
            // THE FAST PATH (the production gather's policy, UseContractCube): the contracted cube's jets; the walk is the reference
            if (!(UseContractCube() && CubeJets(si.begin,sj.begin,task.Roff,A,N_L,route,l,plan.Tolerance(),V_L,sizes,ia,jb,/*virial*/false,acc.data(),census ? &cc : nullptr)))
            ForPrimitivePairBoxes<true>(si.begin,nIs,sj.begin,nJs,task.Roff,A,N_L,route,l,plan.Tolerance(),
                                [&](size_t Lp, size_t idx, const PointJets& I, const PointJets& J)
            {
                const double Vv=V_L[Lp][idx]*LevelWeightRatio(sizes, Lp, l);   // c carries the contraction level's weight
                for (size_t q=0;q<c.size();q++)
                {
                    const double vJ=Vv*J.f[jb[q]], vI=Vv*I.f[ia[q]];
                    double* o=&acc[6*q];
                    o[0]+=vJ*I.g[0][ia[q]]; o[1]+=vJ*I.g[1][ia[q]]; o[2]+=vJ*I.g[2][ia[q]];
                    o[3]+=vI*J.g[0][jb[q]]; o[4]+=vI*J.g[1][jb[q]]; o[5]+=vI*J.g[2][jb[q]];
                }
            }, census ? &cc : nullptr);
            for (size_t q=0;q<c.size();q++)   // ∂/∂R = -∇ on each side
            {
                const double* o=&acc[6*q];
                Gi-=c[q]*rvec3_t(o[0],o[1],o[2]);
                Gj-=c[q]*rvec3_t(o[3],o[4],o[5]);
            }
        }
    };
    // ORDERED REDUCTION (OpenWork 3I, lane H 2026-12-08): each LMultiplet pair fills its OWN slot (Gi, Gj), and the slots are summed in
    // LMultiplet-pair order after the loop, threaded or not.  The old per-thread partials folded under `omp critical` summed in arrival
    // order, so a 4-thread force changed run to run (RealComplexTerms, |V_c - V_r| 1e-13 one run, 9e-16 the next).  Now the result is
    // the same bits at ANY thread count, serial included.  Two vectors per pair: the slots cost nothing beside the walk.
    std::vector<rvec3_t> Gi(sprs.size(), rvec3_t(0,0,0)), Gj(sprs.size(), rvec3_t(0,0,0));
#ifdef QCHEM_OPENMP
    if (const int nthreads=PairThreads(); nthreads>1)
    {
        const std::vector<size_t>& order=BoxTaskOrder(A);
        std::exception_ptr firstEx;
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        for (size_t q=0;q<order.size();q++)
        {
            try { pullLMultiplet(order[q], Gi[order[q]], Gj[order[q]]); }
            catch (...)
            {
                #pragma omp critical (gpw_pair_throw)
                if (!firstEx) firstEx=std::current_exception();
            }
        }
        if (firstEx) std::rethrow_exception(firstEx);
    }
    else
#endif
    for (size_t sp=0;sp<sprs.size();sp++) pullLMultiplet(sp, Gi[sp], Gj[sp]);
    rvec3vec_t G(nSites, rvec3_t(0,0,0));
    for (size_t sp=0;sp<sprs.size();sp++)
    {
        G[lMultipletSite[sprs[sp].first ]]+=Gi[sp];
        G[lMultipletSite[sprs[sp].second]]+=Gj[sp];
    }
    if (census) ReportGatherCensus(cc, N_L, "pullbackCensus");
    return G;
}

rmat3_t Collocation::IntegratePotentialVirial(const std::vector<rvec_t>& V_L, const chmat_t& D, const cellphase_t& phase, const UnitCell& A,
                                  const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                  const LatticeScreener& screener, double relFieldSharp,
                                  const StaticFieldRoute* staticField) const
{
    return IntegratePotentialVirialFolded(V_L, {{&D,&phase}}, A, N_L, ecut_L, screener, relFieldSharp, staticField);
}

rmat3_t Collocation::IntegratePotentialVirialFolded(const std::vector<rvec_t>& V_L, const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                        const UnitCell& A, const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                        const LatticeScreener& screener, double relFieldSharp,
                                        const StaticFieldRoute* staticField) const
{
    CheckTerms(terms, "IntegratePotentialVirial");
    return IntegratePotentialVirial(V_L, PhasedTermWeights(terms), A, N_L, ecut_L, screener, relFieldSharp, staticField);
}

rmat3_t Collocation::IntegratePotentialVirial(const std::vector<rvec_t>& V_L, const PairWeights& wts,
                                  const UnitCell& A, const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                  const LatticeScreener& screener, double relFieldSharp,
                                  const StaticFieldRoute* staticField) const
{
    const size_t K=N_L.size(), nn=size();
    if (K==0 || ecut_L.size()!=K || V_L.size()!=K)
        throw std::invalid_argument("IntegratePotentialVirial: the level fields, grids and cutoffs disagree in count");
    if (wts.NumFunctions()!=nn)
        throw std::invalid_argument("IntegratePotentialVirial: D is "+std::to_string(wts.NumFunctions())+" square for "+std::to_string(nn)+" functions");
    qchem::report::Timed timer("stress: gather virial (jet walk)");
    const std::vector<LMultipletPairTasks>& tl=BoxTasks(A);
    const std::vector<LMultiplet>& lMultiplets=LMultiplets();
    std::vector<std::pair<size_t,size_t>> sprs;   // enumerated exactly as BoxTasks and IntegratePotential do
    for (size_t a=0;a<lMultiplets.size();a++) for (size_t b=a;b<lMultiplets.size();b++) sprs.push_back({a,b});
    const LevelRoute route{&ecut_L, 0.0, 0.0, relFieldSharp, staticField};   // the gather's (PrimitivePairLevel)
    const std::vector<size_t> sizes=LevelSizes(V_L);
    const bool census=CollocateCensusOn();
    LevelCensus cc(N_L.size());                                          // diagnostic only (collocate_census)
    // out[0..8]: the moment, row-major (a,b); out[9]: Re Tr(D h), the dilation's coefficient
    auto virialLMultiplet=[&](size_t sp, double* out)
    {
        const LMultiplet& si=lMultiplets[sprs[sp].first]; const LMultiplet& sj=lMultiplets[sprs[sp].second];
        const size_t nIs=si.end-si.begin, nJs=sj.end-sj.begin;
        const size_t l=ContractionPairLevel(route, si.begin, sj.begin);
        if (l>=K) throw std::invalid_argument("IntegratePotentialVirial: a pair's level is past the ladder");
        const rvec_t& V=V_L[l];
        const double  w=A.GetCellVolume()/double(V.size());
        rmat_t cij(nIs,nJs,0.0);   // the pullback's unit weight on the pairs the gather takes (j >= i)
        for (size_t a=0;a<nIs;a++) for (size_t b=0;b<nJs;b++) if (sj.begin+b>=si.begin+a) cij(a,b)=1.0;
        ScreenPlan plan;
        std::vector<size_t> ia, jb; std::vector<double> c, acc;
        std::vector<double> Wd(nIs*nJs);
        for (const BoxTask& task : tl[sp].tasks)
        {
            screener.Screen(task.n,task.pf,cij,plan);
            if (plan.Dead()) continue;
            ia.clear(); jb.clear(); c.clear();
            wts.Fill(si.begin, nIs, sj.begin, nJs, task.n, Wd.data());   // Σ_b Re[conj(D^b_ij) e^{ik_b.R}]: the density's weights
            for (size_t a=0;a<nIs;a++)
                for (size_t b=0;b<nJs;b++)
                {
                    if (cij(a,b)==0.0 || !plan.Keeps(a,b)) continue;
                    const size_t i=si.begin+a, j=sj.begin+b;
                    const double re=Wd[a*nJs+b];
                    const double cw=(i==j ? 1.0 : 2.0)*w*re;
                    if (cw==0.0) continue;
                    ia.push_back(a); jb.push_back(b); c.push_back(cw);
                }
            if (c.empty()) continue;
            acc.assign(10*c.size(),0.0);
            if (!(UseContractCube() && CubeJets(si.begin,sj.begin,task.Roff,A,N_L,route,l,plan.Tolerance(),V_L,sizes,ia,jb,/*virial*/true,acc.data(),census ? &cc : nullptr)))
            ForPrimitivePairBoxes<true>(si.begin,nIs,sj.begin,nJs,task.Roff,A,N_L,route,l,plan.Tolerance(),
                                [&](size_t Lp, size_t idx, const PointJets& I, const PointJets& J)
            {
                const double Vv=V_L[Lp][idx]*LevelWeightRatio(sizes, Lp, l);   // c carries the contraction level's weight
                const double dI[3]={I.d.x,I.d.y,I.d.z}, dJ[3]={J.d.x,J.d.y,J.d.z};
                for (size_t q=0;q<c.size();q++)
                {
                    const double vJ=Vv*J.f[jb[q]], vI=Vv*I.f[ia[q]];
                    double* o=&acc[10*q];
                    for (int x=0;x<3;x++)
                    {
                        const double gi=vJ*I.g[x][ia[q]], gj=vI*J.g[x][jb[q]];
                        for (int y=0;y<3;y++) o[3*x+y]+=gi*dI[y]+gj*dJ[y];
                    }
                    o[9]+=vJ*I.f[ia[q]];
                }
            }, census ? &cc : nullptr);
            for (size_t q=0;q<c.size();q++) for (int k=0;k<10;k++) out[k]+=c[q]*acc[10*q+k];
        }
    };
    // ORDERED REDUCTION, as the pullback's: each LMultiplet pair fills its own 10 slots, summed in LMultiplet-pair order after the loop, so the
    // virial is the same bits at any thread count (the arrival-order fold under `omp critical` changed it run to run; OpenWork 3I).
    std::vector<double> part(10*sprs.size(), 0.0);
#ifdef QCHEM_OPENMP
    if (const int nthreads=PairThreads(); nthreads>1)
    {
        const std::vector<size_t>& order=BoxTaskOrder(A);
        std::exception_ptr firstEx;
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        for (size_t q=0;q<order.size();q++)
        {
            try { virialLMultiplet(order[q], &part[10*order[q]]); }
            catch (...)
            {
                #pragma omp critical (gpw_pair_throw)
                if (!firstEx) firstEx=std::current_exception();
            }
        }
        if (firstEx) std::rethrow_exception(firstEx);
    }
    else
#endif
    for (size_t sp=0;sp<sprs.size();sp++) virialLMultiplet(sp, &part[10*sp]);
    double tot[10]={0,0,0,0,0,0,0,0,0,0};
    for (size_t sp=0;sp<sprs.size();sp++) for (int k=0;k<10;k++) tot[k]+=part[10*sp+k];
    rmat3_t Vab(0,0,0, 0,0,0, 0,0,0);
    for (size_t a=0;a<3;a++) for (size_t b=0;b<3;b++) Vab(a,b)=tot[3*a+b]+(a==b ? tot[9] : 0.0);
    if (census) ReportGatherCensus(cc, N_L, "virialCensus");
    return Vab;
}

Collocation::QPhase Collocation::MakeQPhase(const BoxGeom& g, const rvec3_t& q, const ivec3_t& N, double sign)
{
    QPhase P;
    const int n[3]={2*g.hw[0]+1, 2*g.hw[1]+1, 2*g.hw[2]+1};
    const double qa[3]={q.x,q.y,q.z}; const long Na[3]={N.x,N.y,N.z};
    std::vector<dcmplx>* out[3]={&P.x,&P.y,&P.z};
    for (int a=0;a<3;a++)
    {
        out[a]->resize(size_t(n[a]));
        for (int t=0;t<n[a];t++)
        {
            const double ang=sign*kTwoPi*qa[a]*double(g.c0[a]-g.hw[a]+t)/double(Na[a]);
            (*out[a])[size_t(t)]=dcmplx(std::cos(ang), std::sin(ang));
        }
    }
    return P;
}

template <int LP>
void Collocation::ContractCubeTransitionN(const BoxGeom& g, const PairPoly& qr, const PairPoly& qi, const QPhase& P,
                             const ivec3_t& N, cvec_t& dst) const
{
    const int n[3]={2*g.hw[0]+1, 2*g.hw[1]+1, 2*g.hw[2]+1};
    const GridPoly Qr=ToGridPoly(qr,g), Qi=ToGridPoly(qi,g);
    const rvec3_t sv[3]={g.sx,g.sy,g.sz};
    double h[3][3];
    for (int a=0;a<3;a++) for (int b=0;b<3;b++) h[a][b]=sv[a].x*sv[b].x+sv[a].y*sv[b].y+sv[a].z*sv[b].z;
    auto eOf=[&](int a, int t){ return double(g.c0[a]-g.hw[a]+t)-g.fc[a]; };
    static thread_local rvec_t T12,T23,T31,E1;              // per-thread scratch, resized and fully rewritten per cube (CLAUDE.md, mutable statics)
    BuildCubeTables(g,qr.p,LP,n,h,T12,T23,T31,E1);
    static thread_local std::vector<size_t> wrapX, wrapY, wrapZ;   // per-thread scratch, rewritten per box
    auto wrapAxis=[&](int a, long N_a, std::vector<size_t>& w)
    { w.resize(size_t(n[a])); for (int t=0;t<n[a];t++) w[size_t(t)]=size_t((((g.c0[a]-g.hw[a]+t)%N_a)+N_a)%N_a); };
    wrapAxis(0,N.x,wrapX); wrapAxis(1,N.y,wrapY); wrapAxis(2,N.z,wrapZ);
    double cr[LP+1][LP+1], cim[LP+1][LP+1], ir[LP+1], ii_[LP+1];
    const double inv=0.5/h[0][0];
    for (int k=0;k<n[2];k++)
    {
        const double e3=eOf(2,k);
        const double b3=h[2][0]*e3, c3=h[2][2]*e3*e3;
        for (int a=0;a<=LP;a++)
            for (int b=0;a+b<=LP;b++)
            {
                double vr=0.0, vi=0.0, e=1.0;
                for (int c=0;a+b+c<=LP;c++) { vr+=Qr.q[a][b][c]*e; vi+=Qi.q[a][b][c]*e; e*=e3; }
                cr[a][b]=vr; cim[a][b]=vi;
            }
        const size_t mk=wrapZ[size_t(k)];
        for (int j=0;j<n[1];j++)
        {
            const double e2=eOf(1,j);
            const double B2=2.0*(h[0][1]*e2+b3);
            const double C2=h[1][1]*e2*e2+c3+2.0*h[1][2]*e2*e3-g.Rq;
            const double D2=B2*B2-4.0*h[0][0]*C2;
            if (D2<0.0) continue;
            const double sq=std::sqrt(D2);
            constexpr double kChordFuzz=1e-9;          // the EXACT chord -- see ContractCubeN
            long ia=long(std::ceil ((-B2-sq)*inv+g.fc[0]-kChordFuzz))-(g.c0[0]-g.hw[0]);
            long ib=long(std::floor((-B2+sq)*inv+g.fc[0]+kChordFuzz))-(g.c0[0]-g.hw[0]);
            if (ia<0) ia=0;
            if (ib>n[0]-1) ib=n[0]-1;
            if (ia>ib) continue;
            for (int a=0;a<=LP;a++)
            {
                double vr=0.0, vi=0.0, e=1.0;
                for (int b=0;a+b<=LP;b++) { vr+=cr[a][b]*e; vi+=cim[a][b]*e; e*=e2; }
                ir[a]=vr; ii_[a]=vi;
            }
            const dcmplx line=qr.Eij*T23[size_t(j)*n[2]+k]*P.y[size_t(j)]*P.z[size_t(k)];
            const size_t my=wrapY[size_t(j)];
            size_t mi=wrapX[size_t(ia)];
            for (long t=ia; t<=ib; t++, mi=(mi+1==size_t(N.x)?0:mi+1))
            {
                double vr=0.0, vi=0.0;
                for (int a=0;a<=LP;a++) { const double e1=E1[size_t(a)*n[0]+t]; vr+=ir[a]*e1; vi+=ii_[a]*e1; }
                dst[(mi*size_t(N.y)+my)*size_t(N.z)+mk]
                    += dcmplx(vr,vi)*(T12[size_t(t)*n[1]+j]*T31[size_t(k)*n[0]+t])*line*P.x[size_t(t)];
            }
        }
    }
}

template <int LP>
void Collocation::GatherCubeTransitionN(const BoxGeom& g, const PairPoly& q, const QPhase& P, const ivec3_t& N,
                           const cvec_t& V, GridPoly& Wr, GridPoly& Wi) const
{
    const int n[3]={2*g.hw[0]+1, 2*g.hw[1]+1, 2*g.hw[2]+1};
    const rvec3_t sv[3]={g.sx,g.sy,g.sz};
    double h[3][3];
    for (int a=0;a<3;a++) for (int b=0;b<3;b++) h[a][b]=sv[a].x*sv[b].x+sv[a].y*sv[b].y+sv[a].z*sv[b].z;
    auto eOf=[&](int a, int t){ return double(g.c0[a]-g.hw[a]+t)-g.fc[a]; };
    static thread_local rvec_t T12,T23,T31,E1;              // per-thread scratch, resized and fully rewritten per cube (CLAUDE.md, mutable statics)
    BuildCubeTables(g,q.p,LP,n,h,T12,T23,T31,E1);
    Wr.Zero(LP); Wi.Zero(LP);
    const double inv=0.5/h[0][0];
    static thread_local std::vector<size_t> wrapX, wrapY, wrapZ;   // per-thread scratch, rewritten per box
    auto wrapAxis=[&](int a, long N_a, std::vector<size_t>& w)
    { w.resize(size_t(n[a])); for (int t=0;t<n[a];t++) w[size_t(t)]=size_t((((g.c0[a]-g.hw[a]+t)%N_a)+N_a)%N_a); };
    wrapAxis(0,N.x,wrapX); wrapAxis(1,N.y,wrapY); wrapAxis(2,N.z,wrapZ);
    dcmplx cij[LP+1][LP+1], ci[LP+1];
    for (int k=0;k<n[2];k++)
    {
        const double e3=eOf(2,k);
        for (int a=0;a<=LP;a++) for (int b=0;a+b<=LP;b++) cij[a][b]=0.0;
        const size_t mk=wrapZ[size_t(k)];
        const double b3=h[2][0]*e3, c3=h[2][2]*e3*e3;
        for (int j=0;j<n[1];j++)
        {
            const double e2=eOf(1,j);
            const double B2=2.0*(h[0][1]*e2+b3);
            const double C2=h[1][1]*e2*e2+c3+2.0*h[1][2]*e2*e3-g.Rq;
            const double D2=B2*B2-4.0*h[0][0]*C2;
            if (D2<0.0) continue;
            const double sq=std::sqrt(D2);
            constexpr double kChordFuzz=1e-9;
            long ia=long(std::ceil ((-B2-sq)*inv+g.fc[0]-kChordFuzz))-(g.c0[0]-g.hw[0]);
            long ib=long(std::floor((-B2+sq)*inv+g.fc[0]+kChordFuzz))-(g.c0[0]-g.hw[0]);
            if (ia<0) ia=0;
            if (ib>n[0]-1) ib=n[0]-1;
            if (ia>ib) continue;
            for (int a=0;a<=LP;a++) ci[a]=0.0;
            const dcmplx line=T23[size_t(j)*n[2]+k]*P.y[size_t(j)]*P.z[size_t(k)];
            const size_t my=wrapY[size_t(j)];
            size_t mi=wrapX[size_t(ia)];
            for (long t=ia; t<=ib; t++, mi=(mi+1==size_t(N.x)?0:mi+1))
            {
                const dcmplx gv=V[(mi*size_t(N.y)+my)*size_t(N.z)+mk]
                                *(T12[size_t(t)*n[1]+j]*T31[size_t(k)*n[0]+t])*line*P.x[size_t(t)];
                for (int a=0;a<=LP;a++) ci[a]+=gv*E1[size_t(a)*n[0]+t];
            }
            for (int a=0;a<=LP;a++) { double e=1.0; for (int b=0;a+b<=LP;b++) { cij[a][b]+=ci[a]*e; e*=e2; } }
        }
        for (int a=0;a<=LP;a++)
            for (int b=0;a+b<=LP;b++)
            {
                double e=1.0;
                for (int c=0;a+b+c<=LP;c++) { const dcmplx v=cij[a][b]*e; Wr.q[a][b][c]+=v.real(); Wi.q[a][b][c]+=v.imag(); e*=e3; }
            }
    }
}

void Collocation::ContractCubeTransition(const BoxGeom& g, const PairPoly& qr, const PairPoly& qi, const QPhase& P,
                            const ivec3_t& N, cvec_t& dst) const
{
    switch (qr.lp)
    {
        case 0: ContractCubeTransitionN<0>(g,qr,qi,P,N,dst); return;
        case 1: ContractCubeTransitionN<1>(g,qr,qi,P,N,dst); return;
        case 2: ContractCubeTransitionN<2>(g,qr,qi,P,N,dst); return;
        case 3: ContractCubeTransitionN<3>(g,qr,qi,P,N,dst); return;
        case 4: ContractCubeTransitionN<4>(g,qr,qi,P,N,dst); return;
        case 5: ContractCubeTransitionN<5>(g,qr,qi,P,N,dst); return;
        case 6: ContractCubeTransitionN<6>(g,qr,qi,P,N,dst); return;
        case 7: ContractCubeTransitionN<7>(g,qr,qi,P,N,dst); return;
        case 8: ContractCubeTransitionN<8>(g,qr,qi,P,N,dst); return;
    }
    throw std::logic_error("ContractCubeTransition: lp outside [0,kMaxPoly)");
}

void Collocation::GatherCubeTransition(const BoxGeom& g, const PairPoly& q, const QPhase& P, const ivec3_t& N,
                          const cvec_t& V, GridPoly& Wr, GridPoly& Wi) const
{
    switch (q.lp)
    {
        case 0: GatherCubeTransitionN<0>(g,q,P,N,V,Wr,Wi); return;
        case 1: GatherCubeTransitionN<1>(g,q,P,N,V,Wr,Wi); return;
        case 2: GatherCubeTransitionN<2>(g,q,P,N,V,Wr,Wi); return;
        case 3: GatherCubeTransitionN<3>(g,q,P,N,V,Wr,Wi); return;
        case 4: GatherCubeTransitionN<4>(g,q,P,N,V,Wr,Wi); return;
        case 5: GatherCubeTransitionN<5>(g,q,P,N,V,Wr,Wi); return;
        case 6: GatherCubeTransitionN<6>(g,q,P,N,V,Wr,Wi); return;
        case 7: GatherCubeTransitionN<7>(g,q,P,N,V,Wr,Wi); return;
        case 8: GatherCubeTransitionN<8>(g,q,P,N,V,Wr,Wi); return;
    }
    throw std::logic_error("GatherCubeTransition: lp outside [0,kMaxPoly)");
}

template <class Body>
void Collocation::ForTransitionBoxes(size_t sp, const std::vector<std::pair<size_t,size_t>>& sprs, const UnitCell& A,
                        const std::vector<ivec3_t>& N_L, const LevelRoute& route, size_t contractionPairLevel, Body&& body) const
{
    const std::vector<LMultiplet>& lMultiplets=LMultiplets();
    const LMultiplet& si=lMultiplets[sprs[sp].first]; const LMultiplet& sj=lMultiplets[sprs[sp].second];
    const size_t nIs=si.end-si.begin, nJs=sj.end-sj.begin;
    const rvec_t ei=radials[si.begin]->GetExponents(), ej=radials[sj.begin]->GetExponents();
    const std::vector<LMultipletPairTasks>& tl=BoxTasks(A);
    for (const BoxTask& task : tl[sp].tasks)
        for (size_t ip=0;ip<ei.size();ip++)
            for (size_t jp=0;jp<ej.size();jp++)
            {
                const size_t L=PrimitivePairLevel(route, contractionPairLevel, ei[ip], ej[jp], PairDegree(si.begin,sj.begin));   // each primitive pair on its own level
                const BoxGeom bg=MakeBoxGeomFor(ei[ip], radials[si.begin]->GetCenter(), ej[jp],
                                                radials[sj.begin]->GetCenter()+task.Roff, A, N_L[L], kDensityEps());
                if (!bg.live) continue;
                const PairPoly pq=MakePrimPairPoly(si.begin,nIs,sj.begin,nJs,task.Roff,nullptr,ip,jp);
                if (pq.lp>=kMaxPoly)
                    throw std::logic_error("TransitionCollocation: an LMultiplet pair beyond the separable kernel's extent (lp >= kMaxPoly)");
                body(task, bg, pq, ip, jp, L);
            }
}

std::vector<cvec_t> Collocation::CollocateTransition(const mat_t<dcmplx>& dD, const cellphase_t& ketPhase, const rvec3_t& q,
                                        const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                        const std::vector<double>& ecut_L, double relFieldSharp) const
{
    const size_t K=N_L.size(), nn=size();
    if (K==0 || ecut_L.size()!=K) throw std::invalid_argument("CollocateTransition: the ladder shapes disagree");
    if (dD.rows()!=nn || dD.columns()!=nn) throw std::invalid_argument("CollocateTransition: dD is not n x n in this basis");
    qchem::report::Timed timer("response: collocate transition density (pair scatter)");
    const LevelRoute route{&ecut_L, 0.0, 0.0, relFieldSharp, nullptr};   // as CollocateDensityFolded's
    std::vector<cvec_t> u(K);
    for (size_t l=0;l<K;l++) u[l]=cvec_t(size_t(N_L[l].x)*N_L[l].y*N_L[l].z, dcmplx(0.0));
    const std::vector<LMultiplet>& lMultiplets=LMultiplets();
    std::vector<std::pair<size_t,size_t>> sprs;
    for (size_t a=0;a<lMultiplets.size();a++) for (size_t b=a;b<lMultiplets.size();b++) sprs.push_back({a,b});
    auto scatterLMultiplet=[&](size_t sp, std::vector<cvec_t>& dst)
    {
        const LMultiplet& si=lMultiplets[sprs[sp].first]; const LMultiplet& sj=lMultiplets[sprs[sp].second];
        const size_t nIs=si.end-si.begin, nJs=sj.end-sj.begin;
        const size_t L=PairLevel(si.begin,sj.begin,ecut_L,0.0,0.0,relFieldSharp);
        double wr[kMaxLMultiplet*kMaxLMultiplet], wi[kMaxLMultiplet*kMaxLMultiplet];
        ivec3_t lastN(1<<30,0,0);
        ForTransitionBoxes(sp, sprs, A, N_L, route, L, [&](const BoxTask& task, const BoxGeom& bg, const PairPoly&, size_t ip, size_t jp, size_t Lp)
        {
            if (!(task.n==lastN))
            {
                const dcmplx ph=ketPhase(task.n);
                const double qn=kTwoPi*(q.x*task.n.x+q.y*task.n.y+q.z*task.n.z);
                const dcmplx qph(std::cos(qn), std::sin(qn));
                bool any=false;
                for (size_t a=0;a<nIs;a++)
                    for (size_t b=0;b<nJs;b++)
                    {
                        const size_t i=si.begin+a, j=sj.begin+b;
                        dcmplx c(0.0);
                        if (j>i)       c=dD(i,j)*std::conj(ph)+dD(j,i)*ph*qph;   // the (j,i,-n) partner folded in
                        else if (j==i) c=dD(i,j)*std::conj(ph);                  // its partner is its own task
                        wr[a*nJs+b]=c.real(); wi[a*nJs+b]=c.imag();
                        any = any || c!=dcmplx(0.0);
                    }
                lastN = any ? task.n : ivec3_t(1<<30,0,0);
                if (!any) return;
            }
            const PairPoly qr=MakePrimPairPoly(si.begin,nIs,sj.begin,nJs,task.Roff,wr,ip,jp);
            const PairPoly qi=MakePrimPairPoly(si.begin,nIs,sj.begin,nJs,task.Roff,wi,ip,jp);
            ContractCubeTransition(bg, qr, qi, MakeQPhase(bg, q, N_L[Lp], -1.0), N_L[Lp], dst[Lp]);
        });
    };
#ifdef QCHEM_OPENMP
    if (const int nthreads=PairThreads(); nthreads>1)
    {
        const std::vector<size_t>& order=BoxTaskOrder(A);
        // Run-to-run reproducible, as CollocateDensity: fixed round-robin shares, accumulators folded in index order.
        const size_t nacc=size_t(nthreads);
        std::vector<std::vector<cvec_t>> acc(nacc, std::vector<cvec_t>(K));
        std::exception_ptr firstEx;
        #pragma omp parallel for schedule(static,1) num_threads(nthreads)
        for (size_t c=0;c<nacc;c++)
        {
            std::vector<cvec_t>& mine=acc[c];
            for (size_t l=0;l<K;l++) mine[l]=cvec_t(u[l].size(), dcmplx(0.0));
            for (size_t t=c;t<order.size();t+=nacc)
            {
                try { scatterLMultiplet(order[t], mine); }
                catch (...)
                {
                    #pragma omp critical (gpw_transition_throw)
                    if (!firstEx) firstEx=std::current_exception();
                }
            }
        }
        if (firstEx) std::rethrow_exception(firstEx);
        for (size_t c=0;c<nacc;c++) for (size_t l=0;l<K;l++) for (size_t g=0, m=u[l].size(); g<m; g++) u[l][g]+=acc[c][l][g];
        return u;
    }
#endif
    for (size_t sp=0;sp<sprs.size();sp++) scatterLMultiplet(sp,u);
    return u;
}

mat_t<dcmplx> Collocation::IntegrateTransition(const std::vector<cvec_t>& v_L, const cellphase_t& ketPhase, const rvec3_t& q,
                           const UnitCell& A, const std::vector<ivec3_t>& N_L,
                           const std::vector<double>& ecut_L, double relFieldSharp) const
{
    const size_t K=N_L.size(), nn=size();
    if (K==0 || ecut_L.size()!=K || v_L.size()!=K) throw std::invalid_argument("IntegrateTransition: the ladder shapes disagree");
    qchem::report::Timed timer("response: integrate transition potential (pair gather)");
    const LevelRoute route{&ecut_L, 0.0, 0.0, relFieldSharp, nullptr};   // as CollocateTransition's
    mat_t<dcmplx> h(nn, nn, dcmplx(0.0));
    const std::vector<LMultiplet>& lMultiplets=LMultiplets();
    std::vector<std::pair<size_t,size_t>> sprs;
    for (size_t a=0;a<lMultiplets.size();a++) for (size_t b=a;b<lMultiplets.size();b++) sprs.push_back({a,b});
    auto integrateLMultiplet=[&](size_t sp)
    {
        const LMultiplet& si=lMultiplets[sprs[sp].first]; const LMultiplet& sj=lMultiplets[sprs[sp].second];
        const size_t nIs=si.end-si.begin, nJs=sj.end-sj.begin;
        const size_t L=PairLevel(si.begin,sj.begin,ecut_L,0.0,0.0,relFieldSharp);
        double br[kMaxLMultiplet*kMaxLMultiplet], bi[kMaxLMultiplet*kMaxLMultiplet];
        ForTransitionBoxes(sp, sprs, A, N_L, route, L, [&](const BoxTask& task, const BoxGeom& bg, const PairPoly& pq, size_t, size_t, size_t Lp)
        {
            if (v_L[Lp].size()==0) throw std::logic_error("IntegrateTransition: a primitive pair routes to level "+std::to_string(Lp)+", which the field does not carry");
            const double w=A.GetCellVolume()/double(v_L[Lp].size());   // the primitive pair's own level's weight
            GridPoly Wr, Wi;
            GatherCubeTransition(bg, pq, MakeQPhase(bg, q, N_L[Lp], +1.0), N_L[Lp], v_L[Lp], Wr, Wi);
            MomentsToPairs(bg,pq,Wr,si.begin,nIs,sj.begin,nJs,br);
            MomentsToPairs(bg,pq,Wi,si.begin,nIs,sj.begin,nJs,bi);
            const dcmplx ph=ketPhase(task.n);
            const double qn=kTwoPi*(q.x*task.n.x+q.y*task.n.y+q.z*task.n.z);
            const dcmplx qph(std::cos(qn), std::sin(qn));
            for (size_t a=0;a<nIs;a++)
                for (size_t b=0;b<nJs;b++)
                {
                    const size_t i=si.begin+a, j=sj.begin+b;
                    if (j<i) continue;                       // the scatter's j >= i set
                    const dcmplx bv=w*dcmplx(br[a*nJs+b], bi[a*nJs+b]);
                    h(i,j)+=ph*bv;                                        // h_ij = Σ_n e^{ik.R_n} W^(ij,n)
                    if (j>i) h(j,i)+=std::conj(ph)*std::conj(qph)*bv;     // h_ji = Σ_n e^{-i(k+q).R_n} W^(ij,n)
                }
        });
    };
#ifdef QCHEM_OPENMP
    if (const int nthreads=PairThreads(); nthreads>1)
    {
        // Each LMultiplet pair writes its OWN elements (i,j) and (j,i) -- disjoint across pairs, so no reduction.
        std::exception_ptr firstEx;
        #pragma omp parallel for num_threads(nthreads) schedule(dynamic)
        for (size_t sp=0;sp<sprs.size();sp++)
        {
            try { integrateLMultiplet(sp); }
            catch (...)
            {
                #pragma omp critical (gpw_transition_gthrow)
                if (!firstEx) firstEx=std::current_exception();
            }
        }
        if (firstEx) std::rethrow_exception(firstEx);
        return h;
    }
#endif
    for (size_t sp=0;sp<sprs.size();sp++) integrateLMultiplet(sp);
    return h;
}

} //namespace
