// File: BasisSet/Gaussian/Lattice/Imp/GPWTolerances.C  See the interface.
module qchem.BasisSet.Gaussian.Lattice.GPWTolerances;
import std.compat;
import qchem.Vector3D;   // KeyString (the exact key form of a double)

namespace qchem::BasisSet::Gaussian
{

std::string GPWTolerances::Describe() const
{
    const GPWTolerances d;
    std::ostringstream os;
    if (vlocEps          != d.vlocEps)          os << " vlocEps="          << vlocEps;
    if (VlocEpsDerived())                       os << " (derived: rigorous " << vlocEpsRigorous << " / eta_routing " << vlocRoutingEta << ")";
    if (localPPRelCutoff != d.localPPRelCutoff) os << " localPPRelCutoff=" << localPPRelCutoff << " Ha";
    if (relFieldSharp    != d.relFieldSharp)    os << " relFieldSharp="    << relFieldSharp;
    if (screenEps        != d.screenEps)        os << " screenEps="        << screenEps;
    if (fieldSharp       != d.fieldSharp)       os << " fieldSharp="       << fieldSharp;
    if (relCutoff        != d.relCutoff)        os << " relCutoff="        << relCutoff << " Ha";
    if (densityEps       != d.densityEps)       os << " densityEps="       << densityEps;
    if (ScreensDerived())                       os << " (screens derived: target " << screenTarget << " / eta " << screenEta << "; overlap drop bound "
                                                   << overlapDropBound << " <= " << overlapDropLimit << ")";
    if (imageTailEps     != d.imageTailEps)     os << " imageTailEps="     << imageTailEps;
    if (ImageTailEpsDerived())                  os << " (derived: rigorous " << imageTailEpsRigorous << " / eta " << imageTailEta << ")";
    if (cp2kTaskList     != d.cp2kTaskList)     os << " cp2kTaskList="     << (cp2kTaskList.on ? "on" : "off") << "(epsPgfOrb " << cp2kTaskList.epsPgfOrb
                                                   << ", epsRho " << cp2kTaskList.epsRhoRspace << ")";
    if (levelCube        != d.levelCube)        os << " levelCube="        << (levelCube ? "on" : "off");
    if (rungGateC        != d.rungGateC)        os << " rungGateC="        << rungGateC;
    if (relCutoffSafety  != d.relCutoffSafety)  os << " relCutoffSafety="  << relCutoffSafety;
    if (pairRoutingEps   != d.pairRoutingEps)   os << " pairRoutingEps="   << pairRoutingEps;
    if (PairRoutingEpsDerived())                os << " (derived: rigorous " << pairRoutingEpsRigorous << " / eta " << pairRoutingEta
                                                   << " at alpha_max " << pairRoutingAlphaMax << ")";
    if (rasterX          != d.rasterX)          os << " rasterX="          << rasterX;
    if (vlocRasterX      != d.vlocRasterX)      os << " vlocRasterX="      << vlocRasterX;
    if (xcRasterX        != d.xcRasterX)        os << " xcRasterX="        << xcRasterX;
    if (xcRungFeed       != d.xcRungFeed)       os << " xcRungFeed="       << (xcRungFeed==XCRungFeed::RungMultiple ? "RungMultiple" : xcRungFeed==XCRungFeed::None ? "None" : "PairsOnL0");
    if (!mgridEcuts.empty()) { os << " mgridEcuts="; for (size_t i=0;i<mgridEcuts.size();++i) os << (i?",":"") << mgridEcuts[i]; }
    return os.str();
}

std::string GPWTolerances::KeyFragment() const
{
    std::string k="vlocEps="+KeyString(vlocEps)+",rig="+KeyString(vlocEpsRigorous)+",etaR="+KeyString(vlocRoutingEta)
                 +",gateC="+KeyString(rungGateC)+",rcSafety="+KeyString(relCutoffSafety)+",pairEps="+KeyString(pairRoutingEps)+",pairRig="+KeyString(pairRoutingEpsRigorous)+",pairEta="+KeyString(pairRoutingEta)+",pairAmax="+KeyString(pairRoutingAlphaMax)+",ppRel="+KeyString(localPPRelCutoff)
                 +",relSharp="+KeyString(relFieldSharp)+",screen="+KeyString(screenEps)+",sharp="+KeyString(fieldSharp)
                 +",relCut="+KeyString(relCutoff)+",dens="+KeyString(densityEps)+",scr="+KeyString(screenTarget)+":"+KeyString(screenEta)+":"+KeyString(overlapDropLimit)+":"+KeyString(overlapDropBound)+",imgTail="+KeyString(imageTailEps)+":"+KeyString(imageTailEpsRigorous)+":"+KeyString(imageTailEta)+",rX="+KeyString(rasterX)
                 +",vX="+KeyString(vlocRasterX)+",xX="+KeyString(xcRasterX)+",xcRung="+ShortName(xcRungFeed)
                 +",cp2kTL="+(cp2kTaskList.on ? "1" : "0")+":"+KeyString(cp2kTaskList.epsPgfOrb)+":"+KeyString(cp2kTaskList.epsRhoRspace)+",cube="+(levelCube ? "1" : "0")+",mgrid=";
    for (double e : mgridEcuts) k+=KeyString(e)+";";
    return k;
}

GPWTolerances GPWTolerances::PairLoopPart() const
{
    GPWTolerances t=*this;
    const GPWTolerances d{};
    t.vlocEps=d.vlocEps; t.vlocEpsRigorous=d.vlocEpsRigorous; t.vlocRoutingEta=d.vlocRoutingEta;
    t.rungGateC=d.rungGateC; t.relFieldSharp=d.relFieldSharp; t.mgridEcuts=d.mgridEcuts; t.levelCube=d.levelCube;
    t.rasterX=d.rasterX; t.vlocRasterX=d.vlocRasterX; t.xcRasterX=d.xcRasterX; t.xcRungFeed=d.xcRungFeed;
    return t;
}

double SpectralReach(double p, int L, double eps)
{
    if (!(p>0.0)) throw std::invalid_argument("SpectralReach: the pair exponent must be > 0 (got "+std::to_string(p)+")");
    if (!(eps>0.0 && eps<1.0)) throw std::invalid_argument("SpectralReach: eps must lie in (0,1) (got "+std::to_string(eps)+")");
    if (L<0) throw std::invalid_argument("SpectralReach: the pair's degree L must be >= 0 (got "+std::to_string(L)+")");
    const double lnInv=std::log(1.0/eps);
    if (L==0) return 2.0*p*lnInv;
    // f(t) = t - (L/2) ln(2t/L) - L/2 - ln(1/eps): increasing and convex for t > L/2, f(L/2) = -ln(1/eps) < 0.  Start right of the root and
    // Newton from there: on a convex increasing f the iterates fall monotonically onto it.
    const double h=0.5*L;
    auto f=[&](double t){return t-h*std::log(t/h)-h-lnInv;};
    double t=h+lnInv;
    while (f(t)<0.0) t*=2.0;
    for (int it=0; it<60; it++)
    {
        const double dt=f(t)/(1.0-h/t);
        t-=dt;
        if (std::abs(dt)<=1e-14*t) break;
    }
    return 2.0*p*t;
}

double RoutingFieldBeta(double relFieldSharp, double fieldSharp, double alphaMax)
{
    return relFieldSharp>=0.0 ? relFieldSharp : fieldSharp*alphaMax;
}

double RoutingFieldFloor(double ecutRef, double beta, double alphaMax, double relCutoffSafety)
{
    if (!(beta>0.0)) return 0.0;
    if (!(alphaMax>0.0)) throw std::invalid_argument("RoutingFieldFloor: alpha_max must be > 0 (got "+std::to_string(alphaMax)+")");
    return relCutoffSafety*ecutRef*beta/(2.0*alphaMax);
}

double UniformMeshPairCutoff(double p, int L, double eps) {return SpectralReach(p, L, eps)/16.0;}   // derivation at the declaration

double AliasTail::Bound(double x) const {return S*std::pow(x,n)*std::exp(-x);}

double AliasTail::Exponent(double eps) const
{
    // f(L) = ln S + n ln L - L is decreasing for L > n; its maximum is at L = n.  Newton on f(L) = ln eps from the bare guess.
    if (!(eps>0.0)) throw std::invalid_argument("AliasTail::Exponent: eps must be > 0");
    const double lnEps=std::log(eps);
    if (std::log(S)+n*std::log(n)-n <= lnEps) throw std::invalid_argument("AliasTail::Exponent: eps exceeds the tail's maximum -- no raster needed");
    double L=std::max(n+1.0, std::log(S/eps));
    for (int it=0; it<100; ++it)
    {
        const double f=std::log(S)+n*std::log(L)-L-lnEps, df=n/L-1.0;
        const double dL=-f/df;
        L+=dL;
        if (L<=n) L=n*(1.0+1e-12)+1e-12;
        if (std::fabs(dL)<1e-13*L) return L;
    }
    throw std::logic_error("AliasTail::Exponent: Newton did not converge");
}

GridAccuracy::GridAccuracy(double e, const GridCalibration& calibration) : eps(e), cal(calibration)
{
    if (!(eps>0.0))
        throw std::invalid_argument("GridAccuracy: an accuracy target must be > 0 (got "+std::to_string(eps)+"); a run with no target says so "
                                    "with GridAccuracy::NoTarget");
}
GridAccuracy GridAccuracy::NoTarget(const GridCalibration& calibration) {return GridAccuracy(calibration);}

double GridAccuracy::Calibrated(const AliasTail& t, double etaTerm) const
{
    if (!(etaTerm>0.0 && etaTerm<=1.0)) throw std::invalid_argument("GridAccuracy: eta = delivered/bound must be in (0, 1] (1 = rigorous)");
    const double target=eps/etaTerm;
    return t.Bound(t.n) <= target ? t.n : t.Exponent(target);
}

GPWTolerances GridAccuracy::Stated(GPWTolerances t) const
{
    if (!cal.eta) throw std::logic_error("GridAccuracy::Stated: no stated calibration -- this run self-calibrates (the pilot audit)");
    t.rasterX    =Calibrated(kDensityTail, cal.eta->density);
    t.vlocRasterX=Calibrated(kVlocLongTail, cal.eta->vlocLong);
    t.xcRasterX  =t.rasterX;
    return t;
}

double GridAccuracy::MeasuredDemand(double delivered, double xRun, double target)
{
    if (!(target>0.0)) throw std::invalid_argument("GridAccuracy::MeasuredDemand: the target must be > 0");
    if (!(delivered>target)) return 0.0;
    if (!(xRun>0.0)) throw std::invalid_argument("GridAccuracy::MeasuredDemand: a term over its target on a raster with no alias exponent");
    const AliasTail measured{delivered/(std::pow(xRun,kAliasTailPower)*std::exp(-xRun)), kAliasTailPower};
    return measured.Bound(measured.n) <= target ? measured.n : measured.Exponent(target);
}

double GridAccuracy::MeasuredPowerDemand(double x1, double d1, double x2, double d2, double target)
{
    if (!(target>0.0)) throw std::invalid_argument("GridAccuracy::MeasuredPowerDemand: the target must be > 0");
    if (!(d2>target)) return 0.0;
    if (!(x2>x1 && x1>0.0 && d1>d2 && d2>0.0)) return 0.0;   // no decrease measured: no slope to extrapolate (the caller falls back)
    const double k=std::log(d1/d2)/std::log(x2/x1);         // d ~ x^{-k}
    return x2*std::pow(d2/target, 1.0/k);
}

std::string GridAccuracy::Describe(const GPWTolerances& used) const
{
    std::ostringstream os;
    if (!(eps>0.0))
    {
        os<<"NO target (eps 0): the rasters as stated, x(density, V_long, XC L0)=("<<used.rasterX<<", "<<used.vlocRasterX<<", "<<used.xcRasterX
          <<") (0 = the ball's own raster)";
        return os.str();
    }
    os<<std::setprecision(3)<<"eps="<<eps<<" Ha";
    if (cal.eta) os<<"  eta(V_long, density)=("<<cal.eta->vlocLong<<", "<<cal.eta->density<<") STATED";
    else     os<<"  eta SELF-CALIBRATED (the pilot audit sizes the rasters)";
    os<<"  rigorous x=G_N^2/p: V_long "<<std::setprecision(4)<<Rigorous(kVlocLongTail)<<", density "<<Rigorous(kDensityTail)
      <<";  XC raster: MEASURED (no rigorous bound)"
      <<";  USED: raster x density "<<used.rasterX<<", V_long "<<used.vlocRasterX<<", XC L0 "<<used.xcRasterX<<" (0 = the ball's own raster)"
      <<", vlocEps="<<std::setprecision(3)<<used.vlocEps;
    if (used.VlocEpsDerived()) os<<" (derived: rigorous per-pair "<<used.vlocEpsRigorous<<" / calibration eta_routing "<<used.vlocRoutingEta<<")";
    else                     os<<(used.vlocEps>0.0 ? " (STATED)" : " (no-target fallback)");
    os<<", pairRoutingEps="<<::qchem::BasisSet::Gaussian::PairRoutingEps(used);
    if (used.PairRoutingEpsDerived()) os<<" (derived: rigorous per-pair "<<used.pairRoutingEpsRigorous<<" / calibration eta "<<used.pairRoutingEta
                                        <<" at alpha_max "<<used.pairRoutingAlphaMax<<")";
    else                              os<<(used.pairRoutingEps>0.0 ? " (STATED)" : " (no-target fallback)");
    os
      <<", kappa="<<used.localPPRelCutoff<<" Ha (L "<<used.localPPRelCutoff/2<<"), screenEps="<<ScreenEps(used)<<", densityEps="<<DensityEps(used);
    if (used.ScreensDerived()) os<<" (derived: target "<<used.screenTarget<<" / EMPIRICAL eta "<<used.screenEta<<"; dropped overlap, RIGOROUS "
                                 <<used.overlapDropBound<<" <= "<<used.overlapDropLimit<<")";
    os<<", imageTailEps="<<used.imageTailEps;
    if (used.ImageTailEpsDerived()) os<<" (derived: rigorous "<<used.imageTailEpsRigorous<<" / calibration eta "<<used.imageTailEta<<" (eta_tail,E for an energy, eta_tail,H for matrix elements))";
    else                            os<<(used.imageTailEps>0.0 ? " (STATED)" : " (pointwise 1e-10 floor)");
    return os.str();
}

double TightenScreenForOverlap(double start, double limit, const std::function<double(double)>& overlapNorm)
{
    if (!(start>0.0 && limit>0.0)) throw std::invalid_argument("TightenScreenForOverlap: the starting screen and the limit must be > 0");
    double eps=start;
    for (double b=overlapNorm(eps); b>limit; b=overlapNorm(eps))
    {
        eps*=std::min(0.95, 0.98*limit/b);
        if (!(eps>1e-30)) throw std::runtime_error("TightenScreenForOverlap: no screen above 1e-30 brings the dropped overlap under "+std::to_string(limit));
    }
    return eps;
}

} // namespace qchem::BasisSet::Gaussian
