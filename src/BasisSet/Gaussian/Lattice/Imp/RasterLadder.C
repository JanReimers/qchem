// File: BasisSet/Gaussian/Lattice/Imp/RasterLadder.C  The GPW raster ladder (V-BS-RASTER).  The arithmetic is the evaluator's, step for
// step (its ctor's density-grid build, PairCap, MakeLevel, BuildLevels), so the two agree to the bit -- UTLattice_BS RasterLadder.*
// compares them on Si Γ, Si k222, MnO and an O2 box.
module;
#include <cassert>
module qchem.BasisSet.Gaussian.Lattice.RasterLadder;
import std.compat;
import qchem.BasisSet.Orbital_1E_IBS;   // Real_OIBS (the molecular basis's one orbital block)
import qchem.Reporting;                 // the grids facts and audit rows, written cursor-relative
import qchem.Vector3D;                  // norm (the raster Nyquist radius, |G|)
import qchem.Math;                      // Pi
import qchem.FFT;                       // Next5Smooth (the rung multiple's FFT menu)
import qchem.BasisSet.AoLMultipletSource;   // PrimitivePairSpectrum: the LMultiplets' centres, l and exponents

namespace qchem::BasisSet::Gaussian
{

namespace
{
//! The top completion rung's gate: a rung is appended when the reference grid sits below this Ecut.  The ONE place the pair rule's
//! stiffness (\a relCutoffSafety, itself a measured calibration: \c kRelCutoffSafety) meets the calibration \a C
//! (\c kRungGateC); no rigorous bound is folded in, and \c ReportGrids prints both factors and the result.
double RungGateEcut(double relCutoffSafety, double C, double alphaMax) {return relCutoffSafety*C*alphaMax;}

// THE GRID AUDIT (user 2026-10-25: "the max effective exponent and the ideal max G for every relevant H term ... quickly see
// that all grids are correct").  A term that integrates (or collocates) Gaussian PAIRS on a raster has TWO requirements:
//   BALL   -- its G-space sum must reach where the integrand's transform dies: a pair p against a field of Gaussian exponent
//             beta sums e^{-G^2 (1/4p + 1/4beta)}, the harmonic exponent p_h = p beta/(p+beta) (beta = 0: no field, p_h = p);
//             the tail at the ball edge is e^{-G_b^2/4p_h}.
//   RASTER -- the pair is SAMPLED in real space, so its spectrum beyond the raster's Nyquist G_N aliases back: the first
//             image sits at 2 G_N, relative amplitude e^{-(2G_N)^2/4p} = e^{-G_N^2/p}.  The ball's own raster puts G_N at the ball
//             edge (G_N^2 = 2 E_cut), and a raster demand x raises it to G_N^2 >= x p.  G_N here = the raster's inscribed Nyquist radius min_i pi N_i/|a_i|.
// The tightest pair (p = 2 alpha_max) is routed to the finest level, so the finest raster is the one that must pass.
// C2 step 3: the raster is SIZED to its demand x (GPWTolerances::rasterX ..., derived from the accuracy target), so the verdict is the
// demand's -- x = G_N^2/p >= xDemand, an ASSERTION (a level built short of it is a construction defect and throws).  The alias
// column stays the measured fact (the oracle gates: G_N^2/p = 2 is 4% on a tight pair's density and 1.5 Ha on its V_loc-long
// diagonal; 8 is <= 4e-5 / 3e-4 Ha -- UTLattice_BS GPW.TightPrimitive*).
double RasterNyquist(const ivec3_t& N, const UnitCell& A)
{
    const double a1=norm(A.ToCartesian(rvec3_t(1,0,0))), a2=norm(A.ToCartesian(rvec3_t(0,1,0))), a3=norm(A.ToCartesian(rvec3_t(0,0,1)));
    return std::min({Pi*N.x/a1, Pi*N.y/a2, Pi*N.z/a3});
}
//! The grid-audit ROW of one raster: PURE (a function of the raster and its demand).  THROWS when the raster is short of its demand
//! (a level built short of GPWTolerances' raster demand).
qchem::report::json GridAudit(const std::string& term, double p, double beta, double ecutBall, const ivec3_t& N, const UnitCell& A,
                              double xDemand, bool judgeBall, double ballTol=1e-6)
{
    namespace rpt = qchem::report;
    const double ph   = beta>0.0 ? p*beta/(p+beta) : p;
    const double Gb   = std::sqrt(2.0*ecutBall);
    const double tail = std::exp(-Gb*Gb/(4.0*ph));
    const double GN   = RasterNyquist(N, A);
    const double alias= std::exp(-GN*GN/p);
    if (GN*GN/p < xDemand*(1.0-1e-9))
        throw std::logic_error("GPW grid audit: "+term+" -- the finest raster delivers x = G_N^2/p = "+std::to_string(GN*GN/p)
                               +" below its demand "+std::to_string(xDemand)+" (a level was built short of GPWTolerances' raster demand)");
    const bool   ok   = !judgeBall || tail<=ballTol*(1.0+1e-9);   // the raster meets its demand (asserted above); the ball by the tolerance it was BUILT to
    rpt::json r;
    r["term"]        = term;
    r["pPair"]       = p;                                   // the tightest pair sampled on this raster (2 alpha_max)
    r["betaField"]   = beta;                                // the field's own Gaussian exponent (0 = none)
    r["ballEcut"]    = ecutBall;
    r["ballGneed"]   = std::sqrt(4.0*ph*std::log(1.0/ballTol));
    r["ballTol"]     = ballTol;
    r["ballGhave"]   = Gb;
    r["ballTail"]    = tail;
    r["ballJudged"]  = judgeBall;
    r["rasterN"]     = { N.x, N.y, N.z };
    r["rasterGneed"] = std::sqrt(p*xDemand);
    r["rasterGhave"] = GN;
    r["xDemand"]     = xDemand;
    r["x"]           = GN*GN/p;
    r["alias"]       = alias;
    r["status"]      = ok ? "OK" : "UNDER";
    return r;
}
//! File the row at <cursor>.<key>, and say UNDER loudly when it fails.  The ladder reports ONCE per point (it is shared), so there is
//! nothing to de-duplicate (the per-k repeat the old EmitAt dedup absorbed is gone with the per-block ladders).
void FileGridAudit(const std::string& key, const qchem::report::json& r)
{
    namespace rpt = qchem::report;
    rpt::Set(key, r);
    if (r["status"]=="OK") return;
    const auto N=r["rasterN"];
    std::ostringstream os;
    os<<"[grid audit] UNDER: "<<r["term"].get<std::string>()<<" -- tightest pair p="<<r["pPair"].get<double>()<<" on raster "
      <<N[0].get<int>()<<"x"<<N[1].get<int>()<<"x"<<N[2].get<int>()<<" (G_N="<<r["rasterGhave"].get<double>()
      <<", alias e^{-G_N^2/p}="<<r["alias"].get<double>()<<"): ball tail "<<r["ballTail"].get<double>()
      <<" (ball tolerance "<<r["ballTol"].get<double>()<<")";
    std::cout<<os.str()<<std::endl;
    rpt::Log(os.str());
}
size_t FinestLevel(const RasterLevels& L)
{
    size_t Lf=0;
    for (size_t l=1;l<L.ecut.size();l++) if (L.ecut[l]>L.ecut[Lf]) Lf=l;
    return Lf;
}
}

double ExponentAtCutoff(double cutoff, double eps)
{
    if (!(cutoff>0.0)) throw std::invalid_argument("ExponentAtCutoff: the basis's resolution has no positive cutoff ("+std::to_string(cutoff)+")");
    if (!(eps>0.0 && eps<1.0)) throw std::invalid_argument("ExponentAtCutoff: eps must lie in (0,1)");
    return cutoff/(4.0*std::log(1.0/eps));
}

GpwRasterLadder::GpwRasterLadder(PlanOnly, const UnitCell& cell, const Resolution& res, double resEps, double densityEcut,
                                 double cutoffFactor, double ladderFactor, PlaneWave::RasterFields rasterFields, const GPWTolerances& tol,
                                 double ppSharpness)
    : itsInputs{densityEcut, cutoffFactor, ladderFactor, rasterFields, tol}
    , itsCell(cell), itsPPSharpness(ppSharpness)
    , itsAlphaMax(ExponentAtCutoff(res.cutoff, resEps)), itsAlphaMin(ExponentAtCutoff(res.coarseCutoff, resEps)), itsRelCutoffSafety(tol.relCutoffSafety)
    , itsLadderFactor(ladderFactor), itsTol(tol)
{
    if (!(resEps>0.0 && resEps<1.0)) throw std::invalid_argument("GpwRasterLadder: the resolution's eps must lie in (0,1)");
    if (!(itsRelCutoffSafety>0.0)) throw std::invalid_argument("GpwRasterLadder: GPWTolerances::relCutoffSafety must be > 0");
    if (rasterFields==PlaneWave::RasterFields::HartreeOnly) itsRelFieldSharp=itsTol.relFieldSharp*itsAlphaMax;
    if (densityEcut==0.0) return;                       // the DFT tier is off: no grid, no ladder
    const double floor = cutoffFactor * itsAlphaMax;    // cutoffFactor*alpha_max (DENSITY scale)
    itsL0Ecut = densityEcut < 0.0 ? floor : densityEcut;   // AUTOMATIC: the basis-derived floor; else as stated
    itsL0Rung = itsTol.mgridEcuts.empty() && itsL0Ecut < RungGateEcut(itsRelCutoffSafety, itsTol.rungGateC, itsAlphaMax);
}

GpwRasterLadder::GpwRasterLadder(const UnitCell& cell, const Resolution& res, double resEps, double densityEcut, double cutoffFactor,
                                 double ladderFactor, PlaneWave::RasterFields rasterFields, const GPWTolerances& tol,
                                 std::shared_ptr<qcMesh::RasterGridRegistry> grids, double ppSharpness)
    : GpwRasterLadder(PlanOnly{}, cell, res, resEps, densityEcut, cutoffFactor, ladderFactor, rasterFields, tol, ppSharpness)
{
    itsGrids=std::move(grids);
    if (itsL0Ecut==0.0) return;                         // the DFT tier is off: no grid, no ladder (and no r-grid object to ask for)
    Grids();                                            // a ladder with rasters DEMANDS the point's registry: refused here, at construction
    const double floor = cutoffFactor * itsAlphaMax;
    if (densityEcut > 0.0 && densityEcut < floor)       // EXPLICIT but under-resolved: warn, honour as given
        std::cerr << "[GPW] WARNING: densityEcut=" << densityEcut << " < " << cutoffFactor
                  << "*alpha_max=" << floor << " (basis alpha_max=" << itsAlphaMax << "): the density grid "
                  << "under-resolves the basis -- charge will leak off-grid (integral rho_grid < N). Prefer "
                  << "densityEcut>=" << floor << ", or the automatic default (densityEcut<0)." << std::endl;
    itsGrid=BuildLevel(ReciprocalLattice(cell.MakeReciprocal()), PlanL0());
    itsLevels=MakeLevels(itsGrid);
}

RasterLadderSizes GpwRasterLadder::PredictSizes(const UnitCell& cell, const Resolution& res, double resEps, double densityEcut,
                                                double cutoffFactor, double ladderFactor, PlaneWave::RasterFields rasterFields, const GPWTolerances& tol)
{
    const GpwRasterLadder rules(PlanOnly{}, cell, res, resEps, densityEcut, cutoffFactor, ladderFactor, rasterFields, tol, 0.0);
    RasterLadderSizes z;
    if (rules.itsL0Ecut==0.0) return z;                 // the DFT tier is off
    const ReciprocalLattice recip(cell.MakeReciprocal());
    const LevelPlan L0=rules.PlanL0();
    size_t nBase=0;
    for (const LevelPlan& l : rules.PlanLevels(recip, L0.ecut, L0.N, nBase)) { z.N.push_back(l.N); z.ecut.push_back(l.ecut); }
    z.rung=rules.RungShapeOf(recip, L0.ecut, L0.N);
    // The floor the router applies under this plan (the MnD evaluator's level rule, at the reference level and this ladder's field).
    z.routingFloor=RoutingFieldFloor(z.ecut.front(), RoutingFieldBeta(rules.itsRelFieldSharp, tol.fieldSharp, rules.itsAlphaMax), rules.itsAlphaMax,
                                     rules.itsRelCutoffSafety);
    return z;
}

const RasterLevels& GpwRasterLadder::Levels() const
{
    if (!itsGrid) throw std::logic_error("GpwRasterLadder::Levels: the DFT tier is off (densityEcut 0) -- there is no ladder");
    return itsLevels;
}

double GpwRasterLadder::PairCap(double ecut, double ecutRef, bool finest) const
{
    const double amax=itsAlphaMax;
    const double beta=RoutingFieldBeta(itsRelFieldSharp, itsTol.fieldSharp, amax);   // the relative rule's field floor
    const double pmax=std::max(2.0*amax, beta);                                              // the tightest p_eff of any pair
    if (finest) return pmax;
    // The tightest pair the routing can seat on a level of this cutoff: the inverse of its bound.  The ABSOLUTE rule (SpectralReach,
    // the density route and, since 2026-12-11, the static field's quadrature floor) seats an s pair p on ecut >= 2 p ln(1/eps), so p <= ecut /
    // (2 ln(1/eps)); a grid-matching kappa (relCutoff) seats p on ecut >= kappa p.  The L = 0 reach is the SMALLEST at a given p (an
    // l > 0 pair reaches further, SpectralReach), so its inverse is the tightest p any pair seated here can have: the cap stays conservative.
    // THE REFERENCE LEVEL (ecut = ecutRef) keeps the relative cap 2 alpha_max / s: its raster is also the uniform XC feed's (rho[D] at
    // L0's points, the rung's pairs collocated onto it, XCRungFeed B), and every stated raster x (decks, saved states, the pilot's
    // calibration) is measured against that cap.  Only the COARSE levels below it serve their own pairs alone.
    if (itsTol.relCutoff>0.0) return std::min(pmax, ecut/itsTol.relCutoff);
    if (ecut>=ecutRef)        return std::min(pmax, ecut*2.0*amax/(itsRelCutoffSafety*ecutRef));
    return std::min(pmax, ecut/SpectralReach(1.0, 0, PairRoutingEps(itsTol)));
}

qcMesh::RasterGridRegistry& GpwRasterLadder::Grids() const
{
    if (!itsGrids) throw std::invalid_argument("GpwRasterLadder: no r-grid registry was handed in (its levels' r-grid objects come from the "
                                               "point's: GPWParams::rasterGrids, or the caller's own when it is its own point)");
    return *itsGrids;
}

std::shared_ptr<const PlaneWave::PW_Grid_Evaluator>
GpwRasterLadder::MakeLevel(const ReciprocalLattice& recip, double ecut, double pCap, double x) const
{
    assert(x>=0.0 && pCap>0.0);
    return std::make_shared<const PlaneWave::PW_Grid_Evaluator>(PlaneWave::PW_Evaluator(recip, rvec3_t(0,0,0), ecut, PlaneWave::NyquistRaster{std::sqrt(x*pCap)}),
                                                                Grids());
}

GpwRasterLadder::LevelPlan GpwRasterLadder::PlanL0() const
{
    assert(itsL0Ecut>0.0);
    // L0's raster: the density demand at the exponent L0 serves -- every pair when it is the finest level (an explicit mgridEcuts list,
    // or no completion rung above it), else the relative rule's cap -- raised for the uniform XC's own demand.
    const double ecut=itsL0Ecut;
    const double x=std::max(itsTol.rasterX, itsTol.xcRasterX), pCap=PairCap(ecut, ecut, !itsL0Rung);
    assert(x>=0.0 && pCap>0.0);
    LevelPlan l{.ecut=ecut, .nyquistG=std::sqrt(x*pCap), .cube=itsTol.levelCube};
    l.N=PlaneWave::PredictFFTGrid(ReciprocalLattice(itsCell.MakeReciprocal()), ecut, PlaneWave::NyquistRaster{l.nyquistG});
    return l;
}

std::vector<GpwRasterLadder::LevelPlan> GpwRasterLadder::PlanLevels(const ReciprocalLattice& recip, double efine, const ivec3_t& Nfine,
                                                                     size_t& nBase) const
{
    auto plan=[&](double e, double pCap, double x)
    {
        assert(x>=0.0 && pCap>0.0);
        LevelPlan l{.ecut=e, .nyquistG=std::sqrt(x*pCap), .cube=itsTol.levelCube};
        l.N=PlaneWave::PredictFFTGrid(recip, e, PlaneWave::NyquistRaster{l.nyquistG});   // a cube level keeps the sphere's raster
        return l;
    };
    std::vector<LevelPlan> P;
    P.push_back(LevelPlan{.ecut=efine, .N=Nfine});      // the reference (the caller's grid)
    if (!itsTol.mgridEcuts.empty())                     // GRID-MATCHING OVERRIDE: the explicit list replaces the progression + the rung
    {
        for (const double e : itsTol.mgridEcuts)
        {
            assert(e>0.0 && "GPWTolerances::mgridEcuts: sub-level cutoffs must be positive");
            if (e>=efine)
            {
                std::cerr<<"[GPW] mgridEcuts: skipping sub-level "<<e<<" >= reference "<<efine<<std::endl;
                continue;
            }
            P.push_back(plan(e, PairCap(e, efine, false), itsTol.rasterX));
        }
        nBase=P.size();
        return P;
    }
    const double amax=itsAlphaMax, amin=itsAlphaMin;
    // The coarsest level that can hold a pair: the most diffuse product (exponent 2 amin) under the routing's bound -- the absolute rule
    // seats it at 2 (2 amin) ln(1/eps), so a level below that receives no pair (lane A 2026-12-11; was the relative rule's efine amin/amax).
    // A grid-matching kappa (relCutoff) keeps the relative floor.
    const double ecoarse=itsTol.relCutoff>0.0 ? efine*amin/amax : SpectralReach(2.0*amin, 0, PairRoutingEps(itsTol));
    const double f=itsLadderFactor>1.0 ? itsLadderFactor : 4.0;
    double e=efine;
    while (e/f>=ecoarse)                                // factor-f coarsening down to the diffuse floor
    {
        e/=f;
        const LevelPlan g=plan(e, PairCap(e, efine, false), itsTol.rasterX);
        static constexpr int kMinLevelN=3;              // the DEGENERACY FLOOR: a cell too small to hold a coarser grid
        if (std::min(std::min(g.N.x,g.N.y),g.N.z) < kMinLevelN) break;
        P.push_back(g);
    }
    nBase=P.size();
    if (efine < RungGateEcut(itsRelCutoffSafety, itsTol.rungGateC, amax)) // the TOP COMPLETION RUNG
    {
        const double e2=itsRelCutoffSafety*efine;
        if (itsTol.xcRungFeed==XCRungFeed::RungMultiple)   // C: the rung on an integer multiple of L0's raster (XCRungFeed)
        {
            LevelPlan l{.ecut=e2, .statedN=RungShapeOf(recip, efine, Nfine).MultipleN(), .cube=itsTol.levelCube};
            l.N=PlaneWave::PredictFFTGrid(recip, e2, PlaneWave::StatedRaster{l.statedN});
            P.push_back(l);
        }
        else
            P.push_back(plan(e2, PairCap(e2, efine, true), itsTol.rasterX));
    }
    return P;
}

std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> GpwRasterLadder::BuildLevel(const ReciprocalLattice& recip, const LevelPlan& l) const
{
    // A CUBE level (GPWTolerances::levelCube, cp2kCompat): the raster its sphere would have had, every index of it kept.
    // The BALL first (its {G} answers the raster it requires), then the level FROM the point's r-grid object on that raster (S3b).
    const PlaneWave::PW_Evaluator ball = l.cube        ? PlaneWave::PW_Evaluator(recip, rvec3_t(0,0,0), l.ecut, PlaneWave::CubeRaster{l.N})
                                       : l.statedN.x>0 ? PlaneWave::PW_Evaluator(recip, rvec3_t(0,0,0), l.ecut, PlaneWave::StatedRaster{l.statedN})
                                       :                 PlaneWave::PW_Evaluator(recip, rvec3_t(0,0,0), l.ecut, PlaneWave::NyquistRaster{l.nyquistG});
    const ivec3_t n=ball.FFTGrid();
    if (!(n.x==l.N.x && n.y==l.N.y && n.z==l.N.z))
        throw std::logic_error("GpwRasterLadder: a level at Ecut "+std::to_string(l.ecut)+" built "+std::to_string(n.x)+"x"+std::to_string(n.y)+"x"
                               +std::to_string(n.z)+" but its plan (PlaneWave::PredictFFTGrid) said "+std::to_string(l.N.x)+"x"+std::to_string(l.N.y)
                               +"x"+std::to_string(l.N.z)+" -- the sizes a resource policy admits would be wrong");
    return std::make_shared<const PlaneWave::PW_Grid_Evaluator>(ball, Grids());
}

RasterLevels GpwRasterLadder::MakeLevels(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const
{
    if (!grid) throw std::invalid_argument("GpwRasterLadder::MakeLevels: no fine grid");
    RasterLevels L;
    size_t nBase=0;
    const std::vector<LevelPlan> P=PlanLevels(grid->Recip(), grid->Ecut(), grid->FFTGrid(), nBase);
    L.levels.push_back(grid);
    for (size_t i=1;i<P.size();++i) L.levels.push_back(BuildLevel(grid->Recip(), P[i]));
    L.nBase=nBase;
    for (const auto& g : L.levels) { L.N.push_back(g->FFTGrid()); L.ecut.push_back(g->Ecut()); }
    L.relFieldSharp=itsRelFieldSharp;
    L.xcRungFeed   =itsTol.xcRungFeed;
    return L;
}

RungShape GpwRasterLadder::MakeRungShape(const PlaneWave::PW_Grid_Evaluator& grid) const
{
    return RungShapeOf(grid.Recip(), grid.Ecut(), grid.FFTGrid());
}

RungShape GpwRasterLadder::RungShapeOf(const ReciprocalLattice& recip, double efine, const ivec3_t& N0) const
{
    RungShape sh;
    sh.N0=N0;
    if (!itsTol.mgridEcuts.empty() || !(efine < RungGateEcut(itsRelCutoffSafety, itsTol.rungGateC, itsAlphaMax))) return sh;   // no rung
    const double e2=itsRelCutoffSafety*efine;
    // The rung's OWN raster, as MakeLevel would build it -- predicted (no evaluator, no {G}, no raster for the question).
    sh.Nown=PlaneWave::PredictFFTGrid(recip, e2, PlaneWave::NyquistRaster{std::sqrt(itsTol.rasterX*PairCap(e2, efine, true))});
    // m per axis: the least integer with m N0 >= the rung's own raster (so the multiple meets every demand the own raster met), raised
    // to 5-smooth so m N0 stays on the FFT menu (N0 is on it).
    auto mul=[](int Nr, int N0){ return int(qchem::FFT::Next5Smooth(size_t((Nr+N0-1)/N0))); };
    sh.m=ivec3_t(mul(sh.Nown.x,sh.N0.x), mul(sh.Nown.y,sh.N0.y), mul(sh.Nown.z,sh.N0.z));
    return sh;
}

std::vector<GpwRasterLadder::Decision> GpwRasterLadder::Decisions() const
{
    const RasterLevels& L=Levels();
    auto num=[](double v){ std::ostringstream os; os<<std::setprecision(4)<<v; return os.str(); };
    const double amax=itsAlphaMax, s=itsRelCutoffSafety, C=itsTol.rungGateC, gate=RungGateEcut(s, C, amax);
    const bool   stated=itsInputs.densityEcut>0.0;
    const bool   listed=!itsTol.mgridEcuts.empty();
    const size_t Lf=FinestLevel(L);
    const double finest=L.ecut[Lf];
    std::vector<Decision> out;
    // 1. THE BALL: L0's cutoff.
    out.push_back({"LadderDensityBall", "L0 at Ecut "+num(itsL0Ecut)+" Ha",
                   stated ? "densityEcut as stated"
                          : "cutoffFactor "+num(itsInputs.cutoffFactor)+" x alpha_max "+num(amax)+" (the basis's tightest exponent at its resolution eps)",
                   {{"cutoffFactor",itsInputs.cutoffFactor},{"densityEcut",itsInputs.densityEcut},{"alphaMax",amax},{"ecutL0",itsL0Ecut}},
                   {{"cutoffFactor",{"",3}},{"densityEcut",{"Ha",6}}}});
    // 2. THE COMPLETION LEVEL: where the density's top |G| layer is, beside the ball stated.
    {
        Decision d{"LadderCompletionLevel", "", "", {{"statedBall",stated ? itsInputs.densityEcut : itsInputs.cutoffFactor},{"ecutL0",itsL0Ecut},
                   {"rungGateEcut",gate},{"relCutoffSafety",s},{"rungGateC",C},{"finestEcut",finest},{"effectiveCutoffFactor",finest/amax}}};
        const std::string ball = stated ? "densityEcut "+num(itsInputs.densityEcut)+" Ha" : "cutoffFactor "+num(itsInputs.cutoffFactor);
        if (listed)
        {
            d.decided="none: the levels are stated (mgridEcuts); the density's finest cutoff is L0's "+num(finest)+" Ha";
            d.reason ="an explicit mgridEcuts list replaces the coarse progression and the completion level";
        }
        else if (itsL0Rung)
        {
            d.decided="a completion level at Ecut "+num(finest)+" Ha = "+num(s)+" x L0: the density reaches effective cutoffFactor "+num(finest/amax)
                     +" on the stated "+ball;
            d.reason ="L0's Ecut "+num(itsL0Ecut)+" < the rung gate "+num(gate)+" Ha = relCutoffSafety "+num(s)+" x rungGateC "+num(C)+" x alpha_max"
                     +(stated ? "" : " (cutoffFactor "+num(itsInputs.cutoffFactor)+" < "+num(s*C)+")")
                     +"; NOT MONOTONE in the ball: just under the gate the density reaches nearly "+num(s*gate)+" Ha, at the gate the level drops out and its finest cutoff falls"
                     +" to "+num(gate)+" Ha (OpenWork §3, the monotone ladder)";
        }
        else
        {
            d.decided="none: the density's finest cutoff is L0's "+num(finest)+" Ha (effective cutoffFactor "+num(finest/amax)+", the stated "+ball+")";
            d.reason ="L0's Ecut "+num(itsL0Ecut)+" >= the rung gate "+num(gate)+" Ha = relCutoffSafety "+num(s)+" x rungGateC "+num(C)+" x alpha_max";
        }
        out.push_back(d);
    }
    // 3. THE PAIR CAPS: which pairs each level serves, as PairCap (the routing's raster rule) answers for each built level -- printed, not
    // restated, so the row stays true when the rule changes.
    {
        const double beta=RoutingFieldBeta(itsRelFieldSharp, itsTol.fieldSharp, amax), pmax=std::max(2.0*amax, beta);
        std::ostringstream caps;
        for (size_t l=0;l<L.ecut.size();l++)
            caps<<(l ? ", " : "")<<num(L.ecut[l])<<" Ha: p <= "<<num(PairCap(L.ecut[l], L.ecut[0], l==Lf));
        Decision d{"LadderPairCap", "each level's sampled pairs (Ecut: tightest p) "+caps.str(),
                   (itsTol.relCutoff>0.0 ? "a grid-matching kappa relCutoff "+num(itsTol.relCutoff)+" sizes the coarse levels; "
                                         : std::string("the routing's own rule sizes them; "))
                   +(itsL0Rung ? std::string("a completion level sits above L0, so L0 caps its pairs and the tightest go to the completion level")
                               : std::string("L0 is the finest level, so it serves every pair"))
                   +"; the tightest pair is p = max(2 alpha_max, field) = "+num(pmax),
                   {{"pMax",pmax},{"capL0",PairCap(L.ecut[0], L.ecut[0], Lf==0)},{"relCutoff",itsTol.relCutoff},{"relCutoffSafety",s}}};
        out.push_back(d);
    }
    // 4. THE RASTERS: each level's sampling (x = G_N^2 / p on its pair cap).
    {
        const double xL0=std::max(itsTol.rasterX, itsTol.xcRasterX);
        std::ostringstream lv;
        for (size_t l=0;l<L.ecut.size();l++) lv<<(l ? ", " : "")<<num(L.ecut[l])<<" Ha "<<L.N[l].x<<"x"<<L.N[l].y<<"x"<<L.N[l].z;
        Decision d{"LadderRasterX", "L0 sampled at x "+num(xL0)+", coarser levels at x "+num(itsTol.rasterX)+"; levels: "+lv.str(),
                   "L0's x is max(rasterX "+num(itsTol.rasterX)+", xcRasterX "+num(itsTol.xcRasterX)+") (the uniform XC samples on L0); x 0 is the ball's own raster"
                   +(itsL0Rung ? (itsTol.xcRungFeed==XCRungFeed::RungMultiple ? "; the completion level on an integer multiple of L0's raster (XCRungFeed)"
                                                                               : "; the completion level on its own raster at rasterX") : std::string()),
                   {{"rasterX",itsTol.rasterX},{"xcRasterX",itsTol.xcRasterX},{"vlocRasterX",itsTol.vlocRasterX},{"levels",double(L.ecut.size())}}};
        out.push_back(d);
    }
    // 5. THE COARSE LEVELS.
    if (!listed)
    {
        const double f=itsLadderFactor>1.0 ? itsLadderFactor : 4.0;
        out.push_back({"LadderCoarsening", std::to_string(L.nBase-1)+" level(s) below L0, each Ecut / "+num(f)+", the coarsest at "
                       +num(L.ecut[L.nBase-1])+" Ha",
                       "down to the coarsest level a pair can use (the most diffuse pair product, alpha_min "+num(itsAlphaMin)
                       +"), or a level under 3 points a side",
                       {{"ladderFactor",f},{"alphaMin",itsAlphaMin},{"ecutCoarsest",L.ecut[L.nBase-1]}}});
    }
    return out;
}

GpwRasterLadder::SphereTail GpwRasterLadder::DensitySphereTail(double tol) const
{
    if (!(tol>0.0 && tol<1.0)) throw std::invalid_argument("GpwRasterLadder::DensitySphereTail: tol must lie in (0,1)");
    const RasterLevels& L=Levels();
    const size_t Lf=FinestLevel(L);
    const double beta = RoutingFieldBeta(itsRelFieldSharp, itsTol.fieldSharp, itsAlphaMax);   // DensityRow's field
    SphereTail t;
    t.pPair    =2.0*itsAlphaMax;
    t.pHarmonic=beta>0.0 ? t.pPair*beta/(t.pPair+beta) : t.pPair;
    t.ecut     =L.ecut[Lf];
    t.gSphere  =std::sqrt(2.0*t.ecut);
    t.sphereTail=std::exp(-t.gSphere*t.gSphere/(4.0*t.pHarmonic));
    const ivec3_t N=L.N[Lf];
    auto face=[&](int n, const rvec3_t& e){ return 2.0*Pi*double((n-1)/2)/norm(itsCell.ToCartesian(e)); };   // the plane m_i = h_i
    t.gCube    =std::min({face(N.x, rvec3_t(1,0,0)), face(N.y, rvec3_t(0,1,0)), face(N.z, rvec3_t(0,0,1))});
    t.cubeTail =std::exp(-t.gCube*t.gCube/(4.0*t.pHarmonic));
    t.gNeed    =std::sqrt(4.0*t.pHarmonic*std::log(1.0/tol));
    t.tol      =tol;
    t.cube     =itsTol.levelCube;   // every planned level carries it (PlanL0, PlanLevels' plan), and BuildLevel builds a cube from it
    t.rung     =Lf>=L.nBase;
    return t;
}

RasterLevels GpwRasterLadder::MakeVlocLongLevels(double beta, double lnE) const
{
    const RasterLevels& D=Levels();
    RasterLevels L=D;
    // The custom top level: the sharpest pair's harmonic requirement (2 alpha_max against beta) -- appended LAST so ecut[0] stays the
    // resolution reference.  Skipped when an existing level (the completion rung) already satisfies it.  The requirement SATURATES at
    // 2 lnE beta for a hard basis (the field's own bandwidth is the ceiling), so the ball never runs away.
    const double p2=2.0*itsAlphaMax;
    const double ecutTop=2.0*lnE*p2*beta/(p2+beta);
    double emax=0.0;
    for (double e : L.ecut) emax=std::max(emax,e);
    const double xV=std::max(itsTol.vlocRasterX, itsTol.rasterX);
    if (ecutTop>emax)
    {
        auto g=MakeLevel(itsGrid->Recip(), ecutTop, PairCap(ecutTop, L.ecut[0], true), xV);
        L.levels.push_back(g); L.N.push_back(g->FFTGrid()); L.ecut.push_back(g->Ecut());
    }
    // V_long's OWN rasters (C2 step 3): when its demand exceeds the density's, every level of this private ladder is re-sampled at it
    // (the same balls, so the harmonic routing is unchanged; a static, once-per-geometry integrate-back).
    if (itsTol.vlocRasterX>itsTol.rasterX)
    {
        size_t Lf=0;
        for (size_t l=1;l<L.ecut.size();l++) if (L.ecut[l]>L.ecut[Lf]) Lf=l;
        const size_t nOwn = ecutTop>emax ? L.levels.size()-1 : L.levels.size();   // the top level was built at xV already
        for (size_t l=0;l<nOwn;l++)
        {
            L.levels[l]=MakeLevel(itsGrid->Recip(), L.ecut[l], PairCap(L.ecut[l], L.ecut[0], l==Lf), xV);
            L.N[l]=L.levels[l]->FFTGrid();
        }
    }
    return L;
}

std::shared_ptr<const GpwRasterLadder> MakeRasterLadder(const UnitCell& cell, const Real_BS& mol, const RasterLadderInputs& in,
                                                        std::shared_ptr<qcMesh::RasterGridRegistry> grids, double ppSharpness)
{
    size_t nOrb=0;                               // the single orbital block of the raw molecular basis (the evaluator's itsOrb)
    for ([[maybe_unused]] auto ibs : mol.Iterate<Real_OIBS>()) nOrb++;
    if (nOrb!=1) throw std::logic_error("MakeRasterLadder: a molecular basis with "+std::to_string(nOrb)+" orbital blocks (one expected)");
    const double eps=GpwRasterLadder::kResolutionEps;
    return std::make_shared<const GpwRasterLadder>(cell, mol.MakeResolution(eps), eps, in.densityEcut, in.cutoffFactor, in.ladderFactor,
                                                   in.rasterFields, in.tol, std::move(grids), ppSharpness);
}

RasterLadderSizes PredictRasterLadderSizes(const UnitCell& cell, const Real_BS& mol, const RasterLadderInputs& in)
{
    size_t nOrb=0;                               // the one orbital block MakeRasterLadder demands
    for ([[maybe_unused]] auto ibs : mol.Iterate<Real_OIBS>()) nOrb++;
    if (nOrb!=1) throw std::logic_error("PredictRasterLadderSizes: a molecular basis with "+std::to_string(nOrb)+" orbital blocks (one expected)");
    const double eps=GpwRasterLadder::kResolutionEps;
    return GpwRasterLadder::PredictSizes(cell, mol.MakeResolution(eps), eps, in.densityEcut, in.cutoffFactor, in.ladderFactor, in.rasterFields, in.tol);
}

std::vector<PrimitivePairClass> PrimitivePairSpectrum(const Real_BS& mol)
{
    const Real_OIBS* orb=nullptr;
    size_t nOrb=0;
    for (auto ibs : mol.Iterate<Real_OIBS>()) { orb=ibs; nOrb++; }
    if (nOrb!=1) throw std::logic_error("PrimitivePairSpectrum: a molecular basis with "+std::to_string(nOrb)+" orbital blocks (one expected)");
    const auto* src=dynamic_cast<const AoLMultipletSource*>(orb);   // abstract -> abstract
    if (!src) throw std::logic_error("PrimitivePairSpectrum: the orbital block has no AoLMultipletSource face");
    const std::vector<Symmetry::Molecule::AoLMultiplet> lm=src->GetAoLMultiplets();
    // Each LMultiplet's routing degree: the largest l over the LMultiplets on its centre with the same exponent list (its ExponentSet).
    std::vector<int> deg(lm.size(), 0);
    for (size_t a=0; a<lm.size(); a++)
    {
        if (lm[a].exponents.size()==0) throw std::logic_error("PrimitivePairSpectrum: LMultiplet "+std::to_string(a)+" carries no exponents (not Gaussian)");
        for (size_t b=0; b<lm.size(); b++)
            if (lm[b].center==lm[a].center && lm[b].exponents.size()==lm[a].exponents.size()
             && std::ranges::equal(lm[b].exponents, lm[a].exponents)) deg[a]=std::max(deg[a], lm[b].rep->L());
    }
    std::vector<PrimitivePairClass> out;
    for (size_t a=0; a<lm.size(); a++)
        for (size_t b=a; b<lm.size(); b++)
            for (double ea : lm[a].exponents)
                for (double eb : lm[b].exponents)
                {
                    const PrimitivePairClass c{ea+eb, deg[a]+deg[b]};
                    if (std::ranges::find(out, c)==out.end()) out.push_back(c);
                }
    return out;
}

double LocalPPSharpness(const Structure& cl, const SpeciesRadialField& loc)
{
    // V_loc decays in G as e^{-G^2 rloc^2/2}: its effective Gaussian exponent is beta = 1/(2 rloc^2), the short-range Gaussian's alpha.
    double beta=0.0;
    if (const auto* gauss=dynamic_cast<const SpeciesRadialField_Gaussian*>(&loc))   // abstract -> abstract
        for (const Site& a : cl.Sites())
        {
            const auto terms=gauss->AsGaussians(a.Z,FieldRange::Short);
            if (!terms.empty()) beta=std::max(beta, terms[0].alpha);   // alpha = 1/(2 rloc^2)
        }
    return beta;
}

namespace
{
double VlocEps(const GPWTolerances& t) {return t.vlocEps>0.0 ? t.vlocEps : kVlocEpsNoTarget;}   // MakeLocalPPLong's rule
//! V_loc long's audit row: its finest private level at the tightest pair (p = 2 alpha_max) against the PP field beta, the ball judged
//! by the eps it was routed to.
qchem::report::json VlocLongRow(const RasterLevels& V, double p2, double beta, const UnitCell& cell, const GPWTolerances& t)
{
    const size_t Lf=FinestLevel(V);
    return GridAudit("V_loc long (integrate-back)", p2, beta, V.ecut[Lf], V.N[Lf], cell, std::max(t.vlocRasterX, t.rasterX),
                     /*judgeBall*/true, VlocEps(t));
}
//! The DENSITY raster's audit row: the finest density level at p = 2 alpha_max, against the routing field.  Only the RASTER is judged
//! here; the BALL is not "suppressed by 1/G^2" -- it enters the energy through the G-space quadratures (Hartree, V_loc long), and the
//! raster pilot judges it (SolidCalculation's CalibrateRasters: Eee at fixed D against twice the ball, doubling while over eps).  XC is
//! not where it enters: with the cusp-deficit feed (the default) XC reads rho[D] at the fixed point; linear D-mixing and GDM feed rho[D].
qchem::report::json DensityRow(const RasterLevels& L, double relFieldSharp, double fieldSharp, double aMax, const UnitCell& cell, double rasterX)
{
    const size_t Lf=FinestLevel(L);
    const double beta = RoutingFieldBeta(relFieldSharp, fieldSharp, aMax);   // the routing field (PairCap's)
    return GridAudit("density collocation (Hartree + XC raster)", 2.0*aMax, beta, L.ecut[Lf], L.N[Lf], cell, rasterX, /*judgeBall*/false);
}
}

std::vector<RasterVerdict> GpwRasterLadder::DeliveredRasterVerdicts() const
{
    std::vector<RasterVerdict> v;
    if (!itsGrid) return v;
    auto verdict=[](const char* audit, const qchem::report::json& r)
    { return RasterVerdict{audit, r["status"].get<std::string>(), r["alias"].get<double>()}; };
    v.push_back(verdict("auditDensity", DensityRow(itsLevels, itsRelFieldSharp, itsTol.fieldSharp, itsAlphaMax, itsCell, itsTol.rasterX)));
    if (itsPPSharpness>0.0)
        v.push_back(verdict("auditVlocLong", VlocLongRow(MakeVlocLongLevels(itsPPSharpness, -std::log(VlocEps(itsTol))), 2.0*itsAlphaMax,
                                                         itsPPSharpness, itsCell, itsTol)));
    return v;
}

void GpwRasterLadder::ReportGrids(const Symmetry::StarGroup* group) const
{
    namespace rpt = qchem::report;
    // The density ball the ladder RUNS: a stated densityEcut (honoured even under the floor, warned above), else the auto floor C*alpha_max.
    // It printed the floor even when a value was stated (lane G, 2026-11-07: Si Γ stated 4 Ha read as the floor), so the source rides with it.
    const bool statedEcut=itsInputs.densityEcut>0.0;
    rpt::Set("densityEcut",  { {"value", statedEcut ? itsInputs.densityEcut : itsInputs.cutoffFactor * itsAlphaMax}, {"source", statedEcut ? "stated" : "floor"} });
    // The floor under its OWN name, stated or not (OpenWork "The grids report prints the AUTO floor under the name densityEcut", 2026-11-14):
    // a stated value is judged against it (the under-resolution warning), so a reader of the report sees both numbers the judgement used.
    rpt::Set("densityEcutFloor", itsInputs.cutoffFactor * itsAlphaMax, rpt::Unit{"Ha",6});
    rpt::Set("cutoffFactor", itsInputs.cutoffFactor, rpt::Unit{"",3});
    rpt::Set("raster",       { {"x", itsTol.rasterX}, {"vlocX", itsTol.vlocRasterX}, {"xcX", itsTol.xcRasterX} });   // the demands (0 = the ball's own)
    // THE PAIR RULE: the RIGOROUS bound (SpectralReach: a pair of exponent p and degree L goes to ecut >= 2 p t_L(eps), t_0 = ln(1/eps)), the CALIBRATED eps it is evaluated
    // at (kPairRoutingEps, its measurement record there, or a stated value), and the FIELD FLOOR (a separate piece, only when V_xc rides
    // the raster).  The RESULT: the pair exponent above which the bound outruns the finest level (those pairs sit there), and the tail
    // the finest level leaves on the tightest pair, 2 alpha_max -- the ladder's completeness, which the charge calibration owns.
    {
        const double eps=PairRoutingEps(itsTol);
        const double beta=RoutingFieldBeta(itsRelFieldSharp, itsTol.fieldSharp, itsAlphaMax);
        rpt::json rule={ {"bound", "ecut >= SpectralReach(p, L, eps) = 2 p t_L(eps), t_0 = ln(1/eps)"}, {"eps", eps},
                         {"tLOverT0", {{"L2", SpectralReach(1.0, 2, eps)/SpectralReach(1.0, 0, eps)}, {"L4", SpectralReach(1.0, 4, eps)/SpectralReach(1.0, 0, eps)},
                                       {"L6", SpectralReach(1.0, 6, eps)/SpectralReach(1.0, 0, eps)}}},
                         {"epsSource", itsTol.PairRoutingEpsDerived() ? "derived" : itsTol.pairRoutingEps>0.0 ? "stated" : "calibration kPairRoutingEps (no target)"},
                         {"fieldFloor", beta>0.0 ? "ecut >= relCutoffSafety * ecut_ref * beta / (2 alpha_max)" : "none"}, {"beta", beta},
                         {"relCutoffSafety", itsRelCutoffSafety}, {"alphaMax", itsAlphaMax}, {"alphaMin", itsAlphaMin} };
        if (itsTol.PairRoutingEpsDerived())   // the two pieces the derived eps came from (report-only; the policy row PairRoutingEps decided it)
            rule["derived"]={{"rigorous", itsTol.pairRoutingEpsRigorous}, {"eta", itsTol.pairRoutingEta}, {"alphaMax", itsTol.pairRoutingAlphaMax}};
        if (itsGrid)
        {
            const double eFine=itsLevels.ecut[FinestLevel(itsLevels)];
            rule["pSaturates"]  = eFine/SpectralReach(1.0, 0, eps);           // pairs tighter than this sit on the finest level
            rule["finestTail"]  = std::exp(-eFine/(2.0*2.0*itsAlphaMax));    // e^{-E_fine/2p} at p = 2 alpha_max
        }
        rpt::Set("pairRule", rule);
    }
    rpt::Set("rungGate",     rpt::WithUnits({ {"relCutoffSafety", itsRelCutoffSafety}, {"C", itsTol.rungGateC}, {"ecut", RungGateEcut(itsRelCutoffSafety, itsTol.rungGateC, itsAlphaMax)} },
                                            {{"ecut",{"Ha",6}}}));
    rpt::Set("routing",      itsRelFieldSharp>=0.0 ? "HartreeOnly" : "HartreeXC");   // field-sharpness routing policy
    rpt::Set("routingBeta",  RoutingFieldBeta(itsRelFieldSharp, itsTol.fieldSharp, itsAlphaMax));
    if (!itsGrid) return;                                              // DFT tier off: no grids
    // The {G}-star column (see PrintGrids): star counts per level under the imposed ops, so the fold is VISIBLE in the grids table
    // (nG vs Gstars = the T1 reduction).  The trivial group = no column.
    const bool fold=group && !group->IsTrivial();
    const size_t Lf=FinestLevel(itsLevels);
    rpt::json ladder = rpt::json::array();
    for (size_t L = 0; L < itsLevels.levels.size(); ++L)
    {
        const PlaneWave::PW_Grid_Evaluator& lv = *itsLevels.levels[L];
        const ivec3_t N = lv.FFTGrid();
        // role: L==0 is the density/collocation reference (== FFT grid); the top rung completes the ladder above the local-PP
        // sub-ladder; everything between is a coarser multigrid level.
        const char* role = (L == 0) ? "reference" : (L >= itsLevels.nBase ? "rung" : "coarse");
        rpt::json row;
        row["level"] = (long)L;
        row["N"]     = { N.x, N.y, N.z };
        row["ecut"]  = lv.Ecut();
        rpt::AddUnit(row, "ecut", {"Ha",6});
        row["nG"]    = (long)lv.size();
        {   // the alias exponent this level DELIVERS at the tightest pair the rule can route to it (C2 step 3: >= the demand)
            const double GN=RasterNyquist(N, itsCell);
            row["x"] = GN*GN/PairCap(lv.Ecut(), itsLevels.ecut[0], L==Lf);
        }
        if (fold)
            row["Gstars"] = (long)group->CountGStars(lv.Gs());
        row["role"]  = role;
        ladder.push_back(row);
    }
    rpt::Set("ladder", ladder);
    if (fold)
        rpt::Set("GstarFold", { { "ops", (long)group->size() },
                                { "activeOn", "static local-PP sweeps (T1); per-iteration G fields unfolded" } });
    rpt::Set("localPP", rpt::WithUnits({ { "kappa", itsTol.localPPRelCutoff } }, {{"kappa",{"",4}}}));
    // the V_loc long routing tolerance that RUNS, and where it came from (MakeLocalPPLong's rule)
    rpt::json ve = { { "value",  VlocEps(itsTol) },
                     { "source", itsTol.VlocEpsDerived() ? "derived" : itsTol.vlocEps>0.0 ? "stated" : "no-target fallback" } };
    if (itsTol.VlocEpsDerived())   // derived = the rigorous per-pair map / the measured calibration (GridAccuracy::VlocEps)
    {
        ve["rigorous"]   = itsTol.vlocEpsRigorous;
        ve["etaRouting"] = itsTol.vlocRoutingEta;
    }
    rpt::Set("vlocEps", ve);
    FileGridAudit("auditDensity", DensityRow(itsLevels, itsRelFieldSharp, itsTol.fieldSharp, itsAlphaMax, itsCell, itsTol.rasterX));
    if (itsPPSharpness>0.0)            // V_long's row, a pure function of the ladder and the PP sharpness (no V_long run needed)
        FileGridAudit("auditVlocLong", VlocLongRow(MakeVlocLongLevels(itsPPSharpness, -std::log(VlocEps(itsTol))), 2.0*itsAlphaMax,
                                                   itsPPSharpness, itsCell, itsTol));
}

// GRID DIAGNOSTIC (doc/GPWPlan §0e): one line per stored grid, printed at run start so GPW's grids can be lined up against CP2K's
// &MGRID log (NGRIDS/CUTOFF/REL_CUTOFF + per-level N).  |G|min is the smallest NONZERO |G| (the cell scale 2*pi/a); |G|max the ball
// edge (sqrt(2*Ecut)).
std::ostream& PrintGrid(std::ostream& os, const std::string& tag, const PlaneWave::PW_Grid_Evaluator& g)
{
    double gmin=-1.0, gmax=0.0;
    for (const ivec3_t& m : g.Gs())
    {
        if (m.x==0 && m.y==0 && m.z==0) continue;
        const double gn=norm(g.GetGCartesian(m));
        if (gmin<0.0 || gn<gmin) gmin=gn;
        if (gn>gmax) gmax=gn;
    }
    const ivec3_t N=g.FFTGrid();
    return os<<"[GPW grid] "<<tag<<": N=("<<N.x<<","<<N.y<<","<<N.z<<") Ecut="<<g.Ecut()
             <<" Ha nG="<<g.size()<<" |G|min="<<gmin<<" |G|max="<<gmax<<"\n";
}

void GpwRasterLadder::PrintGrids(std::ostream& os, size_t nFunctions, const Symmetry::StarGroup* group) const
{
    os<<"[GPW basis] n="<<nFunctions<<" alpha_min="<<itsAlphaMin<<" alpha_max="<<itsAlphaMax
      <<" cutoffFactor="<<itsInputs.cutoffFactor
      <<" raster x(density, V_long, XC L0)=("<<itsTol.rasterX<<", "<<itsTol.vlocRasterX<<", "<<itsTol.xcRasterX<<")"
      <<" routing="<<(itsRelFieldSharp>=0.0?"HartreeOnly beta=":"HartreeXC beta=2/3*alpha_max=")
      <<(itsRelFieldSharp>=0.0?itsRelFieldSharp:itsTol.fieldSharp*itsAlphaMax)<<" Ha-exp"
      <<" pairs at ecut >= 2 p ln(1/"<<PairRoutingEps(itsTol)<<")"
      <<" (auto density floor Ecut="<<itsInputs.cutoffFactor*itsAlphaMax<<" Ha)"<<std::endl;
    if (!itsGrid)
    {
        os<<"[GPW grid] DFT tier OFF (densityEcut=0): no grids"<<std::endl;
        return;
    }
    PrintGrid(os, "FFT rho<->G (density/collocation)", *itsGrid);
    // T1 {G}-STAR FOLD VISIBILITY (user 2026-08-15: "no hint anywhere of folding").  Under imposed ops each level's ball partitions
    // into stars; report the count + reduction beside nG.  HONESTY NOTE: today the fold is CONSUMED only by the static local-PP sweeps
    // (MakeLocalPP/MakeLocalPPLong T1 reduced evaluation); the per-iteration G-space consumers run unfolded -- doc/OpenWork.md item 5.
    const bool fold=group && !group->IsTrivial();
    for (size_t L=0;L<itsLevels.levels.size();L++)
    {
        std::string tag="ladder L="+std::to_string(L);
        if (fold) tag+=" stars="+std::to_string(group->CountGStars(itsLevels.levels[L]->Gs()));
        if (L==0)                     tag+=" (== FFT grid; resolution reference)";
        else if (L>=itsLevels.nBase) tag+=" (top completion rung; local-PP uses base sub-ladder only)";
        PrintGrid(os, tag, *itsLevels.levels[L]);
    }
    os<<"[GPW grid] local-PP integration: FULL ladder L=0.."<<itsLevels.levels.size()-1
      <<" absolute REL_CUTOFF kappa="<<itsTol.localPPRelCutoff<<" Ha (e^{-kappa/2} pair tails)"<<std::endl;
    if (fold)
        os<<"[GPW grid] T1 {G}-star fold: "<<group->size()<<" imposed ops; ACTIVE on the static local-PP"
            " sweeps (form factor at star reps); per-iteration G fields UNFOLDED (OpenWork item 5)"<<std::endl;
    os.flush();
}

RasterExponents GpwRasterLadder::DeliveredRasterExponents() const
{
    RasterExponents x;
    if (!itsGrid) return x;
    const size_t Lf=FinestLevel(itsLevels);
    const double Gf=RasterNyquist(itsLevels.N[Lf], itsCell), G0=RasterNyquist(itsLevels.N[0], itsCell);
    x.density =Gf*Gf/(2.0*itsAlphaMax);
    x.xcL0    =G0*G0/PairCap(itsLevels.ecut[0], itsLevels.ecut[0], Lf==0);
    if (itsPPSharpness>0.0)
    {
        const RasterLevels V=MakeVlocLongLevels(itsPPSharpness, -std::log(VlocEps(itsTol)));
        const double GN=RasterNyquist(V.N[FinestLevel(V)], itsCell);
        x.vlocLong=GN*GN/(2.0*itsAlphaMax);
    }
    return x;
}

} // namespace qchem::BasisSet::Gaussian
