// File: ChargeDensity/Internal/Imp/DensitySampler_Pair.C  the PAIR strategy: rho collocated through the
// orbital-PAIR 3-centre tensor, H by that tensor's raw adjoint.
//
// One implementation unit of module qchem.ChargeDensity.DensitySampler (extracted from
// qchem.Hamiltonian.Internal.PWTerms 2026-09-08 -- see that module's header for why).  Split 2026-09-08 out of a
// single 1213-line Imp/PWTerms.C (user: "PWTerms.C is huge, again doing too many things") into the
// interface-plus-many-Imp-units shape Internal/Terms.C has always had.  Helpers shared by more than
// one unit (NarrowExact, SampledField) live in the module INTERFACE's non-exported section, which is
// exactly what module-internal linkage is for -- they are visible to every unit of this module and to
// nothing outside it.
module;
#include <cassert>
module qchem.ChargeDensity.Internal.DensitySampler;
import std.compat;
import qchem.Diagnostics;                     // the ONE diagnostics registry (D-ENV)
import qchem.ChargeDensity;
import qchem.BasisSet.RasterDensityProjector;  // the RAW ρ_DM projector on the raster (R1.0n/o)
import qchem.BasisSet.Orbital_DFT_IBS;         // cast bs UP to the reciprocal-space DFT capability (Hartree/XC)
import qchem.BasisSet.G_FieldEvaluator;    // G_RasterTransform: the fit basis's FFT pair (RhoOnGrid, the BALL route)
import qchem.Fitting.FunctionFitter;        // Fitting::Factory (both PW fitters) + ProjectedDensity_G / ProjectedScalar_R
import qchem.BasisSet.Transition_DFT_IBS;    // the (k+q, k) pair faces the transition Sample/Matrix go through (R3)
import qchem.Mesh.Quadrature;                 // qcMesh::Mesh (the cVxc_DFT engine's quadrature mesh)
import qchem.Timing;      // report::Timed / TimingWindow (the timing ledger)
import qchem.FormatGuard;   // FormatGuard
import qchem.Blaze;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where


namespace qchem::ChargeDensity
{


// ---- PairDensitySampler: rho by collocation, H by the SAME tensor's raw adjoint -------------------------

// It carries the fit basis (quadrature + collocation key + Overlap3C key) and, for the BALL fallback only,
// an ortho scalar fitter over it.  No grid announcement here: the fit basis self-reports at ITS
// construction, role-labeled (user ruling 2026-08-16).
PairDensitySampler::PairDensitySampler(fbs_t fb, std::shared_ptr<const qcMesh::SitePartition> sites)
    : itsFitBasis(std::move(fb))
    , itsSiteIntegrals(std::move(sites))
    , itsRhoProjector(BasisSet::MakeGSpaceDensityProjector(itsFitBasis, "xc: rho-tilde IBZ star-average (SymmetrizeGMap)"))
    , itsRasterProjector(BasisSet::MakeRasterDensityProjector(itsFitBasis))
{
    assert(itsFitBasis);
}
PairDensitySampler::~PairDensitySampler() = default;


// rho(r) on the raster for cd -- recomputed only on a new density serial, so the XC pair's two terms and
// their two energies share ONE collocation per iteration (it used to be one per TERM: the same raw
// collocation ran twice an iteration because each term owned its own copy of this).
// Forward declarations: these two helpers are defined below, beside the singles route that shares them.
// Declared rather than moved so the diff stays about the pair route (and so ONE definition still serves
// both, which is the point).
bool HasXCCorrection(const qchem::ChargeDensity::ρ* cd);
void ReportNegativeRho(const DensitySamplerBase& q, const rvec_t& rho, const char* route);

// ONE density object -> rho(r) on the raster.  RAW when it can collocate, BALL otherwise; extracted
// 2026-08-28 so the scalar route and the two spin channels cannot make that decision differently.
// PIN 28 ON THIS ROUTE.  A Kerker/Pulay-mixed density answers RAW with its raster SHADOW: rho[D] collocated pointwise on the
// raster and mixed there (RasterKerker, the filter over the full raster FFT) -- at the fixed point that IS rho[D] at every
// quadrature point, exception 2's form, so the N4 correction map the mixer also carries is not needed here.  BALL is the
// fitted rho; a run that asked for the cusp deficit must never be served it (it would be the +7.7 mHa of the O2 box).
bool BallHoldsPairs(const BasisSet::cFIT_SF_ABS& fit)
{
    auto* b=dynamic_cast<const BasisSet::G_OrbitalPairBall*>(&fit);   // abstract -> abstract
    return b && b->HoldsEveryOrbitalPair();
}
void RequireRawForCusp(const ρ* cd, bool isRaw, bool ballHoldsPairs)
{
    // An EXACT-fit ball (G_OrbitalPairBall: plane waves at >= 4 Ecut) IS rho[D]: the cusp deficit is identically zero there, so the BALL
    // route is what the flag asks for (OpenWork §3 "The cusp-deficit guard refuses an EXACT-fit basis", fixed 2026-10-26).
    if (!isRaw && HasXCCorrection(cd) && !ballHoldsPairs)
        throw std::logic_error("PairDensitySampler: XCCuspDeficit asks for XC from rho[D] (doc/Pins.md pin 28), but this mixed density "
            "has no raster shadow, so the pair route would feed XC the FITTED rho (BALL)");
}

// The pin-28 source of ONE sampled density object (see XCRhoSource): RAW is rho[D] itself for a D-backed density and its mixed
// raster SHADOW otherwise; BALL is the fit of rho -- an EXACT one when the fit's ball holds every orbital pair (\a ballHoldsPairs,
// a plane-wave orbital basis at >= 4 Ecut, Parseval), an inexact (pin-28-illegal) one otherwise.  On an exact ball a MIXED field
// is exact too: a (Kerker-filtered) linear combination of exact rho[D_i] truncates nothing -- QE's density mixing, the plane-wave
// counterpart of the GPW raster shadow.
XCRhoSource PairSource(const ρ* cd, bool isRaw, bool ballHoldsPairs)
{
    const bool dm=dynamic_cast<const ChargeDensity::cDM_CD*>(cd)!=nullptr;
    if (!isRaw) return ballHoldsPairs ? XCRhoSource::ExactFit : XCRhoSource::Fitted;
    return dm ? XCRhoSource::DM : XCRhoSource::Shadow;
}

rvec_t PairDensitySampler::SampleOne(const ρ* cd, bool& isRaw) const
{
    assert(cd);
    // RAW: <δ_g|ρ> through the one projection face -- a D-backed density collocates its D (star-averaged once by a k-composite), a
    // mixed one hands back its raster shadow, the seed answers none (empty) and takes the BALL below.
    rvec_t rho=cd->Project(*itsRasterProjector).Vector();
    isRaw=(rho.size()!=0);
    RequireRawForCusp(cd, isRaw, BallHoldsPairs(*itsFitBasis));
    if (!isRaw)
    {
        auto* ge=&RequireFace<BasisSet::G_RasterTransform>(itsFitBasis.get(), "PairDensitySampler (the BALL route)", "the fit basis");
        rho=ge->RhoOnGrid(cd->Project(*itsRhoProjector).GMap());   // ρ̃ from the density's own projection
    }
    return rho;
}

// The periodic part of a transition density on my raster (R2; pair-shaped since R3 step 3): each block pair through
// its KET block's RAW transition collocation -- the RAW route the ground state latches for every GPW lineage.  No
// cache, no route latch (the latch guards the SCF iterate), no BALL fallback: a lineage that cannot collocate a
// pair (a plane-wave basis) throws, since its ball fit would be a different functional's derivative.
namespace {
const BasisSet::Transition_DFT_IBS& PairFace(const cobs_t& bs, const char* which)
{
    auto* t=dynamic_cast<const BasisSet::Transition_DFT_IBS*>(&bs);   // abstract -> abstract
    if (!t) throw std::logic_error(std::string("PairDensitySampler: the ")+which+" block has no Transition_DFT_IBS face "
                                   "-- this lineage cannot collocate a transition density on the raster");
    return *t;
}
//! The ket block's raw transition collocation on my fit raster, as the density's projector.
class RasterTransitionProjector : public TransitionProjector
{
public:
    RasterTransitionProjector(const BasisSet::cFIT_SF_ABS& fit, size_t n) : itsFit(fit), itsN(n) {}
    virtual cvec_t Forward(const cobs_t& bra, const cobs_t& ket, const mat_t<dcmplx>& dD, const rvec3_t& q) const override
    {
        return PairFace(ket, "ket").TransitionOnGrid(itsFit, PairFace(bra, "bra"), dD, q);
    }
    virtual size_t NumCoefficients() const override {return itsN;}
private:
    const BasisSet::cFIT_SF_ABS& itsFit;
    size_t                       itsN;
};
} // namespace

cvec_t PairDensitySampler::Sample(const TransitionDensity<dcmplx>& delta, const Spin& s) const
{
    const auto* ch=delta.Channel(s);
    if (!ch) throw std::logic_error("PairDensitySampler::Sample: the transition density does not resolve this spin channel");
    auto* p=dynamic_cast<const ProjectableTransition*>(ch);
    if (!p) throw std::logic_error("PairDensitySampler::Sample: this transition density cannot be projected pair by pair");
    qchem::report::Timed timed("response: raster delta-rho sampling");
    return p->ProjectOnto(RasterTransitionProjector(*itsFitBasis, NumPoints()));
}

mat_t<dcmplx> PairDensitySampler::Matrix(const cobs_t* bra, const cobs_t* ket, const cvec_t& v, const rvec3_t& q) const
{
    return PairFace(*ket, "ket").TransitionGridAdjoint(*itsFitBasis, PairFace(*bra, "bra"), v, q);
}

// ROUTE STABILITY (R2.16), in one place for both shapes -- see the declaration.
void PairDensitySampler::LatchRoute(const ρ* cd, bool isRaw) const
{
    if (!dynamic_cast<const ChargeDensity::cDM_CD*>(cd)) return;   // the seed cannot answer RAW; exempt it
    if (!itsRouteLatched) { itsRouteLatched=true; itsLatchedRaw=isRaw; return; }
    if (itsLatchedRaw!=isRaw)
        throw std::runtime_error(
            std::string("PairDensitySampler: the XC route changed mid-SCF (")
            + (itsLatchedRaw?"RAW -> BALL":"BALL -> RAW")
            + ").  These minimise DIFFERENT functionals -- BALL's ball-projected rho is non-variational "
              "-- so the optimiser would be chasing a moving target.  The route is a property of the "
              "orbital basis and must not change once the SCF is running.");
}

// THE SPIN-NATIVE SIBLING (2026-08-28).  Structurally the mirror of SampleTotal, once per channel -- and it
// walks the SAME two density shapes the singles route walks: a D-backed polarized composite (its channel
// VIEWS), and a matrix-free SpinResolved_CD (the polarized seed, and the rho-tilde-mixed density on every
// Kerker/Pulay iteration) -- both through the one face (V1.37).
void PairDensitySampler::SampleChannels(const ρ* cd) const
{
    assert(cd);
    const ρ* up=nullptr;
    const ρ* dn=nullptr;
    up=ChannelOf(cd, Spin::Up);   // through the face (V1.37): composite views or the seed's channel objects
    dn=ChannelOf(cd, Spin::Down);

    qchem::report::Timed timed("scf: XC raw rho sampling (per channel)");
    if (!up || !dn)
    {
        // THE SPIN-AGNOSTIC SEED: rho_up = rho_dn = rho/2, the same HalfDensity rule the singles route
        // applies (cd85d13c).  Iteration 0's density has no channels to sample -- that is inherent to
        // seeding, not a gap here -- and its energy is discarded anyway.
        bool raw=false;
        itsRhoUp=SampleOne(cd, raw);
        itsRhoUp*=0.5;
        itsRhoDn=itsRhoUp;
        LatchRoute(cd, raw);                      // a no-op here: the seed carries no D, hence no latch
        // ★ THE SEED TAKES THE RAW ADJOINT EVEN WHEN ITS rho CAME FROM THE BALL ROUND TRIP, and that is
        // the exemption the route latch already grants in so many words: "a matrix-free density has no D
        // to collocate ... that is inherent to seeding, not a design choice, and iteration 0's energy is
        // discarded anyway".  Without it a SEEDED POLARIZED run on a real TRIM block has no adjoint at all
        // (the ball fit has no real contraction face -- see Matrix), which would put a grid restriction
        // back on a polarization property, i.e. re-make the conflation this change removed.
        // ⚠ What it costs: at iteration 0 ONLY, H_xc is not the exact derivative of the ball E_xc.  From
        // the first density-matrix-backed density both sides are RAW and the pairing is exact again --
        // and the latch makes that a checked property, not a hope.
        itsRhoIsRaw=raw;
        itsSource=PairSource(cd, raw, BallHoldsPairs(*itsFitBasis));
        ReportNegativeRho(*this, itsRhoUp, "half-density seed");
        return;
    }
    // NOT WIRED HERE: the WHOLESALE DM-source repair (policy.xcFromDM), which the singles route applies per channel -- refused by
    // MakeDensitySampler when the strategy is chosen, so this sampler never meets it.  The N4 cusp deficit IS served (SampleOne:
    // the raw shadow, pin 28).
    bool rawUp=false, rawDn=false;
    itsRhoUp=SampleOne(up, rawUp);
    itsRhoDn=SampleOne(dn, rawDn);
    assert(rawUp==rawDn && "the two channels of one density must take the same XC route");
    LatchRoute(cd, rawUp);
    itsRhoIsRaw=rawUp;
    itsSource=PairSource(up, rawUp, BallHoldsPairs(*itsFitBasis));
    ReportNegativeRho(*this, itsRhoUp, "raw(up)");
    ReportNegativeRho(*this, itsRhoDn, "raw(dn)");
}

void PairDensitySampler::SampleTotal(const ρ* cd) const
{
    assert(cd);
    // RAW-FIRST (doc/GPWPlan 0.5(f2)): a collocation-backed density answers with rho_DM(r) directly --
    // pointwise >= 0 for an aufbau D, so the rho>0 guard never bites and the grid calibration can relax
    // (the C=8 driver was the BALL path's Gibbs lobes).  A plane-wave density (or a matrix-free seed)
    // answers EMPTY and takes the ball round trip -- bit-identical to the pre-f2 path.  ONE decision,
    // in SampleOne, shared with the spin-resolved sibling.
    bool raw=false;
    itsRho=SampleOne(cd, raw);
    // THE SEED EXEMPTION, stated once for both shapes (see SampleChannels): a density with no D IS the seed,
    // it can only answer BALL, and it takes the RAW adjoint because the ball fit has no real contraction
    // face.  Iteration 0's energy is discarded and the latch below never fires on it, so the pairing is
    // exact from the first matrix-backed density onward.
    itsRhoIsRaw = raw;
    itsSource=PairSource(cd, raw, BallHoldsPairs(*itsFitBasis));
    LatchRoute(cd, raw);
    // DIAGNOSTIC (env GPW_XCROUTE): which V_xc route fires this iteration -- RAW (applyRawAdjoint, FD-exact/
    // variational; gate GPW.RawXCConsistencyFD) vs BALL (DoFit/Overlap, non-variational on the ball's own raster;
    // gate GPW.XCPotentialConsistencyFD).  Answers whether GDM is fighting the ball non-variationality.
    qchem::FormatGuard keep(std::cout);   // the three diagnostics below set precision; restore it for the run's later prints
    if (qchem::Diagnostics::Enabled("xc_route"))
    {
        double rmin=1e300, rmax=-1e300;
        for (double r : itsRho) { rmin=std::min(rmin,r); rmax=std::max(rmax,r); }
        std::cout << "[xc route] " << (itsRhoIsRaw ? "RAW (applyRawAdjoint, variational)"
                                                   : "BALL (DoFit/Overlap, NON-variational on the ball's own raster)")
                  << "  rho grid=[" << std::scientific << std::setprecision(2) << rmin << ", " << rmax << "]"
                  << " npts=" << itsRho.size() << std::defaultfloat << std::endl;
    }
    if (qchem::Diagnostics::Enabled("grid_charge"))
    {
        // Grid charge vs analytic charge: the electrons LOST to grid truncation (high-G aliasing of rho).
        // == CP2K's "Electronic density on regular grids: <int rho> <error>" -- a controlled cutoff metric.
        const double qGrid=Integrate(itsRho);   // integral rho_grid d3r
        const double qDM  =cd->GetTotalCharge();                // Tr(D S) (analytic, ~ N)
        std::cout << "[grid charge] integral rho_grid=" << std::fixed << std::setprecision(6) << qGrid
                  << "  Tr(DS)=" << qDM
                  << "  lost=" << std::scientific << std::setprecision(3) << (qGrid-qDM)
                  << std::defaultfloat << std::endl;
        // XC-collapse diagnostic (doc/GPWPlan §0e step 2): the collocated rho's min/max/negative content.
        // If rho rings locally-negative near the sharp F peaks, GetEpsXc(rho<=0)=0 silently drops that
        // eps_xc*rho -- the +7 Ha Exc collapse.  Separates lead (c) [Gibbs ringing + guard: rho_min very
        // negative, big negCharge] from lead (b) [genuinely lower peaks: rho_max small, rho_min ~ 0].
        // NB the eps_xc estimate needs a functional and this object has none (the functional lives in the
        // TERM, which is the right place for it), so the lost-Exc column is reported by magnitude only.
        double rmin=1e300, rmax=-1e300; size_t nneg=0;
        rvec_t negOnly(itsRho.size());
        for (size_t q=0;q<itsRho.size();q++)
        {
            const double r=itsRho[q];
            rmin=std::min(rmin,r); rmax=std::max(rmax,r);
            negOnly[q] = r<0.0 ? r : 0.0;                                  // negative-charge density
            if (r<0.0) ++nneg;
        }
        std::cout << "[xc grid] rho_min=" << std::scientific << std::setprecision(3) << rmin
                  << " rho_max=" << rmax << " neg-frac=" << double(nneg)/double(itsRho.size())
                  << " negCharge=" << Integrate(negOnly)
                  << std::defaultfloat << std::endl;
    }
}

// Both go to the fit basis's RASTER face.  Not to the fit face: these two questions are about VOXELS (the
// array this strategy passes around is one value per voxel), and a plane-wave fit basis's own count is its
// {G} ball, which is a smaller and different number -- the exact confusion the 2026-08-23 "one fit-basis
// interface" pass removed by taking NumPoints/Integrate off FIT_SF_ABS.  Integral stays the raster's own
// (sum f)*Omega/N summation order, which the periodic energies are pinned to at 10 digits.
const BasisSet::G_RasterTransform& PairDensitySampler::Raster() const
{
    // Raster-backed by construction (MakeDensitySampler selects this strategy on exactly that capability).
    auto* ge=&RequireFace<BasisSet::G_RasterTransform>(itsFitBasis.get(), "PairDensitySampler (the pair route)", "the fit basis");
    return *ge;
}
double PairDensitySampler::Integrate(const rvec_t& f) const {return Raster().Integral(f);}
size_t PairDensitySampler::NumPoints() const {return Raster().RasterSize();}

namespace
{
//! One Cartesian coordinate of the point, as a field: sampling x, y, z on the raster hands back its voxel positions in raster order,
//! through the raster's own face (\c G_RasterTransform::Sample), so no second notion of "where the voxels are" exists.
class CoordinateField : public DifferentiableFunction<double>
{
public:
    explicit CoordinateField(int axis) : itsAxis(axis) {}
    double  operator()(const rvec3_t& r) const override {return itsAxis==0 ? r.x : itsAxis==1 ? r.y : r.z;}
    rvec3_t Gradient  (const rvec3_t&)   const override {return rvec3_t(itsAxis==0 ? 1.0 : 0.0, itsAxis==1 ? 1.0 : 0.0, itsAxis==2 ? 1.0 : 0.0);}
private:
    int itsAxis;
};
} // namespace

rvec_t RasterSiteIntegrals::operator()(const BasisSet::G_RasterTransform& raster, const rvec_t& f) const
{
    if (!itsSites) return rvec_t();
    {
        std::lock_guard<std::mutex> lock(itsLock.m);
        if (!itsShares)
        {
            const rvec_t x=raster.Sample(CoordinateField(0)), y=raster.Sample(CoordinateField(1)), z=raster.Sample(CoordinateField(2));
            rvec3vec_t pts(x.size());
            for (size_t g=0; g<pts.size(); g++) pts[g]=rvec3_t(x[g], y[g], z[g]);
            itsShares=itsSites->Shares(pts);
        }
    }
    const size_t n=raster.RasterSize();
    if (f.size()!=n) throw std::invalid_argument("RasterSiteIntegrals: the field must be sampled on this raster's voxels");
    const double w=raster.Integral(rvec_t(n, 1.0))/double(n);   // the raster's own weight Omega/N (its rule, not a second one)
    return itsShares->Integrals(f, w);
}

rvec_t PairDensitySampler::SiteIntegrals(const rvec_t& f) const {return itsSiteIntegrals(Raster(), f);}

void PairDensitySampler::RefreshForDensity(const ρ* cd, bool polarized) const
{
    if (polarized) SampleOnce(cd, itsPolVersion, [&]{SampleChannels(cd);});
    else           SampleOnce(cd, itsRhoVersion, [&]{SampleTotal(cd);});
}
const rvec_t& PairDensitySampler::Rho(const ρ* cd) const
{
    RequireSampled(cd, itsRhoVersion, "PairDensitySampler::Rho");
    return itsRho;
}

const rvec_t& PairDensitySampler::RhoPol(const ρ* cd, const Spin& s) const
{
    assert(s!=Spin::None && "PairDensitySampler::RhoPol: ask for a channel, not the total");
    RequireSampled(cd, itsPolVersion, "PairDensitySampler::RhoPol");
    return s==Spin::Up ? itsRhoUp : itsRhoDn;
}

// <i|v|j>, THE EXACT ADJOINT of whichever route Refresh took (which is why both live on one object):
//   RAW  -- the raw adjoint of the SAME tensor whose applyRaw produced itsRho (box-truncation per level +
//           the analytic gather), so H_xc == dE_xc/dD of the ONE raw discrete functional to machine
//           precision (gate: GPW.RawXCConsistencyFD).  No ball fit anywhere.
//   BALL -- fit v_xc on the {G} ball and contract: the legacy, non-variational pairing.
// Two-axis face (V1.1): the tensor follows TFit==dcmplx for both block scalars; narrow at the end.
template <class U> hmat_t<U> PairDensitySampler::MatrixT(const tobs_t<U>* bs, const rvec_t& v) const
{
    assert((itsRhoVersion!=size_t(-1) || itsPolVersion!=size_t(-1))
           && "PairDensitySampler::Matrix before RefreshForDensity: the adjoint must follow the collocation that "
              "fixed the route");
    const auto& orb=RequireFace<BasisSet::Orbital_DFT_IBS<U,dcmplx>>(*bs, "PairDensitySampler", "basis "+bs->GetID());   // genuine "is it?" cross-cast (throws)
    // ★ THE ADJOINT FOLLOWS THE LINEAGE'S CAPABILITY; rho follows the DENSITY's.  They differ on exactly
    // one iteration and the design already grants it: a matrix-free SEED has no D to collocate, so it can
    // only sample BALL, while the route latch exempts it and iteration 0's energy is discarded anyway.
    // From the first matrix-backed density a GPW lineage always answers RAW, so the pairing is exact from
    // there on -- and the latch makes that a CHECKED property rather than a hope.
    //
    // ⚠ WHY THE TEST IS THE CAPABILITY AND NOT THE SEED FLAG.  A plane-wave lineage never sets applyRaw at
    // all, so it takes the ball fit throughout -- as it always has.  A GPW lineage always has the raw
    // adjoint.  So `does this lineage have one?` decides it, and it can only be asked HERE, with `bs` in
    // hand.  Trying to decide it back in Refresh needs a "is this the seed?" flag, and the polarized seed
    // showed why that is the wrong question: PolarizedSeedCD IS spin-resolved, so it HAS channels and looks
    // matrix-backed from the parent, while its channels carry no D.
    //
    // ⚠ AND WITHOUT THIS a seeded POLARIZED run on a real TRIM block has no adjoint at all -- the ball fit
    // has no FitContraction<double,dcmplx> face -- which would put a grid restriction back on a
    // polarization property, i.e. re-make the conflation this change removed.
    //
    // ▶ THE CAPABILITY TEST IS NOW `BlockAdjoint` RETURNING NULL (2026-09-09), which is the same question
    // asked once per block instead of once per call -- and the answer comes back as the ADJOINT FACE rather
    // than as the tensor, so this function no longer names `applyRawAdjoint` or `PairProjection` at all.  The
    // tensor is dcmplx whichever scalar the BLOCK is (a real TRIM block contracts against the run's complex
    // fit axis, 3c-3), so the narrow stays here.
    if (const qcMesh::MatrixAdjoint<dcmplx>* adj=BlockAdjoint(orb))
        return blazem::NarrowExact<U>(adj->Adjoint(v));
    // A block with no raw pair is a plane-wave lineage, and MakeDensitySampler sends that to the PROJECTED strategy (V-XC-ONE-TERM
    // step 2, 2026-11-09): the ball fit of v that used to answer here lives there now.  Reaching this is a factory defect.
    throw std::logic_error("PairDensitySampler: this orbital block has no raw collocation adjoint (a plane-wave block?) -- the pair "
                           "route cannot assemble H_xc for it; MakeDensitySampler should have chosen the projected strategy");
}
// MY ADJOINT HALF for one block, or null when this lineage has no raw pair (then the BALL fallback answers).
//
// ★ CONSTRUCTED WITH THE RASTER'S OWN ENERGY RULE, and that is the point of the ctor argument (2026-09-09).
// ScreenedMatrixIntegrator's default Integrate is Sum_a w_a f_a; this route's authoritative rule is the
// raster's (Sum f)*Omega/N, which is algebraically the same and DIFFERENT IN THE LAST BITS -- and the
// periodic energies are pinned to it at ten digits.  Handing the rule in at construction means the object
// cannot offer a second, differently-ordered answer, so `Integrate` below and this view agree by
// construction rather than by the caller remembering which to use.
//
// ⚠ The view is CACHED per block because the face returns a reference and a ScreenedMatrixIntegrator
// BORROWS its PairProjection; a temporary would dangle on use.  The tensor itself is the basis's own cached
// one, and the coefficient axis (a raster-sized vector the rule never reads, RasterSize doubles) is ONE vector
// shared by every block's view, so this map holds a view per block, not a table.
template <class U> const qcMesh::MatrixAdjoint<dcmplx>*
PairDensitySampler::BlockAdjoint(const BasisSet::Orbital_DFT_IBS<U,dcmplx>& orb) const
{
    std::lock_guard<std::mutex> lock(itsAdjLock.m);  // k-block workers (KAxisPlan P1): the ↑ and ↓ pairs share a block
    const auto& view=itsAdj.GetOrFill(orb.Instance(), [&]() -> std::optional<ScreenedMatrixIntegrator<dcmplx>>
    {
        const PairProjection<dcmplx>& g=orb.Overlap3C(*itsFitBasis);
        if (!g.applyRawAdjoint) return std::nullopt;     // a plane-wave lineage: the ball fit answers instead
        const BasisSet::G_RasterTransform& r=Raster();
        if (!itsAdjAxis) itsAdjAxis=std::make_shared<const rvec_t>(r.RasterSize(), 0.0);   // sizes the coefficient axis; the RULE does the sum
        // LIFETIME: the lambda captures the raster BY REFERENCE, and that reference points into *itsFitBasis --
        // which this engine co-owns through a shared_ptr, so it outlives every view in this map.  The same
        // invariant ScreenedMatrixIntegrator relies on for the PairProjection it borrows; stated because a stored
        // closure over a reference is the kind of thing that is only safe on purpose.
        return ScreenedMatrixIntegrator<dcmplx>(g, itsAdjAxis, [&r](const rvec_t& f){return r.Integral(f);});
    });
    return view ? &*view : nullptr;
}

chmat_t PairDensitySampler::Matrix(const cobs_t* bs, const rvec_t& v) const {return MatrixT<dcmplx>(bs,v);}
rsmat_t PairDensitySampler::Matrix(const robs_t* bs, const rvec_t& v) const {return MatrixT<double>(bs,v);}

// THE DERIVATIVES OF MatrixT at the fixed field v (GeometryOptimizationPlan §13.2; CellHalf_Design §5; lane B 2026-11-19): the block's raw
// tensor's applyRawAdjointPullback / Virial -- the gather MatrixT runs (applyRawAdjoint), differentiated on the same level fields, screener
// and rule.  A real TRIM block hands its D over widened: its tensor is the run's complex one (TFit = dcmplx), as MatrixT narrows at the end.
namespace
{
template <class U> chmat_t WidenD(const hmat_t<U>& D)
{
    if constexpr (std::is_same_v<U,dcmplx>) return D;
    else { chmat_t c(D.rows()); for (size_t i=0;i<D.rows();i++) for (size_t j=i;j<D.rows();j++) c(i,j)=dcmplx(D(i,j),0.0); return c; }
}
} // namespace

template <class U> const PairProjection<dcmplx>* PairDensitySampler::RawDerivativeTensor(const tobs_t<U>* bs) const
{
    const auto* orb=dynamic_cast<const BasisSet::Orbital_DFT_IBS<U,dcmplx>*>(bs);   // abstract -> abstract: a block without the DFT tier refuses
    if (!orb) return nullptr;
    const PairProjection<dcmplx>& g=orb->Overlap3C(*itsFitBasis);
    return (g.applyRawAdjointPullback && g.applyRawAdjointVirial) ? &g : nullptr;
}
bool PairDensitySampler::CanPullbackMatrix(const cobs_t* bs) const {return RawDerivativeTensor(bs)!=nullptr;}
bool PairDensitySampler::CanPullbackMatrix(const robs_t* bs) const {return RawDerivativeTensor(bs)!=nullptr;}
bool PairDensitySampler::CanVirialMatrix  (const cobs_t* bs) const {return RawDerivativeTensor(bs)!=nullptr;}
bool PairDensitySampler::CanVirialMatrix  (const robs_t* bs) const {return RawDerivativeTensor(bs)!=nullptr;}

Outcome<rvec3vec_t,AutoDiff::NoGradient> PairDensitySampler::MakeMatrixPullback(const cobs_t* bs, const rvec_t& v, const chmat_t& D, const Structure* st) const
{
    const auto* g=RawDerivativeTensor(bs);
    if (!g) return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Fail({"the raw raster XC gather has no geometry gradient on the block "+bs->Name()
                                                             +" (its tensor carries no applyRawAdjointPullback)"});
    return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Ok(g->applyRawAdjointPullback(v, D, st));
}
Outcome<rvec3vec_t,AutoDiff::NoGradient> PairDensitySampler::MakeMatrixPullback(const robs_t* bs, const rvec_t& v, const hmat_t<double>& D, const Structure* st) const
{
    const auto* g=RawDerivativeTensor(bs);
    if (!g) return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Fail({"the raw raster XC gather has no geometry gradient on the real block "+bs->Name()
                                                             +" (its tensor carries no applyRawAdjointPullback)"});
    return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Ok(g->applyRawAdjointPullback(v, WidenD<double>(D), st));
}
Outcome<rmat3_t,AutoDiff::NoGradient> PairDensitySampler::MakeMatrixVirial(const cobs_t* bs, const rvec_t& v, const chmat_t& D, const Structure* st) const
{
    const auto* g=RawDerivativeTensor(bs);
    if (!g) return Outcome<rmat3_t,AutoDiff::NoGradient>::Fail({"the raw raster XC gather has no virial on the block "+bs->Name()
                                                           +" (its tensor carries no applyRawAdjointVirial)"});
    return Outcome<rmat3_t,AutoDiff::NoGradient>::Ok(g->applyRawAdjointVirial(v, D, st));
}
Outcome<rmat3_t,AutoDiff::NoGradient> PairDensitySampler::MakeMatrixVirial(const robs_t* bs, const rvec_t& v, const hmat_t<double>& D, const Structure* st) const
{
    const auto* g=RawDerivativeTensor(bs);
    if (!g) return Outcome<rmat3_t,AutoDiff::NoGradient>::Fail({"the raw raster XC gather has no virial on the real block "+bs->Name()
                                                           +" (its tensor carries no applyRawAdjointVirial)"});
    return Outcome<rmat3_t,AutoDiff::NoGradient>::Ok(g->applyRawAdjointVirial(v, WidenD<double>(D), st));
}

} //namespace

namespace qchem::ChargeDensity
{
// ---- PairGradientSampler: the raster GGA (the derivation is at BasisSet::G_RasterSpectralDerivative) ---------------------------------

PairGradientSampler::PairGradientSampler(fbs_t fb, std::shared_ptr<const qcMesh::SitePartition> sites)
    : PairDensitySampler(fb, std::move(sites))
    , itsSpectral(dynamic_cast<const BasisSet::G_RasterSpectralDerivative*>(fb.get()))   // abstract -> abstract
{
    if (!itsSpectral)
        throw std::invalid_argument("PairGradientSampler: the raster fit basis "+fb->Name()+" cannot differentiate a field on its voxels "
                                    "(G_RasterSpectralDerivative), so a GGA has no density gradient on this raster");
}
const BasisSet::G_RasterSpectralDerivative& PairGradientSampler::Spectral() const {return *itsSpectral;}

namespace
{
rvec3vec_t Interleave(const std::array<rvec_t,3>& g)
{
    rvec3vec_t out(g[0].size());
    for (size_t q=0;q<out.size();q++) out[q]=rvec3_t(g[0][q], g[1][q], g[2][q]);
    return out;
}
}

const rvec3vec_t& PairGradientSampler::GradRhoPol(const ρ* cd, const Spin& s) const
{
    RequireSampled(cd, itsGradVersion, "PairGradientSampler::GradRhoPol");
    return s==Spin::Down ? itsGradDn : itsGradUp;
}

void PairGradientSampler::RefreshGradientForDensity(const ρ* cd) const
{
    RefreshForDensity(cd, true);
    SampleOnce(cd, itsGradVersion, [&]
    {
        qchem::report::Timed timed("scf: XC raster grad-rho (spectral, per channel)");
        itsGradUp=Interleave(Spectral().SpectralGradient(RhoPol(cd, Spin::Up)));
        itsGradDn=Interleave(Spectral().SpectralGradient(RhoPol(cd, Spin::Down)));
    });
}

const rvec_t& PairGradientSampler::Rho(const ρ* cd) const
{
    RequireSampled(cd, itsRhoSumVersion, "PairGradientSampler::Rho");
    return itsRhoSum;
}

void PairGradientSampler::RefreshForDensity(const ρ* cd, bool polarized) const
{
    PairDensitySampler::RefreshForDensity(cd, true);
    if (!polarized) SampleOnce(cd, itsRhoSumVersion, [&]{itsRhoSum=RhoPol(cd, Spin::Up)+RhoPol(cd, Spin::Down);});
}

rvec_t PairGradientSampler::EffectivePotential(const rvec_t& v, const rvec3vec_t& w) const
{
    if (w.size()!=v.size()) throw std::invalid_argument("PairGradientSampler: w and v are not on the same raster");
    std::array<rvec_t,3> wc{rvec_t(w.size()), rvec_t(w.size()), rvec_t(w.size())};
    for (size_t q=0;q<w.size();q++) { wc[0][q]=w[q].x; wc[1][q]=w[q].y; wc[2][q]=w[q].z; }
    const rvec_t div=Spectral().SpectralDivergence(wc);
    rvec_t veff(v.size());
    for (size_t q=0;q<v.size();q++) veff[q]=v[q]-div[q];
    return veff;
}
chmat_t PairGradientSampler::Matrix(const cobs_t* bs, const rvec_t& v, const rvec3vec_t& w) const
{
    return PairDensitySampler::Matrix(bs, EffectivePotential(v, w));
}
rsmat_t PairGradientSampler::Matrix(const robs_t* bs, const rvec_t& v, const rvec3vec_t& w) const
{
    return PairDensitySampler::Matrix(bs, EffectivePotential(v, w));
}

// THE NAMED REFUSALS (OpenWork §3B): the setup refuses these combinations first (policy GGARoute); reaching one here is a broken contract.
std::array<cvec_t,3> PairGradientSampler::SampleGradient(const TransitionDensity<dcmplx>&, const Spin&) const
{
    throw std::logic_error("PairGradientSampler: the GGA response kernel on the uniform XC raster is not built (OpenWork §3B) -- the setup "
                           "should have refused it (policy GGARoute); state the Becke XC mesh for GGA linear response");
}
mat_t<dcmplx> PairGradientSampler::Matrix(const cobs_t*, const cobs_t*, const cvec_t&, const std::array<cvec_t,3>&, const rvec3_t&) const
{
    throw std::logic_error("PairGradientSampler: the GGA response kernel on the uniform XC raster is not built (OpenWork §3B) -- the setup "
                           "should have refused it (policy GGARoute); state the Becke XC mesh for GGA linear response");
}
// THE GGA FORCE AND VIRIAL (step R3; the physics at the declaration): the LDA pair derivatives at the fixed scalar v - div w.
Outcome<rvec3vec_t,AutoDiff::NoGradient> PairGradientSampler::MakeMatrixPullbackGGA(const cobs_t* bs, const rvec_t& v, const rvec3vec_t& w, const chmat_t& D, const Structure* st) const
{return MakeMatrixPullback(bs, EffectivePotential(v, w), D, st);}
Outcome<rvec3vec_t,AutoDiff::NoGradient> PairGradientSampler::MakeMatrixPullbackGGA(const robs_t* bs, const rvec_t& v, const rvec3vec_t& w, const hmat_t<double>& D, const Structure* st) const
{return MakeMatrixPullback(bs, EffectivePotential(v, w), D, st);}
Outcome<rmat3_t,AutoDiff::NoGradient> PairGradientSampler::MakeMatrixVirialGGA(const cobs_t* bs, const rvec_t& v, const rvec3vec_t& w, const chmat_t& D, const Structure* st) const
{return MakeMatrixVirial(bs, EffectivePotential(v, w), D, st);}
Outcome<rmat3_t,AutoDiff::NoGradient> PairGradientSampler::MakeMatrixVirialGGA(const robs_t* bs, const rvec_t& v, const rvec3vec_t& w, const hmat_t<double>& D, const Structure* st) const
{return MakeMatrixVirial(bs, EffectivePotential(v, w), D, st);}
// The k-fold: block by block (each block's own {v, w}), the first refusal the answer.
Outcome<rvec3vec_t,AutoDiff::NoGradient> PairGradientSampler::MakeMatrixPullbackBlocksGGA(const SampledBlocksGGA<dcmplx>& b, const Structure* st) const
{
    using R=Outcome<rvec3vec_t,AutoDiff::NoGradient>;
    rvec3vec_t F;
    auto add=[&](const R& r) -> bool
    {
        if (!r) return false;
        if (F.size()==0) F=*r;
        else for (size_t a=0;a<F.size();a++) F[a]+=(*r)[a];
        return true;
    };
    for (const auto& x : b.blocks) if (auto r=MakeMatrixPullbackGGA(x.bs, *x.v, *x.w, *x.D, st); !add(r)) return r;
    for (const auto& x : b.real)   if (auto r=MakeMatrixPullbackGGA(x.bs, *x.v, *x.w, *x.D, st); !add(r)) return r;
    return R::Ok(F);
}
Outcome<rmat3_t,AutoDiff::NoGradient> PairGradientSampler::MakeMatrixVirialBlocksGGA(const SampledBlocksGGA<dcmplx>& b, const Structure* st) const
{
    using R=Outcome<rmat3_t,AutoDiff::NoGradient>;
    rmat3_t V(0,0,0, 0,0,0, 0,0,0);
    for (const auto& x : b.blocks) { auto r=MakeMatrixVirialGGA(x.bs, *x.v, *x.w, *x.D, st); if (!r) return r; V+=*r; }
    for (const auto& x : b.real)   { auto r=MakeMatrixVirialGGA(x.bs, *x.v, *x.w, *x.D, st); if (!r) return r; V+=*r; }
    return R::Ok(V);
}
} // namespace qchem::ChargeDensity
