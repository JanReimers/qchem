// File: ChargeDensity/Internal/Imp/DensitySampler_FitAtPoints.C  XC of a fitted density at a point set: the decorator and its fit spaces.
//
// V-XC-ONE-TERM step 4 (lane S, 2026-11-14): a PW Vxc fit on a Becke XC mesh.  A decorator over the raster strategy (see the class note):
// its exact forward/adjoint pair, plus the exact pair raster -> ball -> points (forward FFT and truncation, then the direct synthesis)
// and back (the ball's projection from the points, then the inverse FFT).  First built ON the projected strategy's ball projector and
// fitter: exact on plane-wave orbitals (FD 7e-14) but 0.7% off dE/dD on a GPW block, whose ball projection and fitter contraction are
// not one pair there.  Composing with the raster strategy's own Rho/Matrix pair is what makes it exact on both.
module;
#include <cassert>
module qchem.ChargeDensity.Internal.DensitySampler;
import std.compat;
import qchem.NanMax;   // NanMax / NanMin: a max or min that keeps a NaN (D-NAN-SWALLOW-PROD)
import qchem.ChargeDensity;
import qchem.BasisSet.G_FieldEvaluator;
import qchem.BasisSet.Orbital_1E_IBS;   // the periodic A1 Gamma block's overlap and point values
import qchem.Reporting;
import qchem.Timing;      // the timing ledger
import qchem.Blaze;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem::ChargeDensity
{

// ---- the plane-wave ball as a fit space ---------------------------------------------------------------------------------------------
BallFitSpace::BallFitSpace(std::shared_ptr<const BasisSet::cFIT_SF_ABS> fb, BasisSet::FitQuadrature points)
    : itsFitBasis(std::move(fb)), itsPoints(std::move(points))
{
    if (!itsFitBasis) throw std::logic_error("BallFitSpace: needs the ball");
    if (!itsPoints.GetMesh() || itsPoints.GetMesh()->size()==0) throw std::logic_error("BallFitSpace: a point set with no points");
    if (!dynamic_cast<const BasisSet::G_RasterTransform*>(itsFitBasis.get()) || !dynamic_cast<const BasisSet::G_FieldEvaluator*>(itsFitBasis.get()))
        throw std::logic_error("BallFitSpace: the fit basis must transform on a raster and evaluate / project its field at points");
}

// ---- the decorator --------------------------------------------------------------------------------------------------------------------
FitAtPointsDensitySampler::FitAtPointsDensitySampler(std::shared_ptr<const FitSpace> fit, std::shared_ptr<const DensitySampler> raster, BasisSet::FitQuadrature points,
                                                     const SamplingAccuracy& accuracy)
    : itsFit(std::move(fit)), itsRaster(std::move(raster)), itsPoints(std::move(points)), itsAccuracy(accuracy)
{
    if (!itsFit || !itsRaster) throw std::logic_error("FitAtPointsDensitySampler: needs the fit space and its raster strategy");
    if (!itsPoints.GetMesh() || itsPoints.GetMesh()->size()==0) throw std::logic_error("FitAtPointsDensitySampler: a point set with no points");
}

double FitAtPointsDensitySampler::Integrate(const rvec_t& f) const
{
    const rvec_t& w=itsPoints.GetMesh()->Weights();
    assert(f.size()==w.size());
    double s=0.0;
    for (size_t g=0; g<w.size(); g++) s+=w[g]*f[g];
    return s;
}

// raster rho -> rho~ on the ball (the forward FFT, normalised /N, gathered on the ball's own {G}) -> the series at each point.
rvec_t BallFitSpace::AtPoints(const rvec_t& onRaster) const
{
    qchem::report::Timed timed("scf: XC ball synthesis at the Becke points");
    const auto& raster=RequireFace<BasisSet::G_RasterTransform>(*itsFitBasis, "FitAtPoints sampler", "the fit basis");   // checked at construction
    const auto& field =RequireFace<BasisSet::G_FieldEvaluator>(*itsFitBasis, "FitAtPoints sampler", "the fit basis");
    const ΔG_Map rhoTilde=raster.FieldCoeffs(raster.ForwardFFT(onRaster));
    const rvec3vec_t& R=itsPoints.GetMesh()->Points();
    rvec_t rho(R.size());
#ifdef QCHEM_OPENMP
    #pragma omp parallel for schedule(static) num_threads(qchem::InnerThreads())
#endif
    for (size_t g=0; g<R.size(); g++) rho[g]=field.EvalField(rhoTilde, R[g]);
    return rho;
}

// v at my points -> v~(G) = (1/Omega) sum_g w_g v_g e^{-iG.r_g} on the ball -> the band-limited field on the raster.  The raster strategy's
// Matrix(v_raster) is sum_k (Omega/N) v_k d rho_k/dD, and dE/d rho_k = (Omega/N) v_fit(r_k) for E = sum_g w_g e(rho_P(r_g)): no other factor.
rvec_t BallFitSpace::OnRaster(const rvec_t& atPoints) const
{
    qchem::report::Timed timed("scf: XC ball projection from the Becke points");
    const auto& raster=RequireFace<BasisSet::G_RasterTransform>(*itsFitBasis, "FitAtPoints sampler", "the fit basis");
    const auto& field =RequireFace<BasisSet::G_FieldEvaluator>(*itsFitBasis, "FitAtPoints sampler", "the fit basis");
    return raster.RhoOnGrid(field.ProjectField(itsPoints.GetMesh()->Points(), itsPoints.GetMesh()->Weights(), atPoints));
}

void FitAtPointsDensitySampler::ReportHealth(const rvec_t& rhoP, double N) const
{
    double minRho=rhoP.size() ? rhoP[0] : 0.0;
    for (double x : rhoP) minRho=qchem::NanMin(minRho, x);   // a NaN rho is reported, never skipped
    const double dq=Integrate(rhoP)-N;
    const double target=itsAccuracy.target;   // 0 = the run stated no target: report, and warn on a negative density only
    {
        qchem::report::Scope here("xcFitAtPoints");
        qchem::report::Set("fitSpace", itsFit->Name());
        qchem::report::Set("chargeError", dq);
        qchem::report::Set("minRho", minRho);
        qchem::report::Set("chargeTarget", target);
        itsFit->ReportHealthFacts();
    }
    const bool overCharge= target>0.0 && std::fabs(dq)>target, negative= minRho<0.0;
    if (!itsAnnounced || (overCharge && !itsWarnedCharge) || (negative && !itsWarnedNegative))
    {
        std::cout << "[xc fit at points] " << itsFit->Name() << ": charge error " << dq << " e (target " << target << ")  min rho_P " << minRho;
        if (overCharge) std::cout << "  WARNING: the fit misses the charge target (no eps sizing of the fit yet)";
        if (negative)   std::cout << "  WARNING: rho_P < 0 at some points (a sharp cut rings, pin 1; a fit undershoots): XC drops them";
        std::cout << std::endl;
        itsAnnounced=true; itsWarnedCharge|=overCharge; itsWarnedNegative|=negative;
    }
}

void FitAtPointsDensitySampler::RefreshForDensity(const ρ* cd, bool polarized) const
{
    itsRaster->RefreshForDensity(cd, polarized);
    auto synthesize=[&](const rvec_t& r, rvec_t& out, rvec_t& from)   // true when the raster's sample changed
    {
        if (r.size()==from.size() && r==from) return false;
        out=itsFit->AtPoints(r); from=r;
        return true;
    };
    if (polarized) SampleOnce(cd, itsPolVersion, [&]
    {
        synthesize(itsRaster->RhoPol(cd, Spin::Up), itsRhoUp, itsUpFrom);
        // the health of the total: once both channels are synthesized for the same density
        if (synthesize(itsRaster->RhoPol(cd, Spin::Down), itsRhoDn, itsDnFrom)) ReportHealth(rvec_t(itsRhoUp+itsRhoDn), cd->GetTotalCharge());
    });
    else SampleOnce(cd, itsRhoVersion, [&]
    {
        if (synthesize(itsRaster->Rho(cd), itsRho, itsRhoFrom)) ReportHealth(itsRho, cd->GetTotalCharge());
    });
}
const rvec_t& FitAtPointsDensitySampler::Rho(const ρ* cd) const
{
    RequireSampled(cd, itsRhoVersion, "FitAtPointsDensitySampler::Rho");
    return itsRho;
}
const rvec_t& FitAtPointsDensitySampler::RhoPol(const ρ* cd, const Spin& s) const
{
    RequireSampled(cd, itsPolVersion, "FitAtPointsDensitySampler::RhoPol");
    return s==Spin::Up ? itsRhoUp : itsRhoDn;
}

chmat_t FitAtPointsDensitySampler::Matrix(const cobs_t* bs, const rvec_t& v) const {return itsRaster->Matrix(bs, itsFit->OnRaster(v));}
rsmat_t FitAtPointsDensitySampler::Matrix(const robs_t* bs, const rvec_t& v) const {return itsRaster->Matrix(bs, itsFit->OnRaster(v));}

cvec_t FitAtPointsDensitySampler::Sample(const TransitionDensity<dcmplx>&, const Spin&) const
{
    throw std::logic_error("FitAtPointsDensitySampler::Sample: a linear response on the fit-at-points XC route is not realized");
}
mat_t<dcmplx> FitAtPointsDensitySampler::Matrix(const cobs_t*, const cobs_t*, const cvec_t&, const rvec3_t&) const
{
    throw std::logic_error("FitAtPointsDensitySampler: the transition adjoint on the fit-at-points XC route is not realized");
}

} //namespace

// ---- the periodic A1 Gaussian set as a fit space (V-XC-ONE-TERM step 6) ----------------------------------------------------------------
namespace qchem::ChargeDensity
{

static const BasisSet::Orbital_1E_IBS<double>& RequireBlock(const std::shared_ptr<const BasisSet::Orbital_1E_IBS<double>>& a1)
{
    if (!a1) throw std::logic_error("GaussianFitSpace: needs the periodic A1 block");
    return *a1;
}
static const Symmetry::GroupPtr& RequireForces(const LatticeSummedSet& a1)
{
    if (!a1.forces) throw std::logic_error("GaussianFitSpace: the periodic A1 block came without the translations it is summed over");
    return a1.forces;
}
GaussianFitSpace::GaussianFitSpace(const LatticeSummedSet& a1, BasisSet::FitQuadrature points)
    : GaussianFitSpace(RequireBlock(a1.set).MakeOverlap(), [b=a1.set](const rvec3vec_t& R) {return rmat_t((*b)(R));}, std::move(points),
                       "the periodic A1 Gaussian set", RequireForces(a1))   // lattice-summed at Gamma: T of its cell
{}
GaussianFitSpace::GaussianFitSpace(const rsmat_t& S, Evaluator eval, BasisSet::FitQuadrature points, std::string name,
                                   Symmetry::GroupPtr forces)
    : itsEval(std::move(eval)), itsPoints(std::move(points)), itsName(std::move(name)), itsForces(std::move(forces))
{
    if (!itsEval) throw std::logic_error("GaussianFitSpace: needs the set's evaluator at points");
    if (!itsForces) throw std::logic_error("GaussianFitSpace: needs the group its set forces (Forces)");
    if (!itsPoints.GetMesh() || itsPoints.GetMesh()->size()==0) throw std::logic_error("GaussianFitSpace: a point set with no points");
    // S^-1, robust to a near-dependent set: S = V diag(w) V^T, the modes below kMetricRelTol x w_max dropped and REPORTED.
    const size_t n=S.rows();
    rsmat_t Sd(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) Sd(i,j)=S(i,j);
    rvec_t w; rmat_t V;
    blazem::eigen(Sd, w, V);
    double wmax=0.0;
    for (size_t k=0;k<n;k++) wmax=qchem::NanMax(wmax, w[k]);
    if (std::isnan(wmax))   // a NaN would drop no mode and invert the metric anyway (D-NAN-SWALLOW-PROD)
        throw std::runtime_error("FitAtPointsDensitySampler: the fit metric has a NaN eigenvalue");
    size_t dropped=0;
    for (size_t k=0;k<n;k++) if (w[k]<kMetricRelTol*wmax) dropped++;
    if (dropped)
    {
        qchem::report::Set("a1MetricModesDropped", (long)dropped);
        qchem::report::Set("a1MetricFloor", kMetricRelTol*wmax);
        std::cout<<"["<<itsName<<"] the overlap metric of "<<n<<" functions is near-singular: "<<dropped<<" mode(s) below the floor "
                 <<kMetricRelTol*wmax<<" (= "<<kMetricRelTol<<" x the largest eigenvalue) are dropped"<<std::endl;
    }
    itsSinv=rsmat_t(n);
    for (size_t i=0;i<n;i++)
        for (size_t j=i;j<n;j++)
        {
            double s=0.0;
            for (size_t k=0;k<n;k++) if (w[k]>=kMetricRelTol*wmax) s+=V(i,k)*V(j,k)/w[k];
            itsSinv(i,j)=s;
        }
    // THE METRIC GAP: the XC quadrature's metric Phi^T w Phi against the analytic S, streamed in chunks.
    {
        const rvec3vec_t& R=itsPoints.GetMesh()->Points();
        const rvec_t&     W=itsPoints.GetMesh()->Weights();
        rmat_t Sq(n, n, 0.0);
        for (size_t lo=0; lo<R.size(); lo+=2048)
        {
            const size_t hi=std::min(R.size(), lo+2048);
            rvec3vec_t sub(hi-lo);
            for (size_t g=lo; g<hi; g++) sub[g-lo]=R[g];
            const rmat_t P=itsEval(sub);
            for (size_t g=lo; g<hi; g++) for (size_t a=0; a<n; a++) { const double wa=W[g]*P(g-lo,a); for (size_t b=0; b<n; b++) Sq(a,b)+=wa*P(g-lo,b); }
        }
        double num=0.0, den=0.0;
        for (size_t a=0; a<n; a++) for (size_t b=0; b<n; b++) { const double d=S(a,b)-Sq(a,b); num+=d*d; den+=S(a,b)*S(a,b); }
        itsMetricGap=std::sqrt(num/std::max(den, 1e-300));
        qchem::report::Set("a1MetricGap", itsMetricGap);
        std::cout<<"["<<itsName<<"] metric gap ||S - Phi^T w Phi|| / ||S|| = "<<itsMetricGap<<" on "<<R.size()<<" XC points"
                 <<(itsMetricGap>1e-3 ? "  WARNING: the XC mesh does not resolve the set's functions (R is not a projector there)" : "")<<std::endl;
    }
    // The footprint facts, one level in: what streaming saves, against what a stored table would cost (the policy layer judges them).
    qchem::report::Set("a1Functions", (long)n);
    qchem::report::Set("a1XCPoints", (long)itsPoints.GetMesh()->size());
}

// Phi(R) evaluated in chunks of points (the block's image-summed bulk evaluation): never the whole table at once.
static constexpr size_t kA1Chunk=2048;
rvec_t GaussianFitSpace::PhiT(const rvec3vec_t& R, const rvec_t& f) const
{
    assert(f.size()==R.size());
    const size_t n=NumFunctions(), nblk=(R.size()+kA1Chunk-1)/kA1Chunk;
    std::vector<rvec_t> part(nblk, rvec_t(n, 0.0));   // one partial per chunk: a deterministic sum at any thread count
#ifdef QCHEM_OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(qchem::InnerThreads())
#endif
    for (size_t b=0; b<nblk; b++)
    {
        const size_t lo=b*kA1Chunk, hi=std::min(R.size(), lo+kA1Chunk);
        rvec3vec_t sub(hi-lo);
        for (size_t g=lo; g<hi; g++) sub[g-lo]=R[g];
        const rmat_t P=itsEval(sub);
        for (size_t g=lo; g<hi; g++) for (size_t a=0; a<n; a++) part[b][a]+=P(g-lo,a)*f[g];
    }
    rvec_t out(n, 0.0);
    for (const auto& p : part) out+=p;
    return out;
}
rvec_t GaussianFitSpace::Phi(const rvec3vec_t& R, const rvec_t& c) const
{
    const size_t n=NumFunctions(), nblk=(R.size()+kA1Chunk-1)/kA1Chunk;
    rvec_t out(R.size(), 0.0);
#ifdef QCHEM_OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(qchem::InnerThreads())
#endif
    for (size_t b=0; b<nblk; b++)
    {
        const size_t lo=b*kA1Chunk, hi=std::min(R.size(), lo+kA1Chunk);
        rvec3vec_t sub(hi-lo);
        for (size_t g=lo; g<hi; g++) sub[g-lo]=R[g];
        const rmat_t P=itsEval(sub);
        for (size_t g=lo; g<hi; g++) { double s=0.0; for (size_t a=0; a<n; a++) s+=P(g-lo,a)*c[a]; out[g]=s; }
    }
    return out;
}

rvec_t GaussianFitSpace::Resample(const rvec_t& atPoints) const
{
    qchem::report::Timed timed("scf: XC A1 fit of v");
    const rvec_t& w=itsPoints.GetMesh()->Weights();
    rvec_t wv(atPoints.size());
    for (size_t g=0; g<wv.size(); g++) wv[g]=w[g]*atPoints[g];
    const rvec_t c=itsSinv*PhiT(itsPoints.GetMesh()->Points(), wv);
    return Phi(itsPoints.GetMesh()->Points(), c);
}

rvec_t GaussianFitSpace::AtPoints(const rvec_t&) const
{
    throw std::invalid_argument("GaussianFitSpace::AtPoints: "+itsName+" would hand XC its projection P rho, not rho[D] (doc/Pins.md pin 28; the "
                                "projected cell was deleted with the rho axis, 2026-11-15) -- this fit space serves the fitted potential's v only");
}

void GaussianFitSpace::ReportHealthFacts() const {qchem::report::Set("metricGap", itsMetricGap);}

// ---- the multipole channels as a fit space (FittedVxc's retirement) ---------------------------------------------------------------------
MultipoleFitSpace::MultipoleFitSpace(std::shared_ptr<const qcMesh::SiteMultipoles> sites, BasisSet::FitQuadrature points)
    : itsSites(std::move(sites)), itsPoints(std::move(points))
{
    if (!itsSites) throw std::logic_error("MultipoleFitSpace: needs the site multipoles");
    if (!itsPoints.GetMesh() || itsPoints.GetMesh()->size()==0) throw std::logic_error("MultipoleFitSpace: a point set with no points");
    // Each channel's divisor, the RadialSphere weight r_i^2 dr_i (the layout of SiteMultipoles::Flatten: site, radial node, lm).
    const auto& W=itsSites->RadialSphereWeights();
    const size_t nLM=itsSites->NumLM();
    itsDiagonal=rvec_t(itsSites->NumChannels());
    size_t k=0;
    for (size_t a=0; a<itsSites->NumSites(); a++)
        for (size_t i=0; i<W.size(); i++)
            for (size_t c=0; c<nLM; c++) itsDiagonal[k++]=W[i];
}
rvec_t MultipoleFitSpace::AtPoints(const rvec_t&) const
{
    throw std::logic_error("MultipoleFitSpace::AtPoints: the projected multipole cell (xc.rho fit x the multipole Vxc fit) is not realized -- "
                           "the channels are a dual pair, not a projection self-adjoint in the XC weights (an X cell of VxcProductSpace)");
}
rvec_t MultipoleFitSpace::Resample(const rvec_t& x) const
{
    qchem::report::Timed timed("scf: XC multipole fit of v");
    const rvec_t& w=itsPoints.GetMesh()->Weights();
    if (x.size()!=w.size()) throw std::logic_error("MultipoleFitSpace::Resample: a field on "+std::to_string(x.size())+" points for a mesh of "
                                                   +std::to_string(w.size()));
    rvec_t q(x.size());
    for (size_t g=0; g<q.size(); g++) q[g]=w[g]*x[g];
    rvec_t c=itsSites->Flatten(itsSites->Moments(q));
    for (size_t a=0; a<c.size(); a++) c[a]/=itsDiagonal[a];
    return itsSites->Synthesize(itsSites->Split(c));
}

// ---- the fitted-potential cell -------------------------------------------------------------------------------------------------------
FittedPotentialDensitySampler::FittedPotentialDensitySampler(std::shared_ptr<const FitSpace> fit, std::shared_ptr<const DensitySampler> inner)
    : tFittedPotentialDensitySampler<dcmplx>(std::move(fit), inner), itsInner(std::move(inner))
{}
cvec_t FittedPotentialDensitySampler::Sample(const TransitionDensity<dcmplx>&, const Spin&) const
{
    throw std::logic_error("FittedPotentialDensitySampler::Sample: a linear response on the fitted-potential cell is not realized");
}
mat_t<dcmplx> FittedPotentialDensitySampler::Matrix(const cobs_t*, const cobs_t*, const cvec_t&, const rvec3_t&) const
{
    throw std::logic_error("FittedPotentialDensitySampler: the transition adjoint on the fitted-potential cell is not realized");
}

} //namespace
