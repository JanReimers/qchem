// File: ChargeDensity/DensitySampler.C  The SCF iteration's rho on a fit basis's sampling axis --
//! \file ChargeDensity/DensitySampler.C
//! \brief The SCF iteration's rho on a fit basis's sampling axis -- the ABSTRACT face and its factory.
//! \ingroup qcChargeDensity
// the ABSTRACT face and its factory.  Nothing else.
//
// ★★ WHY IT LIVES IN qcChargeDensity (R1.0e, settled 2026-09-10).  Its whole interface takes a
// `const ρ*` -- RefreshForDensity, Rho, RhoPol -- so the DAG decides the question
// before taste gets a vote: qcChargeDensity sits ABOVE qcFitting, which means qcFitting could not host this
// even if it wanted to (it cannot import qchem.ChargeDensity).  And it does not want to: every reference to
// this engine in qcFitting is a COMMENT citing it as precedent.  qcChargeDensity, by contrast, already
// describes how its own classes serve this consumer in five places (IrrepCD::ProjectOnto, the RhoPol
// cross-cast, DensityMixer, FourierDensity).
//
// ⇒ It was never an XC-library citizen.  It touches a functional ZERO times; a Hartree term or a +U
// projector would want the same object, which is why it stopped being called `XC_Quadrature` (2026-09-09)
// and why it stopped living in qcHamiltonian (here).  Moved BEFORE DFT+U is written against it, because
// moving it afterwards would churn +U too.
//
// ★ THE SPLIT IS THE PROJECT'S STANDING PATTERN (user, 2026-09-10: *"abstract interface + factory and
// concrete imp internal is a consistent pattern for this project.  Give the clients what they need and
// nothing more."*):
//   - HERE, public:  the abstract `DensitySampler` + `MakeDensitySampler`.  That is the whole client surface.
//   - `qchem.ChargeDensity.Internal.DensitySampler`: the two concrete strategies.  A client never names one.
// The factory is DEFINED in this module's own Imp unit, which may import the Internal module -- so the
// concretes stay invisible to everyone above.
module;
#include <cassert>
export module qchem.ChargeDensity.DensitySampler;
import std.compat;
import qchem.BasisSet;                      // BasisSet_DFT (the orbital basis set a sampler is built with), the fit-basis faces
import qchem.BasisSet.Orbital_1E_IBS;       // Orbital_1E_IBS<double>: the periodic A1 Gamma block
import qchem.BasisSet.Fit_Types;            // FitQuadrature
import qchem.ChargeDensity.Types;           // tobs_t/cobs_t/robs_t -- this library has its OWN, identical to the
                                            // qcHamiltonian typedefs the engine used to borrow (R1.0e, 2026-09-10)
                                            // with no Hamiltonian dependency of its own; it moves with the engine
import qchem.ChargeDensity;
export import qchem.ChargeDensity.TransitionDensity;   // Sample: δρ of a linear response (R2)
import qchem.Mesh;                          // qcMesh::Mesh/MeshParams (the quadrature the engine integrates on)
import qchem.Mesh.SiteMultipoles;           // the multipole fitted-potential cell's channels
export import qchem.Mesh.SitePartition;     // qcMesh::SitePartition: MakeDensitySampler's site-partition argument
export import qchem.Mesh.Integrator;        // qcMesh::MatrixAdjoint -- the ONE face this engine names
export import qchem.BasisSet.IrrepFold;     // FoldPlan: the factories' which-blocks-fold argument (D-KFOLDABLE-CAST; molecular: D-IRREPFOLD-SALC)
import qchem.Types;
import qchem.XCSourceRoute;                      // XCSourceRoute: the XC-from-D route the singles strategy is handed
import qchem.Symmetry.Group;                 // Symmetry::GroupPtr: what a fit FORCES (Forces, Group face step 3a)
import qchem.Mesh.Recipe;                    // SamplingSlot (FourierTarget's slot), SamplingAccuracy

export namespace qchem::ChargeDensity
{

// The density names this engine consumes, pulled in EXPLICITLY rather than inherited from
// qchem.Hamiltonian.  The engine must not import the term face -- that is the dependency the extraction
// exists to break -- so it states for itself what it takes.  This list IS the engine's coupling to
// qcChargeDensity, and it is what makes qcFitting an illegal home (see the header).
using ChargeDensity::ρ;
using ChargeDensity::cDM_CD;

//! \brief WHICH \f$\rho\f$ a sampled raster came from -- the pin-28 audit (doc/Pins.md pin 28: XC sees \f$\rho[D]\f$,
//! never a fitted \f$\rho\f$).  One value per sampling; the XC term records the one its \f$V_{xc}\f$ build saw.
enum class XCRhoSource
{
    DM,           //!< \f$\rho[D]\f$ of a density matrix, pointwise
    CuspDeficit,  //!< N4: \f$\tilde\rho_{mix}+(\rho[D]-\tilde\rho_{fit})\f$ -- pin 28's exception 2, in its legal form
    DMSource,     //!< the wholesale retained-D route (policy.xcFromDM): a damped mix of \f$\rho[D]\f$
    Shadow,       //!< the raster route's RAW shadow of a mixed density: \f$\rho[D]\f$ collocated, Kerker-mixed on the raster
    //! An EXACT fit of \f$\rho[D]\f$: rho always goes through the fit (user's definition, 2026-10-26: that keeps the SCF loop
    //! basis-independent), and for a plane-wave orbital basis whose fit ball holds every pair difference (\c G_OrbitalPairBall,
    //! >= 4 Ecut) the fit is Parseval-exact -- \f$\rho[D]\f$ to roundoff.  Legal under pin 28.
    ExactFit,
    Fitted,       //!< an INEXACT fit / projected field (the seed, a bare \f$\tilde\rho_{mix}\f$, a truncated ball) -- legal only for the seed
    // (Projected, the stated-Pρ cell, is RETIRED with the ρ axis: user 2026-11-15, pin 28.)
};
//! The short label the SCF trace's "XC ρ" column prints for \a s.
inline const char* ShortName(XCRhoSource s)
{
    switch (s)
    {
        case XCRhoSource::DM:          return "DM";
        case XCRhoSource::CuspDeficit: return "cusp";
        case XCRhoSource::DMSource:    return "DMsrc";
        case XCRhoSource::Shadow:      return "shadow";
        case XCRhoSource::ExactFit:    return "fit=";
        case XCRhoSource::Fitted:      return "fitted";
    }
    assert(false && "ShortName: unhandled XCRhoSource");
    return "?";
}

//! \brief THE PIN-28 CERTIFICATE of one \f$V_{xc}\f$ build, FAIL CLOSED (user ruling 2026-11-15; doc/Pins.md pin 28): the DENSITY's own answer
//! (\a densityIsRhoD = \c ρ::HasNoFitComponent, true only for \c IrrepCD_Core and composites of it) AND how the SAMPLER handed
//! it to XC (\a s), or one of pin 28's NAMED exception routes.  Certified:
//!   - pointwise \f$\rho[D]\f$: \c DM or \c ExactFit (a fit that holds every pair) on a density that is \f$\rho[D]\f$;
//!   - exception 2, the Kerker step: \c CuspDeficit (\f$\tilde\rho_{mix}+(\rho[D]-\tilde\rho_{fit})\f$; the SCF also checks a G filter
//!     sits beside it), \c Shadow (its raster form: \f$\rho[D]\f$ collocated, mixed on the raster), and \c ExactFit on a MIXED density
//!     (the cusp deficit of an exact fit is zero, so \f$\tilde\rho_{mix}\f$ IS that form; labelled "fit=mix");
//!   - \c DMSource: \c policy.xcFromDM, a declared CP2K-deviation route (a damped mix of \f$\rho[D]\f$ via the retained D), certified only
//!     as that named route and labelled so in the trace.
//! Everything else -- \c Fitted, a \c DM label on a density that is not \f$\rho[D]\f$, any value added later and not listed -- is uncertified,
//! and the SCF throws on it past the seed.
inline bool CertifiesRhoD(XCRhoSource s, bool densityIsRhoD)
{
    switch (s)
    {
        case XCRhoSource::DM:          return densityIsRhoD;
        case XCRhoSource::ExactFit:    return true;          // rho[D] when the density is; exception 2 with a zero deficit when it is mixed
        case XCRhoSource::CuspDeficit:
        case XCRhoSource::Shadow:
        case XCRhoSource::DMSource:    return true;          // the named routes
        case XCRhoSource::Fitted:      return false;
    }
    return false;
}
//! The trace's XC ρ label for one \f$V_{xc}\f$ build: the source's \c ShortName, except an exact fit of a MIXED density ("fit=mix", the
//! exception-2 form) so the column shows which of \c CertifiesRhoD's cases certified it.
inline const char* CertificateLabel(XCRhoSource s, bool densityIsRhoD)
{
    return s==XCRhoSource::ExactFit && !densityIsRhoD ? "fit=mix" : ShortName(s);
}

//! \brief THE XC QUADRATURE: ONE OBJECT WITH TWO ADJOINT-PAIRED FACES -- \f$\rho\f$ at the points from
//! the density, and \f$\langle i|v|j\rangle\f$ from a field at those SAME points.
//!
//! WHY THEY ARE ONE OBJECT AND NOT TWO AXES (doc/OpenWork.md, "separation of concerns in the XC terms").
//! \f$H=\partial E/\partial D\f$ holds only if the integrate-back is the EXACT ADJOINT of the collocation
//! ON THE SAME TRUNCATED OPERATOR -- what the \c GPW.RawXCConsistencyFD gate enforces.  Split the two
//! across separate owners and a mismatch becomes EXPRESSIBLE: measured 2026-08-22, an unscreened singles
//! \f$\rho\f$ paired with a screened pair \f$H\f$ sent Si from 14 to 60 iterations and moved E by 35 μHa.
//! With both faces on one type, the pairing is a class invariant instead of a convention, and "GDM just
//! works" stops resting on discipline.
//!
//! The two implementations below are a COST/TRUNCATION STRATEGY, not a semantics: on the same points both
//! compute \f$H_{ij}=\sum_g w_g v(r_g)\chi_i(r_g)\chi_j(r_g)\f$, differing only in evaluation order and
//! hence in what each truncates (the pair route's ε-screening and multigrid boxes).  Neither always wins --
//! pair scales with the SCREENED pair count, singles with \f$n_{pts}n^2\f$ -- so which one runs is decided
//! by \c MakeDensitySampler from the fit basis's capabilities, once, and LATCHED for the run (switching
//! mid-SCF would change the truncated operator, i.e. the functional).
//! \brief The scalar-free half of the XC quadrature: what it integrates and over how many points.  Shared by both scalar
//! types (V-XC-ONE-TERM, 2026-10-31): a molecule's real density and a crystal's Bloch density sample onto the same kind of
//! point set, and nothing here knows which.
class DensitySamplerBase
{
public:
    virtual ~DensitySamplerBase() = default;
    //! \f$\int f\,d^3r\f$ for a field sampled at MY points -- the \f$E_{xc}\f$ quadrature.  A term hands
    //! back a value array and never learns where the points are (nor which kind of mesh they came from).
    //! \note POINT vocabulary is correct HERE and nowhere below it: this face IS a quadrature (its whole
    //! job is \f$\rho\f$ at points and the adjoint back), which is exactly what the fit BASIS is not.  How
    //! each strategy answers differs accordingly -- the \f$\delta\f$ one dots the coefficients with its
    //! functions' integrals (\c FIT_SF_ABS::Integrals), the raster one uses the raster's uniform rule.
    virtual double Integrate(const rvec_t& f) const=0;
    //! How many points I sample at.
    virtual size_t NumPoints() const=0;
    //! The source of the \f$\rho\f$ I HOLD -- i.e. what the last \c RefreshForDensity sampled.
    //! Client: the XC term, right after it sampled for a \f$V_{xc}\f$ build, so the SCF trace can show what the
    //! Fock matrix's XC saw each iteration (pin 28).  Asked of the term's own build rather than logged here, because
    //! this engine also samples for the energy pass and the residual, which would bury the one sampling that matters.
    virtual XCRhoSource RhoSource() const=0;
    //! \brief H_fit: what the Vxc FIT this strategy realizes FORCES on the potential, as a Group in the Cartesian frame (doc/Pins.md pin 30;
    //! Group face step 3, admission on the built object): the fit basis's own \c BasisSet::FIT_SF_ABS::Forces where it holds one, else the
    //! fit space's (the periodic A1 Gamma block, lattice-summed: T of its cell; the site multipole channels: {e}).  It is the WHOLE
    //! realization's answer, not one object's: on a solid the A1 cell is a delta basis inside a Gaussian fit space.  CLIENT: the Vxc builder,
    //! which asks the structure's group to contain it.  The POINTS' group is the mesh's (\c qcMesh::Mesh::Forces), asked beside it.
    virtual Symmetry::GroupPtr Forces() const=0;
    //! \brief R2.1 (doc/SCFRobustnessPlan.md P2): the density this sampler last cached, measured against the imposed group
    //! BEFORE its own projector -- \f$\max|f-Pf|/\max|\rho|\f$ over \f$\rho\f$ (and \f$m\f$ on a polarized run).  What XC reads is
    //! \f$Pf\f$; the number says how far from invariant the density it was HANDED was.  0 on a free run (P is the identity);
    //! nullopt from a sampler that does not project at all, which therefore cannot answer.
    virtual std::optional<double> GroupResidual() const=0;
    //! \brief \f$\int w_A f\,d^3r\f$ per SITE BLOCK of my quadrature, for a field sampled at MY points -- the
    //! atom-partitioned sibling of \c Integrate.  Default EMPTY: a quadrature with no atomic partition (a
    //! uniform raster) has no basins to integrate over, and the caller must ask rather than assume.
    //! A QUADRATURE question and nothing more (R1.0h): the OBSERVABLE built on it -- the integrated site
    //! moment \f$\mu_A\f$ of \f$\rho_\uparrow-\rho_\downarrow\f$ -- is the spin-native XC term's to
    //! compute and \c ChargeBreakdown's to carry; this engine no longer knows what it is integrating.
    virtual rvec_t SiteIntegrals(const rvec_t& f) const {return rvec_t();}
    //! \brief The sampling slot of MY points (the rho-tilde sampler, step 2): the accuracy the run stated for this quadrature and the ONE
    //! tolerance tau a Fourier series sampled here is held to.  Client: the XC term, which derives tau from the seed density (it alone
    //! has v_xc and f_xc in hand) and reports what was delivered.  Default null: a quadrature that samples no Fourier series by NUFFT
    //! (the raster pair route) has no slot to size.
    virtual SamplingSlot* FourierTarget() const {return nullptr;}
protected:
    //! The read's check: THROWS unless \a cd is the density whose serial is \a sampled (the one the last refresh sampled for this face).
    static void RequireSampled(const ρ* cd, size_t sampled, const char* face);
    //! The refresh's bookkeeping, one place for every cache: run \a fill unless \a sampled already names \a cd, and stamp it only when
    //! \a fill RETURNS -- a sampling that throws leaves the cache naming no density, so the next read refuses.
    template <class F> static void SampleOnce(const ρ* cd, size_t& sampled, F fill)
    {
        if (!cd) throw std::invalid_argument("DensitySampler: a refresh needs a density");
        if (cd->Version()==sampled) return;
        sampled=size_t(-1);
        fill();
        sampled=cd->Version();
    }
};

//! \brief The XC quadrature for densities and blocks of scalar type \a T -- the faces \c cVxc_DFT<T> drives.
//! \c double for the molecular / atom path, \c dcmplx for the periodic one; the periodic sampler adds the response and the
//! real-TRIM faces below (\c DensitySampler).  (V-XC-ONE-TERM: until 2026-10-31 this face was complex-only, which is why a
//! molecule could not run the one XC term.)
//! \brief ONE BLOCK of a whole-density XC pullback / virial (user ruling 2026-11-22 "yes", the k-fold of the forces): the block, the field
//! it sees (its spin's v, fixed by the refresh) and its D.  The term keeps all three alive for the call.
template <class U> struct SampledBlock
{
    const tobs_t<U>* bs=nullptr;
    const rvec_t*    v =nullptr;
    const hmat_t<U>* D =nullptr;
};
//! The blocks of one density for one call: on the run's scalar \a T, and (a periodic run) its real TRIM blocks.
template <class T> struct SampledBlocks
{
    std::vector<SampledBlock<T>>      blocks;
    std::vector<SampledBlock<double>> real;
};
//! The GGA sibling of \c SampledBlock (lane S 2026-11-29, the k-fold of the GGA forces): the block's field is {v, w}, \c w REQUIRED (a GGA
//! call without its gradient adjoint does not compile into an LDA one: user ruling 2026-11-20, the typed gradient).
template <class U> struct SampledBlockGGA
{
    const tobs_t<U>*  bs=nullptr;
    const rvec_t*     v =nullptr;
    const rvec3vec_t* w =nullptr;
    const hmat_t<U>*  D =nullptr;
};
template <class T> struct SampledBlocksGGA
{
    std::vector<SampledBlockGGA<T>>      blocks;
    std::vector<SampledBlockGGA<double>> real;
};

template <class T> class tDensitySampler
    : public virtual DensitySamplerBase
{
public:
    //! \brief SAMPLE \a cd: the one call that computes \f$\rho\f$ at my points (V-ENERGY-LAZY-FIT, 2026-12-26; CLAUDE.md "Lazy caching only
    //! for what never changes").  \a polarized picks the shape the reads then answer: \c RhoPol when true, \c Rho when false.  I hold ONE
    //! density per shape, the last one sampled; a second refresh for the same density does nothing.
    //! CLIENTS: a term's own \c RefreshForDensity, and a caller that measures a density of its own choosing (the Hamiltonian's \c DeltaRho and
    //! \c SiteMoments, a kernel's linearisation point) -- each says so by this call.
    virtual void RefreshForDensity(const ρ* cd, bool polarized) const=0;
    //! \brief \f$\rho(r_g)\f$ of the density \c RefreshForDensity(cd, false) sampled: a pure READ.  THROWS (\c std::logic_error) for any other
    //! density: it never samples on demand, so a skipped refresh cannot pass unnoticed.
    virtual const rvec_t& Rho(const ρ* cd) const=0;
    //! Spin channel \f$\rho_\sigma(r_g)\f$ of the density \c RefreshForDensity(cd, true) sampled, a pure read that THROWS as \c Rho does --
    //! the SPIN-NATIVE sibling of \c Rho (§4 tier 4b).  Not every
    //! quadrature can answer it (the pair route has no per-spin collocation): those THROW, and the
    //! Hamiltonian's Auto rule keeps a polarized run off them.
    virtual const rvec_t& RhoPol(const ρ* cd, const Spin& s) const=0;
    //! \f$\langle i|v|j\rangle=\sum_g w_g\,\overline{\chi_i(r_g)}v_g\chi_j(r_g)\f$ -- the EXACT ADJOINT of
    //! whatever route \c Rho took, weights included (a caller passes the bare field \f$v\f$).
    virtual hmat_t<T> Matrix(const tobs_t<T>* bs, const rvec_t& v) const=0;
    //! THE DERIVATIVE BESIDE \c Matrix (doc/GeometryOptimizationPlan.md §13.2; lane B 2026-11-09): per atom of \a st,
    //! Re Tr(D ∂_R Matrix(bs, v)) at the FIXED field \a v -- the XC term's force at fixed D, since \f$\partial E_{xc}/\partial\rho\f$
    //! at the points IS v and this quadrature's \c Matrix is the exact adjoint of its \c Rho.  CLIENT: the XC term's force face.
    //! The default REFUSES by name: a strategy that has not stated its derivative has none (a moving mesh, a table on fixed points).
    //! \c CanPullbackMatrix answers the same question without the work (CLIENT: the XC term's MissingdE_dR, at setup).
    virtual bool CanPullbackMatrix(const tobs_t<T>*) const {return false;}
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeMatrixPullback(const tobs_t<T>* bs, const rvec_t&, const hmat_t<T>&, const Structure*) const
    {return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Fail({"the XC quadrature's strategy gives no pullback of its matrix on the block "+bs->Name()});}
    //! \name THE STRAIN DERIVATIVE beside them (doc/Records/CellHalf_Design.md §5; user ruling §6.2, 2026-11-10).  A local functional's
    //! \f$E=\sum_g w_g e(\rho_g)\f$ at fixed D splits as the Hartree term's does (\c BasisSet::PairProjection::applyAdjointVirial):
    //!   - its QUADRATURE side, with the pair counts held: when \c HasDilationVirial, my points are fixed in FRACTIONAL coordinates with
    //!     weights \f$\Omega/N\f$, so every \f$\rho_g\f$ scales as \f$1/\Omega\f$ and that side is the pure dilation
    //!     \f$\delta_{ab}(E-\sum_g w_g v_g\rho_g)\f$ -- the term's, which holds e and v (a moving mesh answers false: it refuses);
    //!   - its ORBITAL side, per block: \c MakeMatrixVirial, \f$\partial\,\mathrm{Re\,Tr}(D\,\mathrm{Matrix}(bs,v))/\partial\varepsilon\f$ at the fixed
    //!     field and quadrature, only the block's pair counts moving (a plane-wave block: an exact zero).
    //! CLIENT: the XC term's virial.  Defaults refuse by name; \c CanVirialMatrix is false exactly when \c MakeMatrixVirial refuses.
    //!@{
    virtual bool HasDilationVirial() const {return false;}
    //! \name THE QUADRATURE'S OWN RESPONSE (controller approval 2026-11-19, the READY 4 design note; lane B): an atom-centred mesh's WEIGHTS
    //! move with the atoms (the Becke partition), and the energy sees \f$\sum_g\partial w_g\,e_g\f$ -- contracted against e, not v, so it is
    //! QUADRATURE-side, the XC term's to add (as it adds the raster's \f$\delta_{ab}(E-\int v\rho)\f$).  \c HasQuadratureResponse: my weights
    //! move with the atoms AND I can differentiate them; \c MakeQuadraturePullback: for \a f held per point,
    //! \f$\partial(\sum_g f_gw_g)/\partial R\f$ per site and its strain twin.  The block pullbacks above then hold the weights (the points ride
    //! their owners).  Default: none (fixed weights, or no derivative): a named refusal.
    //!@{
    struct QuadraturePullback { rvec3vec_t gradient; rmat3_t virial; };
    virtual bool HasQuadratureResponse() const {return false;}
    virtual Outcome<QuadraturePullback,AutoDiff::NoGradient> MakeQuadraturePullback(const rvec_t&, const Structure*) const
    {return Outcome<QuadraturePullback,AutoDiff::NoGradient>::Fail({"this XC quadrature gives no response of its weights"});}
    //!@}
    virtual bool CanVirialMatrix(const tobs_t<T>*) const {return false;}
    virtual Outcome<rmat3_t,AutoDiff::NoGradient> MakeMatrixVirial(const tobs_t<T>* bs, const rvec_t&, const hmat_t<T>&, const Structure*) const
    {return Outcome<rmat3_t,AutoDiff::NoGradient>::Fail({"the XC quadrature's strategy gives no virial of its matrix on the block "+bs->Name()});}
    //!@}
    //! \name THE WHOLE DENSITY's pullback and virial (user ruling 2026-11-22 "yes", the k-fold): the SUM of \c MakeMatrixPullback /
    //! \c MakeMatrixVirial over \a b's blocks, asked once.  A strategy whose blocks share their point evaluations (one lattice basis at
    //! several k, \c BasisSet::KFoldable) overrides them to evaluate once.  DEFAULT: block by block (a real block of a periodic run
    //! through \c DensitySampler's real-block face); the first refusal is the answer.  CLIENT: the XC term's PullbackBlocks / VirialBlocks.
    //!@{
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeMatrixPullbackBlocks(const SampledBlocks<T>& b, const Structure* st) const;
    virtual Outcome<rmat3_t,AutoDiff::NoGradient>   MakeMatrixVirialBlocks  (const SampledBlocks<T>& b, const Structure* st) const;
    //!@}
};

//! \brief THE TRANSITION FACES of a sampler (doc/LinearResponsePlan.md R2; templated on the block scalar, lane A 2026-12-19, the user's
//! 2026-12-14 orthogonality ruling): what a linear-response XC term samples δρ with, and gathers its kernel field back through.  A
//! CAPABILITY, cross-cast from the sampler the term holds (the response kernel asks for it when it linearises the term), so a strategy that
//! cannot sample a transition density simply does not have it -- never a pure virtual answered by a throw on the common face.  (The
//! periodic \c DensitySampler carries it, as it always did.)  A REAL pair exists only at q = 0 (a q != 0 pair is complex for any structure).
template <class T> class tTransitionSampler
{
public:
    virtual ~tTransitionSampler() = default;
    //! \brief \f$\delta\rho_\sigma(r_g)\f$ of a TRANSITION density at my points -- through the SAME route and projector as \c Rho, so a
    //! response samples on exactly the quadrature its ground state did.  \a s = \c Spin::None asks for the total (the folded doublet).
    //! UNCACHED, because it must not evict the SCF iterate's \f$\rho\f$ (the ground-state caches stay warm); and NEVER SYMMETRIZED, because a
    //! perturbation may break the imposed symmetry and its response must be free to (the fold's orbit mean is a property of the ground state,
    //! not of δρ).  The density contracts its own δD into my projector (\c tProjectableTransition): no D is handed to me.
    //! ★ In THIS QUADRATURE'S OWN REPRESENTATION of a Bloch-q function (R3 step 3): the point route returns δρ at its points, the raster
    //! route the periodic part \f$e^{-iq\cdot r}\delta\rho\f$ at its raster points.  Either way a PERIODIC pointwise kernel
    //! (\f$f_{xc}[\rho_0]\f$) may multiply it, and the pair \c Matrix below is its exact adjoint -- which is all a term needs to know.  Real
    //! at q = 0 for a Hermitian δD.
    virtual vec_t<T> Sample(const TransitionDensity<T>& delta, const Spin& s) const=0;
    //! \brief The transition ADJOINT of \c Sample: \f$h_{ij}=\langle\chi_i^{k+q}|\,\tilde v\,|\chi_j^k\rangle\f$ for a field \a v in
    //! \c Sample's representation, bra (k+q) x ket (k).  \a q is the wave vector the field was sampled at (the raster route gathers a
    //! periodic part and needs it; the point route does not).
    virtual mat_t<T> Matrix(const tobs_t<T>* bra, const tobs_t<T>* ket, const vec_t<T>& v, const rvec3_t& q) const=0;
};

//! \brief THE GGA RESPONSE (GGA stage 6): the transition faces' gradient twins, a capability as \c tTransitionSampler.
template <class T> class tTransitionGradientSampler
    : public virtual tTransitionSampler<T>
{
public:
    using tTransitionSampler<T>::Matrix;
    //! \brief \f$\partial_a\delta\rho_\sigma(r_g)\f$, a = x, y, z, of a TRANSITION density at my points: \c Sample's gradient, through the same
    //! route and tables, likewise uncached and never symmetrized.  \a s = \c Spin::None asks for the total.
    virtual std::array<vec_t<T>,3> SampleGradient(const TransitionDensity<T>& delta, const Spin& s) const=0;
    //! \brief The transition \f$\{v,\mathbf W\}\f$ ADJOINT of (\c Sample, \c SampleGradient): \f$h_{ij}=\sum_g w_g\big[\overline{\chi^{k+q}_i}v_g\chi^k_j
    //! +\mathbf W_g\cdot\nabla(\overline{\chi^{k+q}_i}\chi^k_j)\big](r_g)\f$, bra (k+q) x ket (k) -- so \f$\sum_{ij}\overline{\delta D_{ij}}h_{ij}=
    //! \sum_g w_g\big[\overline{\delta\rho_g}v_g+\overline{\nabla\delta\rho_g}\cdot\mathbf W_g\big]\f$.  \a W is required (no "empty W means LDA").
    virtual mat_t<T> Matrix(const tobs_t<T>* bra, const tobs_t<T>* ket, const vec_t<T>& v, const std::array<vec_t<T>,3>& W, const rvec3_t& q) const=0;
};

//! \brief THE DENSITY-GRADIENT QUADRATURE (GGA stage 2; GGA design note §3b): a \c tDensitySampler that ALSO samples \f$\nabla\rho_\sigma\f$
//! at its points and gathers a GGA's \f$\{v,\mathbf{w}\}\f$ field back.
//!
//! THE GRADIENT IS A TYPE, NOT A RUN-TIME PROPERTY (user, 2026-11-20: "if GGA/PBE needs a gradient of object X, grad op is either 1) In the
//! X interface or b) not in the X interface.  If b the compile fails").  So it is its OWN face: only a strategy that really produces
//! \f$\nabla\rho\f$ derives it (Singles on a real δ basis in stage 2), a GGA term's constructor DEMANDS one, and a strategy without it simply
//! has no \c GradRhoPol -- never a pure virtual answered by a throw on the common face.
//!
//! \f$\rho\f$ and \f$\nabla\rho\f$ come off ONE cache keyed by the density's serial, and the scalar \c Rho is the sum of the channels: an
//! engine of this kind always samples spin-resolved (an unpolarized density collapses to \f$\rho/2\f$, \f$\nabla\rho/2\f$ per channel, pin 5),
//! so the scalar and spin caches cannot disagree (the cross-invalidation warning on the LDA strategies does not apply here).
template <class T> class tDensityGradientSampler
    : public virtual tDensitySampler<T>
{
public:
    using tDensitySampler<T>::Matrix;
    //! \brief SAMPLE \a cd AND ITS GRADIENT: \c RefreshForDensity(cd, true), then \f$\nabla\rho_\sigma\f$ beside it (the sampler's collapse makes an
    //! unpolarized density its ζ = 0 case).  Its own call, because a client that wants \f$\rho\f$ alone (\f$\Delta\rho\f$, the site moments) must not
    //! pay for the gradient.  THROWS for a density whose gradient this strategy cannot give exactly (a mixed field: GGA stage 4).
    virtual void RefreshGradientForDensity(const ρ* cd) const=0;
    //! \f$\nabla\rho_\sigma(r_g)\f$ of the density \c RefreshGradientForDensity sampled: a pure READ that THROWS for any other density.  A
    //! spin-agnostic density answers \f$\nabla\rho/2\f$ per channel.
    virtual const rvec3vec_t& GradRhoPol(const ρ* cd, const Spin& s) const=0;
    //! \brief HEALTH beside \c GroupResidual (the imposed GGA, lane S 2026-12-02): how far the GGA adjoint \f$(\mathbf w_\uparrow,\mathbf w_\downarrow)\f$ the
    //! term built sits from its vector star average, \f$\max|Q\mathbf w-\mathbf w|/\max|\mathbf w|\f$.  The {v, w} gather never applies \f$Q\f$ (it is
    //! self-adjoint on an invariant mesh with orbit-uniform weights and \f$\mathbf w\f$ is covariant), so this audits that precondition.
    //! 0 on a free run; nullopt where this strategy does not fold.  CLIENT: the GGA term's energy breakdown.
    virtual std::optional<double> AdjointGroupResidual(const rvec3vec_t& wUp, const rvec3vec_t& wDn) const=0;
    //! \f$H_{ij}=\sum_g w_g\left[v_g\,\chi_i\chi_j+\mathbf{w}_g\cdot\nabla(\chi_i\chi_j)\right](r_g)\f$ -- the exact adjoint of (\c RhoPol, \c GradRhoPol)
    //! on this block, so \f$H=\partial E/\partial D\f$ for \f$E=\sum_g w_g\,e(\rho,\sigma)\f$ with \f$v=\partial e/\partial\rho\f$ and
    //! \f$\mathbf{w}_\sigma=2v_{\sigma\sigma\sigma}\nabla\rho_\sigma+v_{\sigma\uparrow\downarrow}\nabla\rho_{\bar\sigma}\f$.  \a w is REQUIRED (the LDA call is
    //! \c Matrix(bs, v)): there is no "empty w means LDA".
    virtual hmat_t<T> Matrix(const tobs_t<T>* bs, const rvec_t& v, const rvec3vec_t& w) const=0;
    //! \brief THE GGA FORCE's orbital side (GGA stage 5b, lane S 2026-11-27): \f$\partial_R\,\mathrm{Re\,Tr}(D\,\mathrm{Matrix}(bs,v,\mathbf w))\f$ at
    //! FIXED \a v, \a w and weights -- the functions moving, the points riding their owners, as \c MakeMatrixPullback.  Through the block's
    //! \c BasisSet::CentreAdjoint::AdjointGGA with \f$c_g=w_gv_g\f$, \f$\mathbf b_g=w_g\mathbf w_g\f$.  The weights' own motion is
    //! \c MakeQuadraturePullback's, contracted with the GGA energy density by the term.  REFUSED by name where \c MakeMatrixPullback is,
    //! and on a block whose family has no basis Hessian (\c CanAdjointGGA).  CLIENT: the GGA term's \c AddForces.
    virtual bool CanPullbackMatrixGGA(const tobs_t<T>* bs) const=0;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeMatrixPullbackGGA(const tobs_t<T>* bs, const rvec_t& v, const rvec3vec_t& w, const hmat_t<T>& D,
                                                                     const Structure* st) const=0;
    //! \brief THE GGA VIRIAL's orbital side (GGA stage 5c, lane S 2026-11-28), the twin of \c MakeMatrixPullbackGGA as \c MakeMatrixVirial is
    //! of \c MakeMatrixPullback: the block's GGA point-set moment with the points riding their owners.  With rigid Gaussians every centre
    //! and point strains with the cell, so the moment holds the whole strain of \f$\mathbf b\cdot\nabla\rho\f$ (no separate
    //! \f$-\sum_g\mathbf b_g\otimes\nabla\rho_g\f$: that is a STRAINED FIELD's term, the raster route's).  Refused where the pullback is
    //! (\c CanPullbackMatrixGGA).  CLIENT: the GGA term's \c AddVirial.
    virtual Outcome<rmat3_t,AutoDiff::NoGradient> MakeMatrixVirialGGA(const tobs_t<T>* bs, const rvec_t& v, const rvec3vec_t& w, const hmat_t<T>& D,
                                                                 const Structure* st) const=0;
    //! \brief THE k-FOLD of the GGA force and virial (lane S 2026-11-29; the LDA's is \c MakeMatrixPullbackBlocks): the SUM of
    //! \c MakeMatrixPullbackGGA / \c MakeMatrixVirialGGA over every block of one density, blocks of one lattice basis that see one {v, w}
    //! walked together.  CLIENT: the GGA term's \c PullbackBlocks / \c VirialBlocks.  The first refusal is the answer.
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeMatrixPullbackBlocksGGA(const SampledBlocksGGA<T>& b, const Structure* st) const=0;
    virtual Outcome<rmat3_t,AutoDiff::NoGradient>   MakeMatrixVirialBlocksGGA  (const SampledBlocksGGA<T>& b, const Structure* st) const=0;
};

//! \brief The PERIODIC quadrature: \c tDensitySampler<dcmplx> plus the faces only a Bloch run has -- the linear-response
//! transition pair (R2/R3) and the real TRIM block (Step 3c).  Its name is the one every periodic client already spells.
class DensitySampler
    : public virtual tDensitySampler<dcmplx>
    , public virtual tTransitionSampler<dcmplx>   // the response's δρ and its adjoint (R2/R3): every periodic strategy has them
{
public:
    using tDensitySampler<dcmplx>::Matrix;
    using tTransitionSampler<dcmplx>::Matrix;
    //! The REAL-BLOCK sibling (Step 3c): a real TRIM block's quadrature runs in REAL arithmetic.
    virtual rsmat_t Matrix(const robs_t* bs, const rvec_t& v) const=0;
    using tDensitySampler<dcmplx>::MakeMatrixPullback;
    using tDensitySampler<dcmplx>::CanPullbackMatrix;
    virtual bool CanPullbackMatrix(const robs_t*) const {return false;}
    //! The REAL-BLOCK sibling of \c MakeMatrixPullback (the derivative beside the real \c Matrix).  Default: a named refusal.
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeMatrixPullback(const robs_t* bs, const rvec_t&, const hmat_t<double>&, const Structure*) const
    {return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Fail({"the XC quadrature's strategy gives no pullback of its matrix on the real block "+bs->Name()});}
    using tDensitySampler<dcmplx>::MakeMatrixVirial;
    using tDensitySampler<dcmplx>::CanVirialMatrix;
    //! The REAL-BLOCK sibling of \c MakeMatrixVirial.  Default: a named refusal.
    virtual bool CanVirialMatrix(const robs_t*) const {return false;}
    virtual Outcome<rmat3_t,AutoDiff::NoGradient> MakeMatrixVirial(const robs_t* bs, const rvec_t&, const hmat_t<double>&, const Structure*) const
    {return Outcome<rmat3_t,AutoDiff::NoGradient>::Fail({"the XC quadrature's strategy gives no virial of its matrix on the real block "+bs->Name()});}
};

//! The defaults: block by block.  A real block in a periodic run takes \c DensitySampler's real-block face (abstract -> abstract).
template <class T> Outcome<rvec3vec_t,AutoDiff::NoGradient> tDensitySampler<T>::MakeMatrixPullbackBlocks(const SampledBlocks<T>& b, const Structure* st) const
{
    using R=Outcome<rvec3vec_t,AutoDiff::NoGradient>;
    rvec3vec_t F;
    auto add=[&](const rvec3vec_t& f)
    {
        if (F.size()==0) { F=f; return; }
        if (f.size()!=F.size()) throw std::logic_error("tDensitySampler::MakeMatrixPullbackBlocks: two blocks answered for different atom counts");
        for (size_t A=0;A<F.size();A++) F[A]+=f[A];
    };
    for (const SampledBlock<T>& x : b.blocks)
    {
        const R r=MakeMatrixPullback(x.bs, *x.v, *x.D, st);
        if (!r) return r;
        add(*r);
    }
    if (!b.real.empty())
    {
        if constexpr (std::is_same_v<T,double>)
            for (const auto& x : b.real) { const R r=MakeMatrixPullback(x.bs, *x.v, *x.D, st); if (!r) return r; add(*r); }
        else
        {
            const auto* p=dynamic_cast<const DensitySampler*>(this);
            if (!p) return R::Fail({"a real TRIM block needs the periodic sampler's real-block face"});
            for (const auto& x : b.real) { const R r=p->MakeMatrixPullback(x.bs, *x.v, *x.D, st); if (!r) return r; add(*r); }
        }
    }
    return R::Ok(std::move(F));
}
template <class T> Outcome<rmat3_t,AutoDiff::NoGradient> tDensitySampler<T>::MakeMatrixVirialBlocks(const SampledBlocks<T>& b, const Structure* st) const
{
    using R=Outcome<rmat3_t,AutoDiff::NoGradient>;
    rmat3_t V(0,0,0, 0,0,0, 0,0,0);
    for (const SampledBlock<T>& x : b.blocks)
    {
        const R r=MakeMatrixVirial(x.bs, *x.v, *x.D, st);
        if (!r) return r;
        V+=*r;
    }
    if (!b.real.empty())
    {
        if constexpr (std::is_same_v<T,double>)
            for (const auto& x : b.real) { const R r=MakeMatrixVirial(x.bs, *x.v, *x.D, st); if (!r) return r; V+=*r; }
        else
        {
            const auto* p=dynamic_cast<const DensitySampler*>(this);
            if (!p) return R::Fail({"a real TRIM block needs the periodic sampler's real-block face"});
            for (const auto& x : b.real) { const R r=p->MakeMatrixVirial(x.bs, *x.v, *x.D, st); if (!r) return r; V+=*r; }
        }
    }
    return R::Ok(V);
}

//! \brief THE PERIODIC DENSITY-GRADIENT QUADRATURE (GGA stage 3): \c tDensityGradientSampler<dcmplx> plus the periodic sampler's faces, and
//! the real TRIM block's {v, w} gather (Step 3c: a real block's tables are real, so its quadrature runs in real arithmetic).
class DensityGradientSampler
    : public virtual tDensityGradientSampler<dcmplx>
    , public virtual DensitySampler
    , public virtual tTransitionGradientSampler<dcmplx>   // the GGA response's ∇δρ and its {v, W} adjoint (GGA stage 6)
{
public:
    using tDensityGradientSampler<dcmplx>::Matrix;
    using DensitySampler::Matrix;
    using tTransitionGradientSampler<dcmplx>::Matrix;
    using tDensityGradientSampler<dcmplx>::CanPullbackMatrixGGA;
    using tDensityGradientSampler<dcmplx>::MakeMatrixPullbackGGA;
    using tDensityGradientSampler<dcmplx>::MakeMatrixVirialGGA;
    //! \copydoc tDensityGradientSampler::Matrix -- on a real TRIM block.
    virtual rsmat_t Matrix(const robs_t* bs, const rvec_t& v, const rvec3vec_t& w) const=0;
    //! The GGA force and virial faces on a real TRIM block (GGA stage 5c): \c tDensityGradientSampler's, in real arithmetic.
    virtual bool CanPullbackMatrixGGA(const robs_t* bs) const=0;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeMatrixPullbackGGA(const robs_t* bs, const rvec_t& v, const rvec3vec_t& w, const hmat_t<double>& D,
                                                                     const Structure* st) const=0;
    virtual Outcome<rmat3_t,AutoDiff::NoGradient> MakeMatrixVirialGGA(const robs_t* bs, const rvec_t& v, const rvec3vec_t& w, const hmat_t<double>& D,
                                                                 const Structure* st) const=0;
};

//! \brief Pick the assembly strategy for \a fb -- CAPABILITY decides, and the answer is fixed for the run.
//!
//! A δ fit basis carries points and nothing else, so it can only be contracted
//! through a Φ table: SINGLES.  A raster-backed one additionally carries the FFT transforms and keys the
//! orbital's 3-centre tensor, so the PAIR route is available and is chosen -- it is the production GPW
//! path and the one whose screening pays on large cells.  There is no extra input to supply: both routes
//! are already functions of (orbital basis, fit basis).
//! The fit basis a sampler is built over -- named HERE because it is the FACTORY's parameter type, and a
//! client that has to spell it should not have to reach into a concrete strategy for the spelling.
typedef std::shared_ptr<const BasisSet::cFIT_SF_ABS> fitbasis_t;

//! \a orbitals, in every factory below: the orbital basis set whose blocks (and densities) the sampler will serve.  Its 3-centre tables
//! against the fit basis are taken at construction (\c BasisSet_DFT::Overlap3C); a block of another set THROWS there.

//! \a sites: the structure's site partition (its \c qcMesh::MeshMaker's), handed to a RASTER strategy, whose voxels carry no site blocks,
//! so it can answer \c SiteIntegrals (the integrated site moments); an atom-centred quadrature answers from its own site blocks and
//! ignores it.  Null: a raster strategy answers \c SiteIntegrals empty.
//! \a accuracy: what the run states for a Fourier series sampled on \a quad's points (the rho-tilde sampler, step 2): the seed of the
//! strategy's OWN sampling slot (\c FourierTarget; never the mesh's, which is a shareable geometry value).  Unset = the step-1 tolerance.
std::shared_ptr<const DensitySampler>
//! \a folds: which of the run's orbital blocks fold together (irrep blocks of one parent basis: one real-space walk for the whole-density
//! XC pullback and virial), built by the factory that built the blocks; empty = every block alone.  Only the singles strategy folds.
MakeDensitySampler(const BasisSet::BasisSet_DFT<dcmplx>& orbitals, const fitbasis_t& fb, BasisSet::FitQuadrature quad={}, const XCSourceRoute& source={},
                   std::shared_ptr<const qcMesh::SitePartition> sites={}, const SamplingAccuracy& accuracy={}, BasisSet::FoldPlan folds={});

//! \brief The REAL path's strategy (V-XC-ONE-TERM, 2026-10-31): a molecule's or an atom's δ basis -- points and nothing else,
//! so SINGLES.  A non-orthogonal (A1 Gaussian) fit THROWS \c invalid_argument: its projection \f$P\rho\f$ is not \f$\rho[D]\f$ and never
//! reaches XC (pin 28; the projected strategy was deleted with the ρ axis, 2026-11-15) -- its cell is \c MakeFittedPotentialSampler.
//! \a folds: which of the run's orbital blocks fold together (the SALC blocks of one raw basis, D-IRREPFOLD-SALC), built by the molecular
//! term factory that knows its blocks; empty = every block alone.
std::shared_ptr<const tDensitySampler<double>>
MakeDensitySampler(const BasisSet::BasisSet_DFT<double>& orbitals, const std::shared_ptr<const BasisSet::rFIT_SF_ABS>& fb, BasisSet::FitQuadrature quad={}, BasisSet::FoldPlan folds={});

//! \brief THE MOLECULAR DENSITY-GRADIENT STRATEGY (GGA stage 2): Singles on a real δ basis that has the gradient 3-centre overlap
//! (\c BasisSet_DFT::GradOverlap3C).  THROWS for a fit basis that is not δ (\c FaceMissing: only points have a gradient table) and for a FOLDED
//! quadrature (the star-average of a vector field rotates it, which no fold does yet): both are refused above, by policy, first.
std::shared_ptr<const tDensityGradientSampler<double>>
MakeDensityGradientSampler(const BasisSet::BasisSet_DFT<double>& orbitals, const std::shared_ptr<const BasisSet::rFIT_SF_ABS>& fb, BasisSet::FitQuadrature quad={}, BasisSet::FoldPlan folds={});

//! \brief THE PERIODIC DENSITY-GRADIENT STRATEGY: CAPABILITY decides, as \c MakeDensitySampler.  A raster-backed fit basis (GPW's uniform
//! XC raster) takes the PAIR strategy with the raster's spectral gradient (the raster GGA, lane S 2026-12-09; \a sites as
//! \c MakeDensitySampler's); a δ basis takes Singles over its dense Φ tables (GGA stage 3).  THROWS \c invalid_argument as the molecular one
//! does (not δ, no gradient face, a FOLDED quadrature), and for a plane-wave orbital ball or a ball at a point set (no raster GGA there yet).
std::shared_ptr<const DensityGradientSampler>
MakeDensityGradientSampler(const BasisSet::BasisSet_DFT<dcmplx>& orbitals, const fitbasis_t& fb, BasisSet::FitQuadrature quad={}, const XCSourceRoute& source={}, BasisSet::FoldPlan folds={},
                           std::shared_ptr<const qcMesh::SitePartition> sites={});

//! \brief THE PERIODIC A1 VXC FIT's strategies (V-XC-ONE-TERM step 6, lane S 2026-11-15), over \a a1: the REAL Gamma block of the A1 set on
//! the cell's sites, built by the Hamiltonian's caller and held by the strategy (a real fit cannot pass the complex lineage's fit-basis
//! factory without changing a tier-1 hub).  The cell works on the XC points through \a delta, the delta basis on \a points: XC of rho[D], its
//! v FITTED (R v, R = Phi_X S^-1 Phi_X^T w) for H (target W, pin 32: H is not dE/dD; the policy layer warns and refuses what needs dE/dD).
//! (Its projected twin, XC of P rho, was deleted with the ρ axis, 2026-11-15: pin 28.)
//! \brief A LATTICE-SUMMED real set and the translations it is summed over (Group face step 3a): the periodic A1 Gamma block, and
//! T of the cell it was built on.  The block's face (\c Orbital_1E_IBS, tier 1) has no lattice to ask, so the FACTORY that built it on
//! its concrete cell issues the group beside it (CLAUDE.md: factories concentrate the concrete associations).  Empty = no A1 fit.
struct LatticeSummedSet
{
    std::shared_ptr<const BasisSet::Orbital_1E_IBS<double>> set;
    Symmetry::GroupPtr                                      forces;   //!< T(cell): what a fit space over \c set forces
    explicit operator bool() const {return bool(set);}
};

std::shared_ptr<const DensitySampler>
MakeAuxiliaryFitSampler(const BasisSet::BasisSet_DFT<dcmplx>& orbitals, const fitbasis_t& delta, BasisSet::FitQuadrature points, const LatticeSummedSet& a1, const XCSourceRoute& source={},
                        const SamplingAccuracy& accuracy={}, BasisSet::FoldPlan folds={});

//! \brief THE MOLECULAR / ATOM FITTED-POTENTIAL CELLS (target W; FittedVxc's retirement, lane S 2026-11-15): XC of rho[D] on \a points through
//! \a delta (the delta basis on them: singles, E = sum_g w_g e(rho[D]) exactly), its v FITTED for H onto
//!   - \c MakeFittedPotentialSampler: \a fit, a non-orthogonal Gaussian set (the A1 Vxc fit), in its analytic overlap metric -- the same fit
//!     space the periodic A1 cell runs (R v = Phi S^-1 Phi^T w v on the points);
//!   - \c MakeMultipoleFittedPotentialSampler: the site multipole channels of \a sites, built on \a points' mesh.
//! H is not dE/dD (pin 32): the policy layer warns, and refuses what needs dE/dD.  Which one is the Hamiltonian factory's choice: it built
//! the fit, so it knows (Martin's dependency inversion: the factory holds the concrete association).
std::shared_ptr<const tDensitySampler<double>>
MakeFittedPotentialSampler(const BasisSet::BasisSet_DFT<double>& orbitals, const std::shared_ptr<const BasisSet::rFIT_SF_ABS>& delta, BasisSet::FitQuadrature points,
                           const std::shared_ptr<const BasisSet::rFIT_SF_ABS>& fit);
std::shared_ptr<const tDensitySampler<double>>
MakeMultipoleFittedPotentialSampler(const BasisSet::BasisSet_DFT<double>& orbitals, const std::shared_ptr<const BasisSet::rFIT_SF_ABS>& delta, BasisSet::FitQuadrature points,
                                    std::shared_ptr<const qcMesh::SiteMultipoles> sites);

} //namespace

