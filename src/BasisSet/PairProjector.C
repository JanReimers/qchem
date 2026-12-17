// File: BasisSet/PairProjector.C  The three-index object a caller hands a density: "project yourself onto my basis".
//
// ★ THE DENSITY'S ONE OPERATION (user rulings 2026-11-08, doc/Records/VOneOfN_D2Design.md §2).  A density answers ONE
// question, \f$\langle c|\rho\rangle\f$ for every function \f$c\f$ of some basis, and returns it as \c Projections.  It
// does so by contracting its own D with the per-block FORWARD this object vends (a 3-centre \f$\langle ab|c\rangle\f$ view:
// dense, screened, \f$\delta\f$, or G-space), or -- a density with no D -- by handing its own field to \c ProjectField.
// Nothing here is a FIT concept: no coefficients, no metric solve, no kernel.  The fitters implement it (they build the
// forward from their fit basis and keep the solve), and so does any other consumer of projections (Hubbard_U).
//
// ★ ONE FACE PER FIT LINEAGE, AT COMPILE TIME (V1.34 shape 3).  The molecular lineage (real fit axis) has only real orbital
// blocks; the periodic lineage (complex fit axis) has complex Bloch blocks AND real TRIM blocks (3c-3).  So the two
// specializations differ in which block faces they name, and a projector exposes exactly the blocks its lineage has.
//
// It replaces Fitting::ScalarProjector / Fitting::DensityProjector (which become thin aliases of it until 3c), so that the
// density hub no longer names a Fitting type.
export module qchem.BasisSet.PairProjector;
import std.compat;
export import qchem.BasisSet.Orbital_DFT_IBS;   // Orbital_DFT_IBS<U,TFit> (the block faces)
export import qchem.Mesh.Integrator;            // MatrixForward<U>
export import qchem.ScalarFunction;             // DifferentiableFunction<double> (a matrix-free density's field)
export import qchem.Projections;                // what a density returns
export import qchem.Symmetry.StarGroup;   // StarGroup (the k-composite's IBZ star-average)

export namespace qchem::BasisSet
{

template <class TFit> class PairProjector;

//! \brief WHAT A PROJECTION COMPUTES, as a key a density may cache its answer under (lane G option A, user ruling 2026-12-05: the
//! replay of rho_DM moves from the GPW evaluator's memos onto the density; "For double dispatch I think dynamic_cast is unavoidable ...
//! My point is don't go too far re-arranging things just avoid the dynamic_cast").  Two projectors with EQUAL keys must return the
//! same \c Projections for any one density, star-average included: \a what names the realization (the raw raster, rho-tilde),
//! \a onBasis the serial of the fit basis it lands on (\c InstanceToken, never reused).  So the Hartree fitter, the mixer and the
//! XC sampler share one answer when they project onto one basis the same way.
struct ProjectionKey
{
    std::string what;
    uint64_t    onBasis=0;
    bool operator==(const ProjectionKey&) const=default;
};

//! \brief The MOLECULAR lineage: real orbital blocks on a real fit axis.
template <> class PairProjector<double>
{
public:
    virtual ~PairProjector() = default;
    //! The forward for one orbital block: the density contracts its D into it.
    virtual const qcMesh::MatrixForward<double>& Forward(const Orbital_DFT_IBS<double,double>&) const=0;
    //! A density with no D projects its FIELD (it is a \c DifferentiableFunction).  The projector says how (quadrature, sampling, a
    //! transform); the answer is on the SAME axis as \c Forward's.  The field is the GRADIENT face (V-SCALARFUNCTION-GRADIENT, user
    //! ruling 2026-12-09, "Change the hub signature (ii)"): every caller is a density's \c Project, and every density differentiates, so
    //! a projector onto \f$\nabla\rho\f$ (\c DeltaGradientProjector) asks the field for its gradient with no cast and no throw.
    virtual Projections ProjectField(const DifferentiableFunction<double>&) const=0;
    //! False exactly when \c ProjectField would throw for every field: the projector needs a D (the analytic (ij|δ) Hartree).  CLIENT:
    //! the Hartree term, which then \c RequiresDensityMatrix so the SCF's matrix-free-seed bootstrap gives it a D0 (SCFIterator).
    virtual bool CanProjectField() const {return true;}
    virtual size_t NumCoefficients() const=0;   //!< the basis's function count (a vector realization's length)
    //! The projections of a ZERO density, in my own realization (a zero block answers with it, so a sum over blocks never mixes
    //! realizations).  The default is the vector realization every molecular projector uses.
    virtual Projections Zero() const {return Projections(rvec_t(NumCoefficients(), 0.0));}
};

//! \brief ONE BLOCK of a periodic density in a k-FOLD (lane A 2026-11-22): exactly one of the two faces is set, a real TRIM block or a
//! Bloch block (the lineage's two block types).
struct FoldBlockRef
{
    const Orbital_DFT_IBS<double,dcmplx>* real =nullptr;
    const Orbital_DFT_IBS<dcmplx,dcmplx>* bloch=nullptr;
};
class FoldBorrower;
//! \brief The density matrix of one \c FoldBlockRef, on the SAME face, LENT for one call (the density keeps its D).
//!
//! SEALED (OOD-SOLID V-PAIRPROJECTOR-D-BORROW, user ruling 2026-12-17 "(c) seal now, invert later").  The k-fold sums several blocks'
//! D before the grid, one collocation for the whole k mesh (lane H measured it 7-34x faster than block by block), so a density LENDS
//! its D to the fold's forward.  That lending must not become a door to D around the \c ChargeDensity hub ("I know I can get D through
//! that PairProjector struct ... and avoid the hub change bureaucracy").  So anyone may LEND (construct from a D they hold), and only a
//! \c FoldBorrower may READ, through its one accessor \c FoldBorrower::LentD.  \c grep LentD lists every read; ctest
//! \c FoldBorrowerAudit holds the borrowing classes to the list ruled.  To compute something else from D, ask the density (a hub change:
//! bring the diff), never a new borrower.
class FoldBlockD
{
public:
    explicit FoldBlockD(const hmat_t<double>& D) : real(&D) {}    //!< a real TRIM block's D
    explicit FoldBlockD(const hmat_t<dcmplx>& D) : bloch(&D) {}   //!< a Bloch block's D
private:
    friend class FoldBorrower;
    const hmat_t<double>* real =nullptr;
    const hmat_t<dcmplx>* bloch=nullptr;
};
//! \brief THE ONE DOOR TO A LENT D (V-PAIRPROJECTOR-D-BORROW): a class that computes the k-fold derives from me, PRIVATELY, by name, and
//! reads each block's D through \c LentD.  The borrowers, ruled (ctest \c FoldBorrowerAudit, \c scripts/audit-fold-borrowers): the
//! projection fold and its per-block default (\c FoldedForward, \c PerBlockForward), and the Hartree force/virial fold and its per-block
//! default (\c FoldedRepulsionTerms, \c PerBlockRepulsion).  Data-free.
class FoldBorrower
{
protected:
    //! The lent D of one block: exactly one of the two is set, on the face its block has.
    struct Lent
    {
        const hmat_t<double>* real;
        const hmat_t<dcmplx>* bloch;
    };
    static Lent LentD(const FoldBlockD& d) {return {d.real, d.bloch};}
    FoldBorrower() = default;
    ~FoldBorrower() = default;
};
//! \brief The forward for SEVERAL blocks of one density, vended by \c PairProjector<dcmplx>::ForwardBlocks: the density applies it to
//! its blocks' D, in the order it named the blocks, and gets the SUM of their projections.
class MultiBlockForward
{
public:
    virtual ~MultiBlockForward() = default;
    virtual Projections Forward(const std::vector<FoldBlockD>& Ds) const=0;
};

//! \brief The PERIODIC lineage: complex Bloch blocks and real TRIM blocks, both on the complex fit axis.
template <> class PairProjector<dcmplx>
{
public:
    virtual ~PairProjector() = default;
    virtual const qcMesh::MatrixForward<double>& Forward(const Orbital_DFT_IBS<double,dcmplx>&) const=0;   //!< a real TRIM block
    virtual const qcMesh::MatrixForward<dcmplx>& Forward(const Orbital_DFT_IBS<dcmplx,dcmplx>&) const=0;   //!< a Bloch block
    virtual Projections ProjectField(const DifferentiableFunction<double>&) const=0;   //!< \copydoc PairProjector<double>::ProjectField
    virtual bool CanProjectField() const {return true;}                        //!< \copydoc PairProjector<double>::CanProjectField
    virtual size_t NumCoefficients() const=0;
    //! \copydoc PairProjector<double>::Zero -- the default is the vector realization (δ points, occupations); a G-space projector
    //! overrides it with an empty map.
    virtual Projections Zero() const {return Projections(rvec_t(NumCoefficients(), 0.0));}
    //! \brief Star-average \a p over \a group, IN THIS BASIS'S OWN TERMS: a k-composite summing its IBZ blocks asks it,
    //! because it holds the group but not the basis.  The group iterates its own ops (\c Symmetry::StarGroup::StarAverage);
    //! only the basis knows how its projections transform under one: a plane-wave basis wraps them as a G-map field
    //! (\c GMapStarField); a \f$\delta\f$ basis on a site-adapted invariant mesh, or an occupation axis, is already
    //! symmetric there, so the default does nothing -- which is today's behaviour for both.
    virtual void StarAverage(Projections& /*p*/, const Symmetry::StarGroup& /*group*/) const {}
    //! \brief THE WHOLE DENSITY'S FORWARD (the k-FOLD, user ruling 2026-11-22 "I agree A"): one forward for SEVERAL blocks of one density.
    //! A k-composite asks it once per projection instead of contracting block by block; the density then applies it to its D's (it
    //! VENDS, as \c Forward does: D stays in the density).  A basis whose blocks collocate the same pair products (GPW: one lattice
    //! basis at several k) overrides it to sum the blocks' coefficients BEFORE the grid -- one collocation whatever the k mesh.  The
    //! DEFAULT is the block-by-block sum through \c Forward, today's behaviour, so every other projector is unchanged.
    virtual std::unique_ptr<MultiBlockForward> ForwardBlocks(std::vector<FoldBlockRef> blocks) const;
    //! \brief WHAT I COMPUTE, so a density may keep my answer for the rest of its life (\c ProjectionKey).  CLIENT: a density matrix
    //! density's \c Project, which answers a second projector with an equal key from its cache instead of collocating its D again (the
    //! residual, the mixer and the energy each ask the current iteration's density; lane G census 2026-12-05).  EMPTY (the default):
    //! do not cache, recompute every time -- right for any projector whose answer is not a pure function of the density.
    virtual std::optional<ProjectionKey> ContentKey() const {return std::nullopt;}
    //! \brief A STAGE: the projector whose answer mine is FINISHED from, for a density made of \a blocks (lane G option A step 2,
    //! controller ruling 2026-12-06, on the user's ProjectionKey ruling of 2026-12-05).
    //!
    //! WHAT A STAGE IS: work two projectors share.  GPW's \f$\tilde\rho\f$ (the Hartree fit, the mixer) and its raw raster (the XC sampler)
    //! are two finishes of ONE collocation of D on the ladder's rasters (\c LevelFields); a stage projector computes that collocation, keyed
    //! by its own \c ContentKey, so the density keeps it once and both finishes read it.  WHO FINISHES FROM IT: the projector that named it,
    //! through \c Finish.  THE INVARIANT, for every density whose blocks are \a blocks:
    //! \f[ \mathtt{Project}(p) = p.\mathtt{Finish}(\mathtt{Project}(*p.\mathtt{Stage}(blocks))) \f]
    //! (then star-averaged by \a p, as any projection), equal to roundoff (the finish is linear, so the sum over blocks moves inside it).
    //! CLIENT: the k-composite density's \c Project; any other density simply projects through \c Forward, which gives the same answer.
    //! It takes the BLOCKS because whether they collocate on a ladder is the orbital basis's property, not mine (a plane-wave orbital
    //! block projects \f$\tilde\rho\f$ through dense columns, with no ladder).  NULL (the default): no stage, project directly.
    virtual const PairProjector<dcmplx>* Stage(const std::vector<FoldBlockRef>& /*blocks*/) const {return nullptr;}
    //! \brief My answer from the projection of my \c Stage: an empty \a staged (every block zero) finishes to \c Zero().  THROWS unless I
    //! name a stage (the default), or when \a staged is not the stage's realization (\c Projections' typed accessor).
    virtual Projections Finish(const Projections& /*staged*/) const
    {
        throw std::logic_error("PairProjector::Finish: this projector names no stage, so it has nothing to finish from");
    }
};

//! \brief A field that knows its own FOURIER COMPONENTS on a plane-wave basis -- a generic \c ScalarFunction capability (user
//! ruling 2026-11-08 (e), doc/Records/VOneOfN_D2Design.md §2): a superposition of atomic densities has an analytic
//! transform (its structure-factor sum), a G-series density has its own map.  A G-space projector asks for it with the
//! usual cross-cast between abstract faces, and samples + transforms a field that lacks it.  Data-free.
class AnalyticFourier
{
public:
    virtual ~AnalyticFourier() = default;
    //! \f$\tilde f(G)\f$ on the field's OWN \f$\{G\}\f$ (its keys), in the projector's convention \f$f(r)=\sum_G\tilde f(G)e^{iG\cdot r}\f$.
    //! The asking projector reads the G its basis has; an absent G reads as 0.  (Until 2026-12-12 this took the asking basis, which every
    //! implementer ignored: D-DEAD-FIELD-BASIS-ARG.)
    virtual ΔG_Map FourierComponents() const=0;
};

//! \brief A field that INTEGRATES ITSELF against a basis's functions, on points it OWNS -- a generic \c ScalarFunction capability, the
//! twin of \c AnalyticFourier for a field that is only a function on space (a SAD seed: radial tables on log grids).
//!
//! ★ A COULOMB FIT HAS NO INTEGRATION GRID (user 2026-11-11, doc/Pins.md): "any Coulomb fit (to any fit basis set) has no
//! *integration* grid.  Sometimes the fit basis set looks like a grid (PW G ball, delta function) but that is a fit basis detail."
//! So a fitter never samples a field on points of its own or its basis's: the field that needs a quadrature brings it, chosen by
//! its factory and reported under its own section, and a Gaussian projector asks for it with the usual cross-cast between
//! abstract faces.  (Until 2026-11-11 the Gaussian Coulomb fit built a PRIVATE mesh from the XC MeshParams to project the SAD seed
//! -- and to normalise its own functions, which earned a mesh-keyed cache after a coarse-mesh norm leaked into a fine run, 585 ppm.)
//! Data-free.
class SelfIntegratingField
{
public:
    virtual ~SelfIntegratingField() = default;
    //! \f$\langle g_a|f\rangle=\int g_a(r)\,f(r)\,d^3r\f$ for every function of \a g, on this field's own quadrature.
    virtual rvec_t OverlapWith(const VectorFunction<double>& g) const=0;
};

} // namespace qchem::BasisSet
