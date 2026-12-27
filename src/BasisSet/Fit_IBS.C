// File: BasisSet/Fit_IBS.C  Interfaces for a fitting (auxiliary) Basis Set -- INTERFACES ONLY.
//! \file BasisSet/Fit_IBS.C
//! \brief Interfaces for a fitting (auxiliary) Basis Set -- INTERFACES ONLY.
//! \ingroup qcBasisSet
//
// The concrete Gaussian-family implementation base moved to Internal/Fit_IBS.C 2026-08-25: nothing above
// the basis-set libraries ever named it (measured -- see that file), so it is not part of this contract.
export module qchem.BasisSet.Orbital_DFT_IBS:Fit_IBS;
import std.compat;
export import qchem.BasisSet.IrrepBasisSet;
export import qchem.ScalarFunction;
import qchem.Structure;               // Structure (the ctor builds the quadrature mesh from it)
import qchem.Symmetry.Group;          // Symmetry::GroupPtr -- what a fit FORCES (Forces, Group face step 3)
export import qchem.BasisSet.Orbital_1E_IBS;  // Orbital_1E_IBS<U> -- the block Integrals_Overlap3C takes
export import qchem.BasisSet.PairProjection;  // PairProjection<U> -- the house CONTRACTIBLE 3-centre object
export import qchem.Math.ReadOnly;            // ReadOnly<M>: the cached tables' owning read-only return (V-CACHED-TABLE-RETURN)

export namespace qchem::BasisSet
{

//! \brief Common base interface for the two 3-centre overlap integrals.
//! Forward declaration: \c Orbital_DFT_IBS is defined in this module's PRIMARY interface unit, which
//! imports this partition.  Legal and it names the SAME entity, because both are attached to this module --
//! the very thing that fails across modules (2026-08-24).  No default argument here: the primary's
//! definition supplies \c TFit=T.
template <class T, class TFit> class Orbital_DFT_IBS;

//! \brief Common base interface for the two 3-centre overlap integrals.
//!
//! BOTH axes are template parameters, and that is not redundancy (2026-08-24): \a U is the ORBITAL block's
//! scalar and \a TFit the scalar of the fit axis it was built on, and doc/RealComplexPlan.md 3c-3 makes
//! them differ -- a real TRIM block on a periodic run is `Orbital_DFT_IBS<double,dcmplx>`.  Keying on
//! \a U alone (via `Orbital_DFT_IBS<U>`, i.e. `<U,U>`) would silently exclude exactly that block, which
//! is the one case this face exists to serve.
//!
//! The argument is the DFT face, not \c Orbital_1E_IBS: a 3-centre overlap against a fit basis is a
//! DFT-tier question, so an orbital basis that has no such tier cannot be passed at all -- a COMPILE error
//! instead of a \c dynamic_cast somewhere downstream (user, 2026-08-24).  The cost is that callers holding
//! only the 1E face must cross-cast; that is deliberate and correct, since they are the ones asserting the
//! block is DFT-capable.
template <class U, class TFit> class Integrals_Overlap3C
{
public:
    virtual ~Integrals_Overlap3C() = default;
    virtual const PairProjection<U>& Overlap3C(const Orbital_DFT_IBS<U,TFit>& orb) const=0;
};



//! \brief Abstract interface for a charge density auxilliary fit basis set: the type \c Orbital_DFT_IBS::Repulsion3C and
//! \c CreateCDFitBasisSet speak.  No behaviour beyond IrrepBasisSet is defined at this level, and it has no metric query (R1.0, user
//! ruling 2026-08-23): no CD consumer CHOOSES between metrics -- Dunlap requires the \c FIT_CD_NonOrtho face, the G-space fitter its G
//! faces -- so each asks for the face it needs, by name.
template <class T> class FIT_CD_ABS
    : public virtual IrrepBasisSet<T>
{
};
using rFIT_CD_ABS = FIT_CD_ABS<double>;  //!< real (Gaussian/Slater/BSpline) density-fit basis
using cFIT_CD_ABS = FIT_CD_ABS<dcmplx>;  //!< complex (plane-wave, G-space) density-fit basis

//! \brief Extension of FIT_CD_ABS for non-orthogonal (Gaussian/Slater/BSpline) density-fit basis sets.
//! For molecules the charge density fit error is minimized by using the Dunlap algorithm (B. I. Dunlap, J. W. D. Connolly, and J. R. Sabin, The Journal of Chemical Physics 71, 3396 (1979)). 
//! Density fitting solves \f$\min_c \|\rho-\sum_c c_c f_c\|_V\f$ in the
//! Coulomb norm under a charge constraint, so this face serves the Coulomb metric \c Repulsion (the
//! \f$\langle f_a|1/r_{12}|f_b\rangle\f$ system matrix), the solve in it, the cross-repulsion against another CD
//! fit basis (self-energy), and the per-function \c Charge.  SOLE consumer: the non-ortho \c ConstrainedFF
//! density fitter. So far only the real version is required.
class FIT_CD_NonOrtho
    : public virtual rFIT_CD_ABS
{
public:
    
    virtual rvec_t Charge() const=0; //!< \brief \f$\langle f_a|1\rangle\f$ -- the integral of each fit function (its charge), what the charge constraint sums.
    //! Coulomb metric <f_a|1/r12|f_b>, cached.  The cached tables on this face return an OWNING read-only value
    //! (V-CACHED-TABLE-RETURN): a caching realization shares its table (one refcount), a direct one hands over a fresh one.  It
    //! cannot dangle, so no lifetimebound; \c .Ref() is the \c const M& for a Blaze expression.
    virtual ReadOnly<rsmat_t> Repulsion   () const=0;
    //! Can this fit give MakeRepulsionPullback?  CLIENT: the Dunlap Hartree term's MissingdE_dR() entry, through its fitter.  False
    //! exactly when it would refuse.
    virtual bool CanPullbackRepulsion() const=0;
    //! THE PULLBACK of Repulsion() (GeometryOptimizationPlan §13.2; the user's 2026-11-08 pre-approval of derivative faces): given the
    //! symmetric adjoint \a A = dE/dG, F[B] = Σ_kl A_kl ∂(f_k|f_l)/∂R_B for every atom B, the fit centres moving.  A family without it
    //! refuses with NoGradient.
    virtual Outcome<rvec3vec_t,AD::NoGradient> MakeRepulsionPullback(const rsmat_t& A, const Structure* st) const=0;
    virtual ReadOnly< rmat_t> Repulsion   (const rFIT_CD_ABS& g) const=0; //!< cross Coulomb <f_a|1/r12|g_b>, cached.
    //! \brief The \a c of \f$Gc=p\f$, \f$G\f$ = \c Repulsion(), on the span the family keeps of a near-singular metric.  CLIENT: the Dunlap fitter (the
    //! fit, the response fit, the charge constraint's \f$G^{-1}g\f$).  A solve, never an explicit inverse, whose \a c is about 1e6 times
    //! further off (qchem.BasisSet.CoulombMetricSolver).  The factorization is cached.  THROWS \c CoulombMetricNotPositive when there is none.
    virtual rvec_t SolveRepulsion(const rvec_t& p) const=0;
};

template <class T> class FIT_SF_Ortho;
class FIT_SF_NonOrtho;
//! \brief THE METRIC DISPATCH of a scalar fit basis (R1.0, user ruling 2026-08-23 and go 2026-12-06): one case per metric face, so a
//! site that CHOOSES between metrics (the scalar fitter factory, the molecular Vxc term factory) is told which it holds without a type
//! test.  A new metric face breaks every visitor at compile time.  The callback interface belongs to this, the lower, layer (DIP).
template <class T> class FitMetricVisitor;
template <> class FitMetricVisitor<double>
{
public:
    virtual ~FitMetricVisitor() = default;
    virtual void Diagonal(const FIT_SF_Ortho<double>&)=0;   //!< the projection divided by the diagonal IS the fit: no solve
    virtual void Solve   (const FIT_SF_NonOrtho&)=0;        //!< the overlap-metric solve (Gaussian/Slater/BSpline auxiliaries)
};
template <> class FitMetricVisitor<dcmplx>   //!< no complex NonOrtho face exists (FIT_SF_NonOrtho is real only)
{
public:
    virtual ~FitMetricVisitor() = default;
    virtual void Diagonal(const FIT_SF_Ortho<dcmplx>&)=0;
};

//! \brief Abstract interface for an auxilliary fit basis set, for fitting  scalar functions.  Its METRIC is one of two faces,
//! \c FIT_SF_Ortho (diagonal) or \c FIT_SF_NonOrtho (a solve), and \c AcceptMetric says which.
//! Typical scalar functions that require fitting are Vxc, Vc, Vex potentials.  Charge density is also a scalar function,
//! but we almost never fit the CD using op(r), insterad we take advantage of density matrix representation and use analytic
//! integrals to compute the projection onto the fit basis.  
template <class T> class FIT_SF_ABS
    : public virtual IrrepBasisSet<T>
    , public virtual Integrals_Overlap3C<T,T>   // <chi_i|f|chi_j> against a SAME-SCALAR orbital block
{
public:
    //! Which metric face this basis is: \a v's case for it is called.  Defined by the two metric faces, never by a leaf.
    virtual void AcceptMetric(FitMetricVisitor<T>& v) const=0;
    //! \brief H: the group this fit FORCES on the potential it carries, in its OWN Cartesian frame (doc/Pins.md pin 30; Group face step 3,
    //! USER RULING 2026-11-21, "I agree with your recommendations": admission on the built object).  The kernel of its action: plane waves
    //! T of the cell they live on, an l = 0 set O(3) about its centre, atom-centred sets and \f$\delta\f$ functions {e}.  CLIENT: the XC
    //! sampler that holds this fit answers its own \c Forces from it, and the Vxc builder asks the structure's group to contain it
    //! (\c G->Contains(*Forces())).  Pure: every fit class must state it.  (Replaced \c Imposes and its three-state enum in step 3b.)
    virtual Symmetry::GroupPtr Forces() const=0;
    virtual vec_t<T> Overlap(const ScalarFunction<double>& f) const=0; //!< \brief \f$\langle f_a|f\rangle\f$ -- the projection of a scalar function onto this basis, NOT cached.
    //! \brief \f$\langle\chi_i|f_a|\chi_j\rangle\f$ -- the 3-CENTRE overlap between an orbital block's
    //! functions and this fit, used by Hamiltonian terms to form \f$H_{ij}\f$ and \f$E\f$ 
    //! DEFAULT: delegate to the orbital basis, \c orb.Overlap3C(*this) -- where a Gaussian's and a
    //! plane-wave's tensor already lives.  A \f$\delta\f$ basis OVERRIDES: it builds its own from
    //! \c op(r) and needs no orbital-side machinery.
    //! \note DEFINED OUT-OF-LINE in this module's PRIMARY interface unit, after \c Orbital_DFT_IBS is
    //! complete.  That is the whole reason this file became a partition of it (2026-08-24): the body needs
    //! the orbital face, which used to be a different module and therefore a cycle.
    const PairProjection<T>& Overlap3C(const Orbital_DFT_IBS<T,T>& orb) const override;

    
    virtual vec_t<T> Charge() const=0; //!< \brief \f$\langle f_a|1\rangle\f$ -- the integral of each fit function over the box or cell.

    // GONE 2026-08-24 (user): Symmetrize / SymmetrizeSpin.  "These look like functions that need access to
    // Fit_IBS's internal (none of your business) integration mesh.  They do not belong in a fit basis set
    // interface."  Correct twice over -- star-averaging a coefficient vector over a crystal point group is
    // not a FITTING question, and the only thing the basis contributed was the geometry it happens to own
    // (the delta basis's orbit fold; the plane-wave basis's raster).  Same cure as SiteIntegrals, for the
    // same reason: give the geometry to the consumer instead of the operation to the basis.
    //   delta      -- the FitQuadrature's fold + Shubnikov tags now travel with its mesh through
    //                 CreateVxcFitBasisSet's out-parameter, and the XC strategy calls the free
    //                 Symmetry::Lattice_3D::SymmetrizeValues / SymmetrizeValuesSigned itself.
    //   plane wave -- a voxel permutation plus an FFT shift-theorem glide, which NEEDS the raster: it went
    //                 to G_RasterTransform, where every other raster-only operation already lives.
};
using rFIT_SF_ABS = FIT_SF_ABS<double>;  //!< real (Gaussian/Slater/BSpline) potential-fit basis
using cFIT_SF_ABS = FIT_SF_ABS<dcmplx>;  //!< complex (plane-wave, G-space) potential-fit basis

//! \brief A scalar fit basis with a DIAGONAL metric, \f$\langle f_a|f_b\rangle=0\f$ for a != b (orthogonal, not necessarily normalized):
//! the projection divided by \c OverlapDiagonal IS the fit, with no solve (R1.0, user ruling 2026-08-23).  The \f$\delta\f$ basis (the mesh
//! weights) and the plane-wave fit (all ones) are its implementers.
template <class T> class FIT_SF_Ortho
    : public virtual FIT_SF_ABS<T>
{
public:
    void AcceptMetric(FitMetricVisitor<T>& v) const final {v.Diagonal(*this);}
    //! \brief The DIAGONAL of the fit basis self overlap metric, \f$\langle f_a|f_a\rangle\f$ 
    virtual vec_t<T> OverlapDiagonal() const=0;
};
using rFIT_SF_Ortho = FIT_SF_Ortho<double>;
using cFIT_SF_Ortho = FIT_SF_Ortho<dcmplx>;

//! \brief THE ADMISSION a factory makes when its consumer needs a diagonal metric: \a b as its \c FIT_SF_Ortho face (co-owning, the
//! aliasing constructor), or THROWS std::logic_error naming \a who and the basis.  Replaces the hand-written `if (!isOrtho()) throw` checks;
//! the consumer behind it demands the face in its type.  The body is in Imp/Fit_IBS.C.
template <class T> std::shared_ptr<const FIT_SF_Ortho<T>> RequireDiagonalMetric(const std::shared_ptr<const FIT_SF_ABS<T>>& b, std::string_view who);

//! \brief Extension of FIT_SF_ABS for non-orthogonal (Gaussian/Slater/BSpline) density-fit basis sets.
class FIT_SF_NonOrtho
    : public virtual rFIT_SF_ABS
    , public virtual Integrals_Overlap<double> 
{
public:
    void AcceptMetric(FitMetricVisitor<double>& v) const final;   //!< \a v.Solve(*this) (Imp/Fit_IBS.C)
    //! The metric \f$\langle f_a|f_b\rangle\f$: \c MakeOverlap, CACHED.  It lives on the fit face, not on the shared \c Integrals_Overlap
    //! (user ruling Q1 2026-12-13: an orbital block has only the uncached Make; its basis caches S).  Pure here: a family implements it by
    //! listing the Internal \c CachedOverlap (the parent's cache).  An OWNING read-only value (V-CACHED-TABLE-RETURN).
    virtual ReadOnly<rsmat_t> Overlap() const=0;
    using Integrals_Overlap<double>::MakeOverlap;
    using rFIT_SF_ABS::Overlap;                     // ...and the projection <f_a|f>, inherited
    typedef ScalarFunction<double> Sf;
    virtual const  rvec_t& Norm   ()            const [[clang::lifetimebound]]=0; //!< 1/sqrt(<f_a|f_a>), cached
    virtual ReadOnly<rsmat_t> InvOverlap()      const=0; //!< inverse of the overlap metric, cached (an owning read-only value, as Repulsion())
};


}//namespace
