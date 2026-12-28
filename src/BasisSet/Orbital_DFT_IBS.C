// File: BasisSet/Orbital_DFT_IBS.C  Interface for a Density Functional Theory (DFT) Orbital Irrep Basis Set.
//! \file BasisSet/Orbital_DFT_IBS.C
//! \brief Interface for a Density Functional Theory (DFT) Orbital Irrep Basis Set.
//! \ingroup qcBasisSet
module;
export module qchem.BasisSet.Orbital_DFT_IBS;
export import qchem.BasisSet.IrrepBasisSet;
export import qchem.BasisSet.Orbital_1E_IBS;
export import :Fit_IBS;   // the fit-basis faces: a PARTITION of this module since 2026-08-24
export import qchem.BasisSet.PairProjection;
import qchem.BasisSet.Fit_Types;          // FitRecipe_CD / FitRecipe_Vxc -- what the fit factories build from (GridOwnershipDesign §5, S4a)
import qchem.Structure;  // Structure (the fit factories' argument)

export namespace qchem::BasisSet
{

//! \brief What an IBS must supply to support DFT -- on TWO independent axes (V1.1).
//!
//! \tparam T    the ORBITAL representation: real (molecular / a TRIM Bloch block) or dcmplx (general k).
//! \tparam TFit the FIT-BASIS representation, defaulting to \a T.
//!
//! They are independent because the fit basis is a property of the RUN, not of a block: every call site
//! builds it once from the whole \c tBasisSet at Hamiltonian construction, and all irrep/k blocks share
//! that one object.  So under doc/RealComplexPlan.md, where \c BlochQN::IsReal() turns TRIM k-blocks REAL
//! while the rest stay complex, those real blocks still share the run's COMPLEX G-space fit basis.  That
//! case -- \c Orbital_DFT_IBS<double,dcmplx> -- had no spelling at all before this parameter.
//!
//! The old parallel dcmplx-hardwired Band_FT_IBS collapsed into the \c <dcmplx,dcmplx> INSTANTIATION of
//! this face (V1.1, 2026-08-16): its own comment already knew ("never assuming orbital==fit"), it simply
//! had no second parameter to say it with.  Before the two-axis form this class even contradicted itself:
//! \c CreateCDFitBasisSet returned \c FIT_CD_ABS<T>* while \c Repulsion3C accepted only
//! \c FIT_CD_ABS<double>, so \c Orbital_DFT_IBS<dcmplx> could not consume the fit basis it created.
//!
//! Three of the four combinations are meaningful (user 2026-08-16): \c <double,double> molecular,
//! \c <dcmplx,dcmplx> GPW, \c <double,dcmplx> a real block on a periodic run.  \c <dcmplx,double> is not
//! used -- complex orbitals do not get a real fit basis -- and is simply never instantiated.
template <class T, class TFit = T> class Orbital_DFT_IBS
    : public virtual Orbital_1E_IBS<T>
    , public virtual IrrepBasisSet_IDs   // Name / BasisSetID identity face
{
public:
    //! 3 centre overlap used for DFT \f$ \left\langle ab\left|1\right|c\right\rangle \f$.  The fit \a c is an
    //! overlap-metric (scalar-function) aux basis, in the FIT representation.  Cached; pure here: a family implements both by listing
    //! the Internal CachedFit3C<T,TFit> (the parent's cache).
    virtual const PairProjection<TFit>& Overlap3C  (const FIT_SF_ABS<TFit>& c) const=0;
    //! 3 centre repulsion used for DFT.  The fit \a c is a Coulomb-metric (charge-density) aux basis.
    virtual const PairProjection<TFit>& Repulsion3C(const FIT_CD_ABS<TFit>& c) const=0;
    //! Can this block give MakeRepulsion3CPullback against the fit \a c?  CLIENT: the Dunlap Hartree term's MissingdE_dR() entry,
    //! through its fitter.  False exactly when it would refuse.
    virtual bool CanPullbackRepulsion3C(const FIT_CD_ABS<TFit>& c) const=0;
    //! THE PULLBACK of Repulsion3C(c) (GeometryOptimizationPlan §13.2; the user's 2026-11-08 pre-approval of derivative faces), for the
    //! factored adjoint D ⊗ a (the Dunlap force's: D the block's density matrix, a the fit coefficients): F[A] = Σ_ijk Re(D_ij* a_k*
    //! ∂(ij|k)/∂R_A) for every atom A, the orbital AND the fit centres moving.  \a D Hermitian.  A family without it refuses with NoGradient.
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeRepulsion3CPullback(const FIT_CD_ABS<TFit>& c, const hmat_t<T>& D, const vec_t<TFit>& a,
                                                                       const Structure* st) const=0;

    //! The Coulomb (rho) fit basis: 100% ANALYTIC, no grid (user 2026-11-11: "The rho fit should be 100% analytic, no grid").  It
    //! took the XC MeshParams until then, and a Gaussian fit built a PRIVATE mesh from them for its normalisation and for projecting a
    //! matrix-free field (the SAD seed).  Any Coulomb fit has no INTEGRATION grid (doc/Pins.md): a field that is only a function on space
    //! integrates itself on points it owns (\c SelfIntegratingField) and releases them once it has projected.
    //! \a recipe: what the fit is built from (\c FitRecipe_CD; GridOwnershipDesign §5 and S4a, the user's rulings "3. Yes", 2026-12-21, and
    //! "OK go with the two types.", 2026-12-22).  Only a plane-wave block reads it: the raster its exact-cover ball sits on (\c recipe.raster).
    virtual FIT_CD_ABS<TFit>* CreateCDFitBasisSet (const Structure*, const FitRecipe_CD& recipe) const=0;
    //! The Vxc fit basis of THIS block's own lineage (V-MESH-FACTORY §5, user ruling 2026-11-21): a QUADRATURE fit (the A1 Gaussians,
    //! the radial set) projects on \a recipe.quad, the run's quadrature, and THROWS when it is null; a G-grid fit (plane waves, GPW) reads only
    //! \a recipe.raster: the cover multiplier (CP2K REL_CUTOFF; was \c MeshParams::relCutoff, then \c FitRecipe::cutoffFactor), and for a
    //! plane-wave block the point's registry and an optional stated FFT raster (a GPW block refuses a stated one).  One face, not two: the
    //! whole-set factory already chooses between realizations, and splitting it would move that choice into every caller.  ONE recipe argument
    //! since 2026-12-21 (GridOwnershipDesign §5, the user's ruling "3. Yes"), the Vxc family's own \c FitRecipe_Vxc since 2026-12-22 (S4a).
    virtual FIT_SF_ABS<TFit>* CreateVxcFitBasisSet(const Structure*, const FitRecipe_Vxc& recipe) const=0;

    // NB: there is deliberately NO Repulsion3C(D,c)/Overlap3C(D,c) here -- the density-matrix contraction
    // <rho|c> = Sum_ab D_ab <ab|c> is a DENSITY operation (it lives in the charge density, which owns D),
    // NOT a basis one.  The basis exposes only the D-free integral tensors above; D never enters qcBasisSet.
    //
    // V1.1(ii): the tensor element type follows TFit, NOT T.  The integrand is g_a g_b f_c, so complex FIT
    // functions make <ab|c> complex even with real orbitals: TFit is right for all three meaningful
    // combinations and wrong only for <dcmplx,double>, which is never instantiated.  The tensor TYPE is the
    // unified PairProjection<TFit> (dense realization for the finite lineages, delta/matrix-free for the
    // reciprocal-space ones) -- the reconciliation that let the old Band_FT_IBS become an INSTANTIATION of this face.
protected:
    virtual PairProjection<TFit> MakeOverlap3C  (const FIT_SF_ABS<TFit>& c) const=0;
    virtual PairProjection<TFit> MakeRepulsion3C(const FIT_CD_ABS<TFit>& c) const=0;
};

typedef Orbital_DFT_IBS<double> Real_DFT_OIBS;
// FIT_SF_ABS<T>::Overlap3C's DEFAULT, defined here because it needs Orbital_DFT_IBS complete -- which is
// exactly why Fit_IBS became a partition of this module rather than staying a module of its own.  Before
// that it had to be a free template declared in the fit interface, defined in an implementation unit and
// EXPLICITLY INSTANTIATED for both scalars, purely to dodge the module cycle; all three of those props are
// now gone.
//
// And since 2026-08-24 there is no cast in it: the parameter IS the DFT face, so "this orbital basis has a
// 3-centre tier" is checked by the compiler at every call site instead of thrown from here.
template <class T> const PairProjection<T>& FIT_SF_ABS<T>::Overlap3C(const Orbital_DFT_IBS<T,T>& orb) const
{
    return orb.Overlap3C(*this);
}
// ...and it must still be EXPLICITLY INSTANTIATED.  The partition move removed the module cycle and with
// it the free-function indirection, but not this: the class is declared in a sibling partition, so Clang
// does not instantiate the out-of-line member on demand in a downstream TU.  Two scalars, two lines.
template const PairProjection<double>& FIT_SF_ABS<double>::Overlap3C(const Orbital_DFT_IBS<double,double>&) const;
template const PairProjection<dcmplx>& FIT_SF_ABS<dcmplx>::Overlap3C(const Orbital_DFT_IBS<dcmplx,dcmplx>&) const;

} //namespace