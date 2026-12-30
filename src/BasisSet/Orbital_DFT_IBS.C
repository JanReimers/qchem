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
import qchem.Structure;  // Structure (the pullback's atoms)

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
//! had no second parameter to say it with.  The fit itself is the whole set's to make (\c BasisSet_DFT, 2026-12-29).
//!
//! Three of the four combinations are meaningful (user 2026-08-16): \c <double,double> molecular,
//! \c <dcmplx,dcmplx> GPW, \c <double,dcmplx> a real block on a periodic run.  \c <dcmplx,double> is not
//! used -- complex orbitals do not get a real fit basis -- and is simply never instantiated.
template <class T, class TFit = T> class Orbital_DFT_IBS
    : public virtual Orbital_1E_IBS<T>
    , public virtual IrrepBasisSet_IDs   // Name / BasisSetID identity face
{
public:
    //! Can this block give MakeRepulsion3CPullback against the fit \a c?  CLIENT: the Dunlap Hartree term's MissingdE_dR() entry,
    //! through its fitter.  False exactly when it would refuse.
    virtual bool CanPullbackRepulsion3C(const FIT_CD_ABS<TFit>& c) const=0;
    //! THE PULLBACK of Repulsion3C(c) (GeometryOptimizationPlan §13.2; the user's 2026-11-08 pre-approval of derivative faces), for the
    //! factored adjoint D ⊗ a (the Dunlap force's: D the block's density matrix, a the fit coefficients): F[A] = Σ_ijk Re(D_ij* a_k*
    //! ∂(ij|k)/∂R_A) for every atom A, the orbital AND the fit centres moving.  \a D Hermitian.  A family without it refuses with NoGradient.
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeRepulsion3CPullback(const FIT_CD_ABS<TFit>& c, const hmat_t<T>& D, const vec_t<TFit>& a,
                                                                       const Structure* st) const=0;

    // This block's 3-centre tables are the basis SET's to hand out (BasisSet_DFT::Overlap3C / Repulsion3C); a block only MAKES them, below.
    //
    // V1.1(ii): the tensor element type follows TFit, NOT T.  The integrand is g_a g_b f_c, so complex FIT
    // functions make <ab|c> complex even with real orbitals: TFit is right for all three meaningful
    // combinations and wrong only for <dcmplx,double>, which is never instantiated.  The tensor TYPE is the
    // unified PairProjection<TFit> (dense realization for the finite lineages, delta/matrix-free for the
    // reciprocal-space ones) -- the reconciliation that let the old Band_FT_IBS become an INSTANTIATION of this face.
protected:
    //! \f$\langle ab|c\rangle\f$ against an overlap-metric (scalar-function) fit basis.
    virtual PairProjection<TFit> MakeOverlap3C  (const FIT_SF_ABS<TFit>& c) const=0;
    //! \f$\langle ab|1/r_{12}|c\rangle\f$ against a Coulomb-metric (charge-density) fit basis.
    virtual PairProjection<TFit> MakeRepulsion3C(const FIT_CD_ABS<TFit>& c) const=0;
};

typedef Orbital_DFT_IBS<double> Real_DFT_OIBS;

} //namespace