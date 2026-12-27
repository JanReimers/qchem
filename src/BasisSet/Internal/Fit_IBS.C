// File: BasisSet/Internal/Fit_IBS.C  The shared IMPLEMENTATION base of a Gaussian-family fit basis.
//! \file BasisSet/Internal/Fit_IBS.C
//! \brief The shared IMPLEMENTATION base of a Gaussian-family fit basis.
//! \ingroup qcBasisSet
//
// INTERNAL since 2026-08-25 (user), and the code had been asking for it: the class carried the comment
// "Design question: Does the client code really need to see this class, or should it just be working with
// abstract interfaces?"  Measured answer: NO, and it already does not.  qcHamiltonian's one alias to the
// concrete union (`using fbs_t = BasisSet::Fit_IBS`) was DEAD -- every term already takes the narrow
// abstract face (rFIT_CD_ABS / rFIT_SF_ABS) -- and deleting it built the whole tree unchanged.  So the
// only things that name this class are the three concrete bases that DERIVE it.
//
// That makes it exactly the shape Internal/ is for, and it follows the precedent of
// Internal.IrrepBasisSetImp: a shared implementation base imported by the concrete bases in the Atom,
// Molecule and Lattice_3D sub-libraries, and by nothing above them.  The abstract faces it implements
// stay public in qchem.BasisSet.Orbital_DFT_IBS:Fit_IBS -- consumers depend on those and never on this.
//
// What it provides: the cached metric accessors (Repulsion / SolveRepulsion / InvOverlap / Norm / Charge), all
// ANALYTIC, and -- on a Vxc fit only -- the projection of a scalar function over the quadrature mesh it owns.
// A Gaussian auxiliary basis is a family of FUNCTIONS.  The Coulomb (rho) fit owns no mesh at all (user
// 2026-11-11: "The rho fit should be 100% analytic, no grid"): every integral it serves is analytic, and the
// one thing that needs points -- projecting a matrix-free field, the SAD seed -- names them in the fitter.
export module qchem.BasisSet.Internal.Fit_IBS;
import std.compat;
export import qchem.BasisSet.Orbital_DFT_IBS;   // FIT_CD_NonOrtho / FIT_SF_NonOrtho -- the faces it implements
export import qchem.Mesh;                       // qcMesh::Mesh -- a Vxc fit's projection mesh
import qchem.BasisSet.CoulombMetricSolver;      // the factored Coulomb metric behind SolveRepulsion
import qchem.SlotMap;                           // OnceSlot: this basis's own integrals (cache-ownership S2)

export namespace qchem::BasisSet
{

//! \brief One class that implements all four abstract interfaces -- the shared Gaussian-family base.
//! The design question this comment used to ask -- "does the client code really need to see this class,
//! or should it just be working with abstract interfaces?" -- is ANSWERED (2026-08-25): it should work
//! with the abstract interfaces, it already did, and the class is now Internal so it cannot do otherwise.
class Fit_IBS
    : public virtual FIT_CD_NonOrtho
    , public virtual FIT_SF_NonOrtho
    //! PUBLIC since V-XC-ONE-TERM step 3 (lane S, 2026-11-10; was protected).  Client: the fitted-potential sampler's A1 fit space
    //! (\c ChargeDensity::MakeFittedPotentialSampler; its projected-rho twin was deleted with the ρ axis, 2026-11-15), which needs
    //! \f$f_a(r_g)\f$ at the XC mesh's points to fit \f$v\f$ there with the SAME points and weights as the energy's quadrature.  The basis's own \c Overlap(f) would
    //! not do: it integrates on this class's PRIVATE mesh, so \f$H\f$ would be the adjoint of a different quadrature than \f$E\f$'s.
    //! The client reaches it by the house cross-cast between abstract faces (rFIT_SF_ABS -> Evaluatable_IBS<double>), never by
    //! naming this class.
    , public virtual Evaluatable_IBS<double> //Support op(r)
{
public:
    using FIT_SF_NonOrtho::Overlap;                 // un-hide the metric Overlap() past the Overlap(Sf) override
    using Integrals_Overlap<double>::MakeOverlap;
    ReadOnly<rsmat_t> Repulsion() const override;                   //!< shares itsRepulsion (one refcount)
    ReadOnly< rmat_t> Repulsion(const rFIT_CD_ABS& b) const override;
    ReadOnly<rsmat_t> InvOverlap() const override;
    rvec_t SolveRepulsion(const rvec_t& p) const override;

protected:
    //! \brief A COULOMB (rho) fit: analytic, no mesh (user 2026-11-11, "The rho fit should be 100% analytic, no grid").
    //! It took the XC MeshParams until then and built a private mesh from them, for \c Norm() and \c Overlap(f); both had
    //! an analytic answer or belong to the field: a field that is only a function on space integrates itself on points it owns
    //! (\c SelfIntegratingField; the SAD seed).
    Fit_IBS();
    //! \brief A Vxc fit: SHARE the run's quadrature mesh as its PROJECTION mesh, for \c Overlap(f) -- the one integral here that is a
    //! quadrature, \f$\langle f_a|v\rangle\f$ of a pointwise field.  It built a private copy from the Structure and the MeshParams until
    //! V-MESH-FACTORY step 4 (doc/MeshFactoryPlan.md §4.2): the same points in the same order as the XC quadrature the caller already
    //! holds, so the fit takes that one instead of a duplicate build.  A null or empty mesh THROWS (it is a quadrature fit).
    explicit Fit_IBS(std::shared_ptr<const qcMesh::Mesh> projectionMesh);

public:
    //! \f$1/\sqrt{\langle f_a|f_a\rangle}\f$ of the functions as \c op(r) evaluates them: ANALYTIC, from the metric's
    //! diagonal (1 to roundoff for the analytically normalised Gaussian/Slater/BSpline LMultiplets).  It was a mesh quadrature,
    //! keyed by the mesh in the cache after a coarse-mesh value leaked into a fine run (a 585 ppm drift); a norm is a
    //! property of the function, so it has no mesh to key on.
    const rvec_t& Norm   ()           const [[clang::lifetimebound]] override;
    //! \f$\langle f_a|f\rangle\f$ by quadrature over the VXC fit's projection mesh, in the NORMALISED
    //! convention, \f$\langle\hat f_a|f\rangle\f$ with \f$\hat f_a=f_a\,\mathrm{Norm}_a\f$, which \c InvOverlap()'s metric and
    //! \c Charge() are also in.  THROWS on a Coulomb fit, which owns no mesh.
    rvec_t        Overlap(const Sf& f) const override; //!< projection <f_a|f> (Vxc fit RHS; NOT cached)
    //! \brief The integral of each fit function.  ONE override satisfying BOTH fit faces -- \f$\langle f_a|1\rangle\f$ is one quantity, so it is
    //! declared once per face with the same signature and answered once here.
    rvec_t        Charge() const override;

protected:
    virtual  rvec_t MakeCharge      () const=0;
    virtual rsmat_t MakeRepulsion   () const=0;
    virtual  rmat_t MakeRepulsion   (const rFIT_CD_ABS&) const=0;
    virtual rsmat_t MakeInvOverlap  () const;
    //! The Coulomb metric, factored: Cholesky.  A family whose metric is near-singular by construction (the radial atoms) overrides it.
    //! THROWS \c CoulombMetricNotPositive, naming the fit.
    virtual CoulombMetricSolver MakeRepulsionSolver() const;

    virtual  rvec_t MakeNorm   () const; //!< analytic: 1/sqrt(diag of the overlap metric)

private:
    std::shared_ptr<const qcMesh::Mesh> itsProjectionMesh;   //!< a Vxc fit's projection mesh (the run's quadrature's); null on a Coulomb fit

    //! THIS BASIS'S OWN INTEGRALS (doc/IntegralCacheOwnershipPlan.md S2): a function of the fit basis alone, so the basis holds
    //! them, built once on first ask and freed with it.  No key: an owner never keys itself.
    OnceSlot<rvec_t>  itsCharge, itsNorm;
    //! The matrix tables are held as the storage the returned ReadOnly shares (V-CACHED-TABLE-RETURN).
    template <class M> using Shared=std::shared_ptr<const M>;
    OnceSlot<Shared<rsmat_t>> itsRepulsion, itsInvOverlap;
    OnceSlot<CoulombMetricSolver> itsRepulsionSolver;
    OnceSlot<Shared< rmat_t>> itsSelfRepulsion;   //!< Repulsion(b) with b this basis (ConstrainedFF's only call)
    InstanceSlotMap<Shared<rmat_t>> itsCrossRepulsion;   //!< Repulsion(b) with b ANOTHER fit: keyed by b's instance token, freed when b dies (S6)
};

}//namespace
