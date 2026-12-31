//! \file BasisSet/Gaussian/Point/PG_Spherical/BasisSet.C
//! \ingroup qcGaussian_BS
// File BasisSet/Gaussian/PG_Spherical/BasisSet.C
//
// The spherical-Gaussian molecular orbital basis -- the IBS tree parallel to PG_Cart, but built on the
// transform-on-Cartesian PG_Spherical_MnD evaluator.  The ONLY divergence from PG_Cart is how the data is
// built (each LMultiplet expands into its 2l+1 real solid harmonics, not the (l+1)(l+2)/2 Cartesian monomials);
// every integral, the cache and the SCF machinery are inherited unchanged.  HF (1E + 4-centre) only for
// now; the DFT 3-centre fit (a spherical EFit_IBS) is the next increment.
export module qchem.BasisSet.Gaussian.Point.PG_Spherical;
import std.compat;
export import qchem.BasisSet.BasisCache;   // a block's constructor takes its parent's cache (IntegralCacheOwnershipPlan S3a)
import qchem.BasisSet.Internal.CachedIntegrals;   // the Cached* mixins the family lists beside its Make* (D-BASISCACHE-FANIN)
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;        // the radial (shared with PG_Cart)
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.PGData;            // a Cartesian block's functions (CartesianEFit_IBS)
import qchem.BasisSet.Gaussian.Point.Reader;
import qchem.BasisSet.Gaussian.Evaluators.PG_Spherical_MnD;              // NR_Evaluator: the IBS IS-A evaluator
import qchem.BasisSet.Gaussian.Point.IBS;                                      // Gaussian::Orbital_{1E,HF}_IBS<E> mixins

import qchem.BasisSet.Internal.BasisSetImp;
import qchem.BasisSet.Internal.BasisSet_DFTImp;   // the DFT face's common part (V-DFT-BASISSET)
import qchem.BasisSet.Internal.IrrepBasisSetImp;
import qchem.BasisSet.Orbital_DFT_IBS;
import qchem.BasisSet.HartreeExpansion;   // the exact Hartree energy of a D
import qchem.BasisSet.Internal.Fit_IBS;   // the shared Gaussian-family implementation base we DERIVE
import qchem.Structure;
import qchem.Symmetry.Group;   // Symmetry::GroupPtr / TrivialGroup (Forces, Group face step 3)
import qchem.BasisSet.Fit_Types;   // BasisSet::Forces(VxcFit, Frame): the one source of what a fit family forces
import qchem.Types;

export namespace qchem::BasisSet::Gaussian::PG_Spherical
{
namespace Sph = ::qchem::BasisSet::Gaussian::Evaluators::PG_Spherical_MnD;
namespace Cart = ::qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD;

rsmat_t MakeOverlap2C  (const Sph::NR_Evaluator* ab);   // EFit 2-centre fit integrals (transform-summed)
rsmat_t MakeRepulsion2C(const Sph::NR_Evaluator* ab);

class IrrepBasisSet
        : public virtual Evaluatable_IBS<double>,   // a Gaussian AO basis IS evaluatable (was the plain Real_IBS,
                                                     // which since 2026-08-22 no longer promises op(r))
          public IrrepBasisSetImp<double>,
          public Sph::NR_Evaluator                 // IS-A spherical evaluator, which IS-A SphData
    {
    public:
        IrrepBasisSet(const std::shared_ptr<BasisCache>& cache, Reader*, const Structure*);   //!< \c KeepEachL for an orbital basis
        IrrepBasisSet(const std::shared_ptr<BasisCache>& cache, const rvec_t& exponents, size_t L, const Structure*);
        //! The functions of the Cartesian block \a cartesian as they are, each component ONE monomial instead of a harmonic.  \a cartesian's radials
        //! are BORROWED: it must outlive this.
        IrrepBasisSet(const std::shared_ptr<BasisCache>& cache, const Cart::PGData& cartesian);
        virtual ~IrrepBasisSet();

        virtual size_t  GetNumFunctions() const override {return SphData::size();}
        virtual size_t  size() const override {return SphData::size();}
        virtual rvec_t     operator() (const rvec3_t&) const override;
        // d/dR, forward (GeometryOptimizationPlan §13.2): the gradient source awaits the user's ruling, so every family refuses for now.
        virtual Outcome<size_t,AutoDiff::NoGradient> Forward(const rvec3vec_t&, size_t, const Structure*, qchem::BasisSet::CentreJets<double>&) const override
            {return qchem::BasisSet::NoGeometryDerivativeYet<size_t>("PG_Spherical", "function jets");}
        virtual rvec3vec_t Gradient   (const rvec3_t&) const override;

        virtual std::string BasisSetID() const override {return SphData::BasisSetID();} // geometry-aware cache identity (molecular: no RadialID/AngularID)
        virtual std::string Name     () const override {return "Sph. Gaussian ";}

    private:
        std::vector<std::unique_ptr<Cart::GaussianRF>> itsRadials;  // owns the radials comps point into
    };

// All 1E / 3-centre (DFT) / 4-centre (HF) integral building is inherited from the Molecule-generic,
// evaluator-templated mixins (instantiated with the spherical NR_Evaluator -- the IBS IS-A that
// evaluator).  Nothing spherical-specific remains in the IBS itself.
class Orbital_IBS
    : public Gaussian::EOrbital_1E_IBS<Sph::NR_Evaluator>
    , public Gaussian::Orbital_ERI4_IBS <Sph::NR_Evaluator>
    , public Gaussian::Orbital_DFT_IBS<Sph::NR_Evaluator>
    , public Gaussian::EOrbital_PP_IBS<Sph::NR_Evaluator>
    , public IrrepBasisSet
    , public virtual ::qchem::BasisSet::HartreeExpansionSource<double>   // the exact Hartree energy of a D (a Coulomb fit's error; lane H 2026-12-29)
{
public:
    Orbital_IBS(const std::shared_ptr<BasisCache>& cache, Reader*, const Structure*);
    Orbital_IBS(const std::shared_ptr<BasisCache>& cache, const rvec_t& exponents, size_t L, const Structure*);


    //! The pair products in Hermite Gaussians (\c Cart::HermiteDensity), through the solid harmonics' monomials.
    virtual std::shared_ptr<const ::qchem::BasisSet::HartreeExpansion<double>> MakeHartreeExpansion() const override;
    //! \c HermiteDensity's tables stop at l = 4.
    virtual bool CanExpandHartree() const override;
    //! This basis's AO LMultiplets in real-solid-harmonic form (delegates to ExtractAoLMultiplets on its own SphData).
    virtual std::vector<Symmetry::Molecule::AoLMultiplet> GetAoLMultiplets() const override;   // Gaussian::Orbital_1E_IBS
};
// The spherical fit (auxiliary) basis: same IBS tree, exposing the Coulomb-fit metric + charges.  E prefix
// to avoid the clash with the interface class Fit_IBS (as in PG_Cart).
class EFit_IBS
    : public virtual CachedOverlap           // the fit metric Overlap(): the MakeOverlap below, cached in the parent's cache (D-BASISCACHE-FANIN)
    , public virtual Fit_IBS
    , public Symmetry::IdentityRepresentation<double>
    , public IrrepBasisSet
{
public:
    // A fit set has no matrix-image client: its representation is the identity at E only, refusing any other op (S3).
    //! \a name = the auxiliary set this was read from ("A1_coul"), a fact only the creating factory knows.
    EFit_IBS(const std::shared_ptr<BasisCache>& cache, Reader*, const Structure*, const std::string& name);                            //!< the Coulomb fit: no mesh
    EFit_IBS(const std::shared_ptr<BasisCache>& cache, Reader*, const Structure*, std::shared_ptr<const qcMesh::Mesh> projectionMesh, const std::string& name); //!< the Vxc fit: the run's quadrature mesh

    //! The run report's name for this fit.  Not the cache identity: \c BasisSetID stays the LMultiplets' own.
    virtual std::string Name() const override {return itsName;}
    //! Atom-centred Gaussians of every l on the structure's sites: no group of their own ({e}, doc/Pins.md pin 30).
    virtual Symmetry::GroupPtr      Forces () const override {return ::qchem::BasisSet::Forces(VxcFit::Auxiliary, {}).Value();}   //!< the molecular A1 set: {e}
    virtual rsmat_t MakeOverlap  () const override {return MakeOverlap2C(this);}
    // d/dR (GeometryOptimizationPlan §13.2): no geometry derivative for this fit block yet (the Dunlap increment adds the fit faces').
    virtual bool CanPullbackOverlap() const override {return false;}
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeOverlapPullback(const ::qchem::BasisSet::PairWeights&, const Structure*) const override
        {return qchem::BasisSet::NoGeometryDerivativeYet<rvec3vec_t>("the PG_Spherical fit block", "overlap pullback");}
    virtual bool CanPullbackRepulsion() const override {return false;}
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeRepulsionPullback(const rsmat_t&, const Structure*) const override
        {return qchem::BasisSet::NoGeometryDerivativeYet<rvec3vec_t>("the PG_Spherical fit block", "Coulomb-metric pullback");}
    virtual  rvec_t MakeCharge   () const override;
    virtual rsmat_t MakeRepulsion() const override {return MakeRepulsion2C(this);}
    virtual  rmat_t MakeRepulsion(const rFIT_CD_ABS& b) const override;
protected:
    EFit_IBS(const std::shared_ptr<BasisCache>& cache, const Cart::PGData& cartesian, const std::string& name);   //!< \c CartesianEFit_IBS
private:
    std::string itsName;
};

//! \brief A CARTESIAN Coulomb fit beside spherical orbitals: the same functions, through this family's evaluator, so the spherical three-centre
//! integrals take it.
//!
//! WHY: a generated set is made of whole products (d x d holds r^2 d and r^4 s too), and pure harmonics would drop those parts.
class CartesianEFit_IBS : public EFit_IBS
{
public:
    //! \a functions are \a fit's own (borrowed from it, so this keeps \a fit).
    CartesianEFit_IBS(const std::shared_ptr<BasisCache>& cache, const Cart::PGData& functions, std::unique_ptr<const FIT_CD_NonOrtho> fit);
    using EFit_IBS::Repulsion;
    virtual ReadOnly<rsmat_t> Repulsion() const override {return itsCartesian->Repulsion();}   //!< the Cartesian block's table, built by LMultiplet blocks
    virtual rvec_t        operator() (const rvec3_t&    r ) const override {return itsValues(r);}    //!< the Cartesian block's values
    virtual mat_t<double> operator() (const rvec3vec_t& rs) const override {return itsValues(rs);}   //!< which share their exponentials
private:
    std::unique_ptr<const FIT_CD_NonOrtho> itsCartesian;
    const Evaluatable_IBS<double>&         itsValues;      //!< \c itsCartesian, as functions of position
};

class BasisSet
    : public virtual ::qchem::BasisSet::tBasisSet<double>
    , public ::qchem::BasisSet::BasisSetImp<double>
    , public ::qchem::BasisSet::BasisSet_DFTImp<double>   // serves density fits (its Gaussian auxiliary sets, or delta)
{
public:
    BasisSet() {};
    BasisSet(Reader*, const Structure*);
    virtual void Insert(obs_t* bs);
    //! With \a recipe.generated: the set generated from this basis's own orbital functions, whole Cartesian products (\c CartesianEFit_IBS); THROWS
    //! \c FitNotGenerated with the reason when that fails.  Without: the A1 Coulomb set on \a cl's sites (Z = 1-54).
    virtual rFIT_CD_ABS* CreateCDFitBasisSet(const Structure* cl, const FitRecipe_CD& recipe) const override;
private:
    const Orbital_IBS* itsReadBlock=nullptr;   //!< the block the reader built: a generated fit is made from its functions; owned by the base
    //! The A1 exchange set on \a cl's sites, projecting on \a recipe.quad (REQUIRED).
    virtual rFIT_SF_ABS* MakeLineageVxcFit(const Structure* cl, const FitRecipe_Vxc& recipe) const override;
};

} //namespace
