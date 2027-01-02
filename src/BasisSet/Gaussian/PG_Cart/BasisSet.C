//! \file BasisSet/Gaussian/PG_Cart/BasisSet.C
//! \ingroup qcGaussian_BS
// File BasisSet/Gaussian/PG_Cart/BasisSet.C
module;
#include "forward.H"    // CollocationRouteTests: sets the collocation kernel of a fresh block
export module qchem.BasisSet.Gaussian.PG_Cart;
import std.compat;
export import qchem.BasisSet.BasisCache;   // a block's constructor takes its parent's cache (IntegralCacheOwnershipPlan S3a)
import qchem.BasisSet.Internal.CachedIntegrals;   // the Cached* mixins the family lists beside its Make* (D-BASISCACHE-FANIN)
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Internal.Block;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.PGData;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import qchem.BasisSet.Gaussian.Point.Reader;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD;  // NR_Evaluator: the IBS IS-A evaluator (base subobject)
import qchem.BasisSet.Gaussian.Point.IBS;                     // what every Gaussian block has in common
export import qchem.BasisSet.Gaussian.IntegralEngine;         // what a block is given to compute its integrals with
import qchem.BasisSet.Gaussian.Lattice.LatticeSums;             // what answers its overlap, kinetic and nuclear matrices
import qchem.BasisSet.Gaussian.Lattice.Collocation;   // the density on the rasters
import qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;            // Gaussian::LatticeSum1E (the GPW periodic-1E seam)
import qchem.UnitCell;                                 // UnitCell (CollocateDensity grid<->cell map)

import qchem.BasisSet.Internal.BasisSetImp;
import qchem.BasisSet.Internal.BasisSet_DFTImp;   // the DFT face's common part (V-DFT-BASISSET)
import qchem.BasisSet.Internal.IrrepBasisSetImp;
import qchem.Structure;
import qchem.Symmetry.Group;   // Symmetry::GroupPtr / TrivialGroup (Forces, Group face step 3)
import qchem.BasisSet.Fit_Types;   // BasisSet::Forces(VxcFit, Frame): the one source of what a fit family forces
import qchem.Types;
import qchem.BasisSet.Orbital_DFT_IBS;
import qchem.BasisSet.HartreeExpansion;   // the exact Hartree energy of a D
import qchem.BasisSet.PointCoulomb;       // (ij|δ_g): the δ-projection Hartree's Coulomb projection
import qchem.BasisSet.Internal.Fit_IBS;   // the shared Gaussian-family implementation base we DERIVE

export namespace qchem::BasisSet::Gaussian::PG_Cart
{
using namespace ::qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD;  // Cartesian glue moved out to PG_Cart_MnD

//! One contracted Cartesian LMultiplet built from code, not read from a basis file (CleanCode D-CONTRACTED-SHELL): its radial is
//! \f$R(r)=\sum_i c_i\, r^l e^{-\alpha_i r^2}\f$ about \a centre, with \a coefficients on the RAW primitives -- the convention of a
//! `Math::Gaussian{c, 0, alpha}` radial (a pseudo-atomic +U projector), NOT a basis file's coefficients on unit-normalised primitives.
//! The overall scale is free: each Cartesian component is renormalised to unit self-overlap (PGData::Init), as for a file's Contraction.
struct ContractedLMultiplet
{
    rvec3_t centre;
    int     l;
    rvec_t  exponents;
    rvec_t  coefficients;   //!< on the raw r^l e^{-alpha r^2}, one per exponent
};

class IrrepBasisSet
        : public virtual Evaluatable_IBS<double>,   // a Gaussian AO basis IS evaluatable (was the plain Real_IBS,
                                                     // which since 2026-08-22 no longer promises op(r))
          public IrrepBasisSetImp<double>,
          public virtual GaussianBlock,
          public Evaluators::PG_Cart_MnD::NR_Evaluator   // IS-A evaluator, which IS-A PGData
    {
    public:
        typedef std::vector<std::unique_ptr<Block>> bv_t;
    
        //! \a cache: the parent's (doc/IntegralCacheOwnershipPlan.md S3a), never null.  \a engine computes this block's integrals, never null.
        IrrepBasisSet(const std::shared_ptr<BasisCache>& cache, Reader *, const Structure *);
        IrrepBasisSet(const std::shared_ptr<BasisCache>& cache, const rvec_t &exponents, size_t L, const Structure *);
        IrrepBasisSet(const std::shared_ptr<BasisCache>& cache, const rvec_t &exponents, size_t L);
        //! One block per LMultiplet, its (l+1)(l+2)/2 Cartesian components (D-CONTRACTED-SHELL).  Throws on an empty Contraction, a negative l, a
        //! coefficient count that is not the exponent count, or a non-positive exponent.
        IrrepBasisSet(const std::shared_ptr<BasisCache>& cache, const std::vector<ContractedLMultiplet>& lMultiplets);
        virtual ~IrrepBasisSet(); //g++ 15.2 BUG Compiler generated, or inline destructor does instance std::vector templates destructor.

        virtual size_t  GetNumFunctions() const override {return PGData::size();}
        virtual size_t  size() const override {return PGData::size();}
        virtual rvec_t     operator() (const rvec3_t&) const override;
        //! The values of operator()(r) to roundoff (not bit for bit), each exponential evaluated once per ExponentSet and point instead of once per contraction.
        virtual mat_t<double> operator() (const rvec3vec_t&) const override;
        // d/dR, forward (GeometryOptimizationPlan §13.2; the user's ruling 2026-11-08: "Use Gradient(r)"): the jets come from this block's
        // values and its hand Gradient(r), since ∂φ/∂R_centre = -∇_r φ.  So they need no Enzyme, and the block never refuses.
        virtual Outcome<size_t,AutoDiff::NoGradient> Forward(const rvec3vec_t& pts, size_t owner, const Structure* st, qchem::BasisSet::CentreJets<double>& out) const override;
        virtual rvec3vec_t Gradient   (const rvec3_t&) const override;
        //! \f$(\nabla\nabla\phi_i)(r)\,\mathbf v\f$ for every function i of the block, one direction \a v for all (GaussianRF::HessianTimes, Enzyme's).
        //! CLIENT: this block's GGA point-set pullback (GGA stage 5).  Not on a face: no other family has it yet.
        rvec3vec_t HessianTimes(const rvec3_t& r, const rvec3_t& v) const;

        virtual std::string BasisSetID() const override {return PGData::BasisSetID();} // geometry-aware cache identity (molecular: no RadialID/AngularID)
        virtual std::string Name     () const override;

        // GaussianBlock.
        virtual const FunctionList& Functions() const override {return PGData::Functions();}
        virtual PairTable           Pairs    () const override {return this->Cache().Primitives();}

    private:
        
        IrrepBasisSet(const IrrepBasisSet *bs, const bv_t&);
    
        bv_t         itsBlocks;
    protected:
    };
// The integrals over these functions come from the block's engine, through the classes it derives from (qchem.BasisSet.Gaussian.Point.IBS).  So do the
// overlap, kinetic and nuclear lattice sums (qchem.BasisSet.Gaussian.Lattice.LatticeSums); the other lattice sums below are still this block's own evaluator's.
class Orbital_IBS
    : public Gaussian::EOrbital_IBS
    , public virtual Gaussian::Periodic_Gaussian_IBS   // the GPW periodic seam: all four faces (ISP split 2026-09-08)
    , public virtual Gaussian::TransitionCollocation   // the (k+q, k) transition density + adjoint (LinearResponsePlan B1)
    , public virtual Gaussian::ToleranceBinding        // the builder binds the pair-loop tolerances (D-ENV-TOL option A)
    , public IrrepBasisSet
    , public virtual ::qchem::BasisSet::HartreeExpansionSource<double>   // the exact Hartree energy of a D (a Coulomb fit's error; lane H 2026-12-29)
    , public virtual ::qchem::BasisSet::PointCoulomb<double>       // (ij|δ_g) at a point set (the δ-projection Hartree; lane S 2026-11-25)
{
public:
    Orbital_IBS(const std::shared_ptr<BasisCache>& cache, const IntegralHandles& integrals, Reader *, const Structure *);
    Orbital_IBS(const std::shared_ptr<BasisCache>& cache, const IntegralHandles& integrals, const rvec_t& exponents, size_t L, const Structure *);
    Orbital_IBS(const std::shared_ptr<BasisCache>& cache, const IntegralHandles& integrals, const rvec_t& exponents, size_t L);
    //! CLIENT: a holder of a contracted radial (a +U projector) asking the engine for its integrals over the CONTRACTED LMultiplet -- 6
    //! functions for a d, not one LMultiplet per Primitive (D-CONTRACTED-SHELL).
    Orbital_IBS(const std::shared_ptr<BasisCache>& cache, const IntegralHandles& integrals, const std::vector<ContractedLMultiplet>& lMultiplets);


    //! This basis's AO LMultiplets in Cartesian-monomial form (delegates to ExtractAoLMultiplets on its own PGData).
    virtual std::vector<GaussianSeed> GetAoLMultiplets() const override;   // Gaussian::Orbital_1E_IBS

    // Gaussian::LatticeSum1E -- forward to the NR_Evaluator base subobject's lattice-sum kernels (it owns the
    // radials/pols/ns and ENUMERATES the offsets internally per LMultiplet pair: there is no cut in R).
    // (The (phase,A) overloads are distinct from the mixin's finite MakeOverlap()/MakeKinetic()/MakeNuclear(cl), which stay visible here:
    // D-WARNINGS, -Woverloaded-virtual's outliers.)
    using Gaussian::EOrbital_1E_IBS::MakeOverlap;
    using Gaussian::EOrbital_1E_IBS::MakeKinetic;
    using Gaussian::EOrbital_1E_IBS::MakeNuclear;
    virtual chmat_t MakeOverlap(const cellphase_t& phase, const UnitCell& A) const override;
    virtual cvec_t  MakeOverlap(const cellphase_t& phase, const UnitCell& A,
                                const Gaussian::LatticeSum1E::GaussianFunction& g) const override;
    virtual cvec_t  MakeOverlap(const Gaussian::LatticeSum1E::GaussianFunction& g) const override;
    virtual dcmplx  MakeOverlap(const cellphase_t& phase, const UnitCell& A, const Gaussian::LatticeSum1E::GaussianFunction& g,
                                const Gaussian::LatticeSum1E::GaussianFunction& h) const override;
    virtual double  MakeOverlap(const Gaussian::LatticeSum1E::GaussianFunction& g, const Gaussian::LatticeSum1E::GaussianFunction& h) const override;
    virtual chmat_t MakeKinetic(const cellphase_t& phase, const UnitCell& A) const override;
    //! Their derivatives (LatticeSum1E's doc), the gradient and the image virial in one walk.
    virtual GeometryPullback MakeLatticeOverlapPullback(const PairWeights& w, const UnitCell& A, const Structure* st) const override;
    virtual GeometryPullback MakeLatticeKineticPullback(const PairWeights& w, const UnitCell& A, const Structure* st) const override;
    virtual double           MakeLatticeOverlapTrace   (const PairWeights& w, const UnitCell& A) const override;
    virtual chmat_t MakeNuclear(const cellphase_t& phase, const UnitCell& A, const Structure* cl) const override;
    //! The Bloch orbitals on a point set (the XC-mesh \f$\Phi\f$ table) -- see LatticeSum1E for WHY the
    //! image sum belongs on this side of the seam rather than in the periodic caller.
    virtual void    BlochPointValues(const rvec3vec_t& pts, const cellphase_t& phase, const UnitCell& A,
                                     mat_t<dcmplx>& Phi) const override;
    //! Their gradient (\c LatticeCollocation::BlochPointGradients): the same images and reach screens, the radials' Enzyme gradient.
    virtual void    BlochPointGradients(const rvec3vec_t& pts, const cellphase_t& phase, const UnitCell& A,
                                        std::array<mat_t<dcmplx>,3>& G) const override;
    //! The same image terms, k-independent and sparse (\c LatticeCollocation::MakePointImages).
    virtual ::qchem::BasisSet::PointImages MakePointImages(const rvec3vec_t& pts, const UnitCell& A) const override;
    virtual double ImageScreenReach() const override;
    //! Their gradient's image terms, one record per direction (\c LatticeCollocation::MakePointGradientImages).
    virtual std::array<::qchem::BasisSet::PointImages,3> MakePointGradientImages(const rvec3vec_t& pts, const UnitCell& A) const override;
    //! Its derivative (LatticeCollocation's doc): the same images and reach screens, the jets from the radials' Enzyme gradient.
    virtual PointPullback BlochPointPullback(const rvec3vec_t& pts, const rvec_t& c, const chmat_t& D, const cellphase_t& phase,
                                             const UnitCell& A, const Structure* st) const override;
    //! The MOLECULAR twin (the block face's \c CentreAdjoint::Adjoint): the same jets with no images, the functions at their own centres.
    virtual Outcome<::qchem::BasisSet::CentreAdjoint<double>::Result,AutoDiff::NoGradient>
            Adjoint(const rvec3vec_t& pts, const rvec_t& c, const hmat_t<double>& D, const Structure* st) const override;
    //! The GGA sibling (stage 5b): \c HessianTimes supplies \f$(\nabla\nabla\phi)\,\mathbf b_q\f$.
    virtual Outcome<::qchem::BasisSet::CentreAdjoint<double>::Result,AutoDiff::NoGradient>
            AdjointGGA(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b, const hmat_t<double>& D, const Structure* st) const override;
    virtual bool CanAdjoint   () const override {return true;}
    virtual bool CanAdjointGGA() const override {return true;}
private:
    //! The ONE body of both point-set pullbacks: \a b == nullptr is \c Adjoint, bit for bit (the LDA arithmetic untouched).
    Outcome<::qchem::BasisSet::CentreAdjoint<double>::Result,AutoDiff::NoGradient>
            PointSetPullbackOn(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t* b, const hmat_t<double>& D, const Structure* st) const;
public:
    //! The pair products in Hermite Gaussians (\c HermiteDensity).
    virtual std::shared_ptr<const ::qchem::BasisSet::HartreeExpansion<double>> MakeHartreeExpansion() const override;
    //! \c HermiteDensity's tables stop at l = 4.
    virtual bool CanExpandHartree() const override;
    //! \copydoc BasisSet::PointCoulomb::MakePointCoulomb -- from the engine.
    virtual bool CanPointCoulomb() const override;
    virtual PairProjection<double> MakePointCoulomb(const rvec3vec_t& pts) const override;
    virtual PointPullback BlochPointPullbackFolded(const rvec3vec_t& pts, const rvec_t& c,
                                                   const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                                   const UnitCell& A, const Structure* st) const override;
    //! The GGA sibling (LatticeCollocation's doc; stage 5c): \c HessianTimes at each image supplies \f$(\nabla\nabla\chi)\,\mathbf b_q\f$.
    virtual PointPullback BlochPointPullbackGGA(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b, const chmat_t& D,
                                                const cellphase_t& phase, const UnitCell& A, const Structure* st) const override;
    virtual PointPullback BlochPointPullbackGGAFolded(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b,
                                                      const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                                      const UnitCell& A, const Structure* st) const override;
private:
    //! The ONE body of the Bloch pullbacks: \a b == nullptr is \c BlochPointPullbackFolded, bit for bit (the LDA arithmetic untouched).
    PointPullback BlochPointPullbackOn(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t* b,
                                       const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                       const UnitCell& A, const Structure* st) const;
public:
    virtual chmat_t MakeLocalGaussian(const cellphase_t& phase, const UnitCell& A, const Structure* cl,
                                      const std::function<Gaussian::LatticeSum1E::GaussianFunction(int)>& opForZ) const override;
    virtual chmat_t MakeLocalGaussian(const Structure* cl,
                                      const std::function<Gaussian::LatticeSum1E::GaussianFunction(int)>& opForZ) const override;
    //! The derivatives of the lattice MakeOverlap(g) vector and MakeLocalGaussian matrix (LatticeSum1E's doc): the GPW PP force and virial.
    virtual GeometryPullback MakeLatticeOverlapPullback(const cellphase_t& phase, const UnitCell& A, const Gaussian::LatticeSum1E::GaussianFunction& g,
                                                        size_t gSite, const cvec_t& ubar, const Structure* st) const override;
    virtual GeometryPullback MakeLatticeLocalGaussianPullback(const PairWeights& w, const UnitCell& A, const Structure* cl,
                                                              const std::function<Gaussian::LatticeSum1E::GaussianFunction(int)>& opForZ) const override;
    virtual double  MaxExponent() const override;   // finest exponent -> the GPW density-grid cutoff floor
    virtual double  MinExponent() const override;   // coarsest exponent -> the multi-grid coarsest level
    virtual const GPWTolerances& Tolerances() const override;
    virtual void    BindTolerances(const GPWTolerances& t) override;   // ToleranceBinding (the builder's door)
    virtual void    BindImageScreen(const CellGeometry& cell, double tau) override;   // ToleranceBinding: the image-tail screen
    //! The radius the image enumerations (MakePointImages, the gradient images, the Bloch pullback) list lattice points out to, beside
    //! the cell: the old \c sqrt(-ln 1e-10/alpha_min) under the pointwise floor (unchanged, bit for bit), and at least the largest reach
    //! under the image-tail screen (whose reaches can pass it at a small tau).
    double EnumerationReach() const;
    // CP2K analytic multi-grid collocation + its exact adjoint (the GPW density/KS bridge).
    virtual std::vector<rvec_t> CollocateDensity(const chmat_t& D, const cellphase_t& phase, const UnitCell& A,
                                                 const std::vector<ivec3_t>& N_L,
                                                 const std::vector<double>& ecut_L,
                                                 const LatticeScreener& screener,
                                                 double relFieldSharp=-1.0, const StreamFold* fold=nullptr) const override;
    virtual std::vector<rvec_t> CollocateDensityFolded(const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms, const UnitCell& A,
                                                       const std::vector<ivec3_t>& N_L,
                                                       const std::vector<double>& ecut_L,
                                                       const LatticeScreener& screener,
                                                       double relFieldSharp=-1.0, const StreamFold* fold=nullptr) const override;
    virtual chmat_t IntegratePotential(const std::vector<rvec_t>& V_L, const cellphase_t& phase, const UnitCell& A,
                                       const std::vector<ivec3_t>& N_L,
                                       const std::vector<double>& ecut_L,
                                       const LatticeScreener& screener, double relCutoffScale,
                                       const chmat_t* screenD, double fieldSharpness=0.0,
                                       double relFieldSharp=-1.0,
                                       const StaticFieldRoute* staticField=nullptr, const StreamFold* fold=nullptr) const override;
    virtual rvec3vec_t IntegratePotentialPullback(const std::vector<rvec_t>& V_L, const chmat_t& D, const cellphase_t& phase,
                                                  const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                  const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                                  double relFieldSharp, const Structure* st,
                                                  const StaticFieldRoute* staticField=nullptr) const override;
    virtual rmat3_t IntegratePotentialVirial(const std::vector<rvec_t>& V_L, const chmat_t& D, const cellphase_t& phase,
                                              const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                              const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                              double relFieldSharp, const StaticFieldRoute* staticField=nullptr) const override;
    virtual rvec3vec_t IntegratePotentialPullbackFolded(const std::vector<rvec_t>& V_L, const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                                        const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                        const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                                        double relFieldSharp, const Structure* st,
                                                        const StaticFieldRoute* staticField=nullptr) const override;
    virtual rmat3_t IntegratePotentialVirialFolded(const std::vector<rvec_t>& V_L, const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                                    const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                    const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                                    double relFieldSharp, const StaticFieldRoute* staticField=nullptr) const override;
    virtual rvec3vec_t IntegratePotentialPullback(const std::vector<rvec_t>& V_L, const PairWeights& w,
                                                  const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                  const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                                  double relFieldSharp, const Structure* st,
                                                  const StaticFieldRoute* staticField=nullptr) const override;
    virtual rmat3_t IntegratePotentialVirial(const std::vector<rvec_t>& V_L, const PairWeights& w,
                                              const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                              const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                              double relFieldSharp, const StaticFieldRoute* staticField=nullptr) const override;
    virtual double IntegratePotentialTrace(const std::vector<rvec_t>& V_L, const PairWeights& w,
                                           const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                           const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                           double relFieldSharp, const StaticFieldRoute* staticField=nullptr) const override;
    virtual std::vector<size_t> DensityPairLevels(const std::vector<double>& ecut_L, double relFieldSharp) const override;
    virtual DroppedSeries DroppedSeriesBound(SeriesKernel K, const UnitCell& A, double eps) const override;   // rigorous: what S and T drop at a screen
    virtual void EmitLatticeSumReport(const UnitCell& A) const override;             // lattice-sum economy readout
    virtual std::shared_ptr<const StreamFold> MakeStreamFold(const std::vector<Symmetry::SymOp>& ops, const UnitCell& A,
                                                             const rvec3_t& kFrac=rvec3_t(0,0,0)) const override;  // T3 stream fold (§6b)
    virtual std::vector<cvec_t> CollocateTransition(const mat_t<dcmplx>& dD, const cellphase_t& ketPhase, const rvec3_t& q,
                                                    const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                    const std::vector<double>& ecut_L, double relFieldSharp=-1.0) const override;
    virtual mat_t<dcmplx> IntegrateTransition(const std::vector<cvec_t>& v_L, const cellphase_t& ketPhase, const rvec3_t& q,
                                              const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                              const std::vector<double>& ecut_L, double relFieldSharp=-1.0) const override;
private:
    std::shared_ptr<const Gaussian::PointCoulombIntegrals> itsPointCoulomb;   //!< null = not provided
    Gaussian::Collocation itsCollocation;   //!< the density on the rasters, and its adjoint
    friend class ::CollocationRouteTests;
    Gaussian::LatticeSums itsLatticeSums;   //!< the one-electron and pseudopotential Bloch matrices, and the bounds behind them
};
// Use E prefix to avoid name clash with the interface class Fit_IBS
class EFit_IBS
    : public virtual CachedOverlap           // the fit metric Overlap(): the MakeOverlap below, cached in the parent's cache (D-BASISCACHE-FANIN)
    , public virtual Fit_IBS
    , public Symmetry::IdentityRepresentation<double> 
    , public IrrepBasisSet
{
public:
    // A fit set has no matrix-image client: its representation is the identity at E only, refusing any other op (S3).
    //! \a name = the auxiliary set this was read from ("A1_coul"), a fact only the creating factory knows.
    EFit_IBS(const std::shared_ptr<BasisCache>& cache, const FitIntegrals& integrals, Reader *, const Structure *, const std::string& name);                            //!< the Coulomb fit: no mesh
    EFit_IBS(const std::shared_ptr<BasisCache>& cache, const FitIntegrals& integrals, Reader *, const Structure *, std::shared_ptr<const qcMesh::Mesh> projectionMesh, const std::string& name); //!< the Vxc fit: the run's quadrature mesh

    //! The Coulomb fit from LMultiplets made in code (a generated set): no file and no mesh.
    EFit_IBS(const std::shared_ptr<BasisCache>& cache, const FitIntegrals& integrals, const std::vector<ContractedLMultiplet>&, const std::string& name);

    //! The run report's name for this fit.  Not the cache identity: \c BasisSetID stays the LMultiplets' own.
    virtual std::string Name() const override {return itsName;}
    //! Atom-centred Gaussians of every l on the structure's sites: no group of their own ({e}, doc/Pins.md pin 30).
    virtual Symmetry::GroupPtr      Forces () const override {return ::qchem::BasisSet::Forces(VxcFit::Auxiliary, {}).Value();}   //!< the molecular A1 set: {e}
    virtual rsmat_t MakeOverlap() const override;
    // d/dR (GeometryOptimizationPlan §13.2): no geometry derivative for this fit block yet (the Dunlap increment adds the fit faces').
    virtual bool CanPullbackOverlap() const override {return false;}
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeOverlapPullback(const ::qchem::BasisSet::PairWeights&, const Structure*) const override
        {return qchem::BasisSet::NoGeometryDerivativeYet<rvec3vec_t>("the PG_Cart fit block", "overlap pullback");}
    // The Coulomb metric's pullback (the Dunlap force, §13.2): the engine's, when it has one for these functions.
    virtual bool CanPullbackRepulsion() const override;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeRepulsionPullback(const rsmat_t& A, const Structure* st) const override;
    virtual  rvec_t MakeCharge   () const override;
    virtual rsmat_t MakeRepulsion() const override;
    virtual  rmat_t MakeRepulsion(const rFIT_CD_ABS& b) const override;
private:
    std::string itsName;
    FitIntegrals itsIntegrals;
};
//! \brief The Coulomb fit set generated from \a orbitals (\c AtomicCholeskyFits), element by element, on \a cl's sites: whole Cartesian LMultiplets,
//! whatever the angular form of the orbitals, each atom's in order of l.  Writes what it made (`elements` rows) at the report cursor.  THROWS \c FitNotGenerated with the reason.
std::unique_ptr<EFit_IBS> MakeGeneratedCoulombFit(const IntegralHandles& integrals, const Structure& cl, const FunctionList& orbitals, const AtomicCholeskyRecipe& recipe);
//! \brief The name of the file \a recipe states, empty for a generated Coulomb set.  THROWS, naming \a who, when it does not state exactly one source: a Gaussian
//! basis has no fit set of its own to take instead.
std::string RequireOneFitSource(const FitRecipe_CD& recipe, std::string_view who);
//! The same for a Vxc fit, which can only be read from a file; \a recipe.quad is REQUIRED too.
std::string RequireOneFitSource(const FitRecipe_Vxc& recipe, std::string_view who);

class BasisSet 
    : public virtual ::qchem::BasisSet::tBasisSet<double>
    , public ::qchem::BasisSet::BasisSetImp<double>
    , public ::qchem::BasisSet::BasisSet_DFTImp<double>   // serves density fits (its Gaussian auxiliary sets, or delta)
    , public virtual Gaussian::ToleranceBinding   // the builder binds every block's pair-loop tolerances (D-ENV-TOL option A)
{
public:
    //! An empty set to \c Insert blocks into.  \a integrals serve its fits; a block brings its own.
    explicit BasisSet(const IntegralHandles& integrals);
    BasisSet(const IntegralHandles& integrals, Reader*, const Structure*);
    virtual void Insert(obs_t* bs);
    //! With \a recipe.generated: the set generated from this basis's OWN orbital functions (after any trim), element by element, on \a cl's sites;
    //! THROWS \c FitNotGenerated with the reason when that fails.  Writes what it made (`elements` rows) at the report cursor.  With \a recipe.fitFile: that
    //! file's set.  THROWS on a recipe that states neither or both.
    virtual rFIT_CD_ABS* CreateCDFitBasisSet(const Structure* cl, const FitRecipe_CD& recipe) const override;
    virtual void BindTolerances(const GPWTolerances& t) override;   //!< each block that can take them
    virtual void BindImageScreen(const CellGeometry& cell, double tau) override;   //!< each block that can take it
private:
    IntegralHandles itsIntegrals;   //!< handed on to its blocks and fits, each its own part
    const Orbital_IBS* itsReadBlock=nullptr;   //!< the block the reader built: a generated fit is made from its functions; owned by the base
    //! The set of \a recipe.fitFile (REQUIRED) on \a cl's sites, projecting on \a recipe.quad (REQUIRED).
    virtual rFIT_SF_ABS* MakeLineageVxcFit(const Structure* cl, const FitRecipe_Vxc& recipe) const override;
};

} //namespace


