// File: BasisSet/Gaussian/Point/PG_LibCint/BasisSet.C
//! \file BasisSet/Gaussian/Point/PG_LibCint/BasisSet.C
//! \brief Production orbital-basis tree for the PG basis integrated by libcint -- the IBS parallel to PG_Cart / PG_Spherical, but built on
//! the matrix-delivery PG_LibCint evaluator instead of PG_Cart_MnD.
//! \ingroup qcGaussian_BS
//
// Production orbital-basis tree for the PG basis integrated by libcint -- the IBS parallel to PG_Cart /
// PG_Spherical, but built on the matrix-delivery PG_LibCint evaluator instead of PG_Cart_MnD.  The data
// (radials, blocks, PGData component layout) is read EXACTLY as in PG_Cart -- only the integral engine
// differs -- so a full SCF run here is the end-to-end cross-check of libcint against M&D (HF total energy,
// which is basis-ordering invariant; the per-element match is already in tests/M_LibCint.C).
//
// HF only (1E + 4-centre), a single C1 IrrepBasisSet (no SALC) -- enough for the energy cross-check.  The
// `spherical` flag selects the evaluator's int*_sph mode (PG_LibCint serves both angular kinds from one
// tree, unlike the M&D side); spherical is the independent HF oracle for PG_Spherical.  A DFT 3-centre fit
// (a libcint EFit_IBS) is a later increment.
export module qchem.BasisSet.Gaussian.Point.PG_LibCint;
import std.compat;
export import qchem.BasisSet.BasisCache;   // a block's constructor takes its parent's cache (IntegralCacheOwnershipPlan S3a)
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Internal.Block;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import qchem.BasisSet.Gaussian.Point.Reader;
import qchem.BasisSet.Gaussian.Evaluators.PG_LibCint;   // NR_Evaluator: the IBS IS-A evaluator base
import qchem.BasisSet.Gaussian.Point.IBS;                          // Gaussian::Orbital_1E_IBS, the representation
import qchem.BasisSet.Internal.Orbital_ERI4_IBS;
import qchem.BasisSet.Internal.ERI4;
import qchem.BasisSet.PairWeights;

import qchem.BasisSet.Internal.BasisSetImp;
import qchem.BasisSet.Internal.IrrepBasisSetImp;
import qchem.Structure;
import qchem.Types;

export namespace qchem::BasisSet::Gaussian::PG_LibCint
{
namespace Cart = ::qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD;
namespace LC   = ::qchem::BasisSet::Gaussian::Evaluators::PG_LibCint;

class IrrepBasisSet
        : public virtual Evaluatable_IBS<double>,   // a Gaussian AO basis IS evaluatable (was the plain Real_IBS,
                                                     // which since 2026-08-22 no longer promises op(r))
          public IrrepBasisSetImp<double>,
          public LC::NR_Evaluator                  // IS-A libcint evaluator, which IS-A PGData
    {
    public:
        typedef std::vector<std::unique_ptr<Cart::Block>> bv_t;

        IrrepBasisSet(const std::shared_ptr<BasisCache>& cache, Reader*, const Structure*, bool spherical=false);
        IrrepBasisSet(const std::shared_ptr<BasisCache>& cache, const rvec_t& exponents, size_t L, const Structure*, bool spherical=false);
        virtual ~IrrepBasisSet();

        // The number of functions is the evaluator's delivered count (Cartesian (l+1)(l+2)/2 or spherical
        // 2l+1 per LMultiplet), NOT the raw Cartesian PGData count -- in spherical mode they differ.
        virtual size_t  GetNumFunctions() const override {return NR_Evaluator::size();}
        virtual size_t  size() const override {return NR_Evaluator::size();}
        virtual rvec_t     operator() (const rvec3_t&) const override;
        // d/dR, forward (GeometryOptimizationPlan §13.2): the gradient source awaits the user's ruling, so every family refuses for now.
        virtual Outcome<size_t,AutoDiff::NoGradient> Forward(const rvec3vec_t&, size_t, const Structure*, qchem::BasisSet::CentreJets<double>&) const override
            {return qchem::BasisSet::NoGeometryDerivativeYet<size_t>("PG_LibCint", "function jets");}
        virtual rvec3vec_t Gradient   (const rvec3_t&) const override;

        // Geometry-aware cache key with a DISTINCT prefix per engine+mode: the global Jac/Kab cache keys on
        // BasisSetID, and PGData's is " PG {.." == the M&D PG_Cart IBS, so without a distinct prefix the
        // libcint run would serve / be served M&D's cached matrices in the same process (as PG1-vs-PG).
        virtual std::string BasisSetID() const override
        { return (itsSpherical ? "LibCintSph " : "LibCint ") + PGData::BasisSetID(); }
        virtual std::string Name     () const override {return "Pol. Gaussian (libcint) ";}

        //! libcint serves both angular kinds from one class; spherical mode delivers 2l+1 real-harmonic
        //! components while the PGData base still holds the Cartesian layout (so the extractor must NOT read
        //! it as Cartesian -- see GetAoLMultiplets).
        bool IsSpherical() const {return itsSpherical;}

    private:
        bv_t itsBlocks;
        bool itsSpherical=false;
    };

// The one-electron and four-centre matrices, forwarded to the libcint evaluator this block IS.  No derivatives.
class Orbital_IBS
    : public virtual Gaussian::Orbital_1E_IBS
    , public virtual AoLMultipletRepresentation
    , public virtual ::qchem::BasisSet::AoLMultipletLabels
    , public virtual ::qchem::BasisSet::Orbital_ERI4_IBS<double>
    , public IrrepBasisSet
{
public:
    Orbital_IBS(const std::shared_ptr<BasisCache>& cache, Reader*, const Structure*, bool spherical=false);
    Orbital_IBS(const std::shared_ptr<BasisCache>& cache, const rvec_t& exponents, size_t L, const Structure*, bool spherical=false);

    //! AO LMultiplets for SALC.  Cartesian mode delegates to the Cartesian ExtractAoLMultiplets (libcint's Cartesian
    //! PGData layout matches PG_Cart's); spherical mode throws -- libcint's own real-harmonic order/norm is
    //! not yet convention-matched (S3b), so it must NOT be silently read as Cartesian.
    virtual std::vector<Symmetry::Molecule::AoLMultiplet> GetAoLMultiplets() const override;   // Gaussian::Orbital_1E_IBS
    //! Its LMultiplets' labels in Cartesian mode; NONE (empty) in spherical mode, for the reason \c GetAoLMultiplets throws there: libcint's
    //! real-harmonic component order is not ours, and naming its functions by ours would be the silent trap.
    virtual std::vector<FunctionLabel> MakeFunctionLabels() const override;

    using NoPullback=Outcome<rvec3vec_t,AutoDiff::NoGradient>;
    using Partner=::qchem::BasisSet::Orbital_HF_IBS<double>;
    virtual bool CanPullbackOverlap() const override {return false;}
    virtual bool CanPullbackKinetic() const override {return false;}
    virtual bool CanPullbackNuclear() const override {return false;}
    virtual bool CanPullbackERI4(const Partner*) const override {return false;}
    virtual NoPullback MakeOverlapPullback (const PairWeights&, const Structure*) const override {return Refuse("overlap pullback");}
    virtual NoPullback MakeKineticPullback (const PairWeights&, const Structure*) const override {return Refuse("kinetic pullback");}
    virtual NoPullback MakeNuclearPullback (const PairWeights&, const Structure*) const override {return Refuse("nuclear pullback");}
    virtual NoPullback MakeDirectPullback  (const rsmat_t&, const rsmat_t&, const Partner*, const Structure*) const override {return Refuse("Coulomb pullback");}
    virtual NoPullback MakeExchangePullback(const rsmat_t&, const rsmat_t&, const Partner*, const Structure*) const override {return Refuse("exchange pullback");}
protected:
    virtual rsmat_t MakeOverlap() const override {return OverlapMatrix();}
    virtual rsmat_t MakeKinetic() const override {return KineticMatrix();}
    virtual rsmat_t MakeNuclear(const Structure* cl) const override {return NuclearMatrix(cl);}
    virtual ERI4 MakeDirect  (const ::qchem::BasisSet::Orbital_ERI4_IBS<double>& c) const override;
    virtual ERI4 MakeExchange(const ::qchem::BasisSet::Orbital_ERI4_IBS<double>& b) const override;
private:
    static NoPullback Refuse(const char* what) {return NoGeometryDerivativeYet<rvec3vec_t>("PG_LibCint", what);}
};

class BasisSet
    : public virtual ::qchem::BasisSet::tBasisSet<double>
    , public ::qchem::BasisSet::BasisSetImp<double>
{
public:
    BasisSet() {};
    BasisSet(Reader*, const Structure*, bool spherical=false);
    virtual void Insert(obs_t* bs);
};

} //namespace
