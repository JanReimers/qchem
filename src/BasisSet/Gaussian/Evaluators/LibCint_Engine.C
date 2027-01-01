// File: BasisSet/Gaussian/Evaluators/LibCint_Engine.C  The integral engine that asks the libcint library.

//! \brief qchem.BasisSet.Gaussian.LibCint_Engine: the libcint library's integrals, behind the engine faces.
//! \ingroup qcGaussian_BS
//!
//! \anchor LibCint_Engine_usage
//! \par Usage
//! \include BasisSet/Gaussian/Evaluators/examples/LibCint_Engine.C
export module qchem.BasisSet.Gaussian.LibCint_Engine;
import std.compat;
export import qchem.BasisSet.Gaussian.IntegralEngine;
import qchem.BasisSet.Internal.ERI4;
import qchem.BasisSet.Gaussian.Internal.UniqueQuartets;
import qchem.BasisSet.BareCoulombSource;   // ERI4Block
import qchem.BasisSet.PairWeights;         // a density, as the gradients read it
import qchem.Math.SolidHarmonics;          // CartGaussian
import qchem.Structure;
import qchem.Types;

export namespace qchem::BasisSet::Gaussian
{
//! \brief The libcint engine: one-electron, two-, three- and four-centre and pseudopotential integrals, and the gradients of all of them.  It has no point-charge integrals.
//!
//! What it returns is the list's own functions, in their order, sign and norm, so its matrices equal another engine's element by element.  It uses libcint's
//! spherical integrals where the list's harmonics are libcint's up to order and scale; other functions are made from libcint's Cartesian integrals.
//! Consecutive contractions of one l on one exponent list go to libcint together, which then computes each primitive integral once for all of them.
//!
//! THROWS on a function that mixes monomials of several degrees, on more than 64 primitives in one contraction and on l above 15: libcint's own limits.
class LibCint_Engine
    : public virtual OneElectronIntegrals
    , public virtual TwoCentreIntegrals
    , public virtual ThreeCentreIntegrals
    , public virtual FourCentreIntegrals
    , public virtual PseudopotentialIntegrals
    , public virtual OneElectronGradients
    , public virtual TwoCentreGradients
    , public virtual ThreeCentreGradients
    , public virtual FourCentreGradients
    , public virtual PseudopotentialGradients
{
public:
    virtual std::string Name() const override {return "libcint";}
    virtual size_t MaxPrimitives() const override;

    virtual rsmat_t Overlap(const FunctionList& a, const PairTable& pairs) const override;
    virtual rsmat_t Kinetic(const FunctionList& a, const PairTable& pairs) const override;
    virtual rsmat_t Nuclear(const FunctionList& a, const PairTable& pairs, const Structure* nuclei) const override;

    virtual rsmat_t Coulomb2C(const FunctionList& f) const override;
    virtual rmat_t  Coulomb2C(const FunctionList& f, const FunctionList& g) const override;
    virtual PairProjection<double> Overlap3C(const FunctionList& a, const PairTable& pairs, const FunctionList& f) const override;
    virtual PairProjection<double> Coulomb3C(const FunctionList& a, const PairTable& pairs, const FunctionList& f) const override;
    //! 6, of a two-centre and of a three-centre function alike.  libcint itself goes to 15; up to 6 its integrals are tested against our own.
    virtual int MaxL() const override {return 6;}

    virtual std::shared_ptr<const UniqueQuartets> Quartets(const FunctionList& a, const PairTable& pairs) const override;
    virtual ERI4      Direct   (const FunctionList& a, const FunctionList& b, const PairTable& pairs) const override;
    virtual ERI4      Exchange (const FunctionList& a, const FunctionList& b, const PairTable& pairs) const override;
    virtual ERI4Block Coulomb4C(const FunctionList& a, const PairTable& pairs, const std::vector<size_t>& columns) const override;

    virtual rsmat_t GaussianField  (const FunctionList& a, const std::vector<Math::CartGaussian>& g) const override;
    virtual rsmat_t GaussianCharges(const FunctionList& a, const std::vector<CentredCharge>&      q) const override;
    virtual rmat_t  OverlapWith    (const FunctionList& a, const std::vector<Math::CartGaussian>& g) const override;

    virtual bool       CanDifferentiate(const FunctionList& a) const override;   //!< yes, of any kind: Cartesian, spherical, combinations
    virtual rvec3vec_t OverlapPullback  (const FunctionList& a, const PairWeights& w, const Structure* sites) const override;
    virtual rvec3vec_t KineticPullback  (const FunctionList& a, const PairWeights& w, const Structure* sites) const override;
    virtual rvec3vec_t NuclearPullback  (const FunctionList& a, const PairWeights& w, const Structure* sites) const override;
    virtual rvec3vec_t Coulomb2CPullback(const FunctionList& f, const rsmat_t& w, const Structure* sites) const override;
    virtual rvec3vec_t Coulomb3CPullback(const FunctionList& a, const FunctionList& f, const rmat_t& D, const rvec_t& c, const Structure* sites) const override;
    virtual rvec3vec_t DirectPullback   (const FunctionList& a, const FunctionList& b, const rsmat_t& Da, const rsmat_t& Db, const Structure* sites) const override;
    virtual rvec3vec_t ExchangePullback (const FunctionList& a, const FunctionList& b, const rsmat_t& Da, const rsmat_t& Db, const Structure* sites) const override;
    virtual rvec3vec_t GaussianFieldPullback  (const FunctionList& a, const std::vector<Math::CartGaussian>& g, const std::vector<size_t>& on, const rmat_t& D, const Structure* sites) const override;
    virtual rvec3vec_t GaussianChargesPullback(const FunctionList& a, const std::vector<CentredCharge>&      q, const std::vector<size_t>& on, const rmat_t& D, const Structure* sites) const override;
    virtual rvec3vec_t OverlapWithPullback    (const FunctionList& a, const std::vector<Math::CartGaussian>& g, const std::vector<size_t>& on, const rmat_t& w, const Structure* sites) const override;
};
//! One, as a basis set takes it: a handle for each group it has, the others null.
IntegralHandles MakeLibCint_Engine();

} // namespace qchem::BasisSet::Gaussian
