// File: BasisSet/Gaussian/Evaluators/MnD_Engine.C  The McMurchie-Davidson integral engine.

//! \brief qchem.BasisSet.Gaussian.MnD_Engine: our own McMurchie-Davidson integrals, behind the engine faces.
//! \ingroup qcGaussian_BS
//!
//! \anchor MnD_Engine_usage
//! \par Usage
//! \include BasisSet/Gaussian/Evaluators/examples/IntegralEngine.C
export module qchem.BasisSet.Gaussian.MnD_Engine;
import std.compat;
export import qchem.BasisSet.Gaussian.IntegralEngine;
import qchem.BasisSet.Internal.PrimitiveStore;
import qchem.BasisSet.Internal.ERI4;
import qchem.BasisSet.Gaussian.Internal.UniqueQuartets;
import qchem.BasisSet.BareCoulombSource;   // ERI4Block
import qchem.BasisSet.PairWeights;
import qchem.Math.SolidHarmonics;          // CartGaussian
import qchem.Structure;
import qchem.Types;

export namespace qchem::BasisSet::Gaussian
{
//! \brief The McMurchie-Davidson engine.  When every list of a call is Cartesian it uses the Cartesian kernels as they are; otherwise it runs them on the
//! monomials and transforms.  Its derivatives, its point charges and its lattice integrals take Cartesian lists only.
class MnD_Engine
    : public virtual OneElectronIntegrals
    , public virtual TwoCentreIntegrals
    , public virtual ThreeCentreIntegrals
    , public virtual FourCentreIntegrals
    , public virtual PseudopotentialIntegrals
    , public virtual PointCoulombIntegrals
    , public virtual OneElectronGradients
    , public virtual TwoCentreGradients
    , public virtual ThreeCentreGradients
    , public virtual FourCentreGradients
    , public virtual PseudopotentialGradients
    , public virtual LatticeOneElectronIntegrals
    , public virtual LatticePseudopotentialIntegrals
    , public virtual LatticeOneElectronGradients
    , public virtual LatticePseudopotentialGradients
{
public:
    virtual std::string Name() const override {return "McMurchie-Davidson";}
    virtual size_t MaxPrimitives() const override {return std::numeric_limits<size_t>::max();}

    virtual rsmat_t Overlap(const FunctionList& a, const PairTable& pairs) const override;
    virtual rsmat_t Kinetic(const FunctionList& a, const PairTable& pairs) const override;
    virtual rsmat_t Nuclear(const FunctionList& a, const PairTable& pairs, const Structure* nuclei) const override;

    virtual rsmat_t Coulomb2C(const FunctionList& f) const override;
    virtual rmat_t  Coulomb2C(const FunctionList& f, const FunctionList& g) const override;
    virtual PairProjection<double> Overlap3C(const FunctionList& a, const PairTable& pairs, const FunctionList& f) const override;
    virtual PairProjection<double> Coulomb3C(const FunctionList& a, const PairTable& pairs, const FunctionList& f) const override;
    virtual int MaxL() const override;   //!< of a two-centre and of a three-centre function alike

    virtual std::shared_ptr<const UniqueQuartets> Quartets(const FunctionList& a, const PairTable& pairs) const override;
    virtual ERI4      Direct   (const FunctionList& a, const FunctionList& b, const PairTable& pairs) const override;
    virtual ERI4      Exchange (const FunctionList& a, const FunctionList& b, const PairTable& pairs) const override;
    virtual ERI4Block Coulomb4C(const FunctionList& a, const PairTable& pairs, const std::vector<size_t>& columns) const override;

    virtual rsmat_t GaussianField  (const FunctionList& a, const std::vector<Math::CartGaussian>& g) const override;
    virtual rsmat_t GaussianCharges(const FunctionList& a, const std::vector<CentredCharge>&      q) const override;
    virtual rmat_t  OverlapWith    (const FunctionList& a, const std::vector<Math::CartGaussian>& g) const override;

    virtual bool                   CanPointCoulomb(const FunctionList& a) const override;
    virtual PairProjection<double> PointCoulomb   (const FunctionList& a, const PairTable& pairs, const rvec3vec_t& points) const override;

    virtual std::vector<double> Overlap(const FunctionList& a, const FunctionList& b, const ImageList& which) const override;
    virtual std::vector<double> Kinetic(const FunctionList& a, const FunctionList& b, const ImageList& which) const override;
    virtual std::vector<double> Nuclear(const FunctionList& a, const FunctionList& b, const ImageList& which, const Structure* nuclei) const override;
    virtual std::vector<double> GaussianField(const FunctionList& a, const FunctionList& b, const ImageList& which, const std::vector<Math::CartGaussian>& g,
                                              const FieldLists& fields) const override;
    virtual std::vector<double> OverlapWith(const FunctionList& a, const std::vector<Math::CartGaussian>& g, const ImageList& which) const override;

    virtual bool       CanDifferentiate(const FunctionList& a) const override;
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

    virtual std::vector<rvec3_t> OverlapPullback(const FunctionList& a, const FunctionList& b, const ImageList& which, const std::vector<double>& w) const override;
    virtual std::vector<rvec3_t> KineticPullback(const FunctionList& a, const FunctionList& b, const ImageList& which, const std::vector<double>& w) const override;
    virtual FieldGradients GaussianFieldPullback(const FunctionList& a, const FunctionList& b, const ImageList& which, const std::vector<Math::CartGaussian>& g,
                                                 const FieldLists& fields, const std::vector<double>& w) const override;
    virtual std::vector<rvec3_t> OverlapWithPullback(const FunctionList& a, const std::vector<Math::CartGaussian>& g, const ImageList& which,
                                                     const std::vector<double>& w) const override;
};
//! One, as a basis set takes it: every handle filled.
IntegralHandles MakeMnD_Engine();

} // namespace qchem::BasisSet::Gaussian
