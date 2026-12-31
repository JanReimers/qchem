// File: BasisSet/Gaussian/Evaluators/IntegralEngine.C  What computes the integrals over Gaussian functions, as abstract faces.
//
// The design: doc/Records/IntegralEngineDesign.md, sections 2 and 7.  ENGINE-FREE: this module imports no engine.

//! \brief qchem.BasisSet.Gaussian.IntegralEngine: what computes the integrals over Gaussian functions, as abstract faces.
//! \ingroup qcGaussian_BS
//!
//! \anchor IntegralEngine_usage
//! \par Usage
//! \include BasisSet/Gaussian/Evaluators/examples/IntegralEngine.C
export module qchem.BasisSet.Gaussian.IntegralEngine;
import std.compat;
export import qchem.BasisSet.Gaussian.FunctionList;
export import qchem.BasisSet.PairProjection;     // what the three-centre integrals come as
import qchem.BasisSet.Internal.PrimitiveStore;   // a basis set's table of primitive pairs
import qchem.BasisSet.Internal.ERI4;             // the Coulomb and exchange tables
import qchem.BasisSet.Gaussian.Internal.UniqueQuartets;
import qchem.BasisSet.BareCoulombSource;         // ERI4Block
import qchem.BasisSet.PairWeights;               // a density, as the gradients read it
import qchem.Math.SolidHarmonics;                // CartGaussian
import qchem.Structure;
import qchem.Types;

export namespace qchem::BasisSet::Gaussian
{
//! \brief AN INTEGRAL ENGINE, seen from outside: it has a name, and the faces below that it can do.
//!
//! No engine does everything, so each group of integrals is a face of its own.  A client asks for the face it needs with \c RequireFace, which names the
//! engine when it is missing.  An engine keeps nothing between calls, so one object serves every basis set and every thread.
class IntegralEngine
{
public:
    virtual ~IntegralEngine() = default;
    virtual std::string Name() const = 0;
};
using EngineHandle = std::shared_ptr<const IntegralEngine>;
//! \a engine as it is; THROWS when it is null, naming \a who.
const EngineHandle& RequireEngine(const EngineHandle& engine, std::string_view who);

//! \brief The primitive pairs of the basis set the functions belong to, which an engine may read and add to.  Its blocks share one, so what one block computed
//! the next one finds.  An engine that has its own bookkeeping ignores it.
using PairTable = std::shared_ptr<const PrimitiveStore>;
//! An empty one, for functions that belong to no basis set.
PairTable MakePairTable();

//! \brief The one-electron matrices over one list of functions, norms included.  All are symmetric.
class OneElectronIntegrals : public virtual IntegralEngine
{
public:
    virtual rsmat_t Overlap(const FunctionList& a, const PairTable& pairs) const = 0;   //!< \f$\langle a|b\rangle\f$
    virtual rsmat_t Kinetic(const FunctionList& a, const PairTable& pairs) const = 0;   //!< \f$\langle a|-\nabla^2|b\rangle\f$: no factor ½, which is the Hamiltonian's
    //! \f$\langle a|\sum_C -Z_C/|\mathbf r-\mathbf R_C|\,|b\rangle\f$ over the nuclei of \a nuclei.
    virtual rsmat_t Nuclear(const FunctionList& a, const PairTable& pairs, const Structure* nuclei) const = 0;
};

//! \brief What a density or potential fit needs, norms included.  Any list may be Cartesian or spherical, whatever the others are.
class CoulombFitIntegrals : public virtual IntegralEngine
{
public:
    virtual rsmat_t Coulomb2C(const FunctionList& f) const = 0;                          //!< \f$(f|1/r_{12}|f')\f$
    virtual rmat_t  Coulomb2C(const FunctionList& f, const FunctionList& g) const = 0;   //!< \f$(f|1/r_{12}|g)\f$
    //! \f$\langle ab|f\rangle\f$, one symmetric matrix for each function of \a f.  \a pairs is \a a's.
    virtual PairProjection<double> Overlap3C(const FunctionList& a, const PairTable& pairs, const FunctionList& f) const = 0;
    //! \f$(ab|1/r_{12}|f)\f$, the same.
    virtual PairProjection<double> Coulomb3C(const FunctionList& a, const PairTable& pairs, const FunctionList& f) const = 0;
    //! The highest l a function may have here.
    virtual int MaxCoulombL() const = 0;
};

//! \brief The four-centre Coulomb integrals \f$(ab|cd)\f$, norms included.
class FourCentreIntegrals : public virtual IntegralEngine
{
public:
    //! Every integral over \a a, stored once.  Its \c Direct() and \c Exchange() are the tables of \a a against itself.
    virtual std::shared_ptr<const UniqueQuartets> Quartets(const FunctionList& a, const PairTable& pairs) const = 0;
    virtual ERI4 Direct  (const FunctionList& a, const FunctionList& b, const PairTable& pairs) const = 0;   //!< \f$(aa'|bb')\f$.  \a pairs belongs to both
    virtual ERI4 Exchange(const FunctionList& a, const FunctionList& b, const PairTable& pairs) const = 0;   //!< \f$(ab|a'b')\f$, made symmetric in b, b'
    //! \f$(ab|cd)\f$ over the functions \a columns of \a a.
    virtual ERI4Block Coulomb4C(const FunctionList& a, const PairTable& pairs, const std::vector<size_t>& columns) const = 0;
};

//! The charge distribution \f$w\,e^{-\alpha|\mathbf r-\mathbf C|^2}\f$.
struct CentredCharge { rvec3_t center; double alpha, weight; };
//! \brief What a pseudopotential in closed form needs: Gaussians that belong to no basis, taken as they are, without a norm.  The norms of \a a are included.
class PseudopotentialIntegrals : public virtual IntegralEngine
{
public:
    virtual rsmat_t GaussianField  (const FunctionList& a, const std::vector<Math::CartGaussian>& g) const = 0;   //!< \f$\langle a|\sum_kg_k|b\rangle\f$
    virtual rsmat_t GaussianCharges(const FunctionList& a, const std::vector<CentredCharge>&      q) const = 0;   //!< \f$(ab|1/r_{12}|\sum_kq_k)\f$
    virtual rmat_t  OverlapWith    (const FunctionList& a, const std::vector<Math::CartGaussian>& g) const = 0;   //!< \f$\langle a|g_k\rangle\f$, one column for each k
};

//! \brief The Coulomb integrals against unit point charges.
class PointCoulombIntegrals : public virtual IntegralEngine
{
public:
    virtual bool CanPointCoulomb(const FunctionList& a) const = 0;   //!< for these functions?
    //! \f$(ab|\delta_g)\f$ at each of \a points, computed when it is applied.  It keeps what it needs, so \a a and the engine may die first.
    virtual PairProjection<double> PointCoulomb(const FunctionList& a, const PairTable& pairs, const rvec3vec_t& points) const = 0;
};

//! \name THE DERIVATIVES with respect to the sites of a structure, one face beside each group of integrals.
//! Each method takes the weights of its integrals and returns, for each site, \f$\sum w\,\partial(\text{integral})/\partial\mathbf R\f$, every centre
//! on the site moving.  A weight matrix is summed over both triangles.  THROW when a function sits on no site or a size does not fit.
//!@{
class IntegralGradients : public virtual IntegralEngine
{
public:
    virtual bool CanDifferentiate(const FunctionList& a) const = 0;   //!< integrals over these functions?  Ask for every list of a call
};
class OneElectronGradients : public virtual IntegralGradients
{
public:
    virtual rvec3vec_t OverlapPullback(const FunctionList& a, const PairWeights& w, const Structure* sites) const = 0;
    virtual rvec3vec_t KineticPullback(const FunctionList& a, const PairWeights& w, const Structure* sites) const = 0;
    virtual rvec3vec_t NuclearPullback(const FunctionList& a, const PairWeights& w, const Structure* sites) const = 0;   //!< the nuclei are the sites
};
class CoulombFitGradients : public virtual IntegralGradients
{
public:
    virtual rvec3vec_t Coulomb2CPullback(const FunctionList& f, const rsmat_t& w, const Structure* sites) const = 0;
    //! The weight of \f$(ab|f)\f$ is \a D(a,b) \a c[f].
    virtual rvec3vec_t Coulomb3CPullback(const FunctionList& a, const FunctionList& f, const rmat_t& D, const rvec_t& c, const Structure* sites) const = 0;
};
class FourCentreGradients : public virtual IntegralGradients
{
public:
    virtual rvec3vec_t DirectPullback  (const FunctionList& a, const FunctionList& b, const rsmat_t& Da, const rsmat_t& Db, const Structure* sites) const = 0;
    virtual rvec3vec_t ExchangePullback(const FunctionList& a, const FunctionList& b, const rsmat_t& Da, const rsmat_t& Db, const Structure* sites) const = 0;
};
//! Gaussian or charge k sits on site \a on[k] and moves with it.
class PseudopotentialGradients : public virtual IntegralGradients
{
public:
    virtual rvec3vec_t GaussianFieldPullback  (const FunctionList& a, const std::vector<Math::CartGaussian>& g, const std::vector<size_t>& on, const rmat_t& D, const Structure* sites) const = 0;
    virtual rvec3vec_t GaussianChargesPullback(const FunctionList& a, const std::vector<CentredCharge>&      q, const std::vector<size_t>& on, const rmat_t& D, const Structure* sites) const = 0;
    //! \a w(a,k) weighs \f$\langle a|g_k\rangle\f$.
    virtual rvec3vec_t OverlapWithPullback    (const FunctionList& a, const std::vector<Math::CartGaussian>& g, const std::vector<size_t>& on, const rmat_t& w, const Structure* sites) const = 0;
};
//!@}

//! \brief A BLOCK OF GAUSSIAN FUNCTIONS as the shared code sees it: the functions, and what computes integrals over them.
//!
//! CLIENTS: the block's own matrix methods, which ask its engine; and a block it is paired with, which needs nothing of it but the functions.
class EngineBlock
{
public:
    virtual ~EngineBlock() = default;
    virtual const FunctionList&   Functions() const [[clang::lifetimebound]] = 0;
    virtual const IntegralEngine& Engine   () const [[clang::lifetimebound]] = 0;
    virtual PairTable             Pairs    () const = 0;   //!< the parent basis set's
};

} // namespace qchem::BasisSet::Gaussian
