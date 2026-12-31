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
