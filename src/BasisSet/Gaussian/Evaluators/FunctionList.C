// File: BasisSet/Gaussian/Evaluators/FunctionList.C  A Gaussian basis as plain data: what a block hands to an integral engine.
//
// The design: doc/Records/IntegralEngineDesign.md, sections 2, 2a and 8.  ENGINE-FREE: this module imports no engine type.

//! \brief qchem.BasisSet.Gaussian.FunctionList: a Gaussian basis as plain data, what a block hands to an integral engine.
//! \ingroup qcGaussian_BS
//!
//! \anchor FunctionList_usage
//! \par Usage
//! \include BasisSet/Gaussian/Evaluators/examples/FunctionList.C
export module qchem.BasisSet.Gaussian.FunctionList;
import std.compat;
export import qchem.BasisSet.Gaussian.ExponentSets;
import qchem.Math.SolidHarmonics;   // Monomial
import qchem.Types;

export namespace qchem::BasisSet::Gaussian
{
//! \brief The functions of one contraction, in the basis order.  With \f$\mathbf d=\mathbf r-\mathbf R\f$, function \a begin + i is
//! \f[ \chi_i(\mathbf r)=n_i\sum_c S_{ic}\,d_x^{n_c}d_y^{l_c}d_z^{m_c}\;\sum_k c_k\,e^{-\alpha_k d^2}. \f]
//! The exponents \f$\alpha_k\f$ and the centre are the ExponentSet's (\c FunctionList::Exponents, \c FunctionList::Centre) and the norms \f$n_i\f$ the
//! list's.  The monomials have one degree, except in a Cartesian SP contraction, which stays one entry (s first, then p).
struct LMultiplet
{
    size_t begin=0, end=0;
    int    radialL=0;          //!< the highest l on the contraction's radial.  An SP contraction's s functions have 1 here
    rvec_t coefficients;       //!< \f$c_k\f$, the primitives' norms included
    std::vector<qchem::Math::Monomial> monomials;
    std::vector<double>                S;   //!< functions x monomials, row-major.  EMPTY = the identity, which an engine must not multiply by

    size_t size     () const {return end-begin;}
    bool   IsIdentity() const {return S.empty();}
    int    MaxDegree() const;   //!< the highest degree of the monomials
};

//! \brief A GAUSSIAN BASIS AS PLAIN DATA, orbital or fit, Cartesian or spherical: what a block hands to an integral engine.  Immutable.
//!
//! Entry i of \c LMultiplets() is contraction i of \c Sets().  A copy shares its data.  So does a shifted copy (\c Shifted: a crystal's image), which
//! has the same ExponentSets, coefficients, transforms and norms at other centres.
//!
//! AN ENGINE READS EVERY CENTRE FROM \c Centre(), never from \c Sets(), which knows the unshifted ones: an engine that did would compute an image
//! as if it had not moved.
class FunctionList
{
public:
    //! What a family of functions says about one contraction; the ranges follow from the norms.
    struct Input
    {
        rvec3_t centre;
        rvec_t  exponents, coefficients;
        int     radialL=0;
        std::vector<qchem::Math::Monomial> monomials;
        std::vector<double>                S;       //!< functions x monomials; empty, or an exact identity, is marked as the identity
        rvec_t                             norms;   //!< one per function
    };
    FunctionList();
    //! THROWS on an input whose sizes do not agree.
    explicit FunctionList(std::vector<Input> in);

    size_t                         size       () const {return itsData->norms.size();}
    const std::vector<LMultiplet>& LMultiplets() const [[clang::lifetimebound]] {return itsData->multiplets;}
    const rvec_t&                  Norms      () const [[clang::lifetimebound]] {return itsData->norms;}
    //! The contractions' partition into ExponentSets.  Its groups hold consecutive contractions of one radial l, one monomial list and one S.
    const ExponentSetTable&        Sets       () const [[clang::lifetimebound]] {return itsData->sets;}
    const rvec_t& Exponents(size_t contraction) const [[clang::lifetimebound]] {return Sets().Exponents(Sets().SetOf(contraction));}
    rvec3_t       Centre   (size_t contraction) const;   //!< where the contraction sits, the offset included
    const rvec3_t& Offset  () const [[clang::lifetimebound]] {return itsOffset;}
    //! The same functions moved by \a R more.
    FunctionList  Shifted  (const rvec3_t& R) const;
    //! Do the two share their data, so that they differ by an offset at most?
    bool          SameFunctions(const FunctionList& o) const {return itsData==o.itsData;}

private:
    struct Data
    {
        std::vector<LMultiplet> multiplets;
        rvec_t                  norms;
        ExponentSetTable        sets;
    };
    std::shared_ptr<const Data> itsData;
    rvec3_t                     itsOffset{0,0,0};
};

} // namespace qchem::BasisSet::Gaussian
