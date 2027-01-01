// File: Symmetry/Molecule/LMultipletRep.C

//! \brief qchem.Symmetry.Molecule.LMultipletRep: the functions of one \f$l\f$ on one atom, and how they mix under a rotation.
//! \ingroup qcSymmetry
//!
//! A basis has either all functions \f$x^ay^bz^c\f$ of one degree or the \f$2l+1\f$ real spherical harmonics of one \f$l\f$.  Two factory functions take a basis's own list and
//! return an \c LMultipletRep.  It answers for both kinds how the functions turn, how the harmonics are made of them, and what each is called.
//!
//! A rotation \f$R\f$ takes a function \f$\phi(r)\f$ to \f$\phi(R^{-1}r)\f$, which for \f$x^ay^bz^c\f$ is a polynomial of the same degree.  With \f$C\f$ the coefficients of the harmonics in
//! \f$x^ay^bz^c\f$, and \f$D_{cart}\f$ the matrix of those,
//! \f[ D_{sph} = (C C^{\mathsf T})^{-1} C\, D_{cart}\, C^{\mathsf T}. \f]
//!
//! \anchor SymmetryLMultipletRep_usage
//! \par Usage
//! \include Symmetry/examples/LMultipletRep.C
export module qchem.Symmetry.Molecule.LMultipletRep;
import std.compat;
export import qchem.Types;                 // rmat_t, rmat3_t (the fixed 3x3 operation matrix)
export import qchem.Math.SolidHarmonics;   // Math::Monomial, Math::HarmonicC2S: how a basis states its functions

export namespace qchem::Symmetry::Molecule
{

//! \brief The functions of one \f$l\f$ on one atom, without their norms.
class LMultipletRep
{
public:
    virtual ~LMultipletRep() {}
    virtual size_t nComponents() const = 0;
    //! \brief \f$l\f$, the degree of the functions.  Ask, do not count: six functions may be \f$x^ay^bz^c\f$ with \f$l=2\f$.
    virtual int    L() const = 0;
    //! \brief The matrix \f$D\f$ with \f$\phi_a(R^{-1}r)=\sum_b D(b,a)\,\phi_b(r)\f$; \f$D(R_1)D(R_2)=D(R_1R_2)\f$.
    //!
    //! For the functions without their norms: \c BuildOperationRep adds those.
    virtual rmat_t Rep(const rmat3_t& R) const = 0;
    //! \brief The matrix \f$H\f$ that makes the real harmonics out of these functions: \f$Y_{m_l}=\sum_a H(a,l+m_l)\,\phi_a\f$.
    //!
    //! The harmonics are those of \c Math::SphericalLMultiplet, not normalised.  The matrix has a row for each function and \f$2l+1\f$ columns.
    virtual rmat_t Harmonics() const = 0;
    //! \brief What each function is, for a reader: \c "xy" or \c "xx" for \f$x^ay^bz^c\f$, \c "z2" or \c "x2-y2" for a harmonic.  \c "s" for \f$l=0\f$.
    //!
    //! A harmonic with the opposite sign has a minus in front.  A function that is a sum of several harmonics is written out, and one of \f$l>3\f$ is named by its \f$m_l\f$.
    virtual std::vector<std::string> Names() const = 0;
};

using lrep_t=std::shared_ptr<const LMultipletRep>;

//! \name Factory functions
//! They check the list once and throw \c std::invalid_argument, which says what is wrong with it.
//!@{
//! \brief All functions \f$x^ay^bz^c\f$ of one degree \f$l\f$, \f$(l+1)(l+2)/2\f$ of them, in any order.
//!
//! A list that lacks one is refused: a rotation takes \f$xy\f$ into \f$x^2\f$ and \f$y^2\f$ too.
lrep_t CartesianRepFactory(const std::vector<Math::Monomial>& functions);
//! \brief The \f$2l+1\f$ real harmonics of one \f$l\f$ as a basis states them: in its order, with its signs and factors, or independent sums of them.
lrep_t SphericalRepFactory(const Math::HarmonicC2S& functions);
//! The harmonics of \c Math::SphericalLMultiplet(l), \f$m_l=-l\dots l\f$.
lrep_t SphericalRepFactory(int l);
//!@}

} //namespace
