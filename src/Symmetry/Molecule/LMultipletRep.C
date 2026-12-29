// File: Symmetry/Molecule/LMultipletRep.C

//! \brief qchem.Symmetry.Molecule.LMultipletRep: how the functions of one \f$l\f$ on one atom mix under a rotation.
//! \ingroup qcSymmetry
//!
//! The face of one set of functions, for code that need not know whether they are \f$x^ay^bz^c\f$ (\ref SymmetryCartesianRep_usage "CartesianLMultipletRep") or real
//! spherical harmonics (\ref SymmetrySphericalRep_usage "SphericalLMultipletRep").
//!
//! \anchor SymmetryLMultipletRep_usage
//! \par Usage
//! \include Symmetry/examples/LMultipletRep.C
export module qchem.Symmetry.Molecule.LMultipletRep;
import std.compat;
export import qchem.Types;       // rmat_t, rmat3_t (the fixed 3x3 operation matrix)
import qchem.Math.SolidHarmonics;       // Math::Monomial (the Monomials() soft capability)

export namespace qchem::Symmetry::Molecule
{

//! \brief The functions of one \f$l\f$ on one atom, seen by a rotation.
class LMultipletRep
{
public:
    virtual ~LMultipletRep() {}
    virtual size_t nComponents() const = 0;
    //! \brief The matrix \f$D\f$ with \f$\phi_a(R^{-1}r)=\sum_b D(b,a)\,\phi_b(r)\f$; \f$D(R_1)D(R_2)=D(R_1R_2)\f$.
    //!
    //! For the functions without their norms: \c BuildOperationRep adds those.
    virtual rmat_t Rep(const rmat3_t& R) const = 0;
    //! \brief \f$l\f$, the degree of the functions.  Ask, do not count: six functions may be \f$x^ay^bz^c\f$ with \f$l=2\f$.
    virtual int    L() const = 0;
    //! \brief The exponents \f$(a,b,c)\f$ when the functions are \f$x^ay^bz^c\f$, in their order; empty for any other kind.
    virtual std::vector<Math::Monomial> Monomials() const {return {};}
};

} //namespace
