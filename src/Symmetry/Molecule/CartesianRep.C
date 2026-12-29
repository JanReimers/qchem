// File: Symmetry/Molecule/CartesianRep.C

//! \brief qchem.Symmetry.Molecule.CartesianRep: how the functions \f$x^ay^bz^c\f$ of one degree mix under a rotation.
//! \ingroup qcSymmetry
//!
//! \f$R\f$ takes a function \f$\phi(r)\f$ to \f$\phi(R^{-1}r)\f$.  Put into \f$x^ay^bz^c\f$ this gives a polynomial of the same degree, so a sum of the same functions.
//!
//! \anchor SymmetryCartesianRep_usage
//! \par Usage
//! \include Symmetry/examples/CartesianRep.C
export module qchem.Symmetry.Molecule.CartesianRep;
import std.compat;
export import qchem.Symmetry.Molecule.LMultipletRep;   // LMultipletRep (the abstraction this implements), rmat_t / Matrix3D
export import qchem.Math.SolidHarmonics;                 // Monomial (the shared Cartesian-exponent type)

export namespace qchem::Symmetry::Molecule
{

using IVec3 = qchem::Math::Monomial;   //!< The exponents \f$(a,b,c)\f$ of \f$x^ay^bz^c\f$.

//! \brief All functions \f$x^ay^bz^c\f$ of one degree \f$a+b+c=l\f$, in the order given.
//!
//! For \f$l=1\f$ the matrix of \f$R\f$ is \f$R\f$ itself.
class CartesianLMultipletRep : public LMultipletRep
{
public:
    explicit CartesianLMultipletRep(std::vector<IVec3> exps) : itsExps(std::move(exps)) {}
    virtual size_t nComponents() const override {return itsExps.size();}
    virtual rmat_t Rep(const rmat3_t& R) const override;
    //! The degree of the first function; all have the same.
    virtual int    L() const override {return itsExps.empty() ? 0 : itsExps[0].n+itsExps[0].l+itsExps[0].m;}
    virtual std::vector<IVec3> Monomials() const override {return itsExps;}   // the LMultipletRep soft capability
private:
    std::vector<IVec3> itsExps;
};

} //namespace
