//! \file
//! \ingroup qcSymmetry
//! \brief Representation of an orthogonal operation on a Cartesian LMultiplet -- how a Cartesian-Gaussian angular
//! LMultiplet transforms under a point-group operation.  A Cartesian basis function has an angular monomial
//! \f$p(x,y,z)=x^{n_x}y^{n_y}z^{n_z}\f$ of total degree \f$L\f$.  Under the operation with matrix \f$R\f$
//! (about the centroid) a function transforms as \f$\phi(r)\to\phi(R^{-1}r)\f$, so the monomial maps to
//! \f$p(R^{-1}u)\f$, a degree-\f$L\f$ polynomial = a linear combination of the LMultiplet's monomials.  This
//! builds that \f$n_c\times n_c\f$ matrix.  Pure math (no basis/Gaussian knowledge); the molecular basis
//! rep-builder (in BasisSet) combines it with the centre permutation.
export module qchem.Symmetry.Molecule.CartesianRep;
import std.compat;
export import qchem.Symmetry.Molecule.LMultipletRep;   // LMultipletRep (the abstraction this implements), rmat_t / Matrix3D
export import qchem.Math.SolidHarmonics;                 // Monomial (the shared Cartesian-exponent type)

export namespace qchem::Symmetry::Molecule
{

using IVec3 = qchem::Math::Monomial;   //!< Cartesian monomial exponents \f$(n_x,n_y,n_z)\f$ (shared math type)

//! \brief The operation rep of a complete Cartesian LMultiplet whose components are the monomials \a exps (all of
//! the same total degree \f$L\f$), in the given order.  \f$\text{Rep}(R)(b,a)\f$ is the coefficient of
//! monomial \c exps[b] in \f$p_a(R^{-1}u)\f$, so \f$\phi_a(R^{-1}r)=\sum_b \text{Rep}(b,a)\,\phi_b(r)\f$.
//! \f$R\mapsto\text{Rep}(R)\f$ is faithful: for \f$L=1\f$ (a p LMultiplet) \f$\text{Rep}(R)=R\f$.  Unnormalized --
//! the whole-basis builder applies per-component normalization.
class CartesianLMultipletRep : public LMultipletRep
{
public:
    explicit CartesianLMultipletRep(std::vector<IVec3> exps) : itsExps(std::move(exps)) {}
    virtual size_t nComponents() const override {return itsExps.size();}
    virtual rmat_t Rep(const rmat3d_t& R) const override;
    //! Every component of a Cartesian LMultiplet has the same degree; the first says it.
    virtual int    L() const override {return itsExps.empty() ? 0 : itsExps[0].n+itsExps[0].l+itsExps[0].m;}
    virtual std::vector<IVec3> Monomials() const override {return itsExps;}   // the LMultipletRep soft capability
private:
    std::vector<IVec3> itsExps;
};

} //namespace
