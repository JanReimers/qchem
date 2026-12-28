//! \file
//! \ingroup qcSymmetry
//! \brief Abstract per-LMultiplet operation representation -- the angular capability an \c AoLMultiplet needs, as an
//! abstraction (Dependency Inversion): "given an orthogonal operation \f$R\f$, hand me the
//! \f$n_c\times n_c\f$ rep matrix on my components."  Concrete implementations know whether the components
//! are Cartesian monomials (\c CartesianLMultipletRep) or real solid harmonics (\c SphericalLMultipletRep); the
//! whole-basis rep-builder (\c BuildOperationRep) depends only on THIS interface, so it neither branches on
//! angular kind nor imports the concretes.
export module qchem.Symmetry.Molecule.LMultipletRep;
import std.compat;
export import qchem.Types;       // rmat_t, rmat3d_t (the fixed 3x3 operation matrix)
import qchem.Math.SolidHarmonics;       // Math::Monomial (the Monomials() soft capability)

export namespace qchem::Symmetry::Molecule
{

//! \brief One LMultiplet's operation rep.  \c Rep(R) is the \f$n_c\times n_c\f$ matrix \f$D(b,a)\f$ with
//! \f$\phi_a(R^{-1}r)=\sum_b D(b,a)\,\phi_b(r)\f$ on the LMultiplet's components (in the LMultiplet's own order).
//! \f$R\mapsto D(R)\f$ is a faithful representation: \f$D(R_1)D(R_2)=D(R_1R_2)\f$.  Unnormalized -- the
//! whole-basis builder applies the per-component normalization separately.
class LMultipletRep
{
public:
    virtual ~LMultipletRep() {}
    virtual size_t nComponents() const = 0;
    virtual rmat_t Rep(const rmat3d_t& R) const = 0;
    //! \brief The LMultiplet's angular momentum \f$l\f$ -- the DEGREE of its components.  Both concretes know it
    //! (a Cartesian LMultiplet from its monomials, a spherical one from its harmonics' expansions); a consumer
    //! selecting a Hubbard MANIFOLD by (site, \f$l\f$) needs it said, not inferred from a component count
    //! (which would read a Cartesian d LMultiplet, 6 components, as something it is not).  (+U, 2026-09-19.)
    virtual int    L() const = 0;
    //! \brief The component list AS Cartesian monomials, for LMultiplets whose components ARE Cartesian
    //! monomials (\c CartesianLMultipletRep answers; any other kind answers empty = "not my language").
    //! A SOFT capability for consumers needing the Cartesian composition -- the spherical lattice
    //! view's \f$C_l\f$ builder (doc/SphericalLatticePlan.md I1) -- without a concrete-class cast;
    //! \c BuildOperationRep itself never calls it, so the rep abstraction stays angular-agnostic.
    virtual std::vector<Math::Monomial> Monomials() const {return {};}
};

} //namespace
