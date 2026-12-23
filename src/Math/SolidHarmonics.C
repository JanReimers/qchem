// File: Math/SolidHarmonics.C  Real spherical harmonics and their Cartesian-Gaussian forms.
//! \file Math/SolidHarmonics.C
//! \brief Real spherical harmonics and their Cartesian-Gaussian forms.
//! \ingroup qcMath
//
// A separable or local field on a Gaussian basis is integrated analytically by writing it as Cartesian
// Gaussians, so the same polynomials serve every structure: the periodic KB and +U projections
// (GPW_Evaluator) and the molecular PP integrals (Gaussian::EOrbital_PP_IBS).  Moved here from
// GPW_Evaluator.C so the two cannot drift.
module;
export module qchem.Math.SolidHarmonics;
import std.compat;   // std as a module; std.compat because the code uses ::size_t, ::abs
import qchem.Math.Angular;    // SphericalLMultiplet, CartTerm, Monomial
import qchem.Types;           // rvec3_t

export namespace qchem::Math
{

//! \brief A primitive Cartesian-Gaussian scalar function,
//! \f$g(r)=\sum_t c_t\,(r-C)^{m_t}\,e^{-\alpha|r-C|^2}\f$ (one shared exponent, a finite Cartesian-
//! monomial polynomial \f$(r-C)^{m}=x^{m_x}y^{m_y}z^{m_z}\f$ about the centre \f$C\f$) -- the family of
//! scalar functions a Gaussian basis can integrate ANALYTICALLY.  Pure function-language: the caller may
//! think of \f$g\f$ as a projector, a moment, anything.
struct CartGaussian
{
    rvec3_t center;               //!< \f$C\f$
    double  alpha;                //!< the shared exponent \f$\alpha\f$
    std::vector<CartTerm> terms;  //!< \f$\{(m_t,c_t)\}\f$ -- the polynomial about \f$C\f$
};

//! \brief Real (tesseral) spherical harmonic \f$Y_{lm}(\hat r)\f$, unit-normalised on the sphere, from the
//! UNIT vector \a x,y,z.  Only \f$\sum_m|Y_{lm}\rangle\langle Y_{lm}|\f$ enters a KB term, so any orthonormal
//! real degree-\a l set is equivalent; these are the standard Cartesian forms.  GTH/HGH projectors reach
//! \f$l=3\f$ at most, and a larger \a l throws.
double RealYlm(int l, int m, double x, double y, double z);

//! \brief The Cartesian-monomial expansion of \f$r^lY_{lm}(\hat r)\f$, a homogeneous degree-\a l polynomial.
//! \c SphericalLMultiplet supplies the RAW monomial shape; the absolute scale is fixed NUMERICALLY against
//! \c RealYlm (evaluate both at a generic unit direction and take the ratio, exact to machine precision
//! since they are the same polynomial, and checked at a second direction).  POSITIVE scale: the harmonic is
//! \c SphericalLMultiplet's raw polynomial times a positive unit-sphere norm, the convention an atom-centred set
//! declares and a \c SphericalLMultipletRep describes; so this is \c RealYlm up to a sign per \a m, which
//! the KB sum \f$|b|^2\f$ over \a m cannot see.
std::vector<CartTerm> YlmCartesian(int l, int m);

//! Multiply a Cartesian polynomial by \f$(x^2+y^2+z^2)^n\f$ (the \f$r^{2n}\f$ factor of a higher radial
//! term), combining duplicate monomials.
std::vector<CartTerm> MultiplyR2(std::vector<CartTerm> terms, int n);

} //namespace
