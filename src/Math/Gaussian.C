// File: Math/Gaussian.C  One radial Gaussian term (V1.2: it replaced two byte-identical structs in two modules).

//! \brief qchem.Math.Gaussian: one term \f$c\,r^{2n}e^{-\alpha r^2}\f$ of a radial function written as a sum of Gaussians.
//! \ingroup qcMath
//!
//! A pseudopotential, a projector or a fitted density can be given as a list of these terms:
//! \f[ f(r)=\sum_t c_t\,r^{2n_t}\,e^{-\alpha_tr^2}. \f]
//! A basis of Gaussian functions integrates such an \f$f\f$ in closed form, where a general \f$f(r)\f$ needs a numerical integration.  So the object that has
//! the function hands out the list, and the basis set that receives it need not know what the function is.
//!
//! The type holds the three numbers and nothing else.  A factor \f$r^l\f$ of an angular momentum channel is not part of the term: whoever owns the
//! channel knows \f$l\f$.
//!
//! \anchor Gaussian_usage
//! \par Usage
//! \include Math/examples/Gaussian.C
export module qchem.Math.Gaussian;

export namespace qchem::Math
{

//! One term \f$c\,r^{2n}e^{-\alpha r^2}\f$.
struct Gaussian
{
    double c;       //!< the coefficient \f$c\f$
    int    n;       //!< half the power of \f$r\f$: the term has \f$r^{2n}\f$
    double alpha;   //!< the exponent \f$\alpha\f$
    bool operator==(const Gaussian&) const = default;
};

} //namespace
