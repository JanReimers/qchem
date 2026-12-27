// File: Math/Internal/RkDerivatives.C  The one recursion under Rk_Gaussian and Rk_Slater.
//! \file Math/Internal/RkDerivatives.C
//! \brief The one recursion under Rk_Gaussian and Rk_Slater.
//! \ingroup qcMath
export module qchem.Math.Internal.RkDerivatives;
import std.compat;
import qchem.Types;   // rvec_t

export namespace qchem::Math
{

//! \f$D_n=(-\partial_\alpha)^n\,g\f$ for \f$n=0\dots N-1\f$, where \f$g=c\,\alpha^{-1}(\alpha+\beta)^{-\nu}\f$ and \a D0 is \f$g\f$ itself.
//!
//! \f$-g'=g\,h\f$ with \f$h=1/\alpha+\nu/(\alpha+\beta)\f$, so by Leibniz \f$D_n=\sum_{j<n}\binom{n-1}{j}D_j\,(-\partial_\alpha)^{n-1-j}h\f$
//! with \f$(-\partial_\alpha)^jh=j!\,\left[\nu(\alpha+\beta)^{-j-1}+\alpha^{-j-1}\right]\f$.  Every term is positive: nothing cancels.
rvec_t RkDerivatives(double D0, double alpha, double beta, double nu, size_t N);

} // namespace qchem::Math
