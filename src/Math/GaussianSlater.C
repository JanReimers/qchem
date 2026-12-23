// File: Math/GaussianSlater.C  Slater integrals R^k between radial Gaussian densities: the ONE kernel (CleanCode D-RK-ONCE).
//! \file Math/GaussianSlater.C
//! \brief Slater integrals R^k between radial Gaussian densities: the ONE kernel (CleanCode D-RK-ONCE).
//! \ingroup qcMath
//
// Two consumers in two libraries: the radial atom's RkEngine (qcRadial_BS, a table per exponent pair for the HF loops) and the
// atom-centred set's bare one-centre integrals (qcBasisSet, ACBN0 over a pseudo-atomic manifold).  qcRadial_BS links qcBasisSet, so
// the kernel sits below both, here in the math leaf.
export module qchem.Math.GaussianSlater;
import std.compat;
import qchem.Types;   // rvec_t

export namespace qchem::Math
{

//! \brief THE s<r HALF OF A GAUSSIAN SLATER INTEGRAL, every outer power at once.  For an OUTER radial density
//! \f$r^{P_o}e^{-\alpha r^2}\f$ and an INNER one \f$r^{P_i}e^{-\beta r^2}\f$ (each with its \f$r^2\f$ Jacobian in \f$P\f$), the kernel
//! \f$r_<^k/r_>^{k+1}\f$'s half with the inner variable below the outer is
//! \f[ H_b(m) = \int_0^\infty dr\, r^{2b-1} e^{-\alpha r^2} \int_0^r ds\, s^{2m} e^{-\beta s^2},\qquad b=\tfrac{P_o-k}{2}\ge1,\ m=\tfrac{P_i+k}{2}\ge0 . \f]
//! DERIVATION.  \f$r^{2b-1}e^{-\alpha r^2} = (-\partial_\alpha)^{b-1}\, r e^{-\alpha r^2}\f$; swap the order, the \f$r\f$ integral from
//! \f$s\f$ to \f$\infty\f$ is \f$e^{-\alpha s^2}/2\alpha\f$, and the \f$s\f$ integral is a Gamma function:
//! \f[ H_b(m) = \frac{\Gamma(m+\tfrac12)}{4}\,(-\partial_\alpha)^{b-1} g,\qquad g = \alpha^{-1}(\alpha+\beta)^{-(m+1/2)} . \f]
//! The derivatives by Leibniz on the log-derivative: \f$-g' = g\,h\f$ with \f$h = 1/\alpha + (m+\tfrac12)/(\alpha+\beta)\f$, and
//! \f$(-\partial)^j h = j!\,[(m+\tfrac12)(\alpha+\beta)^{-j-1} + \alpha^{-j-1}]\f$, so
//! \f$D_n = \sum_{j<n}\binom{n-1}{j} D_j\,(-\partial)^{n-1-j}h\f$, \f$D_n=(-\partial_\alpha)^n g\f$.  EVERY TERM IS POSITIVE: no
//! cancellation.  (The closed form through the incomplete beta, \f$B_x(a,b)=\sum_j\binom{b-1}{j}(-1)^j x^{a+j}/(a+j)\f$, alternates,
//! and its terms reach \f$2^{b-1}\f$ times its sum as \f$x=\beta/(\alpha+\beta)\to1\f$; it was the atom-centred set's route until
//! 2026-12-04.)
//! \return \f$H_1(m)\dots H_{bMax}(m)\f$ at fixed \a m (element \f$b-1\f$).  Throws on \a bMax < 1, \a m < 0 or a non-positive exponent.
rvec_t SlaterHalves(double alpha, double beta, int m, int bMax);

//! One half (\ref SlaterHalves), indexed by the densities' powers: outer \f$r^{P_o}e^{-\alpha r^2}\f$, inner \f$r^{P_i}e^{-\beta r^2}\f$,
//! multipole \a k.  Throws unless \f$P_o-k\f$ and \f$P_i+k\f$ are even, \f$P_o-k\ge2\f$ and \f$P_i+k\ge0\f$.
double SlaterHalf(int Pout, double alpha, int Pin, double beta, int k);

//! \f$R^k\f$ between the radial densities \f$r^{P_1}e^{-\beta_1 r^2}\f$ and \f$r^{P_2}e^{-\beta_2 r^2}\f$: the double integral with
//! kernel \f$r_<^k/r_>^{k+1}\f$, both halves.
double SlaterRk(int P1, double beta1, int P2, double beta2, int k);

} // namespace qchem::Math
