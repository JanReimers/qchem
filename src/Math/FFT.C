// File: Math/FFT.C  The fast Fourier transform, in one and in three dimensions.
//
// One engine, PocketFFT (header-only, BSD-3).  A radix-2 Cooley-Tukey of our own served the power-of-two grids until 2026-12-27; PocketFFT is
// 3.4 to 5.6 times faster on them too (3-D, n = 16 / 32 / 64 / 128 per axis: 0.031 / 0.29 / 2.4 / 38 ms against 0.175 / 1.4 / 10.4 / 131) and up
// to 8 times more accurate on a round trip (3-6e-16 against 4e-16 to 4e-15, growing with n).  Next5Smooth's menu is CP2K's too.

//! \brief qchem.FFT: the fast Fourier transform, in one and in three dimensions, for any number of points.
//! \ingroup qcMath
//!
//! For \f$n\f$ values \f$x_j\f$ the functions compute
//! \f[ \text{sign}=-1:\quad X_k=\sum_{j=0}^{n-1}x_j\,e^{-2\pi i\,jk/n}, \qquad\qquad \text{sign}=+1:\quad x_j=\sum_{k=0}^{n-1}X_k\,e^{+2\pi i\,jk/n}, \f]
//! and the same with \f$\mathbf{j}\cdot\mathbf{k}/\mathbf{n}\f$, one term for each axis, in three dimensions.  Neither direction divides by anything, so going there and back
//! multiplies by the number of points: the caller divides.
//!
//! \par Any size works; some are faster
//! The transform splits \f$n\f$ into its prime factors, and it is fast when they are small.  A number whose only prime factors are 2, 3 and 5 is called
//! *5-smooth*.  There are many of them (..., 30, 32, 36, 40, 45, 48, 50, ...), so when a grid needs *at least* \f$n\f$ points, \c Next5Smooth(n) is only a
//! little larger.  Other sizes give the same accuracy and just take longer.
//!
//! \par The engine
//! The transform itself is PocketFFT, the library that NumPy and SciPy use.
//!
//! \par Points that are not on a regular grid
//! See \ref NUFFT_usage "qchem.NUFFT"; and \ref PointSet_usage "qchem.PointSet", which picks the right one for a given set of points.
//!
//! \anchor FFT_usage
//! \par Usage
//! \include Math/examples/FFT.C
export module qchem.FFT;
import std.compat;
import qchem.Types;   // cvec_t, ivec3_t

export namespace qchem::FFT
{

//! The transform of \a data, of any length: \f$X_k=\sum_jx_j\,e^{\text{sign}\cdot2\pi i\,jk/n}\f$ with \a sign -1 or +1.  Nothing is divided by \f$n\f$ (\ref FFT_usage "qchem.FFT").
cvec_t FFT1D(cvec_t data, int sign);

//! The transform of a three-dimensional grid with \a n.x, \a n.y, \a n.z points along its axes, each of any length.  The value at \f$(i,j,k)\f$ is
//! element \f$(i\,n_y+j)\,n_z+k\f$ of \a data; \a sign is as for \c FFT1D.  Throws \c std::invalid_argument when \a data does not hold \f$n_xn_yn_z\f$ values.
cvec_t FFT3D(cvec_t data, const ivec3_t& n, int sign);

//! The smallest \f$2^a3^b5^c\ge n\f$.
size_t Next5Smooth(size_t n);

} //namespace
