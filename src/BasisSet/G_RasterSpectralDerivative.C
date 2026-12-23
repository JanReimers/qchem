// File: BasisSet/G_RasterSpectralDerivative.C  A raster that can differentiate a field on its own voxels spectrally.
//! \file BasisSet/G_RasterSpectralDerivative.C
//! \brief A raster that can differentiate a field on its own voxels spectrally.
//! \ingroup qcBasisSet
//
// The raster half of a GGA on the uniform XC grid (OpenWork §3B "GGA on the uniform grid is a missing library feature"; lane S
// 2026-12-09, controller-approved plan R1).  A GGA needs \f$\nabla\rho\f$ at the XC points and gives back a potential with a divergence
// term; on a raster both are one FFT each way, as CP2K's xc_vxc_pw_create does them (XC_DERIV PW).  Its own small capability face, like
// G_RasterStarField beside it, reached by a cross-cast from the fit face that produced the raster (abstract to abstract), so the tier-1
// G_FieldEvaluator hub is untouched.
export module qchem.BasisSet.G_RasterSpectralDerivative;
import std.compat;
import qchem.Types;                       // rvec_t
export namespace qchem::BasisSet
{
//! \brief THE SPECTRAL GRADIENT AND DIVERGENCE on a raster, and why they are each other's exact negative adjoint.
//!
//! A field \f$f\f$ on the \f$N=N_1N_2N_3\f$ voxels \f$r_g\f$ of a cell of volume \f$\Omega\f$ has the discrete Fourier coefficients
//! \f$\hat f(m)=\frac1N\sum_g f_g e^{-iG_m\cdot r_g}\f$, \f$G_m=B\,m\f$ with \f$m\f$ the SIGNED frequency of each FFT bin, and
//! \f$f_g=\sum_m\hat f(m)e^{iG_m\cdot r_g}\f$.  The spectral derivative along Cartesian axis \f$a\f$ is
//! \f[ (\partial_af)_g=\sum_{m\notin\mathcal N} iG_{m,a}\,\hat f(m)\,e^{iG_m\cdot r_g}, \f]
//! exact for every field the raster represents (a band-limited one), and the divergence of a vector field \f$\mathbf w\f$ is
//! \f$(\nabla\!\cdot\mathbf w)_g=\sum_a(\partial_a w_a)_g\f$ with the same multiplier.
//!
//! \b The Nyquist set \f$\mathcal N\f$: on an even axis the bin \f$i_a=N_a/2\f$ stands for both \f$\pm N_a/2\f$, so it has no partner
//! \f$-m\f$ in the grid and \f$iG_m\f$ is not odd there.  Those bins are ZEROED (every bin with any axis at its Nyquist frequency).  Then
//! the multiplier \f$iG_m\f$ is odd under \f$m\to-m\f$ on every kept bin, so a real field's derivative is real, and in the raster's inner
//! product \f$\langle u,v\rangle=\frac\Omega N\sum_gu_gv_g\f$ (Parseval: \f$=\Omega\sum_m\overline{\hat u(m)}\hat v(m)\f$)
//! \f[ \langle\partial_af,\,w_a\rangle=\Omega\sum_m\overline{iG_{m,a}\hat f(m)}\,\hat w_a(m)=-\Omega\sum_m\overline{\hat f(m)}\,iG_{m,a}\hat w_a(m)
//!     =-\langle f,\,\partial_aw_a\rangle , \f]
//! i.e. \f$\nabla^\dagger=-\nabla\cdot\f$ EXACTLY on the raster, not to a discretization error.  That is what makes a GGA on the raster
//! variational: with \f$E=\frac\Omega N\sum_ge(\rho_g,\sigma_g)\f$, \f$\sigma=\nabla\rho\cdot\nabla\rho\f$, the chain rule through the linear
//! map \f$\rho\mapsto\nabla\rho\f$ gives \f$\delta E=\langle v,\delta\rho\rangle+\langle\mathbf w,\nabla\delta\rho\rangle
//! =\langle v-\nabla\!\cdot\mathbf w,\delta\rho\rangle\f$ with \f$v=\partial e/\partial\rho\f$ and \f$\mathbf w=2\,\partial e/\partial\sigma\,\nabla\rho\f$
//! (spin: \f$\mathbf w_\sigma=2v_{\sigma\sigma\sigma}\nabla\rho_\sigma+v_{\sigma\uparrow\downarrow}\nabla\rho_{\bar\sigma}\f$).  So the GGA
//! Hamiltonian is the raster's ordinary LDA gather of the SCALAR field \f$v-\nabla\!\cdot\mathbf w\f$, and \f$H=\partial E/\partial D\f$ holds
//! exactly, up to roundoff.  Dropping \f$\mathcal N\f$ moves only the representable part of \f$\nabla\rho\f$ at the band edge, which a
//! converged raster carries none of.
class G_RasterSpectralDerivative
{
public:
    virtual ~G_RasterSpectralDerivative() = default;
    //! \f$(\partial_xf,\partial_yf,\partial_zf)\f$ on my voxels (\c G_RasterTransform::RasterSize values each, raster order).
    virtual std::array<rvec_t,3> SpectralGradient  (const rvec_t& f) const=0;
    //! \f$\nabla\!\cdot\mathbf w=\sum_a\partial_aw_a\f$ on my voxels: the negative adjoint of \c SpectralGradient in the raster's inner product.
    virtual rvec_t               SpectralDivergence(const std::array<rvec_t,3>& w) const=0;
};
} // namespace qchem::BasisSet
