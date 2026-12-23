// File: Math/NUFFT.C  Type-2 non-uniform FFT on an integer index box: f(s) = Sum_k c_k e^{2 pi i k.s}.
//! \file Math/NUFFT.C
//! \brief Type-2 non-uniform FFT on an integer index box: f(s) = Sum_k c_k e^{2 pi i k.s}.
//! \ingroup qcMath
//
// WHY (doc/OpenWork.md §4, the rho-tilde sampler, 2026-11-04): a density held as Fourier coefficients on a
// G-ball is sampled at every point of an atom-centred (Becke) mesh EVERY Kerker/Pulay iteration.  The direct
// sum is O(N_G * N_r) and grows with the ball though the mesh does not (MnO geometry run: 1415 + 689 s of a
// 4100 s SCF).  This is the SAME band-limited series evaluated to a STATED tolerance in
// O(N_G + n^3 log n + N_r w^3): no lattice sum is cut (doc/Pins.md pin 1) -- the only error is the
// spreading kernel's Fourier alias tail, which the width w controls.
//
// The algorithm (Dutt-Rokhlin / Greengard-Lee, in FINUFFT's "exponential of semicircle" form):
//   1. DECONVOLVE  b_k = c_k / psi^(2 pi k/n)              (psi^ = the kernel's Fourier transform)
//   2. FFT         g_j = Sum_k b_k e^{+2 pi i k.j/n}       (an oversampled grid, n >= sigma * box)
//   3. INTERPOLATE f(s) = Sum_j g_j psi(n s - j)            (the w^3 grid nodes nearest n s)
// Poisson summation makes step 3 reproduce e^{2 pi i k.s} psi^(2 pi k/n) exactly up to the alias images
// psi^(2 pi (k/n + m)), m != 0; step 1 divides the m = 0 image out.  The kernel
//   psi(x) = exp(beta (sqrt(1 - (2x/w)^2) - 1)),  |x| <= w/2 (grid units),  beta = 2.30 w,  sigma = 2,
// leaves a relative error ~10^{1-w} against ||c||_1 (Barnett, Magland & af Klinteberg, SIAM J. Sci. Comput.
// 41 (2019) C479; the width rule w = ceil(log10(1/tol)) + 1 is theirs).  A kernel of compact support is a
// property of the kernel, not a cut of a field: the error is its alias tail, bounded and reported.
//
// Pure math, no threading: Grid() runs once per coefficient set, Interpolate() is const and per point, so a
// caller threads the point loop itself (and each point is one thread's gather -- bit-identical at any count).
export module qchem.NUFFT;
import std.compat;   // std as a module; std.compat because the code uses ::size_t, ::abs
import qchem.Types;   // cvec_t, ivec3_t, rvec3_t, dcmplx
import qchem.FFT;     // FFT3D, Next5Smooth

export namespace qchem::NUFFT
{

//! A type-2 plan on the index box [lo, hi] (inclusive, per axis) at a requested relative tolerance.
class Type2
{
public:
    static constexpr double sigma = 2.0;   //!< the oversampling ratio the width rule is calibrated for
    //! The kernel width for a relative tolerance \a tol at sigma = 2 (FINUFFT's rule, capped at 16 -- double
    //! precision floors near 1e-14 whatever the width).
    static int WidthFor(double tol);

    //! A plan at the width FINUFFT's rule gives for \a tol (relative to ||c||_1) -- a rule, not a bound; see \c Bound.
    Type2(const ivec3_t& lo, const ivec3_t& hi, double tol) : Type2(lo, hi, WidthFor(tol), 0) {}
    //! A plan at a stated kernel WIDTH (2..16), for a caller that chooses w against \c Bound.
    static Type2 OfWidth(const ivec3_t& lo, const ivec3_t& hi, int w) {return Type2(lo, hi, std::clamp(w,2,16), 0);}

    //! \brief THE RIGOROUS ERROR BOUND of this plan: \f$|\tilde f(s)-f(s)|\le\lVert c\rVert_1\,B\f$ at every s.
    //!
    //! Derivation.  For ONE mode c e^{2 pi i k.s}, steps 1-3 return c e^{2 pi i k.s} prod_a (1 + e_a(k_a, y_a)) EXACTLY, with,
    //! per axis (y = n s mod n, xi = 2 pi k/n, the sum over the w nodes j the interpolation visits),
    //!     1 + e(k, y) = (1/psi^(xi)) Sum_j psi(y - j) e^{i xi (j - y)}
    //! -- the separable kernel factorizes the 3-D gather into three 1-D ones, and the FFT puts b_k e^{i xi j} on node j.
    //! By linearity the error of the series is Sum_k c_k e^{..} [prod_a (1 + e_a) - 1], so
    //!     |f~ - f| <= ||c||_1 max_k |prod_a (1 + e_a) - 1| <= ||c||_1 [ prod_a (1 + E_a) - 1 ],   E_a = max_{k, y} |e_a(k, y)|.
    //! e is evaluated DIRECTLY (no alias series, so no tail to truncate), and it uses the SAME psi^ the deconvolution divides by,
    //! so the Gauss-Legendre error of psi^ is inside the bound too.  The one sampled quantity is the max over y: e(k, .) is
    //! 1-periodic and smooth except where the w-node window shifts (y - w/2 an integer, i.e. y mod 1 in {0, 1/2}); the scan
    //! takes 512 phases plus both sides of each shift.
    double Bound() const;
    //! max_{k, y} |e(k, y)| on axis \a a (see \c Bound).
    double AxisErrorMax(int a) const;

private:
    Type2(const ivec3_t& lo, const ivec3_t& hi, int w, int);

public:

    int Width() const {return itsW;}
    ivec3_t  GridSize() const {return itsN;}

    //! Steps 1+2: deconvolve and inverse-FFT the coefficients onto the oversampled grid.  \a terms are
    //! (k, c_k) with every k inside the box; a k absent from \a terms is a zero coefficient.
    template <class Terms> cvec_t Grid(const Terms& terms) const
    {
        const size_t n0=itsN.x, n1=itsN.y, n2=itsN.z;
        cvec_t g(n0*n1*n2, dcmplx(0.0));
        for (const auto& [k, c] : terms)
        {
            if (!(k.x>=itsLo.x && k.x<=itsHi.x && k.y>=itsLo.y && k.y<=itsHi.y && k.z>=itsLo.z && k.z<=itsHi.z))
                throw std::invalid_argument("NUFFT::Type2::Grid: a coefficient's k lies outside the plan's index box");   // read past itsDeconv
            const size_t j0=Wrap(k.x,itsN.x), j1=Wrap(k.y,itsN.y), j2=Wrap(k.z,itsN.z);
            const double d=itsDeconv[0][k.x-itsLo.x]*itsDeconv[1][k.y-itsLo.y]*itsDeconv[2][k.z-itsLo.z];
            g[(j0*n1+j1)*n2+j2] += d*dcmplx(c);
        }
        return FFT::FFT3D(std::move(g), itsN, +1);
    }

    //! Step 3: f(s) at one point, \a s in FRACTIONAL coordinates (any real value; the series is 1-periodic).
    dcmplx Interpolate(const cvec_t& g, const rvec3_t& s) const;

private:
    static size_t Wrap(int j, int n) {const int m=j%n; return size_t(m<0 ? m+n : m);}
    //! psi(x), x in grid units: the ES kernel on |x| <= w/2, zero outside.
    double Kernel(double x) const;
    //! 1/psi^(2 pi k/n_a) for every k in the box along axis \a a.  psi^(xi) = 2 Int_0^{w/2} psi(x) cos(xi x) dx
    //! by Gauss-Legendre: psi is smooth on the open interval and ~e^{-beta} at its ends, so a rule of a few
    //! times w nodes integrates it to machine precision.
    std::vector<double> MakeDeconvolution(int a) const;
    //! Gauss-Legendre nodes/weights on [-1, 1] (Newton on the three-term recurrence).
    static void GaussLegendre(int q, std::vector<double>& x, std::vector<double>& w);

    ivec3_t itsLo, itsHi, itsN;
    int     n[3];        //!< itsN as an array (the per-axis loops)
    int     itsW;
    double  itsBeta;
    std::vector<double> itsDeconv[3];
};

} //namespace
