// File: Math/NUFFT.C  Evaluates a Fourier series at points that are not on a regular grid.
//
// WHY (doc/OpenWork.md §4, the rho-tilde sampler, 2026-11-04): a density held as Fourier coefficients on a G-ball is sampled at every point
// of an atom-centred (Becke) mesh EVERY Kerker/Pulay iteration; the direct sum was 1415 + 689 s of a 4100 s MnO SCF.  This is the SAME
// band-limited series: no lattice sum is cut (doc/Pins.md pin 1).  A kernel of compact support is a property of the kernel, not a cut of a
// field: the error is its alias tail, bounded and reported.

//! \brief qchem.NUFFT: a three-dimensional Fourier series evaluated at arbitrary points, to a stated accuracy.
//! \ingroup qcMath
//!
//! Given the coefficients \f$c_{\mathbf{k}}\f$ on a box of integer triples, the sum
//! \f[ f(\mathbf{s})=\sum_{\mathbf{k}}c_{\mathbf{k}}\,e^{2\pi i\,\mathbf{k}\cdot\mathbf{s}} \f]
//! costs, at \f$N\f$ points, \f$N\f$ times the number of coefficients.  A plain \ref FFT_usage "FFT" is much faster, but gives \f$f\f$ only on a regular grid.  The non-uniform
//! FFT is nearly as fast as the FFT and works at any points.  The price is a small error, which you choose.  (This is the "type 2" transform of the literature.
//! Type 1 goes the other way, from scattered points to coefficients.)
//!
//! \par How it works
//! Let \f$\psi(x)\f$ be a narrow bump, zero for \f$|x|>w/2\f$, and \f$\hat\psi\f$ its Fourier transform.  For each axis:
//! 1. divide each coefficient by the transform of the bump: \f$b_k=c_k/\hat\psi(2\pi k/n)\f$;
//! 2. do an ordinary FFT of \f$b_k\f$ onto a regular grid of \f$n\f$ points, about twice as fine as the coefficients need: \f$g_j=\sum_kb_ke^{2\pi i\,kj/n}\f$;
//! 3. at each point add up the \f$w\f$ nearest grid values, weighted with the bump: \f$f(s)\approx\sum_jg_j\,\psi(ns-j)\f$.
//!
//! Step 3 smears the series with the bump, and step 1 has removed that smearing in advance.  What remains is an error of about \f$10^{1-w}\sum_k|c_k|\f$.  The bump is
//! \f$\psi(x)=\exp\!\big[\beta(\sqrt{1-(2x/w)^2}-1)\big]\f$ with \f$\beta=2.30\,w\f$, from Barnett, Magland and af Klinteberg, SIAM J. Sci. Comput. 41, C479 (2019).
//!
//! \par You may not need this module
//! \ref PointSet_usage "qchem.PointSet" chooses between this and an exact FFT, whichever suits the points.
//!
//! \par Threads
//! \c Grid does the work that is shared by all points.  \c Interpolate only reads, so the points can be divided over threads, and the result does not depend on how many.
//!
//! \anchor NUFFT_usage
//! \par Usage
//! \include Math/examples/NUFFT.C
export module qchem.NUFFT;
import std.compat;
import qchem.Types;   // cvec_t, ivec3_t, rvec3_t, dcmplx
import qchem.FFT;     // FFT3D

//! The non-uniform FFT: see \ref NUFFT_usage "qchem.NUFFT".
export namespace qchem::NUFFT
{

//! \brief A plan: everything that depends on the box of coefficients and the accuracy, but not on the coefficients or the points.
class Type2
{
public:
    static constexpr double sigma = 2.0;   //!< how much finer the grid is than the coefficients need
    //! The width \f$w\f$ of the bump for a relative error \a tol: \f$\lceil\log_{10}(1/tol)\rceil+1\f$, at most 16.  Double precision allows about \f$10^{-14}\f$.
    static int WidthFor(double tol);

    //! A plan for coefficients with \f$lo\le k\le hi\f$ along each axis, both ends included, with an error of about \a tol times \f$\sum_{\mathbf{k}}|c_{\mathbf{k}}|\f$.
    //! That is a rule of thumb and not a bound: see \c Bound.
    Type2(const ivec3_t& lo, const ivec3_t& hi, double tol) : Type2(lo, hi, WidthFor(tol), 0) {}
    //! A plan with a stated width \a w, from 2 to 16.
    static Type2 OfWidth(const ivec3_t& lo, const ivec3_t& hi, int w) {return Type2(lo, hi, std::clamp(w,2,16), 0);}

    //! \brief The largest possible error of this plan: \f$|\tilde f(\mathbf{s})-f(\mathbf{s})|\le B\sum_{\mathbf{k}}|c_{\mathbf{k}}|\f$ at every \f$\mathbf{s}\f$.  Returns \f$B\f$.
    //!
    //! The three steps turn one term \f$c\,e^{2\pi i\mathbf{k}\cdot\mathbf{s}}\f$ into itself times \f$\prod_a(1+\epsilon_a)\f$, exactly, with one factor for each axis \f$a\f$.  With
    //! \f$\xi=2\pi k/n\f$, \f$y=ns\f$ and the sum over the \f$w\f$ grid points used,
    //! \f[ 1+\epsilon(k,y)=\frac{1}{\hat\psi(\xi)}\sum_j\psi(y-j)\,e^{i\xi(j-y)}. \f]
    //! The transform is linear, so
    //! \f[ B=\prod_a(1+E_a)-1,\qquad E_a=\max_{k,y}|\epsilon_a(k,y)|. \f]
    // epsilon is evaluated DIRECTLY (no alias series, so no tail to truncate), with the SAME psi^ the deconvolution divides by, so psi^'s
    // Gauss-Legendre error is inside the bound.  The one sampled quantity is the max over y: epsilon(k, .) is 1-periodic and smooth except where
    // the w-node window shifts (y mod 1 in {0, 1/2}); the scan takes 512 phases plus both sides of each shift.
    double Bound() const;
    double AxisErrorMax(int a) const;   //!< \f$E_a\f$ for axis \a a (0, 1, 2): see \c Bound

private:
    Type2(const ivec3_t& lo, const ivec3_t& hi, int w, int);

public:

    int      Width() const {return itsW;}      //!< \f$w\f$
    ivec3_t  GridSize() const {return itsN;}   //!< \f$n\f$ along each axis

    //! \brief Steps 1 and 2: the grid for one set of coefficients.
    //!
    //! \a terms is any range of pairs \f$(\mathbf{k},c_{\mathbf{k}})\f$; a \f$\mathbf{k}\f$ that is not in it has \f$c_{\mathbf{k}}=0\f$.  Throws
    //! \c std::invalid_argument when a \f$\mathbf{k}\f$ lies outside the box.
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

    //! Step 3: \f$f(\mathbf{s})\f$ at one point, from the \a g that \c Grid made.  \a s is in fractional coordinates; any real values will do, since \f$f\f$ repeats with period 1.
    dcmplx Interpolate(const cvec_t& g, const rvec3_t& s) const;

private:
    static size_t Wrap(int j, int n) {const int m=j%n; return size_t(m<0 ? m+n : m);}
    // psi(x), x in grid units: the ES kernel on |x| <= w/2, zero outside.
    double Kernel(double x) const;
    // 1/psi^(2 pi k/n_a) for every k in the box along axis \a a.  psi^(xi) = 2 Int_0^{w/2} psi(x) cos(xi x) dx
    // by Gauss-Legendre: psi is smooth on the open interval and ~e^{-beta} at its ends, so a rule of a few
    // times w nodes integrates it to machine precision.
    std::vector<double> MakeDeconvolution(int a) const;
    // Gauss-Legendre nodes/weights on [-1, 1] (Newton on the three-term recurrence).
    static void GaussLegendre(int q, std::vector<double>& x, std::vector<double>& w);

    ivec3_t itsLo, itsHi, itsN;
    int     n[3];        // itsN as an array (the per-axis loops)
    int     itsW;
    double  itsBeta;
    std::vector<double> itsDeconv[3];
};

} //namespace
