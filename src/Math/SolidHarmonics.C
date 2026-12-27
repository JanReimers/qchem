// File: Math/SolidHarmonics.C  Real spherical harmonics and their expansions in Cartesian monomials.
//
// In qcMath because two libraries that may not see each other share it: qcSymmetry's rep builders and the basis sets' integral evaluators.
// qchem.Math.Angular (Monomial, CartTerm, the generators) was merged in here 2026-12-27.  A separable or local field on a Gaussian basis is
// integrated analytically by writing it as Cartesian Gaussians, so the same polynomials serve every structure: the periodic KB and +U
// projections (GPW_Evaluator) and the molecular PP integrals (Gaussian::EOrbital_PP_IBS).

//! \brief qchem.Math.SolidHarmonics: real spherical harmonics, and their expansions in the monomials \f$x^{l_x}y^{l_y}z^{l_z}\f$.
//! \ingroup qcMath
//!
//! A *solid* harmonic is \f$r^l\f$ times a spherical harmonic, and is a polynomial in \f$x\f$, \f$y\f$ and \f$z\f$ in which every term has degree \f$l\f$:
//! \f[ r^l\,Y_{lm}(\hat{\mathbf{r}})=\sum_{l_x+l_y+l_z=l}c(l,m,l_x,l_y,l_z)\;x^{l_x}y^{l_y}z^{l_z}. \f]
//! The letter \f$c\f$ and its five arguments follow Schlegel and Frisch, Int. J. Quantum Chem. 54, 83 (1995).  In the code one harmonic is a list of
//! \ref qchem::Math::CartTerm "CartTerm", each a monomial and its \f$c\f$; the terms with \f$c=0\f$ are left out.
//!
//! \par The harmonics are real
//! \f$m<0\f$ goes with \f$\sin|m|\phi\f$ and \f$m\ge0\f$ with \f$\cos m\phi\f$.  Lists over \f$m\f$ run from \f$-l\f$ to \f$+l\f$, so \f$m\f$ is at index \f$l+m\f$.  For \f$l=1\f$ that is the order
//! \f$y,z,x\f$, and for \f$l=2\f$ it is \f$xy,\;yz,\;3z^2-r^2,\;xz,\;x^2-y^2\f$.
//!
//! \par Which function
//! | you want | call |
//! |---|---|
//! | the value of \f$Y_{lm}\f$ in one direction, \f$l\le3\f$ | \c RealYlm |
//! | the expansion, normalised, \f$l\le3\f$ | \c YlmCartesian |
//! | all \f$2l+1\f$ expansions for any \f$l\f$, not normalised | \c SphericalLMultiplet |
//! | a polynomial times \f$r^{2n}\f$ | \c MultiplyR2 |
//!
//! \anchor SolidHarmonics_usage
//! \par Usage
//! \include Math/examples/SolidHarmonics.C
export module qchem.Math.SolidHarmonics;
import std.compat;
import qchem.Types;           // rvec3_t

export namespace qchem::Math
{

//! \brief The powers of a monomial \f$x^{l_x}y^{l_y}z^{l_z}\f$, as \c Monomial{lx,ly,lz}.
//!
//! It can be the key of a \c std::map; the order is by \c n, then \c l, then \c m.
struct Monomial
{
    int n = 0;   //!< \f$l_x\f$
    int l = 0;   //!< \f$l_y\f$
    int m = 0;   //!< \f$l_z\f$

    int  operator[](int i) const {return i==0 ? n : i==1 ? l : m;}   //!< the power along axis \a i: 0, 1, 2 for x, y, z
    int& operator[](int i)       {return i==0 ? n : i==1 ? l : m;}

    bool operator==(const Monomial& p) const {return n==p.n && l==p.l && m==p.m;}
    bool operator!=(const Monomial& p) const {return !(*this==p);}
    // Lexicographic: identical to the two orders it replaced (a std::array key, and Polarization's n 64^2 + l 64 + m), so every map iterates as before.
    bool operator<(const Monomial& p) const
    {
        if (n != p.n) return n < p.n;
        if (l != p.l) return l < p.l;
        return m < p.m;
    }
};

//! Writes \c xNyLzM, a different text for each monomial: usable in a cache key.
inline std::ostream& operator<<(std::ostream& os, const Monomial& p)
{
    return os << 'x' << p.n << 'y' << p.l << 'z' << p.m;
}

//! One term \f$c\,x^{l_x}y^{l_y}z^{l_z}\f$ of an expansion.
struct CartTerm
{
    Monomial p;   //!< the powers
    double   c;   //!< the coefficient
};

//! The expansions of a set of harmonics: element \f$l+m\f$ is the list of terms of harmonic \f$m\f$.
using HarmonicC2S = std::vector<std::vector<CartTerm>>;

//! \brief The expansions of all \f$2l+1\f$ solid harmonics of any \a l, from the formula.
//!
//! \f[ \left.\begin{matrix}\mathrm{Re}\\\mathrm{Im}\end{matrix}\right\}(x+iy)^{|m|}\;\sum_k a_k\,z^{\,l-|m|-2k}\,r^{2k},
//!     \qquad a_k=\frac{(-1)^k\,(2l-2k)!}{k!\,(l-k)!\,(l-|m|-2k)!}, \f]
//! real part for \f$m\ge0\f$, imaginary part for \f$m<0\f$.  Each is \f$r^lY_{lm}\f$ times a positive number that depends on \f$l\f$ and \f$m\f$.  Throws
//! \c std::invalid_argument for \f$l<0\f$.
HarmonicC2S GenerateSolidHarmonics(int l);

//! The same set for any \a l, from a table of small integers for \f$l\le3\f$.  Its harmonics are not normalised either, and their positive factors differ from
//! those of \c GenerateSolidHarmonics.
HarmonicC2S SphericalLMultiplet(int l);

//! \brief A polynomial times a Gaussian about one centre,
//! \f[ g(\mathbf{r})=e^{-\alpha|\mathbf{r}-\mathbf{C}|^2}\sum_tc_t\,(x-C_x)^{l_x}(y-C_y)^{l_y}(z-C_z)^{l_z}. \f]
//! A basis of Gaussian functions integrates any such function in closed form.
struct CartGaussian
{
    rvec3_t center;               //!< \f$\mathbf{C}\f$
    double  alpha;                //!< \f$\alpha\f$
    std::vector<CartTerm> terms;  //!< the polynomial
};

//! The value of \f$Y_{lm}\f$ in the direction \a unit, which must have length 1.  Normalised: \f$\int|Y_{lm}|^2d\Omega=1\f$.  Throws \c std::runtime_error for
//! \f$l>3\f$ or an \f$m\f$ outside \f$-l\dots l\f$.
double RealYlm(int l, int m, const rvec3_t& unit);

//! The expansion of \f$r^lY_{lm}\f$ with the size of \c RealYlm, for \f$l\le3\f$.  Its sign is that of \c SphericalLMultiplet; an expression with
//! \f$|Y_{lm}|^2\f$ does not depend on it.  Throws \c std::runtime_error for the \a l and \a m that \c RealYlm refuses.
std::vector<CartTerm> YlmCartesian(int l, int m);

//! The polynomial \a terms multiplied by \f$r^{2n}=(x^2+y^2+z^2)^n\f$, \f$n\ge0\f$, with equal monomials added up.
std::vector<CartTerm> MultiplyR2(std::vector<CartTerm> terms, int n);

} //namespace
