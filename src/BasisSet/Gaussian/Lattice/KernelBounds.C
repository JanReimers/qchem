// File: BasisSet/Gaussian/Lattice/KernelBounds.C  How far the images of a lattice sum reach: a rigorous bound on each integral, as a function of distance.

//! \brief qchem.BasisSet.Gaussian.Lattice.KernelBounds: how far the images of a lattice sum reach, from a rigorous bound on its integrals.
//! \ingroup qcGaussian_BS
//!
//! \par Usage
//! \include BasisSet/Gaussian/examples/KernelBounds.C
export module qchem.BasisSet.Gaussian.Lattice.KernelBounds;
import std.compat;
export import qchem.BasisSet.Gaussian.FunctionList;
export import qchem.BasisSet.Gaussian.Lattice.GPWTolerances;   // SeriesKernel, DroppedSeries
import qchem.Math.SolidHarmonics;   // CartGaussian
import qchem.Parallel;   // LazyLock
import qchem.Structure;
import qchem.UnitCell;

export namespace qchem::BasisSet::Gaussian
{
//! \brief One Cartesian axis of the overlap's bound.  With A and B at most \a r apart along it, p = a + b and \f$\mu=ab/p\f$,
//! \f[ \Big|\int x_A^l x_B^m e^{-ax_A^2-bx_B^2}dx\Big| \le e^{-\mu D^2} I_{lm}(r),\qquad
//!     I_{lm}(r)=\sum_{s\le l,\,t\le m}\binom ls\binom mt\Big(\frac{br}p\Big)^{l-s}\Big(\frac{ar}p\Big)^{m-t}M_{s+t}(p),\quad
//!     M_k(p)=\int|u|^ke^{-pu^2}du, \f]
//! where D is the separation along the axis.  Returns \f$I_{lm}(r)\f$, and 0 when l or m is negative.
double AxisBound(int l, int m, double a, double b, double r);
//! The distance past which \a f is below \a eps.  \a f must decrease past \a rStar, which is what is returned when f(rStar) < eps already.
double ReachOf(const std::function<double(double)>& f, double rStar, double eps);
//! Past it \f$|\langle g|h(\cdot-\mathbf R)\rangle|\f$ is below \a eps.
double ReachOf(const Math::CartGaussian& g, const Math::CartGaussian& h, double eps);
//! \f$(ab\,|AB|^2+ac\,|AC|^2+bc\,|BC|^2)/(a+b+c)\f$: the product of three s Gaussians is no larger than \f$e^{-\text{this}}\f$.
double ThreeGaussianExponent(double a, const rvec3_t& A, double b, const rvec3_t& B, double c, const rvec3_t& C);

//! \brief THE BOUNDS ON THE ONE-ELECTRON INTEGRALS of one list of Cartesian functions, norms included, and the reaches that follow from them.
//!
//! A lattice sum is cut by magnitude only (doc/Pins.md pin 1): an image is left out when a bound on the integral itself is below
//! \f$\varepsilon\f$.  The Gaussian product's prefactor \f$e^{-\mu d^2}\f$ alone is not such a bound, because an overlap of l > 0 functions and a
//! kinetic energy also carry a polynomial in d.  The bounds here are:
//!   - overlap: \f$e^{-\mu d^2}\prod_cI_c\f$ over the axes c (\c AxisBound);
//!   - kinetic, \f$\langle\nabla a|\nabla b\rangle\f$ without the factor 1/2: \f$e^{-\mu d^2}\sum_cJ_c\prod_{c'\ne c}I_{c'}\f$, where
//!     \f$J_{lm}=lm\,I_{l-1,m-1}+2am\,I_{l+1,m-1}+2bl\,I_{l-1,m+1}+4ab\,I_{l+1,m+1}\f$, from
//!     \f$|\partial_x(x^le^{-ax^2})|\le(l|x|^{l-1}+2a|x|^{l+1})e^{-ax^2}\f$.
//!
//! Each is summed over the primitives with \f$|c_pc_q|\f$.  A bound depends on the distance alone, and past
//! \f$\sqrt{(l_a+l_b+2)/2\mu}\f$ every primitive's term decreases, so the distance where it falls below \f$\varepsilon\f$ is found by bisection.
//!
//! \a a and \a b number contractions.  THROWS on a list that is not Cartesian.  Safe to share between threads.
class KernelBounds
{
public:
    explicit KernelBounds(const FunctionList& functions);

    //! Bounds on |integral| for every function of \a a with every function of \a b, row by row, when their centres are \a r apart.
    void   Block(SeriesKernel K, size_t a, size_t b, double r, std::vector<double>& out) const;
    //! Past it every integral of the two contractions is below \a eps.  Kept for each pair of contraction types, so a repeat costs a lookup.
    double Reach(SeriesKernel K, size_t a, size_t b, double eps) const;
    //! Past it the Gaussian product's prefactor is below \a eps: NOT a bound on an integral.  The nuclear attraction uses it, for want of a
    //! bound of its own.
    double PrefactorReach(size_t a, size_t b, double eps) const;
    //! Past it every integral of contraction \a a with an image of \a g is below \a eps.  Kept, as above.
    double Reach(size_t a, const Math::CartGaussian& g, double eps) const;
    double MinExponent(size_t a) const;   //!< of the contraction's primitives

    //! One image of one atom's Gaussian.
    struct FieldImage { Math::CartGaussian g; size_t site; };
    //! \brief A field of Gaussians, \a ofZ(Z) on every atom of \a atoms and on its images in \a cell: every one near enough to a function of this list,
    //! in the home cell, to matter in a product of two functions.  By \c PrefactorReach's kind of bound.  A null \a cell: the atoms alone.
    std::vector<FieldImage> FieldImages(const Structure& atoms, const std::function<Math::CartGaussian(int Z)>& ofZ, const UnitCell* cell, double eps) const;
    //! \brief RIGOROUS: the summed bound of the images that the \a K series leaves out at \a eps (the derivation is at \c DroppedSeries).
    //!
    //! The bound falls monotonically past the reach, so the images left out are counted in radial bins and each bin is charged at its inner
    //! edge.  That is still an upper bound, at most \f$e^{0.2}\f$ loose, and one table for each pair of contraction types serves every pair of sites.
    DroppedSeries Dropped(SeriesKernel K, const UnitCell& cell, double eps) const;
private:
    using Key=std::vector<double>;   //!< numbers that say what a contraction, or a pair of them, is: never where it sits
    Key    TypeOf(size_t a) const;
    double DecreasesPast(size_t a, size_t b) const;

    FunctionList                 itsFunctions;
    mutable std::map<Key,double> itsReaches;   //!< by (kernel or a Gaussian, eps, the types)
    qchem::LazyLock              itsLock;
};
} // namespace qchem::BasisSet::Gaussian
