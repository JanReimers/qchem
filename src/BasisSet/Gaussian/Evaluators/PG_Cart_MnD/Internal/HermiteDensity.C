// File: BasisSet/Gaussian/Evaluators/PG_Cart_MnD/Internal/HermiteDensity.C  A density in Hermite Gaussians, and its exact self-repulsion.
//! \file BasisSet/Gaussian/Evaluators/PG_Cart_MnD/Internal/HermiteDensity.C
//! \brief A density in Hermite Gaussians, and its exact self-repulsion.
//! \ingroup qcGaussian_BS
export module qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Internal.HermiteDensity;
import std.compat;
import qchem.BasisSet.HartreeExpansion;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;
import qchem.Types;

export namespace qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD
{

//! \brief THE DENSITY IN HERMITE GAUSSIANS (McMurchie and Davidson 1978, eq. 2.17; the density-first order of the "J engine", White and
//! Head-Gordon 1996).  A primitive pair is one Gaussian of exponent \f$p=a+b\f$ at \f$\mathbf P=(a\mathbf A+b\mathbf B)/p\f$ times a polynomial, so
//! \f[ \rho=\sum_\mu\sum_{tuv}h^\mu_{tuv}\,\partial_{P_x}^t\partial_{P_y}^u\partial_{P_z}^v\,e^{-p_\mu|\mathbf r-\mathbf P_\mu|^2},\qquad
//!     h=\sum_{ij}D_{ij}\,c_ic_j\,E^{ij}_{tuv}\ (\mathrm{linear\ in\ }D). \f]
//! Primitive pairs of one exponent and one centre are ONE distribution \f$\mu\f$ (every l product of a contraction pair, both orders), which is what
//! makes the sum short.  Then, D already contracted, one Hermite-Coulomb table serves a whole pair of distributions:
//! \f[ (\mu|\nu)=\frac{2\pi^{5/2}}{pq\sqrt{p+q}}\sum_{tuv}\sum_{t'u'v'}h^\mu_{tuv}(-1)^{t'+u'+v'}h^\nu_{t'u'v'}\,R_{t+t',u+u',v+v'}. \f]
class HermiteDensity : public virtual HartreeExpansion<double>
{
public:
    //! One LMultiplet of the basis: functions \a begin .. \a end on one radial, function f = Σ_c S[(f-begin)*cart.size()+c] cart[c] times the radial
    //! (the norm folded into S; Cartesian: diagonal).  The radial is copied from, not kept.
    struct Functions
    {
        size_t begin=0, end=0;
        const GaussianRF* radial=nullptr;
        std::vector<Polarization> cart;
        std::vector<double>       S;
    };
    //! The highest orbital l the fixed tables hold.  A block above it says so in \c CanExpandHartree; the constructor throws.
    static constexpr int MaxL=4;
    explicit HermiteDensity(const std::vector<Functions>& basis);

    size_t     size() const override {return itsSize;}
    rvec_t     Expand(const hmat_t<double>& D) const override;
    //! Pairs of distributions in falling order of \f$q_\mu=\sqrt{(\mu|\mu)}\f$; \f$|(\mu|\nu)|\le q_\mu q_\nu\f$ (Schwarz), and the pairs with
    //! \f$q_\mu q_\nu\f$ below a level are left out, the level the largest whose left-out bounds SUM to at most \a tolerance.  Threaded over
    //! \f$\mu\f$ and summed in order: bit-identical at any thread count.
    SelfEnergy SelfRepulsion(const rvec_t& h, double tolerance) const override;

private:
    struct Contraction    //!< a \c Functions with its radial's numbers
    {
        size_t begin, end; int l; rvec3_t R; rvec_t a, c;
        std::vector<Polarization> cart; std::vector<double> S;
    };
    struct Distribution {double p; rvec3_t P; int L; size_t at;};   //!< its coefficients: h[at .. at + (L+1)(L+2)(L+3)/6)
    struct PrimitivePair {unsigned i, j, mu; double w;};   //!< primitives i, j of a Contraction pair, their distribution, c_i c_j exp(-ab/p R²)
    struct ContractionPair {unsigned A, B; std::vector<PrimitivePair> prims;};
    std::vector<Contraction>     itsBasis;
    std::vector<ContractionPair> itsPairs;    //!< A >= B
    std::vector<Distribution>    itsDist;
    size_t itsFunctions=0, itsSize=0;
};

} //namespace
