// File: BasisSet/CoulombMetricSolver.C  The solve G c = p of a Coulomb fit, never through an explicit inverse.
//
// The errors quoted below were measured on generated fit sets: doc/Records/GeneratedFitBasis.md §5b.

//! \brief qchem.BasisSet.CoulombMetricSolver: the solve \f$Gc=p\f$ of a Coulomb fit, and what a metric that cannot be solved throws.
//! \ingroup qcBasisSet
//!
//! \anchor CoulombMetricSolver_usage
//! \par Usage
//! \include BasisSet/examples/CoulombMetricSolver.C
//!
//! \par Why not an inverse
//! On generated fit sets \f$c=G^{-1}p\f$ with a formed \f$G^{-1}\f$ is off by 1e-7 to 8e-3 in the Coulomb norm, whichever routine forms it, and the
//! Fock matrix is first order in that error; two triangular solves with the Cholesky factor are off by 5e-9 at worst.  Dunlap's robust energy
//! is second order in it: 2e-10 Ha at tau 1e-6, 3e-5 Ha on the worst set (TeF6 all-electron, tau 1e-7).
export module qchem.BasisSet.CoulombMetricSolver;
import std.compat;
export import qchem.Types;
import qchem.Outcome;

export namespace qchem::BasisSet
{

//! \brief A fit basis whose Coulomb metric is not positive definite in double precision: its functions are linearly dependent, so the fit has no
//! unique answer.  Reached by a user's structure or basis, so the facades turn it into a refusal (policy CoulombFitMetric).
class CoulombMetricNotPositive : public std::runtime_error
{
public:
    using std::runtime_error::runtime_error;
};

//! \brief A Coulomb metric, factored once.  ONE of two realizations, chosen by the producer: the Cholesky factor, or the kept modes of a truncated
//! metric.
//!
//! \ref CoulombMetricSolver_usage "Sample"
class CoulombMetricSolver
{
public:
    //! \f$G=LL^T\f$.  Fails, saying where, when a pivot is not above the factorization's own roundoff \f$n\,\epsilon\,G_{kk}\f$ (or is a NaN).
    static Outcome<CoulombMetricSolver,std::string> Cholesky(const rsmat_t& G);
    //! \brief \f$G\f$ on the span of the modes the caller kept: \a X = \f$V_kw_k^{-1/2}\f$, one column per mode, so \f$c=X(X^Tp)\f$.
    //! \snippet BasisSet/examples/CoulombMetricSolver.C modes
    static CoulombMetricSolver KeptModes(rmat_t X);

    rvec_t Solve(const rvec_t& p) const;   //!< THROWS on a \a p of the wrong length
    double Bytes() const {return double(itsL.rows()*itsL.columns()+itsX.rows()*itsX.columns())*sizeof(double);}
private:
    CoulombMetricSolver()=default;
    rmat_t itsL;   //!< lower triangle, or empty
    rmat_t itsX;   //!< n x kept, or empty
};

} //namespace
