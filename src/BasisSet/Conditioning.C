// File: BasisSet/Conditioning.C  The basis conditioning report: one explicit phase, the same on every facade that has an
//! \file BasisSet/Conditioning.C
//! \brief The basis conditioning report: one explicit phase, the same on every facade that has an overlap (atom, molecule, Gaussian solid;
//! plane waves are orthonormal).
//! \ingroup qcBasisSet
// overlap (atom, molecule, Gaussian solid; plane waves are orthonormal).  doc/Pins.md pin 7.
export module qchem.BasisSet.Conditioning;
import std.compat;
import qchem.BasisSet;

export namespace qchem::BasisSet
{

//! \brief Report how conditioned \a bs is, block by block, and judge the whole: \c perIrrep and \c removed rows and a
//! \c conditioning summary one level into the caller's context (its \c basis section), plus ONE \c [basis trim] line, printed
//! whether or not a run report is open.  Reads the analytic S only, so a facade can run it before any grid exists.  Edits
//! nothing.  S does not depend on spin, so there is one row per block.
//! \return the redundant-function count: the AOs a pivoted Cholesky drops under the overlap eigenvalue floor \a dropFloor (the policy
//! layer's, OrthoDropFloor: the precision floor unless the run states one; 0 == well conditioned).
template <class T> size_t ReportConditioning(const tBasisSet<T>& bs, double dropFloor);

//! \brief The smallest eigenvalue of S over every block of \a bs: how strongly the orthonormal frame amplifies an error in a
//! matrix element (\f$\delta H' \lesssim \delta H/\lambda_{\min}\f$).  The solid facade's restart rule for a pilot run whose
//! first iterate was refused reads it (\c SolidCalculation::Converge: the start raster's alias must not exceed it).
template <class T> double MinOverlapEigenvalue(const tBasisSet<T>& bs);

//! \brief The RIGOROUS roundoff floor of an overlap eigenvalue: \f$n\,\epsilon_{\rm mach}\,\lambda_{\max}\f$ for an \f$n\times n\f$ block.
//! A backward-stable Hermitian eigensolver returns the exact eigenvalues of \f$S+E\f$ with \f$\|E\|_2 \lesssim n\,\epsilon\,\|S\|_2\f$
//! (Weyl: each eigenvalue moves by at most \f$\|E\|_2\f$), and LAPACK's \c potrf meets a non-positive pivot once \f$\lambda_{\min}\f$ is
//! below the same order (Demmel, Applied Numerical Linear Algebra §2.7.3).  So an eigenvalue at or under this floor cannot be told from
//! zero, and a plain Cholesky of S may fail on it.  No calibration: the bound is used as derived.
inline double RoundoffEigenvalueFloor(size_t n, double lambdaMax)
{
    return double(n)*std::numeric_limits<double>::epsilon()*lambdaMax;
}

//! One block whose S is NUMERICALLY SINGULAR: its smallest eigenvalue is at or under \c RoundoffEigenvalueFloor.
struct SingularOverlap
{
    std::string at;          //!< the block's irrep label (a k-point on a solid)
    size_t      n=0;         //!< its function count
    double      lambdaMin=0; //!< its smallest eigenvalue (negative when roundoff made S indefinite)
    double      lambdaMax=0; //!< its largest
    double      floor=0;     //!< RoundoffEigenvalueFloor(n, lambdaMax)
};

//! \brief The block of \a bs furthest under its roundoff floor (smallest \f$\lambda_{\min}/\text{floor}\f$), or nothing when every S is
//! numerically positive-definite.  What a client consumes: whether an ortho that never drops a direction can factor this basis at all.
template <class T> std::optional<SingularOverlap> NumericallySingularOverlap(const tBasisSet<T>& bs);

} // namespace qchem::BasisSet
