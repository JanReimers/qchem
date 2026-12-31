// File: LASolver/Davidson.C  The lowest eigenpairs of a matrix-free Hermitian operator (Davidson-Liu), a general solver.
//! \file LASolver/Davidson.C
//! \brief The lowest eigenpairs of a matrix-free Hermitian operator (Davidson-Liu), a general solver.
//! \ingroup qcLASolver
//
// WHY.  A converged SCF point is checked to be a MINIMUM by the sign of the orbital Hessian's lowest eigenvalue
// (doc/MinimumCheckPlan.md M1; user 2026-12-20: "We will need a Davidson eigen solver for other applications as well.").  So
// this seam is GENERAL, like GMRES beside it: it knows no electronic-structure vocabulary, only a LinearOperator<T> (Krylov's
// face, reused) on a flat vector with the Euclidean inner product, and an optional diagonal for the preconditioner.
//
// THE METHOD (Davidson 1975; Liu's block form).  A subspace V (orthonormal columns) and W = AV.  Rayleigh-Ritz on the
// projected matrix G = V†W gives Ritz pairs (θ, x = Vy); each unconverged root's residual r = Ax - θx is preconditioned,
// t_i = r_i / (θ - d_i), orthogonalised against V and appended.  A subspace past maxSubspace restarts on the current Ritz
// vectors.  Real-symmetric for T = double, Hermitian for T = dcmplx.
//
// WHAT A RESULT PROVES (the bounds the Sign stop uses).
//  - Courant-Fischer: the lowest Ritz value θ_1 of ANY subspace is >= λ_min.  So θ_1 < 0 PROVES a negative eigenvalue, at
//    any iteration, with no convergence at all (Sign::Negative is rigorous).
//  - For a unit Ritz vector, some eigenvalue lies in [θ - ‖r‖, θ + ‖r‖].  θ_1 - ‖r_1‖ > margin proves THAT eigenvalue
//    positive, not that it is the lowest: Davidson, like every Krylov method, can miss an eigenvector orthogonal to
//    everything it has seen.  Sign::Positive is therefore a CONVERGENCE judgement, not a bound, and it is given only once the
//    lowest root has CONVERGED (‖r_1‖ <= tol): a one-vector subspace at the smallest diagonal already satisfies the inclusion
//    test, and is no evidence at all.  So the Sign stop saves work on a saddle (it can stop at the first negative Ritz value);
//    a minimum costs the convergence of the lowest root to tol (only that root, not all nRoots).  On the WHOLE space nothing can be
//    missed, so there the inclusion test alone proves Positive, whatever the residual floors at.  The caller's start vectors
//    (the smallest diagonal entries by default, which the preconditioner also favours) are what covers a missed direction.
//
// A NON-HERMITIAN OPERATOR FLOORS THE RESIDUAL.  The residual is measured with the true A, so it cannot fall below about the
// asymmetry: a solve that stalls there says so through the asymmetry reading, and fails as an Outcome at maxIter.
//
// THE ASYMMETRY READING.  The operator is TRUSTED to be Hermitian, and G is symmetrised before the Ritz step.  What was
// thrown away is reported: ‖(G - G†)/2‖_F on the final subspace.  A response kernel that is not the derivative of its Fock
// (doc/Pins.md pin 32a) shows up there, so a caller can say its verdict is unreliable instead of trusting it.
//
// A NON-CONVERGED SOLVE IS A VALUE, NEVER A NUMBER (as GMRES): a failure returns an Outcome carrying the residual reached.
export module qchem.LASolver.Davidson;
import std;
export import qchem.Types;
export import qchem.Outcome;
export import qchem.LASolver.Krylov;   // LinearOperator<T>: the one matrix-free face

export namespace qchem
{

//! One Davidson step as an observer sees it (the KrylovParams idiom: the caller owns the printing).
struct DavidsonStep
{
    size_t iteration=0;      //!< operator applications so far
    size_t subspace=0;       //!< the subspace dimension
    double lowest=0.0;       //!< the lowest Ritz value θ_1
    double residual=0.0;     //!< the largest residual norm over the roots asked for
};

struct DavidsonParams
{
    //! What ends a successful solve.
    enum class Stop
    {
        Converged,   //!< every root asked for has ‖Ax - θx‖ <= tol
        Sign         //!< the SIGN of λ_min is settled (see the file comment): θ_1 < -signMargin at any step, or the lowest root converged with θ_1 - ‖r_1‖ > signMargin
    };
    size_t nRoots     =1;      //!< the lowest nRoots eigenpairs
    double tol        =1e-8;   //!< residual norm ‖Ax - θx‖ for a unit x (absolute: the operator's own units)
    size_t maxIter    =200;    //!< operator applications allowed, over all restarts
    size_t maxSubspace=40;     //!< restart on the Ritz vectors past this dimension (>= 2 nRoots)
    Stop   stop       =Stop::Converged;
    double signMargin =0.0;    //!< Stop::Sign: |λ| below this is not told from zero (the caller derives it from its own accuracy)
    //! Stop::Sign with a signMargin > 0 and a lowest root CONVERGED to tol whose sign is still Undecided: the solve goes on to
    //! ‖r_1‖ <= signMargin, so that "zero to within the margin" is a statement about the eigenvalue and not about a loose residual
    //! (\c DavidsonSolution::zeroToMargin).  Where maxIter or a stagnation ends it first, the solve still succeeds, Undecided.
    //! Stop::Sign, once the sign is Negative: go on, in the same subspace, until ‖r_1‖ <= negativeResolution |θ_1|, so that the VECTOR is
    //! usable as well as the sign.  The sign cannot change on the way (θ_1 only falls as the subspace grows).  Infinite (the default): stop at
    //! the first negative θ_1.  When maxIter or a stagnation ends it first, the solve still SUCCEEDS with the sign it proved: the caller
    //! reads the residual to see how good the vector is.
    double negativeResolution=std::numeric_limits<double>::infinity();
    std::function<void(const DavidsonStep&)> observer = nullptr;
};

template <class T> struct DavidsonSolution
{
    enum class Sign
    {
        Negative,    //!< θ_1 < -signMargin: a negative eigenvalue PROVEN (Courant-Fischer)
        Positive,    //!< the lowest root CONVERGED (‖r_1‖ <= tol) and θ_1 - ‖r_1‖ > signMargin (a convergence judgement); on the whole space the bound alone, proven
        Undecided    //!< neither: |λ_min| is within the margin (or the residual) of zero
    };
    rvec_t                values;            //!< the lowest Ritz values, ascending (nRoots of them)
    std::vector<vec_t<T>> vectors;           //!< their unit Ritz vectors
    rvec_t                residuals;         //!< ‖Ax - θx‖ per root
    size_t                iterations=0;      //!< operator applications spent
    size_t                signIterations=0;  //!< the applications spent when \c sign was settled (0: it never was)
    double                asymmetry=0.0;     //!< ‖(G - G†)/2‖_F on the final subspace: how far A was from Hermitian there
    Sign                  sign=Sign::Undecided;
    //! Undecided, and ‖r_1‖ <= signMargin with θ_1 in [-signMargin, 2 signMargin]: some eigenvalue lies within 3 signMargin of zero, resolved.
    bool                  zeroToMargin=false;
};

//! WHY a solve did not finish.  It carries the residual reached, so the caller can report how far off it was.
struct DavidsonFailure
{
    double      residual=0.0;     //!< +inf when a Ritz value or a residual was not finite
    size_t      iterations=0;
    std::string detail;
};

//! \brief The lowest \a p.nRoots eigenpairs of the Hermitian operator \a A (Davidson-Liu, diagonal preconditioner).
//! \a diagonal: A's diagonal (or an approximation of it), the preconditioner; null = none (plain Lanczos-like residual
//! expansion).  \a start: start vectors (need not be orthonormal); empty = the unit vectors at the smallest \a diagonal
//! entries (the first ones without a diagonal).  FAILS when \a p.maxIter applications do not finish, the subspace stagnates,
//! or a number goes non-finite -- never returns an unfinished root.  Instantiated for double and dcmplx.
template <class T> Outcome<DavidsonSolution<T>,DavidsonFailure>
SolveDavidson(const LinearOperator<T>& A, const rvec_t* diagonal, const std::vector<vec_t<T>>& start, const DavidsonParams& p);

} // namespace
