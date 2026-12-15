// File: LASolver/LASolver.C  Linear algebra for Lowden orthogonalization and eigen solutions.
export module qchem.LASolver;
import std.compat;
export import qchem.Types;
export import qchem.LASolver.OverlapSpectrum;   // OverlapSpectrum: S and its eigendecomposition, built once (user ruling Q6 2026-12-13)

export namespace qchem
{
    //! Orthogonalisation method for the generalised eigenproblem H C = e S C.
    //!  - \c Auto (the DEFAULT): eigen-analyse S; if it has a droppable near-null mode (a clean spectral
    //!        gap, or modes below the absolute singularity floor) fall to canonical \c Eigen ortho with an
    //!        AUTO gap-detection tolerance; otherwise use \c Cholesky.  The user chooses nothing.
    //!  - \c Cholesky: PLAIN Cholesky, assumes S positive-definite, NEVER truncates.  Pick this deliberately
    //!        when mode-dropping is invalid -- e.g. RELATIVISTIC (Dirac) bases, where the overlap null space
    //!        is tied to kinetic balance and canonical truncation causes variational collapse.
    //!  - \c Eigen / \c SVD: canonical ortho; a truncation tolerance <0 means AUTO (gap detection), =0 keeps
    //!        all modes, >0 is an explicit absolute eigenvalue floor.
    //!  - \c CholeskyPivoted: rank-revealing PIVOTED Cholesky (LAPACK pstrf).  Unlike canonical Eigen/SVD,
    //!        which ROTATE (drop a dense near-null COMBINATION, keeping content on all n AOs), this SELECTS:
    //!        it keeps the m most-independent raw AO functions and DROPS the k redundant ones outright.  The
    //!        transform V is then SPARSE (zero rows on the dropped AOs), so the density D=V·D'·Vᵀ is exactly
    //!        zero on those functions -- and the collocation's D-aware screen skips them for free (the point:
    //!        a rotation gives the SAME ρ hence the SAME collocation cost; only DROPPING functions cheapens it,
    //!        the diffuse-basis "just works" path -- doc/GPWPlan1.md §4a).  Lossless exactly in the near-null
    //!        regime (a dropped AO is ~reproducible by the kept ones); slightly lossier than Eigen for MARGINAL
    //!        modes.  Tolerance: <0 = LAPACK default (n·eps·max diag), >0 = explicit absolute pivot floor.
    //!  - \c Orthonormal: the basis IS orthonormal (S = I, e.g. plane waves): V = I, so nothing is stored and
    //!        Transform/BackTransform are the identity.  SetBasisOverlap THROWS unless S is the identity -- it is
    //!        a statement about the basis, chosen by whoever knows the family, never a guess from S.
    enum Ortho {Cholesky, Eigen, SVD, Auto, CholeskyPivoted, Orthonormal};

    //! \brief BASIS-NEUTRAL linear-dependence detector: which basis functions are redundant in overlap S.
    //! Eigen-analyses S to find the near-null/physical spectral GAP -> the exact COUNT k of redundant
    //! dimensions (the "block", defined by the overlap numbers alone -- not by LMultiplets/polarization); then a
    //! rank-revealing pivoted Cholesky gives the ORDERING, and the k LEAST-independent functions are returned
    //! (ascending original indices).  Empty when S is well-conditioned (no gap).  Pure LA -- no basis-type
    //! knowledge; the vetting driver feeds these indices to IrrepBasisSet::Prune (doc/GPWPlan1.md §4a).
    template <class T> std::vector<size_t> PivotedCholeskyDrops(const hmat_t<T>& S);
    //! \brief The SAME detector at an EXPLICIT pivot floor \a tol: exactly the AOs \c Ortho::CholeskyPivoted
    //! would drop at that \c orthoTol (the residual self-overlap falls below \a tol), ascending.  What the
    //! VET-STAGE trim (doc/Pins.md pin 22) iterates on, so that after it the ortho step has nothing left to
    //! drop -- the ortho path's "shut up and work" half.
    template <class T> std::vector<size_t> PivotedCholeskyDrops(const hmat_t<T>& S, double tol);
    //! The gap-detecting detector above, reading S's spectrum from \a S instead of diagonalising it again (BasisSet stage 3b, user ruling
    //! Q6 2026-12-13).  Same answer: the one-argument form is this one on a spectrum of its own.
    template <class T> std::vector<size_t> PivotedCholeskyDrops(const OverlapSpectrum<T>& S);
}

//#################################################################################
//
//  The goal here is to provide solutions to the generalized eigen problem:
//
//                H*C = e*S*C
//
//  Where H is the Hamiltonian matrix, C is a matrix of eigen vectors, e is a diagonal matrix
//  of eigen values, S is the orbital basis overlap matrix.  S is fixed with a call to SetBasisOverlap
//  And C and e are then calculated for various matrices H.  We need to find a decomposition
//  of S such that the general eigen problem is reduced to a normal eigen problem:
//
//                  H'*C'=e*C'
//
//  There are numerous ways of doing this: Eigen, SVD or Cholesky decomposition of S. These can
//  be selected using the enum qchem::Ortho.  This interface is hard coded to use blaze matrix
//  classes.  Under the hood blaze uses the Lapack and Blas libraries for linear algebra operations.
//
//  hmat_t<double> = blaze::SymmetricMatrix, hmat_t<dcmplx> = blaze::HermitianMatrix.
//

export template <class T> class LASolver
{
public:
    virtual ~LASolver() {};

    typedef std::tuple<mat_t<T>         ,rvec_t> Ud_t;
    typedef std::tuple<mat_t<T>,mat_t<T>,rvec_t> UUd_t; //U,U',E  where U' has not been back transformed, U=V*Uprime.

    //! \a numBands > 0: keep only the lowest \a numBands eigenpairs (QE's nbnd) -- a partial eigensolve; only
    //! \c Ortho::Orthonormal implements it today, any other ortho THROWS on it.  0 = every eigenpair.
    static  LASolver* Factory(qchem::Ortho ortho, double TruncationTolerance=0.0, size_t numBands=0);

    //! Factor S=U*Ud then invert U, V=U^-1  and store V and Vd.  \a S carries the overlap AND its eigendecomposition, built once on
    //! the first ask: a solver that needs the spectrum (Eigen, Auto, the auto-tolerance pivoted Cholesky) reads it instead of
    //! diagonalising S again; one that does not (Cholesky, Orthonormal) never builds it.  The basis caches one per block
    //! (\c tBasisSet::GetOverlapSpectrum), the PURE part only; the orthoTol-trimmed transform stays here, with its tolerance (user
    //! ruling Q6 2026-12-13, "I agree with your recommendations for Q{4,5,6}", on the BasisSet design note §2b).
    virtual void       SetBasisOverlap(const qchem::OverlapSpectrum<T>& S)=0;
    //! An overlap with no cached spectrum: a copy of \a S in a spectrum of its own.  CLIENTS: the frames rebuilt from a SAVED state's S
    //! (SolidCalculation::Adopt, the grid audit), the band-structure demo and the unit tests -- an S no basis caches.
    void               SetBasisOverlap(const hmat_t<T>& S) {SetBasisOverlap(qchem::OverlapSpectrum<T>(qchem::ReadOnly<hmat_t<T>>(hmat_t<T>(S))));}
    //! The ORTHONORMAL-basis dimension m = columns of V.  m = n for Cholesky and for an untruncated
    //! Eigen/SVD; m = n-k after a canonical-ortho truncation drops k near-null overlap modes.  Callers
    //! that allocate the orthonormal-basis density D' (n rows in the AO basis, m in the ortho basis)
    //! MUST size it to m, not n -- otherwise a rectangular V throws a size mismatch (the periodic
    //! diffuse-basis path; doc/GPWPlan.md §1).  Valid only after SetBasisOverlap.
    virtual size_t     GetOrthoDim() const=0;
    virtual rvec_t     Get_BS_Diagonal() const=0;
    virtual Ud_t       Solve(const hmat_t<T>& H) const=0;       //! H' = Vd*H*V, eigen-solve, back-transform.
    //! returns U,U',E  where U' has not been back transformed, U=V*Uprime.
    virtual UUd_t      SolveOrtho(const hmat_t<T>& Hprime) const=0; //! Hprime = Vd * H * V
    virtual hmat_t<T>  Transform(const hmat_t<T>& M) const=0;  //! M' = Vd * M * V
    //! Back-transform orthonormal-basis coefficients to the AO basis: U = V * Uprime.
    virtual mat_t<T>   BackTransform(const mat_t<T>& Uprime) const=0;
};
