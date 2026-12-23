// File: LASolver/Internal/LASolverLapack.C  Concrete eigen/SVD/Cholesky LASolver implementations.
//! \file LASolver/Internal/LASolverLapack.C
//! \brief Concrete eigen/SVD/Cholesky LASolver implementations.
//! \ingroup qcLASolver
export module qchem.LASolver.Internal.Lapack;
import std.compat;
export import qchem.LASolver;
import qchem.Blaze;

namespace qchem {

export template <class T> class LASolverEigen : public virtual LASolver<T>
{
    typedef LASolver<T> Base;
    typedef typename Base::Ud_t  Ud_t;
    typedef typename Base::UUd_t UUd_t;
public:
    LASolverEigen(double tol) : itsTruncationTolerance(tol) {}

    using LASolver<T>::SetBasisOverlap;   // the uncached-S convenience
    void       SetBasisOverlap(const OverlapSpectrum<T>& S)  override;
    size_t     GetOrthoDim()                           const override { return itsV.columns(); }
    rvec_t     Get_BS_Diagonal()                       const override { return itsD; }
    Ud_t       Solve      (const hmat_t<T>& H)         const override;
    UUd_t      SolveOrtho (const hmat_t<T>& Hprime)   const override;
    hmat_t<T>  Transform  (const hmat_t<T>& M)         const override;
    mat_t<T>   BackTransform(const mat_t<T>& Uprime)   const override;
private:
    static void Rescale (mat_t<T>& V, const rvec_t& w);
    static void Truncate(mat_t<T>& U, rvec_t& w, double tol);
    double   itsTruncationTolerance;
    mat_t<T> itsV, itsVd;
    rvec_t   itsD;
};

export template <class T> class LASolverSVD : public virtual LASolver<T>
{
    typedef LASolver<T> Base;
    typedef typename Base::Ud_t  Ud_t;
    typedef typename Base::UUd_t UUd_t;
public:
    LASolverSVD(double tol) : itsTruncationTolerance(tol) {}

    using LASolver<T>::SetBasisOverlap;   // the uncached-S convenience
    void       SetBasisOverlap(const OverlapSpectrum<T>& S)  override;
    size_t     GetOrthoDim()                           const override { return itsV.columns(); }
    rvec_t     Get_BS_Diagonal()                       const override { return itsD; }
    Ud_t       Solve      (const hmat_t<T>& H)         const override;
    UUd_t      SolveOrtho (const hmat_t<T>& Hprime)   const override;
    hmat_t<T>  Transform  (const hmat_t<T>& M)         const override;
    mat_t<T>   BackTransform(const mat_t<T>& Uprime)   const override;
private:
    static void Rescale (mat_t<T>& U, const rvec_t& s, mat_t<T>& Vt);
    static void Truncate(mat_t<T>& U, rvec_t& s, mat_t<T>& Vt, double tol);
    double   itsTruncationTolerance;
    mat_t<T> itsV, itsVd;
    rvec_t   itsD;
};

// PLAIN Cholesky: assumes S positive-definite, NEVER truncates (potrf then invert).  Pick it deliberately
// where mode-dropping is invalid (relativistic/Dirac bases -- kinetic balance).  The Auto method (below)
// falls to Eigen for a genuinely singular S; this class does not second-guess the caller.
export template <class T> class LASolverCholesky : public virtual LASolver<T>
{
    typedef LASolver<T> Base;
    typedef typename Base::Ud_t  Ud_t;
    typedef typename Base::UUd_t UUd_t;
    using umat_t = blazem::UpperMatrix<mat_t<T>>;
    using lmat_t = blazem::LowerMatrix<mat_t<T>>;
public:
    LASolverCholesky() {}

    using LASolver<T>::SetBasisOverlap;   // the uncached-S convenience
    void       SetBasisOverlap(const OverlapSpectrum<T>& S)  override;
    size_t     GetOrthoDim()                           const override { return itsV.columns(); }
    rvec_t     Get_BS_Diagonal()                       const override { return itsD; }
    Ud_t       Solve      (const hmat_t<T>& H)         const override;
    UUd_t      SolveOrtho (const hmat_t<T>& Hprime)   const override;
    hmat_t<T>  Transform  (const hmat_t<T>& M)         const override;
    mat_t<T>   BackTransform(const mat_t<T>& Uprime)   const override;
private:
    umat_t   itsV;    // U^{-1}, upper triangular
    lmat_t   itsVd;   // trans(U^{-1}), lower triangular
    rvec_t   itsD;
};

// ORTHONORMAL basis (S = I): V = I.  Stores no n×n matrix -- the two Cholesky factors of an identity S were 2 of
// the ~16 full-size matrices per spin a plane-wave run held (doc/OpenWork.md "Dense PW cost", 2026-10-25).
export template <class T> class LASolverOrthonormal : public virtual LASolver<T>
{
    typedef LASolver<T> Base;
    typedef typename Base::Ud_t  Ud_t;
    typedef typename Base::UUd_t UUd_t;
public:
    //! \a numBands > 0: return only the lowest \a numBands eigenpairs (heevx/syevx); 0 = all of them.
    explicit LASolverOrthonormal(size_t numBands=0) : itsNumBands(numBands) {}
    using LASolver<T>::SetBasisOverlap;   // the uncached-S convenience
    void       SetBasisOverlap(const OverlapSpectrum<T>& S)  override;
    size_t     GetOrthoDim()                           const override { return itsN; }
    rvec_t     Get_BS_Diagonal()                       const override { return rvec_t(itsN, 1.0); }
    Ud_t       Solve      (const hmat_t<T>& H)         const override;
    UUd_t      SolveOrtho (const hmat_t<T>& Hprime)   const override;
    hmat_t<T>  Transform  (const hmat_t<T>& M)         const override { return M; }
    mat_t<T>   BackTransform(const mat_t<T>& Uprime)   const override { return Uprime; }
private:
    void Lowest(const hmat_t<T>& H, rvec_t& d, mat_t<T>& U) const;   //!< every eigenpair, or the lowest itsNumBands
    size_t itsN=0;
    size_t itsNumBands=0;
};

//! \brief Rank-revealing PIVOTED Cholesky with a DETERMINISTIC tie rule: P^T A P = U^H U, \a A overwritten with U in its leading
//! rank x rank upper triangle (the strict lower is undefined), \a piv[k] = the ORIGINAL index at permuted position k (0-based, the
//! full permutation), returns the rank: the step at which the largest residual diagonal falls to <= \a tol (\a tol < 0: LAPACK's
//! default n eps max_j A(j,j)).  The contract of LAPACK pstrf, which this replaces for the BASIS SELECTION.
//!
//! WHY (controller ruling 2026-12-01, the NiO.C:83 [F,D] move): pstrf pivots on the largest residual, so two residuals that are
//! EQUAL up to roundoff -- symmetry-equivalent AOs, the NORMAL case once a solid is snapped onto its space group (ed77b0353) -- are
//! ordered by noise, and which AO the trim DROPS is chosen by noise: a different basis, a different [F,D].  Here residuals within
//! the roundoff band of the largest are a TIE, and the LOWEST original index wins (is kept first), so the selection is a function
//! of the overlap and the AO order alone.  The band: kTieRoundoff n eps max_j A(j,j) (absolute: a residual is a difference of
//! O(max diag) entries summed over <= n eliminations, so its roundoff is ~n eps max diag; kTieRoundoff = 64 covers the summation
//! order of a threaded or vectorised build).  A pair of genuinely different pivots that close is equally independent either way.
//! \a maxRank caps the rank (the factor stops after \a maxRank pivots even above \a tol): the COUNT mode
//! \c PivotedCholeskyDropsBelow uses, where the overlap SPECTRUM fixes how many functions go and the pivot order only which.
export template <class T> size_t PivotedCholeskyTieStable(mat_t<T>& A, std::vector<size_t>& piv, double tol,
                                                         size_t maxRank=std::numeric_limits<size_t>::max());
inline constexpr double kTieRoundoff=64.0;

// PIVOTED Cholesky (rank-revealing, LAPACK pstrf): SELECTS the m most-independent raw AO functions and DROPS
// the k redundant ones outright, so the transform V is SPARSE (zero rows on the dropped AOs).  Unlike Eigen/SVD
// (which rotate -> dense V -> same collocation cost), dropping functions makes D=V·D'·Vᵀ exactly zero on the
// dropped AOs, which the collocation's D-aware screen then skips -- the diffuse-basis cost win (doc/GPWPlan1.md
// §4a).  V is a general rectangular n×m (pivoting + truncation break AO-order triangularity), like Eigen's.
export template <class T> class LASolverCholeskyPivoted : public virtual LASolver<T>
{
    typedef LASolver<T> Base;
    typedef typename Base::Ud_t  Ud_t;
    typedef typename Base::UUd_t UUd_t;
public:
    //! A pivot FLOOR \a tol >= 0 (0 keeps every AO with a positive residual): the residual self-overlap a kept AO must exceed.
    LASolverCholeskyPivoted(double tol) : itsTruncationTolerance(tol)
    {
        if (!(tol>=0.0)) throw std::invalid_argument("LASolverCholeskyPivoted: the pivot floor must be >= 0 (the gap-detecting tol < 0 left the "
                                                     "library 2026-12-19: the policy layer states the floor)");
    }

    using LASolver<T>::SetBasisOverlap;   // the uncached-S convenience
    void       SetBasisOverlap(const OverlapSpectrum<T>& S)  override;
    size_t     GetOrthoDim()                           const override { return itsV.columns(); }
    rvec_t     Get_BS_Diagonal()                       const override { return itsD; }
    Ud_t       Solve      (const hmat_t<T>& H)         const override;
    UUd_t      SolveOrtho (const hmat_t<T>& Hprime)   const override;
    hmat_t<T>  Transform  (const hmat_t<T>& M)         const override;
    mat_t<T>   BackTransform(const mat_t<T>& Uprime)   const override;
private:
    double   itsTruncationTolerance;
    mat_t<T> itsV, itsVd;    // n×m selection+orthonormaliser (sparse: nonzero only on the m kept AO rows)
    rvec_t   itsD;           // the kept pivots' Cholesky diagonal (diagnostic)
};

// AUTO (the default; user rulings 2026-12-19, "per block", "redefine Auto", "2. (A) Eigen"): n_drop = the overlap eigenvalues below the
// STATED floor lambda_min (the policy layer's: the library derives none); n_drop = 0 -> plain Cholesky, else Eigen (canonical) at lambda_min,
// which drops exactly those n_drop directions.  Holds whichever it chose and delegates every operation to it.
export template <class T> class LASolverAuto : public virtual LASolver<T>
{
    typedef LASolver<T> Base;
    typedef typename Base::Ud_t  Ud_t;
    typedef typename Base::UUd_t UUd_t;
public:
    //! \a lambdaMin >= 0: the floor the overlap spectrum is counted against (0: nothing drops, plain Cholesky).  THROWS on < 0.
    explicit LASolverAuto(double lambdaMin) : itsLambdaMin(lambdaMin)
    {
        if (!(lambdaMin>=0.0)) throw std::invalid_argument("LASolverAuto: lambda_min must be >= 0 (the policy layer states it; the library's "
                                                           "gap detection was removed 2026-12-19)");
    }

    using LASolver<T>::SetBasisOverlap;   // the uncached-S convenience
    void       SetBasisOverlap(const OverlapSpectrum<T>& S)  override;
    size_t     GetOrthoDim()                           const override { return itsImpl->GetOrthoDim(); }
    rvec_t     Get_BS_Diagonal()                       const override { return itsImpl->Get_BS_Diagonal(); }
    Ud_t       Solve      (const hmat_t<T>& H)         const override { return itsImpl->Solve(H); }
    UUd_t      SolveOrtho (const hmat_t<T>& Hprime)   const override { return itsImpl->SolveOrtho(Hprime); }
    hmat_t<T>  Transform  (const hmat_t<T>& M)         const override { return itsImpl->Transform(M); }
    mat_t<T>   BackTransform(const mat_t<T>& Uprime)   const override { return itsImpl->BackTransform(Uprime); }
private:
    double                       itsLambdaMin;
    std::unique_ptr<LASolver<T>> itsImpl;   // Cholesky, or Eigen at lambda_min, chosen in SetBasisOverlap
};

} // namespace qchem