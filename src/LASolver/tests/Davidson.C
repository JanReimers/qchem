// File: LASolver/tests/Davidson.C  Unit tests for the matrix-free Davidson eigensolver (doc/MinimumCheckPlan.md M1).
//
// The operators are dense Hermitian matrices wrapped in the LinearOperator face, so every answer is checked against the
// dense eigensolver.  Both scalars: a molecule's orbital Hessian is real, a k-point block's is complex Hermitian.
#include <gtest/gtest.h>
#include <complex>
#include <random>
import qchem.LASolver.Davidson;
import qchem.Blaze;
using namespace qchem;

namespace {

template <class T> class DenseOperator : public LinearOperator<T>
{
public:
    explicit DenseOperator(mat_t<T> A) : itsA(std::move(A)) {}
    virtual size_t   Dimension() const override {return itsA.rows();}
    virtual vec_t<T> Apply(const vec_t<T>& x, double) const override {itsCalls++; return itsA*x;}
    mutable size_t itsCalls=0;
private:
    mat_t<T> itsA;
};

template <class T> T Random(std::mt19937& g)
{
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    if constexpr (std::is_floating_point_v<T>) return u(g);
    else return T(u(g), u(g));
}
template <class T> T Cj(const T& x) {if constexpr (std::is_floating_point_v<T>) return x; else return std::conj(x);}

//! A Hermitian test matrix shaped like an orbital Hessian: a spread diagonal (the gaps, from \a lo up) plus a weaker
//! Hermitian coupling of size \a c.  The coupling can push the lowest eigenvalue below zero.
template <class T> mat_t<T> MakeHermitian(size_t n, unsigned seed, double lo, double c)
{
    std::mt19937 g(seed);
    mat_t<T> A(n, n);
    for (size_t i=0;i<n;i++)
        for (size_t j=i;j<n;j++)
        {
            const T x=Random<T>(g)*(c/std::sqrt(double(n)));
            A(i,j)=x; A(j,i)=Cj(x);
        }
    for (size_t i=0;i<n;i++) A(i,i)=T(lo+0.1*double(i)+std::real(A(i,i)));
    return A;
}
template <class T> rvec_t Diagonal(const mat_t<T>& A) {rvec_t d(A.rows()); for (size_t i=0;i<A.rows();i++) d[i]=std::real(A(i,i)); return d;}
template <class T> void DenseEigen(const mat_t<T>& A, rvec_t& w, mat_t<T>& U)
{
    hmat_t<T> H(A.rows());
    for (size_t i=0;i<A.rows();i++) for (size_t j=i;j<A.rows();j++) H(i,j)= i==j ? T(std::real(A(i,i))) : A(i,j);
    blazem::eigen(H, w, U);
}
template <class T> double Overlap(const vec_t<T>& x, const mat_t<T>& U, size_t col)
{
    T s=T(0);
    for (size_t i=0;i<x.size();i++) s+=Cj(U(i,col))*x[i];
    return std::abs(s);
}

//! The lowest \a nRoots eigenpairs equal the dense ones.  Gates: each value within its residual (the inclusion bound
//! |θ - λ| <= ‖r‖ <= tol, rigorous), each vector within (‖r‖/gap)^2 of an eigenvector (Davis-Kahan, squared because the
//! overlap is 1 - sin²/2), the reported residual equal to a re-measured one.
template <class T> void LowestRootsMatchDense(size_t n, size_t nRoots, size_t maxSubspace)
{
    const mat_t<T> A=MakeHermitian<T>(n, 11, -0.3, 0.8);
    rvec_t w; mat_t<T> U; DenseEigen(A, w, U);
    const rvec_t d=Diagonal(A);
    DenseOperator<T> op(A);
    DavidsonParams p; p.nRoots=nRoots; p.tol=1e-9; p.maxSubspace=maxSubspace;
    auto out=SolveDavidson<T>(op, &d, {}, p);
    ASSERT_TRUE(out.IsOk()) << out.Error().detail;
    const auto& s=out.Value();
    ASSERT_EQ(s.values.size(), nRoots);
    ASSERT_EQ(s.vectors.size(), nRoots);
    for (size_t r=0;r<nRoots;r++)
    {
        EXPECT_LE(std::abs(s.values[r]-w[r]), p.tol) << "root " << r;
        const double gap=std::min(r>0 ? w[r]-w[r-1] : 1e300, w[r+1]-w[r]);
        EXPECT_GT(gap, 1e-3) << "the test matrix needs separated roots";
        EXPECT_LE(1.0-Overlap(s.vectors[r], U, r), std::pow(s.residuals[r]/gap, 2)+1e-13) << "root " << r;
        vec_t<T> res=A*s.vectors[r]-T(s.values[r])*s.vectors[r];
        double rr=0; for (size_t i=0;i<n;i++) rr+=std::norm(res[i]);
        EXPECT_NEAR(std::sqrt(rr), s.residuals[r], 1e-12) << "the reported residual is the re-measured one";
    }
    EXPECT_LE(s.asymmetry, 1e-13*double(n)) << "a Hermitian operator shows only roundoff asymmetry";
    EXPECT_LT(s.iterations, n) << "Davidson must beat applying the operator to every unit vector";
    std::cout << "[davidson] n=" << n << " roots=" << nRoots << " maxSubspace=" << maxSubspace << " applications=" << s.iterations
              << " lambda_1=" << s.values[0] << " asym=" << s.asymmetry << std::endl;
}

} // namespace

TEST(Davidson, LowestRootsMatchTheDenseEigensolver_Real)      {LowestRootsMatchDense<double>(80, 3, 40);}
TEST(Davidson, LowestRootsMatchTheDenseEigensolver_Complex)   {LowestRootsMatchDense<dcmplx>(80, 3, 40);}
TEST(Davidson, RestartsOnASmallSubspaceAndStillConverge_Real)    {LowestRootsMatchDense<double>(80, 2, 6);}
TEST(Davidson, RestartsOnASmallSubspaceAndStillConverge_Complex) {LowestRootsMatchDense<dcmplx>(80, 2, 6);}

//! A DEGENERATE lowest pair: the two Ritz vectors span the eigenspace (the projector onto it keeps each), and both values
//! equal the shared eigenvalue.  A = Q diag(λ) Q† with λ_1 = λ_2.
TEST(Davidson, ADegenerateLowestPairSpansItsEigenspace)
{
    const size_t n=40;
    rvec_t w0; mat_t<double> Q; DenseEigen(MakeHermitian<double>(n, 3, 0.0, 1.0), w0, Q);   // a random orthogonal Q
    rvec_t lam(n); for (size_t i=0;i<n;i++) lam[i]=0.2+0.05*double(i);
    lam[0]=lam[1]=-0.4;
    mat_t<double> A(n, n, 0.0);
    for (size_t k=0;k<n;k++) for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) A(i,j)+=Q(i,k)*lam[k]*Q(j,k);
    const rvec_t d=Diagonal(A);
    DenseOperator<double> op(A);
    DavidsonParams p; p.nRoots=2; p.tol=1e-9;
    auto out=SolveDavidson<double>(op, &d, {}, p);
    ASSERT_TRUE(out.IsOk()) << out.Error().detail;
    const auto& s=out.Value();
    for (size_t r=0;r<2;r++)
    {
        EXPECT_NEAR(s.values[r], -0.4, p.tol);
        const double inSpace=std::hypot(Overlap(s.vectors[r], Q, 0), Overlap(s.vectors[r], Q, 1));
        EXPECT_NEAR(inSpace, 1.0, 1e-12) << "root " << r << " must lie in the degenerate eigenspace";
    }
}

//! Stop::Sign: an indefinite operator stops as soon as θ_1 < -margin (Negative, proven by Courant-Fischer), a positive one
//! once the lowest root has converged with θ_1 - ‖r_1‖ > margin (Positive; never from a one-vector subspace).
TEST(Davidson, TheSignStopSettlesASaddleAndAMinimumEarly)
{
    for (const double lo : {-0.5, 0.3})
    {
        const mat_t<double> A=MakeHermitian<double>(120, 5, lo, 0.4);
        rvec_t w; mat_t<double> U; DenseEigen(A, w, U);
        const rvec_t d=Diagonal(A);
        DavidsonParams p; p.tol=1e-10;
        DenseOperator<double> full(A);
        auto conv=SolveDavidson<double>(full, &d, {}, p);
        ASSERT_TRUE(conv.IsOk()) << conv.Error().detail;
        p.stop=DavidsonParams::Stop::Sign; p.signMargin=1e-6;
        DenseOperator<double> sign(A);
        auto quick=SolveDavidson<double>(sign, &d, {}, p);
        ASSERT_TRUE(quick.IsOk()) << quick.Error().detail;
        using S=DavidsonSolution<double>::Sign;
        EXPECT_EQ(quick.Value().sign, w[0]<0.0 ? S::Negative : S::Positive) << "lambda_min=" << w[0];
        EXPECT_EQ(conv.Value().sign,  w[0]<0.0 ? S::Negative : S::Positive);
        EXPECT_GE(quick.Value().values[0], w[0]-1e-14) << "a Ritz value is an upper bound on lambda_min";
        if (w[0]<0.0) EXPECT_LT(quick.Value().iterations, conv.Value().iterations) << "a saddle settles at the first negative Ritz value";
        else          EXPECT_GE(quick.Value().iterations, 3u) << "a minimum is judged only once the lowest root has converged";
        std::cout << "[davidson sign] lambda_min=" << w[0] << " sign stop " << quick.Value().iterations << " applications, full "
                  << conv.Value().iterations << std::endl;
    }
}

//! Stop::Sign with a finite negativeResolution: the sign is proven at the same application as without it, then the solve goes on until the
//! vector is resolved; a cap that bites on the way keeps the proven sign (a success with the residual it reached), never a failure.
TEST(Davidson, AProvenSaddleGoesOnUntilItsVectorIsResolvedAndACapKeepsTheSign)
{
    using S=DavidsonSolution<double>::Sign;
    const mat_t<double> A=MakeHermitian<double>(120, 5, -0.05, 0.4);
    rvec_t w; mat_t<double> U; DenseEigen(A, w, U);
    ASSERT_LT(w[0], 0.0);
    const rvec_t d=Diagonal(A);
    const auto solve=[&](double ratio, size_t cap, double tol=1e-10)
    {
        DavidsonParams p; p.tol=tol; p.stop=DavidsonParams::Stop::Sign; p.negativeResolution=ratio; p.maxIter=cap;
        DenseOperator<double> op(A);
        auto r=SolveDavidson<double>(op, &d, {}, p);
        EXPECT_TRUE(r.IsOk()) << r.Error().detail;
        return r.Value();
    };
    const auto first=solve(std::numeric_limits<double>::infinity(), 200), resolved=solve(0.1, 200);
    EXPECT_EQ(first.sign, S::Negative);
    EXPECT_EQ(first.signIterations, first.iterations);
    ASSERT_GT(first.residuals[0], 0.1*std::abs(first.values[0])) << "the model must start unresolved, or this test shows nothing";
    EXPECT_EQ(resolved.sign, S::Negative);
    EXPECT_EQ(resolved.signIterations, first.iterations) << "the verdict does not wait for the vector";
    EXPECT_GT(resolved.iterations, first.iterations);
    EXPECT_LE(resolved.residuals[0], 0.1*std::abs(resolved.values[0]));
    EXPECT_LT(resolved.values[0], first.values[0]) << "a Ritz value only falls as the subspace grows";
    // A saddle WEAKER than tol: a residual below tol is not a resolved vector (Ni 3d8, lambda -6e-5 at tol 1e-4, lane A 2026-12-27)
    const auto weak=solve(0.1, 200, 10.0);
    EXPECT_LE(weak.residuals[0], 0.1*std::abs(weak.values[0])) << "tol ended the solve before the vector was resolved";
    const auto capped=solve(1e-9, first.iterations+1);
    EXPECT_EQ(capped.sign, S::Negative);
    EXPECT_EQ(capped.iterations, first.iterations+1);
    EXPECT_GT(capped.residuals[0], 1e-9*std::abs(capped.values[0]));
    EXPECT_EQ(capped.vectors.size(), 1u);
}

//! Stop::Sign on the WHOLE space: Rayleigh-Ritz has every root, none can be missed, so theta_1 - ||r_1|| > margin proves a positive lambda_min even
//! where the operator's own roundoff keeps the residual above tol (a one-electron ion: lambda 150 Ha, gaps to 2e7, residual 1e-3 at best).
TEST(Davidson, OnTheWholeSpaceTheSignNeedsNoConvergedResidual)
{
    const size_t n=8;
    mat_t<double> A=MakeHermitian<double>(n, 9, 150.0, 0.8);
    std::mt19937 g(17);
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) A(i,j)+=1e-2*Random<double>(g);   // an asymmetry that no subspace can remove from the residual
    const rvec_t d=Diagonal(A);
    using S=DavidsonSolution<double>::Sign;
    for (const double margin : {0.0, 200.0})
    {
        DenseOperator<double> op(A);
        DavidsonParams p; p.tol=1e-4; p.stop=DavidsonParams::Stop::Sign; p.signMargin=margin;
        auto out=SolveDavidson<double>(op, &d, {}, p);
        ASSERT_TRUE(out.IsOk()) << out.Error().detail;
        EXPECT_GT(out.Value().residuals[0], p.tol) << "the model must floor above tol, or this test shows nothing";
        EXPECT_EQ(out.Value().sign, margin==0.0 ? S::Positive : S::Undecided) << "a root inside the margin stays undecided";
    }
}

//! The asymmetry reading: a non-Hermitian perturbation of size eps shows up at that size; the verdict is still returned
//! (the caller, not the solver, decides whether it is reliable).  The residual floors near the asymmetry (it is measured
//! with the true A), so the tolerance sits above that floor.
TEST(Davidson, ReportsTheOperatorsAsymmetryOnItsSubspace)
{
    const size_t n=50;
    mat_t<double> A=MakeHermitian<double>(n, 9, 0.1, 0.5);
    const double eps=1e-4;
    std::mt19937 g(17);
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) A(i,j)+=eps*Random<double>(g);
    const rvec_t d=Diagonal(A);
    DenseOperator<double> op(A);
    DavidsonParams p; p.tol=1e-2;
    auto out=SolveDavidson<double>(op, &d, {}, p);
    ASSERT_TRUE(out.IsOk()) << out.Error().detail;
    EXPECT_GT(out.Value().asymmetry, 0.1*eps);
    EXPECT_LT(out.Value().asymmetry, 10.0*eps*double(n));
}

//! Failures are values: a NaN from the operator, and a cap too small to converge, each return a failed Outcome.
TEST(Davidson, ANaNOrAnExhaustedCapFailsAsAnOutcome)
{
    class NaNOperator : public LinearOperator<double>
    {
    public:
        virtual size_t       Dimension() const override {return 10;}
        virtual vec_t<double> Apply(const vec_t<double>& x, double) const override
        {vec_t<double> y=x; y[3]=std::numeric_limits<double>::quiet_NaN(); return y;}
    } nan;
    auto bad=SolveDavidson<double>(nan, nullptr, {}, DavidsonParams{});
    ASSERT_FALSE(bad.IsOk());
    EXPECT_TRUE(std::isnan(bad.Error().residual)) << bad.Error().detail;

    const mat_t<double> A=MakeHermitian<double>(80, 13, 0.1, 0.8);
    DenseOperator<double> op(A);
    DavidsonParams p; p.tol=1e-12; p.maxIter=4;
    auto capped=SolveDavidson<double>(op, nullptr, {}, p);
    ASSERT_FALSE(capped.IsOk());
    EXPECT_LE(capped.Error().iterations, 4u);
    EXPECT_GT(capped.Error().residual, p.tol);
}
