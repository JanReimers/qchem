// File: Calculation/tests/MinimumCheck.C  Policy MinimumCheck's VERDICT on model operators (doc/MinimumCheckPlan.md M3).
//
// The orbital Hessian of a real run is exercised by the SCF gates (IntegrationTests/M_Calculation.C, DZVP_H2O.*MinimumCheck*); here
// the verdict logic alone, on matrices whose spectrum is known: a positive one is a minimum, one negative eigenvalue a saddle, and an
// operator whose antisymmetric part is comparable to |λ_min| -- what an H that is not dE/dD gives (doc/Pins.md pin 32a) -- unreliable.
#include "gtest/gtest.h"
import std;
import qchem.MinimumCheckPolicy;
import qchem.Policy;
import qchem.Reporting;
import qchem.Response;
import qchem.LASolver.Krylov;
import qchem.Symmetry;
import qchem.Symmetry.Atom.Internal.SphericalQNs;   // Yl: an atom block label
import qchem.Symmetry.Unit;   // UnitQN: a block label for a reading the policy prints
import qchem.Blaze;
import qchem.Types;

using namespace qchem;
using V=policy::MinimumCheckReading::Verdict;

namespace
{
class DenseOperator : public LinearOperator<double>
{
public:
    explicit DenseOperator(rmat_t A) : itsA(std::move(A)) {}
    virtual size_t       Dimension() const override {return itsA.rows();}
    virtual vec_t<double> Apply(const vec_t<double>& x, double) const override {return itsA*x;}
private:
    rmat_t itsA;
};

//! Q diag(lambda) Q^T for a random orthogonal Q (Gram-Schmidt on a seeded random matrix), so the spectrum is exactly \a lambda.
rmat_t WithSpectrum(const std::vector<double>& lambda, unsigned seed)
{
    const size_t n=lambda.size();
    std::mt19937 g(seed);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    rmat_t Q(n, n);
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) Q(i,j)=u(g);
    for (size_t j=0;j<n;j++)
    {
        for (size_t k=0;k<j;k++)
        {
            double d=0.0; for (size_t i=0;i<n;i++) d+=Q(i,j)*Q(i,k);
            for (size_t i=0;i<n;i++) Q(i,j)-=d*Q(i,k);
        }
        double nn=0.0; for (size_t i=0;i<n;i++) nn+=Q(i,j)*Q(i,j);
        nn=std::sqrt(nn); for (size_t i=0;i<n;i++) Q(i,j)/=nn;
    }
    rmat_t A(n, n, 0.0);
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) for (size_t k=0;k<n;k++) A(i,j)+=Q(i,k)*lambda[k]*Q(j,k);
    return A;
}
rvec_t Diagonal(const rmat_t& A) {rvec_t d(A.rows()); for (size_t i=0;i<A.rows();i++) d[i]=A(i,i); return d;}
std::vector<double> Spectrum(size_t n, double lowest)
{
    std::vector<double> l(n);
    for (size_t k=0;k<n;k++) l[k]=lowest+0.05*double(k);   // a molecule's scale: lowest gap ~0.3 Ha, spread over a few Ha
    return l;
}
} // namespace

TEST(MinimumCheck, APositiveDefiniteHessianIsAMinimumWithItsLowestEigenvalue)
{
    const rmat_t A=WithSpectrum(Spectrum(60, 0.3), 11);
    const DenseOperator H(A);
    const auto r=policy::JudgeMinimum(H, Diagonal(A));
    EXPECT_EQ(r.verdict, V::Minimum);
    EXPECT_NEAR(r.lambda, 0.3, 1e-6) << "the residual tolerance 1e-4 gives the eigenvalue to ~ r^2 / gap";
    EXPECT_LE(r.residual, policy::MinimumCheckParams{}.residualTol);
    EXPECT_LT(r.asymmetry, 1e-12);
}

TEST(MinimumCheck, OneNegativeEigenvalueIsASaddle)
{
    std::vector<double> l=Spectrum(60, 0.3); l[17]=-0.4;
    const rmat_t A=WithSpectrum(l, 12);
    const DenseOperator H(A);
    const auto r=policy::JudgeMinimum(H, Diagonal(A));
    EXPECT_EQ(r.verdict, V::Saddle);
    EXPECT_LT(r.lambda, 0.0);
    EXPECT_GE(r.lambda, -0.4-1e-12) << "a Ritz value never lies below the lowest eigenvalue (Courant-Fischer)";
    EXPECT_EQ(r.lowest.size(), 60u);
}

// THE DIRECTION OF A SADDLE (kSaddleDirectionRatio): the verdict comes at the same application with or without it; with it the vector is
// resolved.  When a step then finds nothing lower, the row's reason names a poor direction only when it was one (pin 32a otherwise).
TEST(MinimumCheck, ASaddlesDirectionIsResolvedAfterItsVerdictAndAFailedStepNamesTheRightCause)
{
    std::vector<double> l=Spectrum(60, 0.3); l[17]=-0.05;
    const rmat_t A=WithSpectrum(l, 12);
    const DenseOperator H(A);
    const double c=policy::kSaddleDirectionRatio;
    const auto first   =policy::JudgeMinimum(H, Diagonal(A));
    const auto resolved=policy::JudgeMinimum(H, Diagonal(A), {.directionRatio=c});
    ASSERT_EQ(first.verdict, V::Saddle);
    ASSERT_EQ(resolved.verdict, V::Saddle);
    ASSERT_GT(first.residual, c*std::abs(first.lambda)) << "the model must start unresolved, or this test shows nothing";
    EXPECT_LE(resolved.residual, c*std::abs(resolved.lambda));
    EXPECT_EQ(resolved.verdictApplications, first.applications);
    EXPECT_GT(resolved.applications, first.applications);

    const auto reasonOfAFailedStep=[](policy::MinimumCheckReading r)
    {
        r.soft.irrep=Irrep(Spin::None, sym_t(new UnitQN()));   // JudgeMinimum knows no blocks; CheckMinimum would name one
        report::ClearGlobal();
        report::Run run("a step that finds nothing lower");
        policy::ReportSaddleStep(r, policy::SearchAlongSoftDirection([](double t){return t*t;}, 1));
        return policy::Rows(report::CurrentRunReport(), "MinimumCheckStep").at(0)["reason"].get<std::string>();
    };
    const std::string poor=reasonOfAFailedStep(first), sound=reasonOfAFailedStep(resolved);
    EXPECT_NE(poor.find("direction is POOR"), std::string::npos) << poor;
    EXPECT_EQ(poor.find("pin 32a"), std::string::npos) << poor;
    EXPECT_NE(sound.find("pin 32a"), std::string::npos) << sound;
}

TEST(MinimumCheck, AnAsymmetryComparableToLambdaMinIsUnreliable)
{
    // A + S: S antisymmetric with |S|_F ~ 0.5, beside lambda_min = 0.05 -- the eigenvalues of A + S are no longer the energy's curvatures.
    rmat_t A=WithSpectrum(Spectrum(40, 0.05), 13);
    std::mt19937 g(14);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    for (size_t i=0;i<A.rows();i++) for (size_t j=0;j<i;j++) { const double s=0.02*u(g); A(i,j)+=s; A(j,i)-=s; }
    const DenseOperator H(A);
    const auto r=policy::JudgeMinimum(H, Diagonal(A));
    EXPECT_EQ(r.verdict, V::Unreliable) << "lambda " << r.lambda << " asymmetry " << r.asymmetry;
}

TEST(MinimumCheck, NoRotationIsTriviallyAMinimum)
{
    const DenseOperator H(rmat_t(0, 0));
    const auto r=policy::JudgeMinimum(H, rvec_t(0));
    EXPECT_EQ(r.verdict, V::Minimum);
    EXPECT_EQ(r.applications, 0u);
}

// A LOWER ROOT IN ANOTHER SECTOR (OpenWork "Davidson can miss lambda_min itself"): a block-diagonal operator whose smallest diagonal entry
// sits in a positive-definite block, while the OTHER block (no coupling to the first) holds a negative eigenvalue.  From the smallest-gap
// unit vector alone Davidson never leaves the first block and reports a MINIMUM; the check's start space reaches every sector, so it is a
// SADDLE, with the other block's lambda_min as an upper bound.
TEST(MinimumCheck, ALowerRootInASectorTheSmallestGapDoesNotReachIsStillFound)
{
    const size_t n=12;
    rmat_t A(n, n, 0.0);
    for (size_t i=0;i<6;i++) A(i,i)=0.1+0.1*double(i);                 // block 1: the smallest diagonal (0.1), positive definite
    for (size_t i=6;i<n;i++) A(i,i)=0.4+0.05*double(i-6);              // block 2: larger diagonals ...
    for (size_t i=6;i<n;i++) for (size_t j=6;j<n;j++) if (i!=j) A(i,j)=-0.2;   // ... strongly coupled: its lowest eigenvalue is < 0
    const DenseOperator H(A);
    const auto r=policy::JudgeMinimum(H, Diagonal(A));
    EXPECT_EQ(r.verdict, V::Saddle) << "lambda " << r.lambda;
    EXPECT_LT(r.lambda, 0.0);
}

// A HEAVY ATOM'S HESSIAN: its steep-core rotations have gaps up to 1e7 Ha (Xe LDA, SG High: 0.33 to 1.6e7).  The start vector must not hold them at
// the soft ones' weight, or its Ritz value starts near 1e5 Ha and the solve spends its applications coming down (Xe LDA: 130; the cap is 60).  The
// lower root sits in a sector the smallest gap does not reach, so a start without its random part fails here too.
TEST(MinimumCheck, SteepCoreRotationsDoNotSpendTheApplications)
{
    const size_t n=200;
    for (const double coupling : {0.05, 0.30})   // the second sector's lowest root: positive, then negative
    {
        rmat_t A(n, n, 0.0);
        for (size_t i=0;i<n;i++) A(i,i)=0.3*std::pow(10.0, 7.5*double(i)/double(n-1));                          // the gaps: 0.3 to 1e7 Ha, log-spaced
        for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) if (i!=j && i%2==j%2)                                  // two sectors, even and odd
            A(i,j)=(i%2 ? -coupling : 0.02)*std::pow(A(i,i)*A(j,j), 0.25)/(1.0+0.1*std::abs(double(i)-double(j)));
        rmat_t odd(n/2, n/2);
        for (size_t i=0;i<n/2;i++) for (size_t j=0;j<n/2;j++) odd(i,j)=A(2*i+1, 2*j+1);
        rsmat_t S(n/2); for (size_t i=0;i<n/2;i++) for (size_t j=i;j<n/2;j++) S(i,j)=odd(i,j);
        rvec_t w; rmat_t U; blazem::eigen(S, w, U);
        const DenseOperator H(A);
        const auto r=policy::JudgeMinimum(H, Diagonal(A));
        EXPECT_EQ(r.verdict, w[0]<0.0 ? V::Saddle : V::Minimum) << "coupling " << coupling << ", the odd sector's lowest root " << w[0] << "; " << r.detail;
        EXPECT_LE(r.applications, 25u) << "coupling " << coupling;
        std::cout << "[steep core] coupling " << coupling << " odd sector " << w[0] << " lambda " << r.lambda << " applications " << r.applications << std::endl;
    }
}

// THE SOLID'S SCREEN (M6): checked below the calibrated gap or on a held frontier at any gap; an unread gap is checked, never screened out.
TEST(MinimumCheck, TheSolidScreenChecksASmallGapOrAHeldFrontierAndClearsAWideGap)
{
    const double L=policy::kMinimumCheckGapLevel;
    EXPECT_TRUE (policy::ScreenMinimumCheck(0.5*L, false).check);
    EXPECT_FALSE(policy::ScreenMinimumCheck(2.0*L, false).check);
    EXPECT_TRUE (policy::ScreenMinimumCheck(2.0*L, true).check)  << "a held degenerate frontier's gap is an artefact of the fill";
    EXPECT_TRUE (policy::ScreenMinimumCheck(std::numeric_limits<double>::quiet_NaN(), false).check);
    EXPECT_EQ(policy::ScreenMinimumCheck(2.0*L, false).level, L);
}

// M5 (b) R1: where no term sees an imaginary δD (no exact exchange, no +U) the real -> complex Hessian is the gap diagonal, so its row is
// STABLE BY CONSTRUCTION only for a smallest gap > 0.  A zero gap (a degenerate frontier) or a negative one (a held or non-aufbau fill) is
// never called stable: it warns, and the internal check owns it.
TEST(MinimumCheck, ComplexStabilityByConstructionNeedsAPositiveSmallestGap)
{
    auto row=[](std::optional<policy::SmallestGap> soft)
    {
        qchem::report::Run run("R1 row");
        policy::ReportComplexByConstruction(soft, 7);
        const auto rows=policy::Rows(qchem::report::CurrentRunReport(), "MinimumCheckExternal");
        EXPECT_EQ(rows.size(), 1u);
        return rows.empty() ? qchem::report::json{} : rows[0];
    };
    auto pair=[](size_t block, size_t i, size_t a, double gap)
    {
        return policy::SmallestGap{.rotation={.irrep=Irrep(Spin::None, sym_t(new UnitQN())), .a=a, .i=i, .share=1.0, .fa=0.0, .fi=1.0}, .block=block, .gap=gap};
    };
    const auto stable=row(pair(1, 4, 5, 0.3));
    EXPECT_NE(stable["decided"].get<std::string>().find("mixing occupied orbital 5 with empty orbital 6)"), std::string::npos) << stable.dump();
    EXPECT_EQ(stable["verdict"], "choose");
    EXPECT_EQ(stable["detail"]["verdict"], "stable by construction");
    EXPECT_EQ(stable["detail"]["minGap"].get<double>(), 0.3);
    for (double gap : {0.0, -0.01})
    {
        const auto r=row(pair(0, 2, 3, gap));
        EXPECT_EQ(r["verdict"], "warn") << "gap " << gap;
        EXPECT_EQ(r["detail"]["verdict"], "not claimed") << "gap " << gap;
    }
    EXPECT_EQ(row(std::nullopt)["detail"]["verdict"], "not checked") << "no rotation moves charge: nothing to judge";
}

// THE ZERO MODE (doc/Records/MinimumCheckDesign.md §8.7): |λ_min| within the margin m of zero is FLAT, resolved to m, never a minimum or a
// saddle by the sign of the SCF's leftover; outside it the verdicts are what they were.  A weak saddle just past the margin is still one.
TEST(MinimumCheck, AnEigenvalueWithinTheMarginIsFlatAndOneOutsideItKeepsItsVerdict)
{
    constexpr double m=1e-6;
    auto judge=[](double lowest, double margin)
    {
        auto l=Spectrum(40, 0.3); l[0]=lowest;
        const DenseOperator H(WithSpectrum(l, 11));
        return policy::JudgeMinimum(H, Diagonal(WithSpectrum(l, 11)), {.zeroMargin=margin});
    };
    for (double lambda : {0.3*m, -0.3*m, 0.0})
    {
        const auto r=judge(lambda, m);
        EXPECT_EQ(r.verdict, V::Flat) << "lambda " << lambda << " read " << r.lambda;
        EXPECT_LE(r.residual, m) << "zero to within the margin is a statement about a RESOLVED root";
        EXPECT_NEAR(r.lambda, lambda, m);
        EXPECT_EQ(r.margin, m);
    }
    EXPECT_EQ(judge(-3.0*m, m).verdict, V::Saddle);
    EXPECT_EQ(judge( 5.0*m, m).verdict, V::Minimum);
    const auto unmeasured=judge(-0.3*m, std::numeric_limits<double>::quiet_NaN());
    EXPECT_NE(unmeasured.verdict, V::Flat) << "an unmeasured [F,D] gives no margin, so nothing can be called flat";
    EXPECT_EQ(unmeasured.margin, 0.0);
}

// THE FLAT ROW, and a rotation IN WORDS (user 2026-12-27): information, not a warning; the orbital table's numbers (from 1; an atom's l block
// from l+1), the occupations as they are, and the detail's stored indices unchanged.
TEST(MinimumCheck, TheFlatRowIsInformationAndSpellsOutItsRotation)
{
    auto rowOf=[](policy::MinimumCheckReading r)
    {
        qchem::report::Run run("flat row");
        policy::ReportMinimumCheck(r, "a model");
        const auto rows=policy::Rows(qchem::report::CurrentRunReport(), "MinimumCheck");
        EXPECT_EQ(rows.size(), 1u);
        return rows.empty() ? qchem::report::json{} : rows[0];
    };
    policy::MinimumCheckReading r;
    r.verdict=V::Flat; r.lambda=-6e-7; r.margin=6.2e-6; r.residual=1e-6; r.dimension=20;
    r.soft={.irrep=Irrep(Spin::Up, sym_t(new UnitQN())), .a=2, .i=1, .share=0.93, .fa=0.0, .fi=1.0};
    const auto flat=rowOf(r);
    EXPECT_EQ(flat["verdict"], "choose");
    EXPECT_EQ(flat["detail"]["verdict"], "flat");
    EXPECT_EQ(flat["detail"]["soft"]["i"], 1);
    EXPECT_EQ(flat["detail"]["soft"]["a"], 2);
    const std::string text=flat["decided"].get<std::string>();
    EXPECT_NE(text.find("-6.0e-07 Ha, is zero to the accuracy this SCF reached (margin 6.2e-06 Ha)"), std::string::npos) << text;
    EXPECT_NE(text.find("mixing occupied orbital 2 with empty orbital 3 (spin up, 93% of the soft direction)"), std::string::npos) << text;
    r.soft.irrep=Irrep(Spin::Down, std::make_shared<const qchem::Symmetry::Atom::Internal::Yl>(1)); r.soft.i=0; r.soft.a=1; r.soft.fi=1.0/3.0; r.soft.share=1.0;
    const std::string partlyFilled=rowOf(r)["decided"].get<std::string>();
    EXPECT_NE(partlyFilled.find("mixing partly filled orbital 2p with empty orbital 3p (spin down)"), std::string::npos) << partlyFilled;
}

// THE STEP'S SIGN: y and -y are one eigenvector, but E's odd terms are not even in t.  E(t) = -a t^2 + c t^3 + q t^4 with c large rises at the first
// trial one way and falls the other; the search must take the way that falls, whichever sign Davidson handed it.
TEST(MinimumCheck, TheLineSearchTakesTheOtherWayWhenTheFirstTrialRises)
{
    for (double c : {4e-3, -4e-3})
    {
        auto E=[c](double t) {return -1.0-4e-5*t*t+c*t*t*t+4e-3*t*t*t*t;};
        const auto s=policy::SearchAlongSoftDirection(E, 1);
        EXPECT_LT(s.e, s.e0) << "c " << c;
        EXPECT_EQ(s.t<0.0, c>0.0) << "c " << c;
        EXPECT_EQ(s.e, E(s.t));
    }
    const auto none=policy::SearchAlongSoftDirection([](double t) {return t*t;}, 1);
    EXPECT_EQ(none.t, 0.0); EXPECT_EQ(none.e, none.e0);
    EXPECT_EQ(none.trials.size(), 3u) << "the start and one trial each way";
}
