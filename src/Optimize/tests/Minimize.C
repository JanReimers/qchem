// File: Optimize/tests/Minimize.C  The Minimize driver and its steppers on ANALYTIC model costs (moved down from
// Calculation/tests/GeometryOptimizer.C, V-OPTIMIZE-DIP §8 step 1; CLAUDE.md: unit over integration).  Each model IS a cost of q
// (doc/Records/VOptimizeDIP_Design.md §7: inheritance is right for a class whose natural parameters are q), so what is tested is the
// algorithm and the driver alone: step counts on a quadratic, the trust radius on Rosenbrock, conditioning on a soft mode, the noise
// rules of §4, the capability faces, and the refusals.
#include "gtest/gtest.h"
#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>
import qchem.Optimize.Minimize;
import qchem.Optimize.Factory;
import qchem.Optimize.Internal.BFGS_RFO;
import qchem.Optimize.Internal.L_BFGS;
import qchem.Optimize.Internal.GradientStepValue;
import qchem.Blaze;
import qchem.Reporting;

using namespace qchem;
using namespace qchem::Optimize;

namespace
{
//! A model cost from closures: counts its evaluations, records every q, and can fail at a chosen evaluation.
class Model : public virtual Cost
{
public:
    using V_t = std::function<double(const rvec_t&)>;
    using G_t = std::function<rvec_t(const rvec_t&)>;
    Model(size_t n, V_t v, G_t g) : itsN(n), itsV(std::move(v)), itsG(std::move(g)) {}
    size_t Dimension() const override {return itsN;}
    Outcome<CostValue, CostFailure> Evaluate(const rvec_t& q) override
    {
        ++evaluations; visited.push_back(q);
        if (failAt && evaluations==*failAt) return Outcome<CostValue, CostFailure>::Fail({"model failure"});
        CostValue c; c.value=itsV(q);
        c.gradient=itsG(q);
        return Outcome<CostValue, CostFailure>::Ok(c);
    }
    size_t evaluations=0;
    std::optional<size_t> failAt;
    std::vector<rvec_t> visited;
private:
    size_t itsN;
    V_t itsV; G_t itsG;
};

//! E = ½ (q − q0)ᵀ A (q − q0) + cᵀ q-noise: \a gradientNoise adds a FIXED vector to the gradient only (the model of a grid's force
//! noise: not the gradient of E).
Model Bowl(const rmat_t& A, const rvec_t& q0, const rvec_t& gradientNoise={})
{
    auto v=[=](const rvec_t& q){const rvec_t d=q-q0; return 0.5*blazem::dot(d, rvec_t(A*d));};
    auto g=[=](const rvec_t& q){rvec_t r=A*rvec_t(q-q0); if (gradientNoise.size()) r+=gradientNoise; return r;};
    return Model(q0.size(), v, g);
}

rmat_t Diag(std::vector<double> d) {rmat_t A(d.size(), d.size(), 0.0); for (size_t i=0;i<d.size();++i) A(i,i)=d[i]; return A;}
rvec_t Vec(std::vector<double> x)  {rvec_t v(x.size()); for (size_t i=0;i<x.size();++i) v[i]=x[i]; return v;}

//! The tight rule of the moved tests: |g| 1e-7, step 1e-6, value change 1e-14.
GradientStepValue Tight(size_t maxIterations=200, double g=1e-7) {return GradientStepValue(g, g, 1e-6, 1e-14, maxIterations);}

StepperOptions UnitCurvature() {StepperOptions o; o.initialCurvature=1.0; return o;}

//! THE LSP PAIR (V-OPTIMIZE-DIP §8 step 3): every model-cost test below runs, unchanged, under each stepper.
using Algo = Algorithm;
std::string Name(Algo a) {return a==Algo::BFGS_RFO ? "BFGS_RFO" : "L_BFGS";}
//! The parameter: gtest prints it with PrintTo, which it looks for beside the type (ctest names the case by it, not by its bytes).
struct Which {Algo a; operator Algo() const {return a;}};
void PrintTo(const Which& w, std::ostream* os) {*os << Name(w.a);}
std::unique_ptr<Stepper> Make(Algo a, double initialCurvature=0.5)
{
    return Factory(a, {.initialCurvature=initialCurvature});
}

//! The 6-d coupled bowl, condition number 10.
rmat_t Coupled6()
{
    const size_t n=6;
    rmat_t A(n, n, 0.0);
    for (size_t i=0;i<n;++i) { A(i,i)=1.0+9.0*double(i)/double(n-1); if (i+1<n) { A(i,i+1)=0.3; A(i+1,i)=0.3; } }
    return A;
}
}

class BothSteppers : public ::testing::TestWithParam<Which>
{
protected:
    std::unique_ptr<Stepper> Make(double initialCurvature=0.5) const {return ::Make(GetParam(), initialCurvature);}
    //! A step-count bound per algorithm (the counts differ; the claim, convergence on the same cost under the same rule, does not).
    size_t Bound(size_t bfgs, size_t lbfgs) const {return GetParam()==Algo::BFGS_RFO ? bfgs : lbfgs;}
};

TEST_P(BothSteppers, AQuadraticBowlConvergesInAboutNSteps)
{
    // n = 6, condition number 10, off-diagonal coupling: BFGS learns the Hessian in about n steps.  The start is INSIDE the trust radius
    // (0.2 away), so the count measures BFGS, not the radius.
    const rvec_t q0=Vec({0.1,-0.2,0.3,1.0,0.5,-0.4});
    Model S=Bowl(Coupled6(), q0);
    auto stepper=Make(1.0);
    auto R=Minimize(S, *stepper, Tight(), Vec({0.18,-0.12,0.25,1.05,0.43,-0.32}));
    ASSERT_TRUE(bool(R)) << R.Error().details;
    for (size_t i=0;i<6;++i) EXPECT_NEAR(R->q[i], q0[i], 1e-6);
    EXPECT_LE(R->Steps(), Bound(12, 14)) << "about n steps to |g| 1e-7 without a line search (2026-11-09: BFGS-RFO 11, L-BFGS 12); measured " << R->Steps();
    EXPECT_EQ(S.evaluations, R->history.size());
}

TEST_P(BothSteppers, RosenbrockIsWalkedByTheTrustRadius)
{
    // E = (1 − x)² + 100 (y − x²)² + z², from the classic start (−1.2, 1): the curved valley needs the radius to shrink and grow.
    auto v=[](const rvec_t& q){const double x=q[0], y=q[1], z=q[2]; return (1-x)*(1-x)+100*(y-x*x)*(y-x*x)+z*z;};
    auto g=[](const rvec_t& q){const double x=q[0], y=q[1], z=q[2]; return Vec({-2*(1-x)-400*x*(y-x*x), 200*(y-x*x), 2*z});};
    Model S(3, v, g);
    auto stepper=Make(1.0);
    auto R=Minimize(S, *stepper, Tight(), Vec({-1.2,1.0,0.5}));
    ASSERT_TRUE(bool(R)) << R.Error().details;
    EXPECT_NEAR(R->q[0], 1.0, 1e-5);
    EXPECT_NEAR(R->q[1], 1.0, 1e-5);
    EXPECT_NEAR(R->q[2], 0.0, 1e-6);
    size_t limited=0, rejected=0;
    for (const auto& s : R->history) { limited+=s.limited; rejected+=!s.accepted; }
    EXPECT_GT(limited, 0u) << "the radius capped at least one step";
    EXPECT_LE(R->Steps(), Bound(50, 60)) << "2026-11-09: BFGS-RFO 35 steps, 4 rejected; L-BFGS 48, 6 rejected; measured " << R->Steps() << " steps, " << rejected << " rejected";
    for (size_t k=1;k<R->history.size();++k)
        EXPECT_LE(R->history[k].stepLength, R->history[k].bound*(1+1e-12)) << "step " << k << " left its radius";
}

TEST_P(BothSteppers, AVerySoftModeIsReachedAndTheGradientTestIsHonest)
{
    // Curvatures 1, 0.5 and 1e-4 from H₀ = 1: the soft mode moves only once BFGS has learned it.  At convergence the soft coordinate's
    // error is bounded by maxGradient / 1e-4 -- the conditioning lesson: a gradient test is loose along a soft mode.
    Model S=Bowl(Diag({1.0, 0.5, 1e-4}), Vec({0,0,0}));
    auto stepper=Make(1.0);
    const GradientStepValue rule=Tight(200, 1e-8);
    auto R=Minimize(S, *stepper, rule, Vec({1,1,1}));
    ASSERT_TRUE(bool(R)) << R.Error().details;
    EXPECT_LE(std::fabs(R->q[2]), 1e-8/1e-4*(1+1e-9)) << "the soft coordinate within the gradient test's own bound";
    EXPECT_NEAR(R->q[0], 0.0, 1e-8);
    EXPECT_LE(R->Steps(), Bound(30, 30)) << "2026-11-09: BFGS-RFO 23, L-BFGS 19; measured " << R->Steps();
}

TEST_P(BothSteppers, AThresholdBelowTheGradientNoiseBuysNoPrecision)
{
    // A fixed 1e-5 offset c on the gradient only: its zero, x* = −A⁻¹c, is not the value's minimum (0).  Above the noise (threshold 1e-4,
    // the calibration margin's own rule) the run converges.  Below it (1e-7) the PRECISION the threshold asks for is not available, and
    // no stepper may pretend otherwise: it either ENDS IN A FAILURE (BFGS-RFO, 2026-11-09: GradientDisagrees at step 8, the trial that met
    // the rule read above the incumbent), or it lands on x* (L-BFGS, 2026-11-09: converged in 8 steps AT x*, 1.2e-5 from the minimum,
    // 40x the 3e-7 the threshold would imply).  Which one is the path's luck, not a property of the algorithm, so the claim is the pair.
    // That is why the geometry client derives its threshold with a margin above the grid's force noise (ForceThresholdCalibration).
    const rmat_t A=Diag({1.0, 0.6, 0.3});
    const rvec_t noise=Vec({0.3e-5,-0.7e-5,0.2e-5});
    const rvec_t xStar=Vec({-0.3e-5/1.0, 0.7e-5/0.6, -0.2e-5/0.3});
    {
        Model S=Bowl(A, Vec({0,0,0}), noise);
        auto stepper=Make();
        auto R=Minimize(S, *stepper, GradientStepValue(1e-4, 1e-4, 1.8e-3, 1e-6, 100), Vec({0.5,-0.4,0.3}));
        ASSERT_TRUE(bool(R)) << R.Error().details;
    }
    {
        Model S=Bowl(A, Vec({0,0,0}), noise);
        auto stepper=Make();
        auto R=Minimize(S, *stepper, GradientStepValue(1e-7, 1e-7, 1e-6, 1e-14, 100), Vec({0.5,-0.4,0.3}));
        if (R)
        {
            EXPECT_LT(blazem::norm(rvec_t(R->q-xStar)), 1e-6) << "a 'converged' answer is the NOISY gradient's zero";
            EXPECT_GT(blazem::norm(R->q), 1e-5) << "... which is not the minimum: the threshold bought no precision";
        }
        else
        {
            const auto why=R.Error().why;
            EXPECT_TRUE(why==Failure::Why::GradientDisagrees || why==Failure::Why::TrustCollapsed || why==Failure::Why::MaxSteps) << R.Error().details;
        }
    }
}

namespace
{
//! The soft-mode bowl (curvatures 1, 0.5, 1e-4) whose VALUE reads high by up to \a amp, at random (a hash of q and the evaluation
//! count): the model of an SCF stopped at its ΔE gate, which is VARIATIONAL, so it reads ABOVE its converged value.  The gradient is
//! exact.  This class does NOT state its noise.
class NoisyValueBowl : public virtual Cost
{
public:
    explicit NoisyValueBowl(double amp) : itsAmp(amp) {}
    size_t Dimension() const override {return 3;}
    Outcome<CostValue, CostFailure> Evaluate(const rvec_t& q) override
    {
        ++evaluations;
        double h=0.0; for (size_t i=0;i<3;++i) h+=std::sin(1e4*q[i]*(i+1.37));
        const double u=0.5*(1.0+std::sin(7.1*h+double(evaluations)));
        CostValue c;
        c.value=0.5*(q[0]*q[0]+0.5*q[1]*q[1]+1e-4*q[2]*q[2])+itsAmp*u;
        c.gradient=Vec({q[0], 0.5*q[1], 1e-4*q[2]});
        return Outcome<CostValue, CostFailure>::Ok(c);
    }
    size_t evaluations=0;
protected:
    double itsAmp;
};
//! The same cost, stating its bound.
class DeclaredNoisyValueBowl : public NoisyValueBowl, public virtual ValueNoise
{
public:
    using NoisyValueBowl::NoisyValueBowl;
    double Noise(const rvec_t&, double) const override {return itsAmp;}
};
}

TEST_P(BothSteppers, ARiseWithinTheValueNoiseIsNotARise)
{
    // §4 rules 1-3 (lane H's rutile finding, 2026-11-09): the value reads high by up to 1e-6, the gradient is exact.  Once the true
    // change per step falls below the noise, the accepted points are the ones that happened to read LOW, so most trials "rise"; the old
    // rule (reject any rise, cut the radius by 4) then walks the radius to trustMin at a point the gradient says is nearly converged.
    // Measured 2026-11-09: declared, CONVERGED in 23 steps; the same cost without the face, TrustCollapsed at step 30 (at noise 1e-8:
    // GradientDisagrees at step 23, the gradient met the rule at a trial that read above the incumbent).
    const GradientStepValue rule(1e-7, 1e-7, 1e-6, 0.0, 200);
    {
        DeclaredNoisyValueBowl S(1e-6);
        auto stepper=Make(1.0);
        auto R=Minimize(S, *stepper, rule, Vec({1,1,1}));
        ASSERT_TRUE(bool(R)) << R.Error().details;
        EXPECT_NEAR(R->q[0], 0.0, 1e-7);
        EXPECT_LE(std::fabs(R->q[2]), 1e-7/1e-4*(1+1e-9));
    }
    {
        NoisyValueBowl S(1e-6);
        auto stepper=Make(1.0);
        auto R=Minimize(S, *stepper, rule, Vec({1,1,1}));
        ASSERT_FALSE(bool(R)) << "the undeclared twin converged: the test no longer shows what the face is for";
        EXPECT_EQ(R.Error().why, Failure::Why::TrustCollapsed) << R.Error().details;
    }
}

namespace
{
//! A bowl that holds coordinate 2 fixed (its step space is coordinates 0 and 1), and optionally offers its exact Hessian.
class HeldBowl : public virtual Cost, public virtual Projected
{
public:
    explicit HeldBowl(rmat_t A) : itsA(std::move(A)) {}
    size_t Dimension() const override {return itsA.rows();}
    Outcome<CostValue, CostFailure> Evaluate(const rvec_t& q) override
    {
        ++evaluations; visited.push_back(q);
        return Outcome<CostValue, CostFailure>::Ok(CostValue{0.5*blazem::dot(q, rvec_t(itsA*q)), itsA*q});
    }
    rvec_t Project(const rvec_t&, const rvec_t& v) const override {rvec_t p=v; p[2]=0.0; return p;}
    size_t evaluations=0;
    std::vector<rvec_t> visited;
protected:
    rmat_t itsA;
};
class ExactHessianBowl : public virtual Cost, public virtual ModelHessian
{
public:
    explicit ExactHessianBowl(rmat_t A) : itsA(std::move(A)) {}
    size_t Dimension() const override {return itsA.rows();}
    Outcome<CostValue, CostFailure> Evaluate(const rvec_t& q) override
    {
        ++evaluations;
        return Outcome<CostValue, CostFailure>::Ok(CostValue{0.5*blazem::dot(q, rvec_t(itsA*q)), itsA*q});
    }
    rvec_t ApplyH0(const rvec_t&, const rvec_t& v) const override {return itsA*v;}
    size_t evaluations=0;
private:
    rmat_t itsA;
};
}

TEST_P(BothSteppers, TheCostsStepSpaceHoldsWhatItFixes)
{
    // Coordinate 2 is held: no evaluated point moves it, and the rule judges the PROJECTED gradient (whose held component, 0.7, is
    // never zero) -- so the run converges.
    rmat_t A=Diag({1.0, 2.0, 3.0}); A(0,2)=A(2,0)=0.2;
    HeldBowl S(A);
    auto stepper=Make(1.0);
    auto R=Minimize(S, *stepper, Tight(), Vec({0.5,-0.4,0.7}));
    ASSERT_TRUE(bool(R)) << R.Error().details;
    for (const auto& q : S.visited) EXPECT_EQ(q[2], 0.7);
    EXPECT_GT(R->Steps(), 0u);
}

TEST(Minimize, AModelHessianIsUsedWhenTheCostOffersOne)
{
    // The exact Hessian as the model: RFO on a quadratic with the exact H steps nearly to Newton's from the start.
    const rmat_t A=Coupled6();
    const rvec_t start=Vec({0.18,-0.12,0.25,1.05,0.43,-0.32});
    ExactHessianBowl exact(A);
    BFGS_RFO a(UnitCurvature());
    auto R=Minimize(exact, a, Tight(), start);
    ASSERT_TRUE(bool(R)) << R.Error().details;
    Model plain=Bowl(A, Vec({0,0,0,0,0,0}));
    BFGS_RFO b(UnitCurvature());
    auto P=Minimize(plain, b, Tight(), start);
    ASSERT_TRUE(bool(P)) << P.Error().details;
    EXPECT_LT(R->Steps(), P->Steps()) << "with the exact Hessian " << R->Steps() << " steps, from c·1 " << P->Steps();
    EXPECT_LE(R->Steps(), 7u) << "6 on 2026-11-09 (RFO with the exact H is not the Newton step); measured " << R->Steps();
}

// A CARRIED CURVATURE (lane H item 6, the resumed relax): a run STOPPED part-way, its BFGS curvature AND trust radius handed to a fresh
// stepper that restarts from where it stopped, continues the uninterrupted run's path -- so the two runs together cost what one would.
// (The curvature alone does not: the radius re-grows from its initial value, measured 11 steps resumed, as many as a cold resume.)  A curvature of the
// wrong size is not taken (the cost's model starts it, and Seeded says so).
TEST(Minimize, ACarriedCurvatureResumesWhereTheStoppedRunLeftOff)
{
    const rmat_t A=Coupled6();
    const rvec_t start=Vec({0.18,-0.12,0.25,1.05,0.43,-0.32});
    Model whole=Bowl(A, Vec({0,0,0,0,0,0}));
    BFGS_RFO w(UnitCurvature());
    auto W=Minimize(whole, w, Tight(), start);
    ASSERT_TRUE(bool(W)) << W.Error().details;
    const size_t cut=3;
    ASSERT_GT(W->Steps(), cut+1);
    Model first=Bowl(A, Vec({0,0,0,0,0,0}));
    BFGS_RFO s1(UnitCurvature());
    auto F=Minimize(first, s1, Tight(cut), start);
    ASSERT_FALSE(bool(F)) << "capped at " << cut << " steps";
    const rvec_t stoppedAt=F.Error().q;   // the last ACCEPTED evaluation (the history and the model's visited points run in step)
    const auto& h=F.Error().history;
    ASSERT_EQ(h.size(), first.visited.size());
    size_t inc=0; for (size_t k=0;k<h.size();++k) if (h[k].accepted) inc=k;
    EXPECT_EQ(stoppedAt, first.visited[inc]);
    Model second=Bowl(A, Vec({0,0,0,0,0,0}));
    BFGS_RFO s2(UnitCurvature());
    s2.Seed(s1.Carried());
    auto S=Minimize(second, s2, Tight(), stoppedAt);
    ASSERT_TRUE(bool(S)) << S.Error().details;
    EXPECT_TRUE(s2.Seeded());
    BFGS_RFO s3(UnitCurvature());
    s3.Seed({rmat_t(2, 2, 1.0), 0.1});
    Model third=Bowl(A, Vec({0,0,0,0,0,0}));
    ASSERT_TRUE(bool(Minimize(third, s3, Tight(), start)));
    EXPECT_FALSE(s3.Seeded()) << "a 2 x 2 curvature is not a 6-d cost's";
    s3.Seed({rmat_t(2, 6, 1.0), 0.1});
    s3.Start(third, start);
    EXPECT_FALSE(s3.Seeded()) << "nor is a 2 x 6 one";
}

namespace
{
struct TypedFailure { int code=0; std::string details; };
//! A typed model cost (the PESCost shape): its own failure type rides back through Minimize<Fail>.
class TypedBowl : public virtual tCost<TypedFailure>
{
public:
    size_t Dimension() const override {return 3;}
    Outcome<CostValue, TypedFailure> EvaluateTyped(const rvec_t& q) override
    {
        if (++evaluations==3) return Outcome<CostValue, TypedFailure>::Fail({42, "typed model failure"});
        return Outcome<CostValue, TypedFailure>::Ok(CostValue{0.5*blazem::dot(q, q), q});
    }
    size_t evaluations=0;
};
//! A stepper that needs a face no model offers.
class NeedsLeastSquares : public virtual Stepper
{
public:
    std::string                Name() const override {return "test-LM";}
    std::optional<std::string> Refuse(const Cost&) const override {return "needs LeastSquares; this cost offers Cost";}
    void     Start  (const Cost&, const rvec_t&) override {}
    Proposal Propose(const rvec_t&, const CostValue&) override {return {};}
    Verdict  Tell   (const rvec_t&, const CostValue&, double) override {return {};}
};
}

TEST(Minimize, RefusalsAndFailuresAreOutcomes)
{
    {   // an evaluation that fails is the minimizer's failure, naming the step; a typed cost gets its own failure back by value
        TypedBowl S;
        BFGS_RFO bfgs(UnitCurvature());
        auto R=Minimize(S, bfgs, Tight(), Vec({1,1,1}));
        ASSERT_FALSE(bool(R));
        EXPECT_EQ(R.Error().why, Failure::Why::Cost);
        ASSERT_TRUE(R.Error().cost.has_value());
        EXPECT_EQ(R.Error().cost->code, 42);
        EXPECT_NE(R.Error().details.find("step 2"), std::string::npos) << R.Error().details;
    }
    {   // the rule's budget
        Model S=Bowl(Diag({1.0, 1e-3, 1e-6}), Vec({0,0,0}));
        BFGS_RFO bfgs(UnitCurvature());
        auto R=Minimize(S, bfgs, Tight(2), Vec({1,1,1}));
        ASSERT_FALSE(bool(R));
        EXPECT_EQ(R.Error().why, Failure::Why::MaxSteps);
        EXPECT_EQ(S.evaluations, 3u);
    }
    {   // a budget of no steps at all: the start is evaluated, and nothing else
        Model S=Bowl(Diag({1.0, 1.0, 1.0}), Vec({0,0,0}));
        BFGS_RFO bfgs;
        auto R=Minimize(S, bfgs, Tight(0), Vec({1,1,1}));
        ASSERT_FALSE(bool(R));
        EXPECT_EQ(R.Error().why, Failure::Why::MaxSteps);
        EXPECT_EQ(S.evaluations, 1u);
    }
    {   // a stepper that needs a missing face refuses BEFORE any evaluation
        Model S=Bowl(Diag({1.0, 1.0, 1.0}), Vec({0,0,0}));
        NeedsLeastSquares lm;
        auto R=Minimize(S, lm, Tight(), Vec({1,1,1}));
        ASSERT_FALSE(bool(R));
        EXPECT_EQ(R.Error().why, Failure::Why::MissingCapability);
        EXPECT_NE(R.Error().details.find("LeastSquares"), std::string::npos) << R.Error().details;
        EXPECT_EQ(S.evaluations, 0u);
    }
    {   // a start already at the minimum: no step
        Model S=Bowl(Diag({1.0, 1.0, 1.0}), Vec({0,0,0}));
        BFGS_RFO bfgs;
        auto R=Minimize(S, bfgs, Tight(), Vec({0,0,0}));
        ASSERT_TRUE(bool(R));
        EXPECT_EQ(R->Steps(), 0u);
        EXPECT_EQ(S.evaluations, 1u);
    }
    {   // inconsistent inputs are broken invariants: they throw
        Model S=Bowl(Diag({1.0, 1.0, 1.0}), Vec({0,0,0}));
        BFGS_RFO bfgs;
        EXPECT_THROW((void)Minimize(S, bfgs, Tight(), Vec({1,1})), std::invalid_argument);
        EXPECT_EQ(S.evaluations, 0u) << "the driver says so, before the cost is asked";
        StepperOptions o; o.trust.min=0.0;
        EXPECT_THROW(BFGS_RFO{o}, std::invalid_argument);
        EXPECT_THROW(GradientStepValue(0.0, 1e-4, 1e-3, 1e-6, 10), std::invalid_argument);
    }
}

TEST(Minimize, TheConventionalRuleJudgesGradientThenStepOrValue)
{
    const GradientStepValue rule(1e-4, 1e-4, 1e-3, 1e-6, 5);
    const rvec_t small=Vec({1e-5, -1e-5}), big=Vec({1e-3, 0.0}), tiny=Vec({1e-4, 0.0}), long_=Vec({1e-2, 0.0});
    using D=StoppingRule::Decision;
    EXPECT_EQ(rule.Judge({0, 1.0, small, nullptr, 1.0}),   D::Converged) << "at the start the gradient alone decides: no step yet, so no change to look at";
    EXPECT_EQ(rule.Judge({1, 1.0, small, &tiny, 1e-3}),    D::Converged) << "a short step";
    EXPECT_EQ(rule.Judge({1, 1.0, small, &long_, 1e-7}),   D::Converged) << "a long step with a small value change";
    EXPECT_EQ(rule.Judge({1, 1.0, small, &long_, 1e-3}),   D::Continue)  << "a long step and a large change";
    EXPECT_EQ(rule.Judge({1, 1.0, small, &long_, -1e-3}),   D::Continue)  << "a large fall is a large change";
    EXPECT_EQ(rule.Judge({1, 1.0, big, &tiny, 0.0}),       D::Continue)  << "the gradient fails";
    EXPECT_EQ(rule.Judge({5, 1.0, big, &tiny, 0.0}),       D::Budget);
    // A NaN component never reads as small (D-NAN-SWALLOW-PROD): std::max dropped it, so a step {1e-4, NaN} read as a short step and stopped.
    const double nan=std::numeric_limits<double>::quiet_NaN();
    const rvec_t nanStep=Vec({1e-4, nan}), nanGrad=Vec({1e-5, nan});
    EXPECT_EQ(rule.Judge({1, 1.0, small, &nanStep, 1e-3}), D::Continue)  << "a NaN step is not a short step";
    EXPECT_EQ(rule.Judge({1, 1.0, nanGrad, &tiny, 0.0}),   D::Continue)  << "a NaN gradient is not a small one";
}

// A value or a gradient that is not finite is a FAILED EVALUATION, whichever stepper asked and wherever in the run it happens.  Without the
// driver's check a NaN value was accepted (NaN > noise is false), an infinite one too when the cost states no noise (the default noise of
// inf is inf), and L-BFGS turned a NaN gradient into an empty step, which read as "converged".
TEST_P(BothSteppers, AnEvaluationThatIsNotFiniteIsAFailedEvaluation)
{
    const double nan=std::numeric_limits<double>::quiet_NaN(), inf=std::numeric_limits<double>::infinity();
    struct Case {const char* what; size_t at; double value, gradient;};
    for (const Case c : {Case{"NaN value at the start", 1, nan, 0.0}, Case{"NaN gradient at the start", 1, 0.0, nan},
                         Case{"NaN value at a trial", 3, nan, 0.0},   Case{"+inf value at a trial", 3, inf, 0.0},
                         Case{"-inf value at a trial", 3, -inf, 0.0}, Case{"NaN gradient at a trial", 3, 0.0, nan},
                         Case{"infinite gradient at a trial", 3, 0.0, inf}})
    {
        size_t values=0, gradients=0;
        Model S(3, [&](const rvec_t& q){return 0.5*blazem::dot(q, q)+(++values==c.at ? c.value : 0.0);},
                   [&](const rvec_t& q){rvec_t g=q; if (++gradients==c.at) g[1]+=c.gradient; return g;});
        auto stepper=Make(3.0);   // softer than the model says: several steps, so a third evaluation exists
        auto R=Minimize(S, *stepper, Tight(), Vec({1.0,-0.7,0.4}));
        ASSERT_FALSE(bool(R)) << c.what << " ended as a minimum";
        EXPECT_EQ(R.Error().why, Failure::Why::Cost) << c.what << ": " << R.Error().details;
        EXPECT_NE(R.Error().details.find("not finite"), std::string::npos) << c.what << ": " << R.Error().details;
        EXPECT_EQ(S.evaluations, c.at) << c.what << ": nothing is evaluated after it";
        EXPECT_EQ(R.Error().history.size(), c.at) << c.what;
        EXPECT_FALSE(R.Error().history.back().accepted) << c.what;
    }
}

// A rejected step that taught the stepper nothing (the slope ROSE against the step, so the pair is not a curvature) leaves the model as it
// was, and the radius is then all that can change the next proposal: it must be cut below the step that failed, not below itself.  A
// ripple on a slope: q = 0.001 is a step 300 times shorter than the radius, and the cost rises there.
TEST_P(BothSteppers, ARejectedStepIsNotEvaluatedAgain)
{
    const double k=2.0*std::numbers::pi/0.0018;
    Model S(1, [=](const rvec_t& q){return -q[0]+0.01*(1.0-std::cos(k*q[0]));}, [=](const rvec_t& q){return Vec({-1.0+0.01*k*std::sin(k*q[0])});});
    auto stepper=Make(1000.0);
    auto R=Minimize(S, *stepper, Tight(12), Vec({0.0}));
    ASSERT_GE(S.visited.size(), 3u);
    for (size_t i=0;i<S.visited.size();++i)
        for (size_t j=i+1;j<S.visited.size();++j)
            EXPECT_NE(S.visited[i][0], S.visited[j][0]) << "evaluations " << i << " and " << j << " are the same point";
}

TEST(Minimize, TheTrustRadiiAreOrdered)
{
    for (const TrustOptions bad : {TrustOptions{0.3, 1.0, 2.0}, TrustOptions{0.3, 1.0, 0.5}, TrustOptions{0.3, 0.2, 1e-6}, TrustOptions{0.3, 1.0, 0.0}})
        EXPECT_THROW(TrustRegion{bad}, std::invalid_argument) << "initial " << bad.initial << " max " << bad.max << " min " << bad.min;
    EXPECT_NO_THROW((TrustRegion{TrustOptions{0.3, 0.3, 0.3}})) << "a fixed radius is allowed";
    TrustRegion r({0.3, 1.0, 1e-3});
    r.ResetTo(7.0);  EXPECT_EQ(r.Radius(), 1.0);
    r.ResetTo(1e-9); EXPECT_EQ(r.Radius(), 1e-3);
    r.Reset();       EXPECT_EQ(r.Radius(), 0.3);
}

// A resumed run may stop before its first step (its start already meets the rule).  What it was handed must still be there to hand on, and
// it must say it took it: a relax rewrites its deck after every point.  One seed serves ONE run.
TEST(Minimize, ACarriedCurvatureOutlivesARunThatStopsAtItsStart)
{
    const rmat_t H=Coupled6();
    Model S=Bowl(H, Vec({0,0,0,0,0,0}));
    BFGS_RFO s(UnitCurvature());
    s.Seed({H, 0.07});
    ASSERT_EQ(s.Carried().curvature.rows(), 6u) << "handed in, not yet started";
    EXPECT_EQ(s.Carried().trustRadius, 0.07);
    auto R=Minimize(S, s, Tight(), Vec({0,0,0,0,0,0}));
    ASSERT_TRUE(bool(R)) << R.Error().details;
    ASSERT_EQ(R->Steps(), 0u);
    EXPECT_TRUE(s.Seeded());
    ASSERT_EQ(s.Carried().curvature.rows(), 6u);
    for (size_t i=0;i<6;++i) for (size_t j=0;j<6;++j) EXPECT_EQ(s.Carried().curvature(i,j), H(i,j));
    EXPECT_EQ(s.Carried().trustRadius, 0.07);
    Model again=Bowl(H, Vec({0,0,0,0,0,0}));
    ASSERT_TRUE(bool(Minimize(again, s, Tight(), Vec({0.18,-0.12,0.25,1.05,0.43,-0.32}))));
    EXPECT_FALSE(s.Seeded()) << "the seed was the first run's";
}

// The rule's TWO gradient thresholds, each alone: many components just inside the largest-component test still make a large gradient, and one
// large component may hide in a small rms.
TEST(Minimize, EachGradientThresholdOfTheRuleIsHeldByItself)
{
    const GradientStepValue rule(4.5e-4, 3.0e-4, 1.8e-3, 1e-6, 100);   // the 3 : 2 of the conventional sets
    using D=StoppingRule::Decision;
    const rvec_t even(9, 4.0e-4), small(9, 2.0e-4), step(9, 1e-5);
    rvec_t spike(9, 0.0); spike[4]=8.0e-4;                             // rms 2.7e-4
    EXPECT_EQ(rule.Judge({1, 1.0, even,  &step, 0.0}), D::Continue)  << "the largest component passes, the rms does not";
    EXPECT_EQ(rule.Judge({1, 1.0, spike, &step, 0.0}), D::Continue)  << "the rms passes, the largest component does not";
    EXPECT_EQ(rule.Judge({1, 1.0, -spike, &step, 0.0}), D::Continue) << "nor when that component points the other way";
    EXPECT_EQ(rule.Judge({1, 1.0, small, &step, 0.0}), D::Converged) << "both pass";
    EXPECT_EQ(rule.Judge({0, 1.0, even,  nullptr, 0.0}), D::Continue) << "the start is held to both as well";
}

// Each threshold decides one point alone, so two of them swapped, or one dropped, on the way through the factory shows.
TEST(Minimize, TheFactoryHandsOverEveryThreshold)
{
    const StoppingThresholds t{.maxGradient=1e-2, .rmsGradient=1e-3, .maxStep=1e-4, .valueChange=1e-5, .maxIterations=7};
    const std::unique_ptr<StoppingRule> rule=Factory(t);
    using D=StoppingRule::Decision;
    const rvec_t zero(400, 0.0), longStep(400, 1.0);
    auto spike=[](double x){rvec_t v(400, 0.0); v[0]=x; return v;};    // its rms is x/20
    const rvec_t even(400, 0.9e-3), over(400, 1.1e-3), step(400, 0.9e-4), stepOver(400, 1.1e-4);
    EXPECT_EQ(rule->Judge({1, 1.0, spike(0.9e-2), &zero, 0.0}),   D::Converged);
    EXPECT_EQ(rule->Judge({1, 1.0, spike(1.1e-2), &zero, 0.0}),   D::Continue) << "maxGradient; the rms is 5.5e-4";
    EXPECT_EQ(rule->Judge({1, 1.0, even, &zero, 0.0}),            D::Converged);
    EXPECT_EQ(rule->Judge({1, 1.0, over, &zero, 0.0}),            D::Continue) << "rmsGradient";
    EXPECT_EQ(rule->Judge({1, 1.0, zero, &step, 1.0}),            D::Converged);
    EXPECT_EQ(rule->Judge({1, 1.0, zero, &stepOver, 1.0}),        D::Continue) << "maxStep";
    EXPECT_EQ(rule->Judge({1, 1.0, zero, &longStep, 0.9e-5}),     D::Converged);
    EXPECT_EQ(rule->Judge({1, 1.0, zero, &longStep, 1.1e-5}),     D::Continue) << "valueChange";
    EXPECT_EQ(rule->Judge({6, 1.0, over, &zero, 0.0}),            D::Continue);
    EXPECT_EQ(rule->Judge({7, 1.0, over, &zero, 0.0}),            D::Budget)   << "maxIterations";
    // A threshold left out is 0, and refused by itself.
    auto refused=[](StoppingThresholds x){EXPECT_THROW((void)Factory(x), std::invalid_argument);};
    refused({                    .rmsGradient=1e-3, .maxStep=1e-4, .valueChange=1e-5});
    refused({.maxGradient=1e-2,                     .maxStep=1e-4, .valueChange=1e-5});
    refused({.maxGradient=1e-2,  .rmsGradient=1e-3,                .valueChange=1e-5});
    refused({.maxGradient=1e-2,  .rmsGradient=1e-3, .maxStep=1e-4, .valueChange=-1e-5});
}

// The radius schedule, one trial at a time.  Every prediction here is far above the noise.
TEST(Minimize, TheTrustRadiusFollowsItsSchedule)
{
    struct Case {const char* what; double from; Trial t; Verdict::Kind kind; double to;};
    const TrustOptions o{0.2, 1.0, 1e-3};
    using K=Verdict::Kind;
    for (const Case& c : {Case{"well predicted, held back by the radius: grows",    0.2,   {.change=-1.0, .predicted=-1.0, .noise=1e-6, .length=0.2,   .limited=true},  K::Accept,    0.4},
                          Case{"the same, near the largest radius: no further",     0.8,   {.change=-1.0, .predicted=-1.0, .noise=1e-6, .length=0.8,   .limited=true},  K::Accept,    1.0},
                          Case{"well predicted, a step inside the radius: held",    0.2,   {.change=-1.0, .predicted=-1.0, .noise=1e-6, .length=0.1,   .limited=false}, K::Accept,    0.2},
                          Case{"half of what was predicted: held",                  0.2,   {.change=-0.5, .predicted=-1.0, .noise=1e-6, .length=0.2,   .limited=true},  K::Accept,    0.2},
                          Case{"a tenth of what was predicted: shrinks",            0.2,   {.change=-0.1, .predicted=-1.0, .noise=1e-6, .length=0.2,   .limited=true},  K::Accept,    0.1},
                          Case{"the same, near the smallest radius: no further",    1.5e-3,{.change=-0.1, .predicted=-1.0, .noise=1e-6, .length=1.5e-3,.limited=true},  K::Accept,    1e-3},
                          Case{"below the noise the gradients judge: as promised",  0.2,   {.change= 9e-7, .slopeChange=-1e-7, .predicted=-1e-7, .noise=1e-6, .length=0.2, .limited=true},  K::Accept, 0.4},
                          Case{"the same, a step inside the radius: held",          0.2,   {.change= 9e-7, .slopeChange=-1e-7, .predicted=-1e-7, .noise=1e-6, .length=0.1, .limited=false}, K::Accept, 0.2},
                          Case{"the same, half of what was promised: held",         0.2,   {.change= 9e-7, .slopeChange=-5e-8, .predicted=-1e-7, .noise=1e-6, .length=0.2, .limited=true},  K::Accept, 0.2},
                          Case{"the same, uphill by the gradients: shrinks",        0.2,   {.change=-9e-7, .slopeChange= 1e-7, .predicted=-1e-7, .noise=1e-6, .length=0.2, .limited=true},  K::Accept, 0.1},
                          Case{"above the noise the gradients have no say",         0.2,   {.change=-1.0, .slopeChange= 1.0, .predicted=-1.0, .noise=1e-6, .length=0.2, .limited=true},      K::Accept, 0.4},
                          Case{"nor three times above it",                          0.2,   {.change=-3e-6, .slopeChange= 1.0, .predicted=-3e-6, .noise=1e-6, .length=0.2, .limited=true},    K::Accept, 0.4},
                          Case{"nor in a rise beyond the noise",                    0.2,   {.change= 1.0, .slopeChange=-1e-7, .predicted=-1e-7, .noise=1e-6, .length=0.2, .limited=true},    K::Reject, 0.05},
                          Case{"a rise: rejected, and cut harder",                  0.2,   {.change= 1.0, .predicted=-1.0, .noise=1e-6, .length=0.2,   .limited=true},  K::Reject,    0.05},
                          Case{"a rise at the smallest radius: the run is over",    1e-3,  {.change= 1.0, .predicted=-1.0, .noise=1e-6, .length=1e-3,  .limited=true},  K::Collapsed, 0.25e-3}})
    {
        TrustRegion r(o);
        r.ResetTo(c.from);
        EXPECT_EQ(r.Judge(c.t).kind, c.kind) << c.what;
        EXPECT_DOUBLE_EQ(r.Radius(), c.to) << c.what;
    }
}

namespace
{
//! A bowl whose step space TURNS from point to point (the plane across q, as a molecule's rotations turn with it), or is all of space.
class TurningSpaceBowl : public virtual Cost, public virtual Projected
{
public:
    explicit TurningSpaceBowl(bool turns) : itsTurns(turns) {}
    size_t Dimension() const override {return 3;}
    Outcome<CostValue, CostFailure> Evaluate(const rvec_t& q) override {return Outcome<CostValue, CostFailure>::Ok(At(q));}
    rvec_t Project(const rvec_t& q, const rvec_t& v) const override {return itsTurns ? rvec_t(v-(blazem::dot(q, v)/blazem::dot(q, q))*q) : v;}
    //! What the driver hands a stepper: the value and the projected gradient.
    CostValue At(const rvec_t& q) const {const rvec_t g=Vec({q[0]+0.3*q[1], 2.0*q[1]+0.3*q[0], 5.0*q[2]}); return {0.5*blazem::dot(q, g), Project(q, g)};}
private:
    bool itsTurns;
};
}

// WHAT ONE STEP TEACHES: the model afterwards maps the step s onto the gradient change y it measured (the secant condition), y taken in the
// step space of the point reached.  Also when the step is REJECTED: the evaluation is paid for, and what it measured still holds.
TEST_P(BothSteppers, AStepTeachesTheModelItsCurvatureAcceptedOrNot)
{
    for (bool turns : {false, true}) for (bool accepted : {true, false})
    {
        const std::string what=std::string(turns ? "a turning step space, " : "all of space, ")+(accepted ? "accepted" : "rejected");
        const TurningSpaceBowl S(turns);
        const rvec_t q=Vec({0.6,-0.5,0.4});
        const CostValue here=S.At(q);
        auto stepper=Make(12.0);   // far stiffer than the bowl: a short step, inside the radius
        stepper->Start(S, q);
        const Proposal p=stepper->Propose(q, here);
        ASSERT_EQ(p.step.size(), 3u) << what;
        ASSERT_FALSE(p.limited) << what;
        const rvec_t q1=q+p.step;
        CostValue there=S.At(q1);
        there.value=here.value+(accepted ? -0.1 : 0.1);   // the values only decide the verdict
        ASSERT_EQ(stepper->Tell(p.step, there, 0.0).kind, accepted ? Verdict::Kind::Accept : Verdict::Kind::Reject) << what;
        const rvec_t y=S.Project(q1, rvec_t(there.gradient-here.gradient));
        if (const auto* c=dynamic_cast<const CurvatureCarrier*>(stepper.get()))
            EXPECT_LT(blazem::norm(rvec_t(c->Carried().curvature*p.step-y)), 1e-12) << what;
        else
        {
            // No matrix to look at: ask for the step against the gradient y.  The model's answer is -s, along which the radius may cut it.
            const rvec_t& at= accepted ? q1 : q;
            const rvec_t back=S.Project(at, rvec_t(-p.step)), d=stepper->Propose(at, CostValue{there.value, y}).step;
            ASSERT_EQ(d.size(), 3u) << what;
            EXPECT_LT(blazem::norm(rvec_t(d/blazem::norm(d)-back/blazem::norm(back))), 1e-12) << what;
        }
    }
}

namespace
{
//! A slope whose "projector" halves every vector: not a projector, so no eigenvalue is 1 and the step space reads as empty, while the gradient is there.
class HalvingSlope : public virtual Cost, public virtual Projected
{
public:
    explicit HalvingSlope(double gradient) : itsGradient(gradient) {}
    size_t Dimension() const override {return 2;}
    Outcome<CostValue, CostFailure> Evaluate(const rvec_t& q) override {return Outcome<CostValue, CostFailure>::Ok({itsGradient*q[0], Vec({itsGradient, 0.0})});}
    rvec_t Project(const rvec_t&, const rvec_t& v) const override {return 0.5*v;}
private:
    double itsGradient;
};
//! A rule that is never content with a start.
class WantsAStep : public virtual StoppingRule
{
public:
    Decision Judge(const IterationState& s) const override {return s.step ? Decision::Converged : Decision::Continue;}
};
}

// AN EMPTY PROPOSAL IS NOT A MINIMUM BY ITSELF.  The driver used to call it converged, which only the stopping rule may say.
TEST(Minimize, NothingToProposeIsAMinimumOnlyIfTheRuleSaysSo)
{
    HalvingSlope S(1.0);
    BFGS_RFO bfgs;
    auto R=Minimize(S, bfgs, Tight(), Vec({0.0,0.0}));
    ASSERT_FALSE(bool(R)) << "a slope of 1 ended as a minimum";
    EXPECT_EQ(R.Error().why, Failure::Why::NothingMoves) << R.Error().details;
    EXPECT_EQ(R.Error().history.size(), 1u);
    // L-BFGS proposes nothing only where the gradient is exactly zero.  A rule that wants a step all the same does not get a minimum either.
    Model flat(2, [](const rvec_t&){return 0.0;}, [](const rvec_t&){return Vec({0.0,0.0});});
    L_BFGS lbfgs;
    auto F=Minimize(flat, lbfgs, WantsAStep(), Vec({0.0,0.0}));
    ASSERT_FALSE(bool(F));
    EXPECT_EQ(F.Error().why, Failure::Why::NothingMoves) << F.Error().details;
}

TEST(Minimize, TheSteppersRefuseOptionsThatMeanNothing)
{
    for (Algo a : {Algo::BFGS_RFO, Algo::L_BFGS})
    {
        EXPECT_THROW(Factory(a, {.initialCurvature= 0.0}), std::invalid_argument) << Name(a);
        EXPECT_THROW(Factory(a, {.initialCurvature=-1.0}), std::invalid_argument) << Name(a);
        EXPECT_THROW(Factory(a, {.trust={0.3, 0.1, 1e-6}}), std::invalid_argument) << Name(a);
    }
    EXPECT_THROW   (Factory(Algo::L_BFGS,   {.memory=0}), std::invalid_argument);
    EXPECT_NO_THROW(Factory(Algo::BFGS_RFO, {.memory=0})) << "it keeps no steps";
    EXPECT_THROW   (Factory(Algo(17)), std::invalid_argument) << "no such algorithm";
}

// THE FACTORY makes the algorithm it is asked for, and each option reaches it.
TEST_P(BothSteppers, TheFactoryHandsOverEveryOption)
{
    Model bowl=Bowl(Diag({1.0}), Vec({0.0}));
    const rvec_t q=Vec({1.0});
    auto first=[&](const StepperOptions& o)
    {
        auto s=Factory(GetParam(), o);
        s->Start(bowl, q);
        return s->Propose(q, *bowl.Evaluate(q));
    };
    EXPECT_EQ(Make()->Name(), GetParam()==Algo::BFGS_RFO ? "BFGS-RFO" : "L-BFGS");
    EXPECT_EQ(first({}).bound, 0.3);
    EXPECT_EQ(first({.trust={.initial=0.1}}).bound, 0.1);
    const double soft=blazem::norm(first({.trust={.initial=50.0, .max=50.0}, .initialCurvature=2.0}).step), stiff=blazem::norm(first({.trust={.initial=50.0, .max=50.0}, .initialCurvature=8.0}).step);
    EXPECT_GT(soft, 2.0*stiff) << "a stiffer first model takes a shorter first step";
    EXPECT_EQ(dynamic_cast<const CurvatureCarrier*>(Make().get())!=nullptr, GetParam()==Algo::BFGS_RFO);
}

namespace
{
//! The method of Barzilai and Borwein: the model's curvature is one number, taken from the last step.
class BarzilaiBorwein : public TrustStepperImp
{
public:
    BarzilaiBorwein() : TrustStepperImp(TrustOptions{}) {}
    std::string Name() const override {return "Barzilai-Borwein";}
protected:
    void Begin(const Cost&, const rvec_t&) override {itsCurvature=1.0;}
    Step Move(const rvec_t&, const rvec_t& g, double radius) override
    {
        const double length=blazem::norm(g)/itsCurvature;
        if (length==0.0) return {};
        const bool   cut=length>radius;
        const rvec_t s=-(cut ? radius/length : 1.0)/itsCurvature*g;
        return {s, blazem::dot(g, s)+0.5*itsCurvature*blazem::dot(s, s), cut};
    }
    void Learn(const rvec_t& s, const rvec_t&, double sy) override {itsCurvature=sy/blazem::dot(s, s);}
private:
    double itsCurvature=1.0;
};
}

// A NEW ALGORITHM is its model and nothing else: the common half does the rest, unchanged (the open-closed principle).
TEST(Minimize, ANewAlgorithmSuppliesOnlyItsModel)
{
    Model bowl=Bowl(Diag({1.0, 2.0, 5.0}), Vec({0,0,0}));
    BarzilaiBorwein s;
    const auto R=Minimize(bowl, s, GradientStepValue(1e-8, 1e-8, 1e-4, 1e-12, 200), Vec({1.0, -1.0, 0.5}));
    ASSERT_TRUE(bool(R)) << R.Error().details;
    EXPECT_LT(blazem::norm(R->q), 2e-8);
}

// THE MODEL'S PROMISE is the whole quadratic, not its slope alone.  Here the model is exact, so a step cut by the radius comes out exactly as promised and the radius doubles.
// By the slope alone the promise would be 0.15 for a gain of 0.105: a ratio of 0.7, and no growth.
TEST_P(BothSteppers, AnExactModelIsTrustedFurther)
{
    Model S=Bowl(Diag({1.0, 1.0}), Vec({0,0}));
    auto stepper=Make(1.0);
    const rvec_t q=Vec({0.5, 0.0});
    const CostValue here=*S.Evaluate(q);
    stepper->Start(S, q);
    const Proposal p=stepper->Propose(q, here);
    ASSERT_TRUE(p.limited);
    EXPECT_EQ(p.bound, 0.3);
    EXPECT_NEAR(blazem::norm(p.step), 0.3, 1e-14);
    const rvec_t q1=q+p.step;
    const CostValue there=*S.Evaluate(q1);
    ASSERT_NEAR(there.value-here.value, -0.105, 1e-14);
    ASSERT_EQ(stepper->Tell(p.step, there, 0.0).kind, Verdict::Kind::Accept);
    EXPECT_EQ(stepper->Propose(q1, there).bound, 0.6);
    // Half of what the model promised: neither good enough to grow nor bad enough to shrink.
    stepper->Start(S, q);
    const Proposal again=stepper->Propose(q, here);
    ASSERT_EQ(stepper->Tell(again.step, CostValue{here.value-0.5*0.105, there.gradient}, 0.0).kind, Verdict::Kind::Accept);
    EXPECT_EQ(stepper->Propose(q1, there).bound, 0.3);
}

// A STEPPER STARTS EACH RUN AFRESH: the radius and what it learned belong to the run before, unless they are handed over on purpose (CurvatureCarrier).
TEST_P(BothSteppers, ANewRunForgetsTheLast)
{
    Model S=Bowl(Diag({1.0, 3.0}), Vec({0,0}));
    auto stepper=Make(2.0);
    const rvec_t q=Vec({2.0, 0.5});
    const CostValue here=*S.Evaluate(q);
    stepper->Start(S, q);
    const Proposal first=stepper->Propose(q, here);
    const rvec_t q1=q+first.step;
    const CostValue there=*S.Evaluate(q1);
    ASSERT_EQ(stepper->Tell(first.step, there, 0.0).kind, Verdict::Kind::Accept);
    const Proposal second=stepper->Propose(q, here);   // asked the same question
    ASSERT_GT(second.bound, first.bound) << "the run did not change the radius: the test shows nothing";
    ASSERT_GT(blazem::norm(rvec_t(second.step/blazem::norm(second.step)-first.step/blazem::norm(first.step))), 1e-3) << "nor the model";
    stepper->Start(S, q);
    const Proposal fresh=stepper->Propose(q, here);
    EXPECT_EQ(fresh.bound, first.bound);
    EXPECT_EQ(blazem::norm(rvec_t(fresh.step-first.step)), 0.0);
}

// A step along which the slope FELL is not a curvature a quasi-Newton model can hold: the model stays as it was.
TEST_P(BothSteppers, ANegativeCurvatureTeachesNothing)
{
    Model S=Bowl(Diag({1.0, 1.0}), Vec({0,0}));
    const rvec_t q=Vec({0.2, 0.1});
    const CostValue here=*S.Evaluate(q);
    auto stepper=Make(2.0);
    stepper->Start(S, q);
    const Proposal before=stepper->Propose(q, here);
    ASSERT_FALSE(before.limited);
    ASSERT_EQ(stepper->Tell(before.step, CostValue{here.value-1.0, rvec_t(here.gradient-before.step)}, 0.0).kind, Verdict::Kind::Accept);
    const Proposal after=stepper->Propose(q, here);   // asked the same question
    ASSERT_EQ(after.step.size(), 2u);
    EXPECT_LT(blazem::norm(rvec_t(after.step-before.step)), 1e-15);
}

namespace
{
//! Records the noise it is told; proposes one step and accepts it.
class Listener : public virtual Stepper
{
public:
    std::string                Name() const override {return "listener";}
    std::optional<std::string> Refuse(const Cost&) const override {return std::nullopt;}
    void     Start  (const Cost&, const rvec_t&) override {}
    Proposal Propose(const rvec_t&, const CostValue&) override {return {Vec({1.0}), 0.0, false};}
    Verdict  Tell   (const rvec_t&, const CostValue&, double noise) override {heard=noise; return {};}
    double heard=-1.0;
};
//! f = 2 + q, whose noise depends on where it is and on the value found there.
class PlacedNoise : public virtual Cost, public virtual ValueNoise
{
public:
    size_t Dimension() const override {return 1;}
    Outcome<CostValue, CostFailure> Evaluate(const rvec_t& q) override {return Outcome<CostValue, CostFailure>::Ok({2.0+q[0], Vec({1.0})});}
    double Noise(const rvec_t& q, double value) const override {return 0.25+q[0]+10.0*value;}
};
}

// The noise of a CHANGE is that of both its ends, each asked at its own point.
TEST(Minimize, TheNoiseOfATrialIsThatOfBothItsEnds)
{
    Listener hears;
    PlacedNoise S;
    (void)Minimize(S, hears, Tight(1), Vec({0.0}));
    EXPECT_DOUBLE_EQ(hears.heard, (0.25+0.0+20.0)+(0.25+1.0+30.0));
    Model exact(1, [](const rvec_t& q){return -2.0-q[0];}, [](const rvec_t&){return Vec({-1.0});});   // it states none: roundoff, of the size of the value
    (void)Minimize(exact, hears, Tight(1), Vec({0.0}));
    EXPECT_DOUBLE_EQ(hears.heard, RoundoffNoise(2.0)+RoundoffNoise(3.0));
    EXPECT_DOUBLE_EQ(RoundoffNoise(-2.0), 32.0*std::numeric_limits<double>::epsilon());
}

// A gradient that vanishes where the value is HIGHER is not the value's gradient there.  The run says so, and where it stood.
TEST_P(BothSteppers, AZeroGradientAtAHigherValueIsNotAMinimum)
{
    const rvec_t start=Vec({0.5, 0.0});
    Model S(2, [&](const rvec_t& q){return q[0]==start[0] ? 0.0 : 1.0;}, [&](const rvec_t& q){return q[0]==start[0] ? Vec({1.0, 0.0}) : Vec({0.0, 0.0});});
    auto stepper=Make();
    auto R=Minimize(S, *stepper, GradientStepValue(1e-7, 1e-7, 1.0, 0.0, 50), start);   // content with any step
    ASSERT_FALSE(bool(R)) << "ended at value " << R->value;
    EXPECT_EQ(R.Error().why, Failure::Why::GradientDisagrees) << R.Error().details;
    EXPECT_EQ(S.evaluations, 2u);
    ASSERT_EQ(R.Error().q.size(), 2u);
    EXPECT_EQ(R.Error().q[0], start[0]);
}

namespace
{
//! The conventional rule, which also writes down the value changes it is told.
class WritesChanges : public virtual StoppingRule
{
public:
    Decision Judge(const IterationState& s) const override {if (s.step) heard.push_back(s.valueChange); return itsRule.Judge(s);}
    mutable std::vector<double> heard;
private:
    GradientStepValue itsRule=Tight();
};
}

// The gradient is exactly zero after one long step.  L-BFGS then has nothing to propose; the rule, asked again without a step, is content.
TEST(Minimize, ARunThatLandsOnTheMinimumStopsThere)
{
    Model S=Bowl(Diag({1.0, 1.0}), Vec({0,0}));
    L_BFGS lbfgs({.trust={}, .initialCurvature=1.0, .memory=8});
    const WritesChanges rule;
    auto R=Minimize(S, lbfgs, rule, Vec({0.25, 0.0}));
    ASSERT_TRUE(bool(R)) << R.Error().details;
    EXPECT_EQ(S.evaluations, 2u);
    EXPECT_EQ(R->q[0], 0.0);
    EXPECT_EQ(R->history.at(1).stepLength, 0.25);
    ASSERT_EQ(rule.heard.size(), 1u);
    EXPECT_EQ(rule.heard[0], -0.03125) << "a fall is a negative change";
}

namespace
{
//! Two wells at x = -1 and 1 with a ridge between them, and its exact second derivatives as the model.
class TwoWells : public virtual Cost, public virtual ModelHessian
{
public:
    size_t Dimension() const override {return 2;}
    Outcome<CostValue, CostFailure> Evaluate(const rvec_t& q) override
    {
        const double x=q[0], y=q[1];
        return Outcome<CostValue, CostFailure>::Ok({0.25*(x*x-1.0)*(x*x-1.0)+0.5*y*y, Vec({x*(x*x-1.0), y})});
    }
    rvec_t ApplyH0(const rvec_t& q, const rvec_t& v) const override {return Vec({(3.0*q[0]*q[0]-1.0)*v[0], v[1]});}
};
}

// THE RATIONAL-FUNCTION STEP GOES DOWNHILL whatever the curvature: from near the ridge, where Newton's step climbs to its top, into the well.
TEST(Minimize, AModelThatCurvesDownIsLeftDownhill)
{
    TwoWells S;
    BFGS_RFO bfgs;
    const rvec_t start=Vec({0.1, 0.2});
    bfgs.Start(S, start);
    const Proposal p=bfgs.Propose(start, *S.Evaluate(start));
    EXPECT_GT(p.step[0], 0.0) << "away from the ridge";
    EXPECT_LT(p.step[1], 0.0) << "down the other way too";
    auto R=Minimize(S, bfgs, Tight(), start);
    ASSERT_TRUE(bool(R)) << R.Error().details;
    EXPECT_NEAR(R->q[0], 1.0, 1e-6);
    // ON the ridge the slope along it is zero, the lowest eigenvector is the ridge's own direction with no share in the last component, and there is no rational-function
    // step at all: steepest descent then.
    const rvec_t top=Vec({0.0, 0.2});
    BFGS_RFO onTop;
    onTop.Start(S, top);
    const Proposal d=onTop.Propose(top, *S.Evaluate(top));
    EXPECT_NEAR(d.step[0], 0.0, 1e-15);
    EXPECT_NEAR(d.step[1], -0.2, 1e-15);
}

// L-BFGS remembers only so many pairs: what it learned before them leaves no trace.
TEST(Minimize, TheOldestPairsAreForgotten)
{
    const Model S=Bowl(Diag({1.0, 2.0, 5.0}), Vec({0,0,0}));
    const rvec_t q=Vec({0.01, 0.02, -0.01}), zero=Vec({0,0,0});
    const std::vector<std::pair<rvec_t, rvec_t>> pairs{{Vec({0.1,0,0}), Vec({0.4,0.1,0})}, {Vec({0,0.1,0}), Vec({0,0.2,0.1})}, {Vec({0,0.1,0.1}), Vec({0.1,0.2,0.5})}};
    auto after=[&](size_t memory, size_t first)
    {
        L_BFGS l({.trust={}, .initialCurvature=1.0, .memory=memory});
        l.Start(S, zero);
        for (size_t k=first;k<pairs.size();++k)
        {
            (void)l.Propose(zero, CostValue{0.0, q});
            EXPECT_EQ(l.Tell(pairs[k].first, CostValue{0.0, rvec_t(q+pairs[k].second)}, 1.0).kind, Verdict::Kind::Accept);
        }
        return l.Propose(zero, CostValue{0.0, q}).step;
    };
    EXPECT_EQ(blazem::norm(rvec_t(after(2, 0)-after(2, 1))), 0.0) << "the first of three pairs is gone";
    EXPECT_GT(blazem::norm(rvec_t(after(3, 0)-after(3, 1))), 1e-4) << "with room for three it counts";
}

// A seed is made symmetric, and one without a radius starts from the usual one.
TEST(Minimize, ASeedIsTakenAsItIsMeant)
{
    Model S=Bowl(Diag({1.0, 1.0}), Vec({0,0}));
    BFGS_RFO s;
    rmat_t H=Diag({2.0, 3.0}); H(0,1)=0.5;
    s.Seed({H, 0.0});
    s.Start(S, Vec({0.1, 0.1}));
    EXPECT_TRUE(s.Seeded());
    EXPECT_EQ(s.Carried().curvature(0,1), 0.25);
    EXPECT_EQ(s.Carried().curvature(1,0), 0.25);
    EXPECT_EQ(s.Carried().curvature(1,1), 3.0);
    EXPECT_EQ(s.Carried().trustRadius, 0.3);
}

// So is a cost's own model: an ApplyH0 that is symmetric only to its roundoff, or not at all, gives a symmetric curvature.
TEST(Minimize, ACostsModelIsMadeSymmetric)
{
    class Lopsided : public virtual Cost, public virtual ModelHessian
    {
    public:
        size_t Dimension() const override {return 2;}
        Outcome<CostValue, CostFailure> Evaluate(const rvec_t& q) override {return Outcome<CostValue, CostFailure>::Ok({0.5*blazem::dot(q, q), q});}
        rvec_t ApplyH0(const rvec_t&, const rvec_t& v) const override {return Vec({2.0*v[0]+0.5*v[1], 3.0*v[1]});}
    } S;
    BFGS_RFO s;
    s.Start(S, Vec({0.1, 0.1}));
    EXPECT_EQ(s.Carried().curvature(0,1), 0.25);
    EXPECT_EQ(s.Carried().curvature(1,0), 0.25);
}

// The client's own failure is the LAST evaluation's: a later success clears it, and a number that is not finite is not one.
TEST(Minimize, TheTypedFailureIsTheLastEvaluations)
{
    TypedBowl S;
    const rvec_t q=Vec({1,1,1});
    (void)S.Evaluate(q); (void)S.Evaluate(q);
    EXPECT_FALSE(S.LastFailure().has_value());
    const auto third=S.Evaluate(q);
    ASSERT_FALSE(bool(third));
    EXPECT_EQ(third.Error().details, "typed model failure");
    ASSERT_TRUE(S.LastFailure().has_value());
    EXPECT_EQ(S.LastFailure()->code, 42);
    BFGS_RFO bfgs;
    auto R=Minimize(S, bfgs, Tight(), Vec({std::numeric_limits<double>::infinity(),1,1}));
    ASSERT_FALSE(bool(R));
    EXPECT_EQ(R.Error().why, Failure::Why::Cost);
    EXPECT_FALSE(R.Error().cost.has_value()) << "the cost answered; the number was the trouble";
}

namespace
{
//! A bowl in one dimension whose value is known no better than \a noise at each point, as a self-consistent energy is; each value IS off, by up to that much.
class NoisyBowl : public Model, public virtual ValueNoise
{
public:
    NoisyBowl(double k, double noise)
        : Model(1, [this,k,noise](const rvec_t& q){return 0.5*k*q[0]*q[0]+0.9*noise*std::sin(12.9898*double(evaluations));}, [k](const rvec_t& q){return Vec({k*q[0]});}), itsNoise(noise) {}
    double Noise(const rvec_t&, double) const override {return itsNoise;}
private:
    double itsNoise;
};

std::unique_ptr<Stepper> MakeWithTrust(Algo a, const TrustOptions& trust)
{
    return Factory(a, {.trust=trust});
}
}

// THE CHANGE FROM THE GRADIENTS is half the sum of the two slopes along the step.  A bowl 1.8 times as stiff as the model thinks gains a fifth of what the model promises, so the radius halves.
// The sum without the half would say two fifths, and the first slope alone twice the promise: both would leave the radius as it is.
TEST_P(BothSteppers, BelowTheNoiseBothSlopesJudgeTheStep)
{
    Model bowl=Bowl(Diag({1.8}), Vec({0.0}));
    const rvec_t q=Vec({0.01});
    auto stepper=Make(1.0);
    stepper->Start(bowl, q);
    const CostValue here=*bowl.Evaluate(q);
    const Proposal p=stepper->Propose(q, here);
    ASSERT_FALSE(p.limited);
    const rvec_t q1=q+p.step;
    ASSERT_EQ(stepper->Tell(p.step, *bowl.Evaluate(q1), 1.0).kind, Verdict::Kind::Accept);   // the noise is far above every value here
    EXPECT_DOUBLE_EQ(stepper->Propose(q1, *bowl.Evaluate(q1)).bound, 0.5*p.bound);
}

// A SMALL RADIUS GROWS BACK, also where no step's change can be seen in the values.  The numbers are a relaxation's at eps 1e-5: a soft mode of
// curvature 0.1, 0.3 from its minimum, values good to 5e-6.  Judged by the values alone the radius was held, and 200 steps from 1e-6 covered 2e-4.
TEST_P(BothSteppers, ASmallRadiusGrowsBackBelowTheValueNoise)
{
    NoisyBowl S(0.1, 5e-6);
    TrustOptions trust; trust.initial=trust.min;
    auto stepper=MakeWithTrust(GetParam(), trust);
    report::Begin("small radius");
    auto R=Minimize(S, *stepper, GradientStepValue(4.5e-4, 3.0e-4, 1.8e-3, 1e-5, 200), Vec({0.3}));
    const report::json rows=report::CurrentRunReport().at("optimizer");
    report::End();
    ASSERT_TRUE(bool(R)) << R.Error().details << "; last radius " << R.Error().history.back().bound << ", at q " << S.visited.back()[0];
    EXPECT_LE(R->Steps(), 25u) << "about 18 doublings from 1e-6 to 0.3";
    EXPECT_LT(std::fabs(R->q[0]), 4.5e-3) << "the gradient's threshold over the curvature";
    // The report says who judged each step: the gradients while it was too short for the values, the values once it was not.
    ASSERT_EQ(rows.size(), R->history.size());
    size_t byGradients=0, byValue=0;
    for (size_t k=1;k<rows.size();++k)
    {
        const std::string by=rows[k].at("judgedBy");
        EXPECT_TRUE(by=="gradients" || by=="value") << by;
        ++(by=="gradients" ? byGradients : byValue);
        const double promise=0.1*0.3*rows[k].at("stepLength").get<double>();   // at most
        if (promise<1e-5) { EXPECT_EQ(by, "gradients") << "step " << k; }
        EXPECT_FALSE(rows[k].contains("reset")) << "step " << k;
    }
    EXPECT_GT(byGradients, 5u);
    EXPECT_GT(byValue, 0u);
}

namespace
{
//! A cost that breaks: from the \a from-th evaluation on every value is 10 too high, more than the bowls here are deep, and every gradient off by up to \a wrong, as when a calculation starts to converge to a wrong solution.
class Breaking : public virtual Cost
{
public:
    Breaking(Cost& c, size_t from, double wrong) : itsCost(c), itsFrom(from), itsWrong(wrong) {}
    size_t Dimension() const override {return itsCost.Dimension();}
    Outcome<CostValue, CostFailure> Evaluate(const rvec_t& q) override
    {
        auto e=itsCost.Evaluate(q);
        CostValue v=e.TakeValue();
        if (++evaluations>=itsFrom)
        {
            v.value+=10.0;
            for (size_t i=0;i<v.gradient.size();++i) v.gradient[i]+=itsWrong*std::sin(12.9898*double(evaluations)+78.233*double(i+1));
        }
        return Outcome<CostValue, CostFailure>::Ok(v);
    }
    size_t evaluations=0;
private:
    Cost& itsCost; size_t itsFrom; double itsWrong;
};
}

// WHAT A COLLAPSED RUN HANDS ON: the curvature it had at its last accepted point, to the last bit, and the initial radius.  The collapse itself is
// a dozen ever shorter steps, and a gradient wrong by 0.05 over a step of 1e-6 writes curvatures of 1e4 and more: carried on, those made two of four relaxations
// of hydrogen peroxide fail (MolecularRelaxation.HFPeroxideGoesOnAfterACollapse_Long is that case).
TEST(Minimize, ACollapsedRunHandsOnItsLastGoodModel)
{
    const rmat_t A=Coupled6();
    const rvec_t zero=Vec({0,0,0,0,0,0}), start=Vec({0.18,-0.12,0.25,1.05,0.43,-0.32});
    for (double wrong : {0.0, 1e-3, 0.05}) for (size_t from : {2, 4})
    {
        const std::string what="gradients wrong by "+std::to_string(wrong)+" from evaluation "+std::to_string(from);
        Model good=Bowl(A, zero);
        Breaking bad(good, from, wrong);
        StepperOptions o=UnitCurvature(); o.trust.initial=0.25;
        BFGS_RFO broken(o);
        report::Begin("collapse");
        auto R=Minimize(bad, broken, Tight(), start);
        const report::json rows=report::CurrentRunReport().at("optimizer");
        report::End();
        ASSERT_FALSE(bool(R)) << what;
        ASSERT_EQ(R.Error().why, Failure::Why::TrustCollapsed) << what << ": " << R.Error().details;
        size_t accepted=0;
        for (const auto& i : R.Error().history) accepted+=i.accepted;
        ASSERT_EQ(accepted, from-1) << what << ": every point after the break was rejected";

        // The same run, stopped by its budget at that point: its curvature is what the collapsed one must hand on.
        Model again=Bowl(A, zero);
        BFGS_RFO stopped(o);
        const auto B=Minimize(again, stopped, Tight(from-2), start);
        ASSERT_FALSE(bool(B)) << what;
        EXPECT_EQ(B.Error().q, R.Error().q) << what;
        EXPECT_EQ(broken.Carried().curvature, stopped.Carried().curvature) << what;
        EXPECT_EQ(broken.Carried().trustRadius, 0.25) << what << ": the initial radius";

        // The report: only the last trial fired the reset.
        for (size_t k=0;k<rows.size();++k) EXPECT_EQ(rows[k].contains("reset"), k+1==rows.size()) << what << ", row " << k;

        // And a run that goes on from there does so as well as one that was never broken.
        Model healthy=Bowl(A, zero);
        BFGS_RFO next(o);
        next.Seed(broken.Carried());
        const auto N=Minimize(healthy, next, Tight(), R.Error().q);
        ASSERT_TRUE(bool(N)) << what << ": " << N.Error().details;
        Model whole=Bowl(A, zero);
        BFGS_RFO never(o);
        const auto W=Minimize(whole, never, Tight(), start);
        ASSERT_TRUE(bool(W));
        EXPECT_LE(N->Steps()+from-2, W->Steps()+3) << what;
    }
}

// A collapse before any step was accepted hands on the model that the run started with: the seed.
TEST(Minimize, ARunThatNeverMovedHandsOnItsSeed)
{
    Model good=Bowl(Diag({1.0, 4.0}), Vec({0,0}));
    Breaking bad(good, 2, 0.05);
    BFGS_RFO s;
    const rmat_t H=Diag({1.5, 3.0});
    s.Seed({H, 0.1});
    const auto R=Minimize(bad, s, Tight(), Vec({0.4, 0.3}));
    ASSERT_FALSE(bool(R));
    ASSERT_EQ(R.Error().why, Failure::Why::TrustCollapsed) << R.Error().details;
    EXPECT_EQ(s.Carried().curvature, H);
    EXPECT_EQ(s.Carried().trustRadius, TrustOptions{}.initial);
}

INSTANTIATE_TEST_SUITE_P(Minimize, BothSteppers, ::testing::Values(Which{Algo::BFGS_RFO}, Which{Algo::L_BFGS}),
                         [](const ::testing::TestParamInfo<Which>& i){return Name(i.param);});
