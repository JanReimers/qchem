// File: Calculation/tests/ConditioningVerdict.C  POLICY ConditioningVerdict (qchem.ConditioningVerdictPolicy) on the MEASURED readings it was
// calibrated from (lane S 2026-12-17, ConditioningMeasure.* on lane-s-condmeasure): the prediction, the quiet cases, the refusals.
#include <gtest/gtest.h>
#include <cmath>
#include <string>
#include <span>
#include <vector>
import qchem.ConditioningVerdictPolicy;
import qchem.Policy;
import qchem.Reporting;
import qchem.Blaze;   // the synthetic S and its eigensolve (ItReadsOnlyTheDirectionsTheOrthoRetains)

using namespace qchem;
using namespace qchem::policy;

namespace
{
ConditioningInputs Inputs(double aliasShift, double x, double frontier, bool smeared=false)
{
    ConditioningInputs in;
    in.alias.maxShift=aliasShift; in.alias.lambda=7e-7; in.alias.weyl=4e2;
    in.xRun=x; in.frontier=frontier; in.smeared=smeared; in.target=6e-5; in.lambdaMin=7e-7;
    return in;
}
}

// beta-MnO2 dense-d end to end (decks/panel/MnO2_dD_Default.json, lane S 2026-12-17, its pilot's three rounds): the frontier is the GAP
// (64 mHa: the deck's kT 1e-3 stands in only for a metal), so the limit is 1.61e-2.  Round 0 at x 4.0 read 0.1316 -> x 7.0 (delivered 8.1);
// round 1 at x 8.1 read 6.61e-2, a sub-floor slope from round 0 (the plateau) -> one plateau step, x 13.1 (delivered 16.0); round 2 at x 16.0
// read 3.99e-3: MET.  The run converged at -93.4407315 (the vendored state's -93.4407483).
TEST(ConditioningVerdict, DenseDClimbsToARasterThatMeetsItsGap)
{
    report::Run run("ConditioningVerdict dense-d");
    const double gap=0.0643;
    const ConditioningDecision r0=JudgeConditioning(Inputs(0.1316, 4.0, gap));
    EXPECT_GT(r0.xRaster, 4.0);
    EXPECT_LT(r0.xRaster, 9.0) << "from the floor slope: ln(0.1316 / 0.0161) / 0.7 = 3.0 above x 4";
    ConditioningInputs i1=Inputs(6.61e-2, 8.1, gap); i1.before=std::pair{4.0, 0.1316};
    EXPECT_NEAR(JudgeConditioning(i1).xRaster, 8.1+kConditioningPlateauStep, 1e-9) << "the plateau: one step";
    ConditioningInputs i2=Inputs(3.99e-3, 16.0, gap); i2.before=std::pair{8.1, 6.61e-2};
    const ConditioningDecision r2=JudgeConditioning(i2);
    EXPECT_EQ(r2.xRaster, 0.0) << "met at x 16";
    EXPECT_FALSE(r2.ballUp);
    // Held to the smearing width instead (a metal), the same x 14 reading of the sweep (2.0e-3 against 2.5e-4) would ask for x ~17: still
    // under the cap, and the sweep's own decay (c 0.77) meets it there.
    const ConditioningDecision metal=JudgeConditioning(Inputs(1.97e-3, 14.0, 1e-3, true));
    EXPECT_GE(metal.xRaster, 16.5);
    EXPECT_LE(metal.xRaster, kConditioningXCap);
    EXPECT_LT(1.97e-3*std::exp(-0.77*(metal.xRaster-14.0)), 1e-3/kConditioningStabilityMargin);
}

// From the plateau (x 4: 0.136) the floor slope predicts a raster past the plateau, never one inside it.
TEST(ConditioningVerdict, FromThePlateauThePredictionLeavesIt)
{
    report::Run run("ConditioningVerdict plateau");
    const double x=PredictConditioningRaster(0.136, 4.0, 2.5e-4, std::nullopt);
    EXPECT_GT(x, 9.0) << "the measured plateau ends near x 9";
    EXPECT_GE(PredictConditioningRaster(6.3e-2, 9.0, 2.5e-4, std::pair{4.0, 0.136}), 9.0+kConditioningPlateauStep) << "a sub-floor slope: the plateau step";
    EXPECT_EQ(PredictConditioningRaster(1e-5, 20.0, 2.5e-4, std::nullopt), 0.0) << "a reading under the limit demands nothing";
}

// NaF (gap 0.23) from x 8 up and LiCoO2 DZVP (gap 0.132) from x 5 up are QUIET: no raise, no ball (measured 2.4e-2 / 2.0e-2 and below).
TEST(ConditioningVerdict, NaFAndLiCoO2DZVPAreQuietFromAModestRaster)
{
    report::Run run("ConditioningVerdict quiet");
    for (auto [shift, x, gap] : {std::tuple{2.36e-2, 8.0, 0.2305}, std::tuple{2.11e-4, 8.0, 0.2305}, std::tuple{1.98e-2, 5.0, 0.1318}, std::tuple{4.85e-5, 10.0, 0.1318}})
    {
        ConditioningInputs in=Inputs(shift, x, gap); in.target=1e-4;
        const ConditioningDecision d=JudgeConditioning(in);
        EXPECT_EQ(d.xRaster, 0.0) << "x " << x << " shift " << shift;
        EXPECT_FALSE(d.ballUp);
    }
    // ... and their starting rasters are NOT quiet: NaF x 0 reads 0.27 against 0.23, LiCoO2 DZVP x 0 0.108 against 0.132.
    EXPECT_GT(JudgeConditioning(Inputs(0.27, 0.0, 0.2305)).xRaster, 0.0);
    EXPECT_GT(JudgeConditioning(Inputs(0.108, 0.0, 0.1318)).xRaster, 0.0);
}

// A STATED raster that breaches is REFUSED by name, with the key to raise; so is a breach at the cap (the basis, not the raster).
TEST(ConditioningVerdict, AStatedCoarseRasterAndTheCapAreRefusedByName)
{
    report::Run run("ConditioningVerdict refusals");
    ConditioningInputs stated=Inputs(0.136, 4.0, 1e-3, true); stated.rasterStated=true;
    try { (void)JudgeConditioning(stated); ADD_FAILURE() << "a stated coarse raster on dense-d is refused"; }
    catch (const policy::Refused& e)
    {
        const std::string w=e.what();
        EXPECT_EQ(e.Name(), "ConditioningVerdict") << w;
        EXPECT_NE(w.find("rasterX"), std::string::npos) << "names the key: " << w;
        EXPECT_NE(w.find("To fix this, please"), std::string::npos) << w;
    }
    ConditioningInputs cap=Inputs(5e-3, kConditioningXCap, 1e-3, true);
    try { (void)JudgeConditioning(cap); ADD_FAILURE() << "a breach at the cap is the basis's"; }
    catch (const policy::Refused& e)
    {
        const std::string w=e.what();
        EXPECT_NE(w.find("trim"), std::string::npos) << "names the trim: " << w;
        EXPECT_NE(w.find("1e-6"), std::string::npos) << "cites the [basis trim] floor: " << w;
    }
    // A STATED ball that breaches is honoured and warned (the ball's own stated-miss rule), never raised.
    ConditioningInputs ball=Inputs(1e-6, 14.0, 1e-3, true); ball.ball.maxShift=1e-2; ball.ballStated=true;
    EXPECT_FALSE(JudgeConditioning(ball).ballUp);
}

// With no frontier to hold (a hole, or a metal at kT 0) stability is not judged; accuracy still is.
TEST(ConditioningVerdict, NoFrontierJudgesAccuracyOnly)
{
    report::Run run("ConditioningVerdict no frontier");
    ConditioningInputs in=Inputs(0.5, 4.0, 0.0);
    EXPECT_EQ(JudgeConditioning(in).xRaster, 0.0) << "no gap: the shift alone decides nothing";
    in.alias.occShift=1e-3;   // over the target 6e-5
    EXPECT_GT(JudgeConditioning(in).xRaster, 4.0) << "the accuracy miss raises one rung";
}

// WHICH directions the verdict reads (lane H 2026-12-22; Li bcc ccGRB-Q under Eigen 1e-6, cloud 20261222-162235): a synthetic S = V diag(λ) V^T
// with a NULL direction (2.5e-13, as ccGRB-Q's) and a near-null one (2e-7) below an Eigen ortho's drop floor 1e-6.  The verdict must read the
// four smallest eigen-directions ABOVE the floor -- the ones the SCF keeps -- and under a pivoted Cholesky (floor 0) the four smallest, null included.
TEST(ConditioningVerdict, ItReadsOnlyTheDirectionsTheOrthoRetains)
{
    const std::vector<double> lam{2.5e-13, 2e-7, 1.13e-6, 5e-6, 1e-4, 0.1, 0.7, 1.9};
    const size_t n=lam.size();
    // a dense orthogonal V (a Householder reflection), so S is not diagonal and the picker meets S's own eigensolve
    rvec_t h(n); for (size_t i=0;i<n;i++) h[i]=1.0+0.37*i;
    const double hh=blazem::dot(h,h);
    rmat_t V(n,n);
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) V(i,j)=(i==j ? 1.0 : 0.0)-2.0*h[i]*h[j]/hh;
    hmat_t<double> S(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) { double v=0.0; for (size_t k=0;k<n;k++) v+=V(i,k)*lam[k]*V(j,k); S(i,j)=v; }
    rvec_t w; rmat_t U;
    blazem::eigen(S, w, U);   // ascending
    ASSERT_EQ(w.size(), n);
    for (size_t k=0;k<n;k++) EXPECT_NEAR(w[k], lam[k], 1e-14*lam.back()) << "the synthetic S's spectrum, k " << k;

    const std::span<const double> ws(w.data(), w.size());
    const std::vector<size_t> eigen=NearNullDirections(ws, 4, 1e-6);   // Eigen / SVD at orthoTol 1e-6
    EXPECT_EQ(eigen, (std::vector<size_t>{2,3,4,5})) << "the dropped null and near-null directions must not be read";
    for (size_t k : eigen) EXPECT_GT(w[k], 1e-6);

    const std::vector<size_t> pivoted=NearNullDirections(ws, 4, 0.0);   // pivoted Cholesky / Cholesky: no eigenvalue floor
    EXPECT_EQ(pivoted.size(), 4u);
    EXPECT_EQ(pivoted.front(), 0u) << "with no drop floor the null direction is read";

    EXPECT_EQ(NearNullDirections(ws, 4, 0.5), (std::vector<size_t>{6,7})) << "fewer than count above the floor: all of them";
}
