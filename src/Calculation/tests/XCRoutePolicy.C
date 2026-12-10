// File: Calculation/tests/XCRoutePolicy.C  The XC route policies (qchem.XCRoutePolicy): the point-count selector (moved here from the
// library's XCPolicyTests with the selector, 2026-12-06) and selector A's switch rule.
#include "gtest/gtest.h"
#include <stdexcept>
#include <string>

import qchem.XCRoutePolicy;
import qchem.Reporting;   // the filed run whose policy rows the vetoed-route test reads
import qchem.Policy;      // policy::Rows

using qchem::policy::JudgeUniformXC;
using qchem::policy::UniformXCVerdict;

TEST(XCRoutePolicy, ATermMeetingEpsNeverSwitches)
{
    EXPECT_FALSE(JudgeUniformXC(false, true,  true,  1e-6, 2e-6).Switch()) << "met: no knob's verdict matters";
    EXPECT_FALSE(JudgeUniformXC(false, false, false, 1e-6, 2e-6).Switch());
}

TEST(XCRoutePolicy, OverWithAKnobLeftKeepsUniform)
{
    // round 0 on every measured case, and a wrong-arm or ball-only round: over, the demand still has a knob, the pilot goes on
    EXPECT_EQ(JudgeUniformXC(true, false, false, 7.5e-4, 2e-5).verdict, UniformXCVerdict::Keep);
}

TEST(XCRoutePolicy, AStalledDemandSwitchesAndSaysWhy)
{
    const auto j=JudgeUniformXC(true, true, false, 6.9e-6, 2e-6);
    ASSERT_EQ(j.verdict, UniformXCVerdict::Stalled);
    EXPECT_NE(j.why.find("6.900e-06"), std::string::npos) << j.why;
    EXPECT_NE(j.why.find("raising L0"), std::string::npos) << j.why;
}

TEST(XCRoutePolicy, ThePilotsEndOverEpsSwitches)
{
    // NaF 1e-5 on main 6002b2492: the raster XC fell every round (2.6e-5 at round 3) but ended over 2e-5 at the cap on uniform
    const auto j=JudgeUniformXC(true, false, true, 2.561e-5, 2e-5);
    ASSERT_EQ(j.verdict, UniformXCVerdict::EndsOver);
    EXPECT_NE(j.why.find("NOT SETTLED"), std::string::npos) << j.why;
}

//================================================================================================
//  The point-count selector (policy::ResolveQuadratureMesh).  The rows it files are inert outside a run; what is pinned is the return value.
//================================================================================================
namespace
{
using namespace qchem::qcMesh;
using qchem::policy::ResolveQuadratureMesh;
using qchem::policy::kUniformMargin;
using qchem::policy::UniformXCRouteName;

// Explicit choices are HONOURED -- the user's ruling is that this is their decision, so no verdict of the cost model may override it.
TEST(QuadratureMeshSelector, ExplicitChoiceIsAlwaysHonoured)
{
    QuadratureMeshSharpness sharp{.cellEdge=8.7, .nAtoms=2, .alphaMax=40.0};    // Becke territory
    MeshParams u; u.cellKind=UnitCellKind::Uniform; u.nUniform=20;
    EXPECT_EQ(ResolveQuadratureMesh(u,sharp).cellKind, UnitCellKind::Uniform)   // dominated, but honoured
        << "the selector must never override an explicit grid choice";
    MeshParams b; b.cellKind=CellKind::RecipeStated(UnitCellKind::Becke);
    QuadratureMeshSharpness soft{.cellEdge=10.26, .nAtoms=2, .alphaMax=2.0};
    EXPECT_EQ(ResolveQuadratureMesh(b,soft).cellKind, UnitCellKind::Becke);
}

// Auto with NO sharpness information falls back to Becke, the SAFE grid -- never a uniform guess from a default-constructed sharpness,
// which would be an under-resolution dressed as a decision.
TEST(QuadratureMeshSelector, AutoWithoutSharpnessTakesTheSafeGrid)
{
    MeshParams a; a.cellKind=UnitCellKind::Auto;
    const MeshParams r=ResolveQuadratureMesh(a, QuadratureMeshSharpness{});
    EXPECT_EQ(r.cellKind, UnitCellKind::Becke);
    EXPECT_EQ(r.nRadial, BeckeXCParams().nRadial) << "the calibrated recipe";
}

// A grid field set beside Auto would be ignored, so the selector refuses it, with or without sharpness.
TEST(QuadratureMeshSelector, AGridFieldSetUnderAutoThrows)
{
    MeshParams a; a.cellKind=UnitCellKind::Auto; a.nRadial=60;
    EXPECT_THROW((void)ResolveQuadratureMesh(a, QuadratureMeshSharpness{}), std::invalid_argument);
    EXPECT_THROW((void)ResolveQuadratureMesh(a, QuadratureMeshSharpness{.cellEdge=8.7, .nAtoms=2, .alphaMax=40.0}), std::invalid_argument);
    MeshParams b=a; b.cellKind=CellKind::RecipeStated(UnitCellKind::Becke);
    EXPECT_EQ(ResolveQuadratureMesh(b, QuadratureMeshSharpness{}).nRadial, 60) << "stating the kind: the field is honoured";
}

// ARMED 2026-08-08 (V2.4): Auto ACTS on the cost verdict, and SIZES what it chose.
TEST(QuadratureMeshSelector, AutoActsOnTheCostVerdict)
{
    MeshParams a; a.cellKind=UnitCellKind::Auto;
    // A genuinely soft PP-free system (Si/sipp moved inside the 2x margin with the R2.15 Lebedev flip, 450 -> 302 dirs, so it now routes to
    // Becke, the safe direction): what is pinned is the MECHANISM, on a case that wins uniform on either angular scheme.
    QuadratureMeshSharpness soft{.cellEdge=10.26, .nAtoms=2, .alphaMax=2.0};
    EXPECT_LE(double(UniformMeshCost(soft))*kUniformMargin, double(BeckeMeshCost(BeckeXCParams(),soft)));
    const MeshParams u=ResolveQuadratureMesh(a,soft);
    EXPECT_EQ(u.cellKind, UnitCellKind::Uniform);
    EXPECT_DOUBLE_EQ(u.eCut, RequiredUniformCutoff(soft)) << "a bare cellKind would leave nUniform's basis-blind default in charge";

    QuadratureMeshSharpness sharp{.cellEdge=8.7, .nAtoms=2, .alphaMax=40.0};                  // F-like: Becke wins
    EXPECT_EQ(ResolveQuadratureMesh(a,sharp).cellKind, UnitCellKind::Becke);
}

// The CP2K veto (RunPolicy::BeckeXC false): uniform whatever was asked, sized from the basis when the sharpness is known.
TEST(QuadratureMeshSelector, TheBeckeVetoTakesASizedUniformMesh)
{
    QuadratureMeshSharpness sharp{.cellEdge=8.7, .nAtoms=2, .alphaMax=40.0};
    for (MeshParams asked : {QuadratureMeshDefault(), BeckeXCParams()})
    {
        const MeshParams r=ResolveQuadratureMesh(asked, sharp, false);
        EXPECT_EQ(r.cellKind, UnitCellKind::Uniform);
        EXPECT_DOUBLE_EQ(r.eCut, RequiredUniformCutoff(sharp));
    }
}

// THE VETOED ROUTE SAYS WHAT IT BUILDS (lane S 2026-12-10, OpenWork 3G): on the plane-wave Vxc fit a uniform route samples v_xc on the density's
// own L0 raster and builds no XC mesh, so its row names no cutoff (the "eCut 90 Ha" it used to file sent the 3E hunt after a grid that never
// existed); on a delta fit the uniform cell mesh IS built, and its sized cutoff is named.
TEST(QuadratureMeshSelector, TheVetoedRouteNamesTheMeshOnlyWhenItIsBuilt)
{
    namespace report=qchem::report;
    QuadratureMeshSharpness sharp{.cellEdge=8.7, .nAtoms=2, .alphaMax=40.0};
    for (bool planeWaveFit : {true, false})
    {
        const std::string run=std::string("vetoed xc route ")+(planeWaveFit ? "plane-wave fit" : "delta fit");
        {
            report::Run r(run);
            const MeshParams m=ResolveQuadratureMesh(BeckeXCParams(), sharp, false, planeWaveFit);
            EXPECT_EQ(m.cellKind, UnitCellKind::Uniform) << run;
        }
        const auto& G=report::GlobalReport();
        const report::json* last=nullptr;
        for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind(run+"@",0)==0) last=&it.value();
        ASSERT_NE(last, nullptr) << run;
        const auto rows=qchem::policy::Rows(*last, "SolidQuadratureMeshVetoed");
        ASSERT_EQ(rows.size(), 1u) << run;
        const std::string decided=rows[0]["decided"];
        EXPECT_EQ(decided.find("eCut")==std::string::npos, planeWaveFit) << run << ": " << decided;
        EXPECT_EQ(decided.find("no XC mesh is built")!=std::string::npos, planeWaveFit) << run << ": " << decided;
        EXPECT_EQ(decided, UniformXCRouteName(planeWaveFit, RequiredUniformCutoff(sharp))) << run << ": one wording for rows and banner";
    }
}
} // namespace
