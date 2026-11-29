// File: Calculation/tests/CoulombRoutePolicy.C  The molecular Coulomb-route heuristic (policy CoulombRoute; lane S 2026-11-27): its pick
// follows its own cost model at the corners that decide it, and every refusal reason is named.  The numbers here are the MODEL's (counts ×
// calibration), not measurements: the measurement record is the calibration's declaration (src/Calculation/CoulombRoutePolicy.C).
#include "gtest/gtest.h"
#include <string>
#include <vector>
import qchem.CoulombRoutePolicy;
import qchem.ERI4MemoryPolicy;

using namespace qchem::policy;

namespace
{
CoulombRouteInputs Inputs(size_t N, size_t atoms, int Zmax, bool allElectron, double available)
{
    CoulombRouteInputs in;
    in.blockSizes={N};
    in.meshPoints=double(atoms)*80.0*(29.0+1.0)*(29.0+1.0)/3.0;   // the molecular mesh's entry rung (80, L29)
    in.allElectron=allElectron; in.Zmax=Zmax;
    in.exactBytes=PredictERI4Bytes(in.blockSizes, ERI4Tensors::DirectOnly).high;
    in.availableBytes=available;
    return in;
}
double QuartetBytes(const CoulombRouteInputs& in) {return CountERI4Bytes(in.blockSizes, ERI4Tensors::DirectOnly);}
const CoulombRouteCandidate& Named(const CoulombRouteChoice& c, const std::string& prefix)
{
    for (const auto& x : c.candidates) if (x.name.rfind(prefix,0)==0) return x;
    throw std::logic_error("no candidate "+prefix);
}
constexpr double GB=1e9;
}

// A small all-electron molecule (water-sized, dzvp): exact J is orders of magnitude cheaper than the mesh-borne Poisson route (Q2).
TEST(CoulombRoutePolicy, ASmallMoleculeTakesExactJ)
{
    const auto in=Inputs(19, 3, 8, true, 8*GB);
    const auto c=PredictRouteCosts(in, QuartetBytes(in));
    EXPECT_EQ(c.route, PickedCoulombRoute::Exact) << c.why;
    EXPECT_FALSE(c.warn);
    EXPECT_LT(Named(c,"exact").ops, Named(c,"delta, radial").ops);
}

// A large light molecule: the N⁴ tensor's cost passes the mesh's, so the delta route is cheaper, and it is eligible (light elements).
TEST(CoulombRoutePolicy, ALargeLightMoleculeTakesTheDeltaRoute)
{
    const auto in=Inputs(300, 40, 8, true, 64*GB);
    const auto c=PredictRouteCosts(in, QuartetBytes(in));
    EXPECT_EQ(c.route, PickedCoulombRoute::Delta) << c.why;
    EXPECT_GT(Named(c,"exact").ops, Named(c,"delta, radial").ops);
}

// RAM decides before cost: an exact tensor over the allowance is not eligible, and the delta route runs.
TEST(CoulombRoutePolicy, AnExactTensorOverTheRAMAllowanceIsNotEligible)
{
    const auto in=Inputs(150, 6, 8, true, 0.2*GB);
    const auto c=PredictRouteCosts(in, QuartetBytes(in));
    EXPECT_FALSE(Named(c,"exact").eligible);
    EXPECT_NE(Named(c,"exact").whyNot.find("memory"), std::string::npos) << Named(c,"exact").whyNot;
    EXPECT_EQ(c.route, PickedCoulombRoute::Delta);
}

// The heavy all-electron gate (a stand-in for the OpenWork §3 defect): Poisson is not eligible, so exact J runs even when it costs more;
// with neither eligible the delta route runs and WARNS; a pseudopotential lifts the gate.
TEST(CoulombRoutePolicy, AHeavyAllElectronMoleculeKeepsExactJAndWarnsWhenItCannot)
{
    {
        const auto in=Inputs(129, 7, 52, true, 8*GB);   // TeF₆ AE dzvp
        const auto c=PredictRouteCosts(in, QuartetBytes(in));
        EXPECT_FALSE(Named(c,"delta, radial").eligible);
        EXPECT_NE(Named(c,"delta, radial").whyNot.find("OpenWork"), std::string::npos);
        EXPECT_EQ(c.route, PickedCoulombRoute::Exact) << c.why;
        EXPECT_FALSE(c.warn);
    }
    {
        const auto in=Inputs(400, 7, 52, true, 2*GB);   // too big for exact, too heavy for Poisson
        const auto c=PredictRouteCosts(in, QuartetBytes(in));
        EXPECT_EQ(c.route, PickedCoulombRoute::Delta);
        EXPECT_TRUE(c.warn) << "no route meets eps within RAM: said, not silent";
    }
    {
        const auto in=Inputs(129, 7, 52, false, 8*GB);  // the PP twin: the gate is all-electron only
        const auto c=PredictRouteCosts(in, QuartetBytes(in));
        EXPECT_TRUE(Named(c,"delta, radial").eligible);
    }
}

// The routes that miss eps are listed with their reason, never picked.
TEST(CoulombRoutePolicy, TheFitsThatMissEpsAreListedNotPicked)
{
    const auto in=Inputs(19, 3, 8, true, 8*GB);
    const auto c=PredictRouteCosts(in, QuartetBytes(in));
    for (const char* n : {"Gaussian RI-J", "delta, analytic"})
    {
        EXPECT_FALSE(Named(c,n).eligible) << n;
        EXPECT_FALSE(Named(c,n).whyNot.empty()) << n;
    }
}
