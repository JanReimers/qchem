// File: src/Pseudopotential/tests/MissingFace.C  THE GATE for V-INTERFACE-TIERS R1/R2 (lane G 2026-12-12): a multi-species
// pseudopotential whose species model lacks the view the basis asks for is SAID -- a FaceMissing naming the species, the face,
// the caller and the remedy -- where it was an assert-only cast (a null deref in every Release build, reachable from a deck that
// mixes a plane-wave-only species model with a real-space / Gaussian basis).
#include "gtest/gtest.h"
#include <memory>
#include <string>

import qchem.Pseudopotential.SeparablePotential;   // MultiSpecies_SeparablePotential, SeparablePotential (= SpeciesProjectorSet)
import qchem.FaceMissing;

using namespace qchem;
using namespace qchem::Pseudopotential;

namespace
{
//! A reciprocal-space-only projector model: it answers the plane-wave view and nothing else (no real-space, no Gaussian form).
class ReciprocalOnly : public virtual SeparablePotential
{
public:
    size_t Count  (int)                   const override { return 1; }
    int    L      (int, size_t)           const override { return 0; }
    double Weight (int, size_t)           const override { return 1.0; }
    double RadialQ(int, size_t, double q) const override { return 1.0/(1.0+q*q); }
};
}

TEST(MissingFace, AMultiSpeciesPPWithoutTheRealSpaceViewSaysWhichSpecies)
{
    MultiSpecies_SeparablePotential router;
    router.Add(26, std::make_shared<ReciprocalOnly>());
    EXPECT_EQ(router.Count(26), 1u) << "the view it has still forwards";
    try
    {
        (void)router.RadialR(26, 0, 1.0);
        FAIL() << "RadialR answered for a species model with no real-space view";
    }
    catch (const FaceMissing& e)
    {
        EXPECT_EQ(e.Who(), "MultiSpecies_SeparablePotential::RadialR");
        EXPECT_EQ(e.Context(), "species Z=26");
        EXPECT_NE(e.Found().find("ReciprocalOnly"), std::string::npos) << e.Found();
        EXPECT_NE(e.Wanted().find("SpeciesProjectorSet_R"), std::string::npos) << e.Wanted();
        EXPECT_NE(std::string(e.what()).find("-- To fix this, please state a pseudopotential"), std::string::npos) << e.what();
    }
    EXPECT_THROW((void)router.AsGaussians(26, 0), FaceMissing) << "the closed-Gaussian view, likewise";
}

TEST(MissingFace, AnUnregisteredSpeciesIsSaidWithItsZ)
{
    MultiSpecies_SeparablePotential router;
    router.Add(26, std::make_shared<ReciprocalOnly>());
    try { (void)router.Count(8); FAIL(); }
    catch (const std::logic_error& e) { EXPECT_NE(std::string(e.what()).find("Z=8"), std::string::npos) << e.what(); }
}
