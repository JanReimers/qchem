// File: Calculation/tests/Environment.C  The retired environment variables (D-ENV step 6): a set one is REPORTED with its replacement and
// never honoured.  Module review of qcCommon (face coverage): the face had no unit test.
#include "gtest/gtest.h"
#include <cstdlib>
#include <optional>
#include <string>
#include <vector>
import qchem.Environment;

using namespace qchem;

namespace
{
//! The retired entry for \a name among the reported ones, if reported.
std::optional<RetiredVariable> Reported(const std::string& name)
{
    for (const auto& r : RetiredEnvironmentSet()) if (r.name==name) return r;
    return std::nullopt;
}
//! RAII: set \a name in this process's environment for the scope, and put back what was there (set or unset) after.
class EnvScope
{
public:
    EnvScope(const char* name, const char* value) : itsName(name)
    {
        if (const char* old=std::getenv(name)) itsOld=old;
        ::setenv(name, value, 1);
    }
    ~EnvScope() { if (itsOld) ::setenv(itsName.c_str(), itsOld->c_str(), 1); else ::unsetenv(itsName.c_str()); }
    EnvScope(const EnvScope&)=delete;
    EnvScope& operator=(const EnvScope&)=delete;
private:
    std::string                itsName;
    std::optional<std::string> itsOld;
};
}

TEST(Environment, ARetiredVariableThatIsSetIsReportedWithItsDeckKey)
{
    {
        const EnvScope set("CP2K_COMPAT", "1");
        const auto r=Reported("CP2K_COMPAT");
        ASSERT_TRUE(r) << "CP2K_COMPAT is set and retired: it must be reported";
        EXPECT_EQ(r->deckKey, "solid.policy.cp2kCompat") << "the report names the deck key that replaces it";
    }
    EXPECT_FALSE(Reported("CP2K_COMPAT")) << "unset again: nothing to report";
}

TEST(Environment, ARemovedSwitchIsReportedWithNoReplacement)
{
    const EnvScope set("GPW_LONG_SWEEP", "1");
    const auto r=Reported("GPW_LONG_SWEEP");
    ASSERT_TRUE(r);
    EXPECT_TRUE(r->deckKey.empty()) << "an A/B switch that was removed has no deck key";
}

TEST(Environment, AnUnretiredVariableIsNeverReported)
{
    const EnvScope set("QCHEM_NOT_A_RETIRED_NAME", "1");
    EXPECT_FALSE(Reported("QCHEM_NOT_A_RETIRED_NAME"));
    for (const auto& r : RetiredEnvironmentSet())
        EXPECT_TRUE(std::getenv(r.name.c_str())) << r.name << " is reported but not set in this process";
}

// The two GPW-era names (moved here from UTBasisSet's GPWTolerances test when Environment moved up, qcCommon review 2026-12-22).
TEST(Environment, TheGPWToleranceAndBeckeNamesReportTheirDeckKeys)
{
    const EnvScope screen("GPW_SCREEN_EPS", "1e-6");
    const EnvScope nr("QCHEM_BECKE_NR", "12");
    const auto s=Reported("GPW_SCREEN_EPS");
    const auto n=Reported("QCHEM_BECKE_NR");
    ASSERT_TRUE(s && n);
    EXPECT_EQ(s->deckKey, "solid.tolerances.screenEps");
    EXPECT_EQ(n->deckKey, "mesh.nRadial");
}
