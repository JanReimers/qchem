// File: Calculation/tests/BasisKindPolicy.C  Policy BasisKind: a run judges the KIND its orbital basis file states (OOD-SOLID-Cleanup row
// "The basis KIND is read by the menu only", lane A 2026-12-02).  Each case is judged on a SHIPPED file, chosen by what its KIND line says.
#include <gtest/gtest.h>
#include <functional>
#include <string>
#include <vector>
#include <nlohmann/json.hpp>
import qchem.BasisKindPolicy;
import qchem.Policy;      // Refused
import qchem.Reporting;

using namespace qchem;

namespace
{
using Species=std::vector<std::pair<std::string,int>>;

//! Judge one case inside its own run and return the BasisKind row it filed (an empty object if it filed none); \a refused is set
//! when the policy refused.
report::json Judge(const std::string& file, const std::string& ppSet, const Species& species, std::string* refused=nullptr)
{
    report::Begin("BasisKindPolicyTest");
    try { policy::JudgeBasisKind(file, file, ppSet, species); }
    catch (const policy::Refused& e) { if (refused) *refused=e.what(); }
    const report::json doc=report::CurrentRunReport();
    report::End();
    report::json row=report::json::object();
    std::function<void(const report::json&)> walk=[&](const report::json& x)
    {
        if (x.is_object())
            for (auto it=x.begin(); it!=x.end(); ++it)
            {
                if (it.key()=="policy" && it.value().is_array())
                    for (const auto& r : it.value()) if (r.value("name","")=="BasisKind") row=r;
                walk(it.value());
            }
        else if (x.is_array()) for (const auto& y : x) walk(y);
    };
    walk(doc);
    return row;
}
} // namespace

TEST(BasisKindPolicy, AFitFileIsRefusedAsTheOrbitalBasisInEitherRun)
{
    for (const std::string& file : {std::string("A1_coul.bsd"), std::string("A2_exch.bsd")})
        for (const std::string& pp : {std::string(), std::string("gth-lda-valence")})
        {
            std::string why;
            const report::json row=Judge(file, pp, pp.empty() ? Species{} : Species{{"O",6},{"H",1}}, &why);
            EXPECT_EQ(row.value("verdict",""), "refuse") << file << " under '" << pp << "'";
            EXPECT_NE(why.find("fit-"), std::string::npos) << why;
        }
}

TEST(BasisKindPolicy, APPValenceFileWithNoPseudopotentialIsRefusedNamingItsSet)
{
    std::string why;
    const report::json row=Judge("valence_lowq.bsd", "", {}, &why);
    EXPECT_EQ(row.value("verdict",""), "refuse");
    EXPECT_NE(why.find("gth-lda-valence"), std::string::npos) << "the refusal names the set to state: " << why;
}

//! valence_lowq_va_liq3 declares Li=3 (PP-PROVENANCE); the run's Li q1 would put the wrong electron count into the basis's span.
TEST(BasisKindPolicy, AValenceCountTheFileWasNotMadeForIsRefused)
{
    std::string why;
    const report::json row=Judge("valence_lowq_va_liq3.bsd", "gth-lda-valence", {{"Li",1},{"F",7}}, &why);
    EXPECT_EQ(row.value("verdict",""), "refuse");
    EXPECT_NE(why.find("Li"), std::string::npos) << why;
    EXPECT_EQ(Judge("valence_lowq_va_liq3.bsd", "gth-lda-valence", {{"Li",3},{"F",7}}).value("verdict",""), "choose")
        << "the q the file was made for is admitted";
}

//! A pp-valence file made for LDA pseudopotentials under the PBE set: same q, so the run is valid; a model choice, WARNED (pin 31).
TEST(BasisKindPolicy, AnotherFunctionalsValenceFileIsWarnedAndRuns)
{
    std::string why;
    const report::json row=Judge("valence_lowq.bsd", "gth-pbe-valence", {{"Si",4}}, &why);
    EXPECT_TRUE(why.empty()) << why;
    EXPECT_EQ(row.value("verdict",""), "warn");
    EXPECT_NE(row.value("reason","").find("LDA"), std::string::npos) << row.dump();
    EXPECT_NE(row.value("reason","").find("PBE"), std::string::npos) << row.dump();
}

TEST(BasisKindPolicy, AnAllElectronFileIsChosenAndLeavesItsCoreToPPBasisCoreMismatch)
{
    EXPECT_EQ(Judge("dzvp.bsd", "", {}).value("verdict",""), "choose");
    const report::json underPP=Judge("dzvp.bsd", "gth-lda-valence", {{"Si",4}});
    EXPECT_EQ(underPP.value("verdict",""), "choose");
    EXPECT_NE(underPP.value("reason","").find("PPBasisCoreMismatch"), std::string::npos) << underPP.dump();
}
