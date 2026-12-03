// File: Calculation/tests/KindDefaultsPolicy.C  Policy KindDefaults: each kind's Options function names every default it fills (OOD-SOLID-Cleanup
// G4 "Per-kind defaults: harmonize where the physics allows", item 1; lane A 2026-12-03).
#include <gtest/gtest.h>
#include <functional>
#include <string>
#include <nlohmann/json.hpp>
import qchem.AtomSetup;
import qchem.MoleculeSetup;
import qchem.SolidSetup;
import qchem.Reporting;

using namespace qchem;

namespace
{
//! Run \a options on \a asked inside its own report; \return the KindDefaults row it filed (empty object if none) and the filled options.
std::pair<report::json, RunOptions> Fill(const std::function<RunOptions(const RunOptions&)>& options, const RunOptions& asked)
{
    report::Begin("KindDefaultsPolicyTest");
    const RunOptions o=options(asked);
    const report::json doc=report::CurrentRunReport();
    report::End();
    report::json row=report::json::object();
    int rows=0;
    std::function<void(const report::json&)> walk=[&](const report::json& x)
    {
        if (x.is_object())
            for (auto it=x.begin(); it!=x.end(); ++it)
            {
                if (it.key()=="policy" && it.value().is_array())
                    for (const auto& r : it.value()) if (r.value("name","")=="KindDefaults") { row=r; ++rows; }
                walk(it.value());
            }
        else if (x.is_array()) for (const auto& y : x) walk(y);
    };
    walk(doc);
    EXPECT_LE(rows, 1) << "one KindDefaults row per Options call";
    return {row, o};
}

//! Every key the row names is one the caller left unstated and the kind filled; every key the caller left unstated is named.
void ExpectNamesExactlyTheFilled(const report::json& row, const RunOptions& asked, const RunOptions& got)
{
    ASSERT_FALSE(row.empty()) << "nothing stated, so the kind filled defaults and must say so";
    EXPECT_EQ(row.value("verdict",""), "choose");
    const report::json& d=row.at("detail");
    for (auto it=d.begin(); it!=d.end(); ++it)
    {
        EXPECT_FALSE(it.value().value("why","").empty()) << it.key()+": a default says why the kind differs";
        EXPECT_FALSE(it.value().value("value","").empty()) << it.key();
    }
    auto named=[&](const char* k){ return d.contains(k); };
    EXPECT_EQ(named("model"),  !asked.model  && got.model.has_value());
    EXPECT_EQ(named("xcMesh"), !asked.xcMesh && got.xcMesh.has_value());
    EXPECT_EQ(named("ortho"),  !asked.ortho  && got.ortho.has_value());
    EXPECT_EQ(named("pp"),     !asked.pp     && got.pp.has_value());
    EXPECT_EQ(named("seed"),   asked.seed==ChargeDensity::SeedStrategy::Default && got.seed!=asked.seed);
    if (named("model")) EXPECT_EQ(d.at("model").value("value",""), Hamiltonian::Name(*got.model));
}
} // namespace

TEST(KindDefaultsPolicy, EachKindNamesEveryDefaultItFills)
{
    const RunOptions asked;
    {
        auto [row, got]=Fill(AtomOptions, asked);
        ExpectNamesExactlyTheFilled(row, asked, got);
        EXPECT_EQ(*got.model, kAtomDefaultModel);
        EXPECT_EQ(*got.ortho, kAtomDefaultOrtho);
        EXPECT_EQ(got.seed, kAtomDefaultSeed);
    }
    {
        auto [row, got]=Fill(MoleculeOptions, asked);
        ExpectNamesExactlyTheFilled(row, asked, got);
        EXPECT_EQ(*got.model, kMoleculeDefaultModel);
        EXPECT_EQ(row.at("detail").at("pp").value("value",""), "all-electron");
        EXPECT_EQ(got.seed, ChargeDensity::SeedStrategy::Default) << "the molecule's seed is the structure-neutral Auto rule, resolved by its setup";
    }
    {
        auto [row, got]=Fill(SolidOptions, asked);
        ExpectNamesExactlyTheFilled(row, asked, got);
        EXPECT_EQ(*got.model, kSolidDefaultModel);
        EXPECT_EQ(*got.pp, std::string(kSolidDefaultPP));
        EXPECT_EQ(*got.ortho, kSolidDefaultOrtho);
    }
}

TEST(KindDefaultsPolicy, AStatedOptionIsNeverNamedAndAllStatedFilesNoRow)
{
    RunOptions partly; partly.model=Hamiltonian::Model::PBE;
    {
        auto [row, got]=Fill(SolidOptions, partly);
        ExpectNamesExactlyTheFilled(row, partly, got);
        EXPECT_EQ(*got.model, Hamiltonian::Model::PBE);
    }
    RunOptions all=partly; all.pp=std::string("gth-pbe-valence"); all.xcMesh=SolidOptions(RunOptions{}).xcMesh; all.ortho=qchem::Cholesky;
    auto [row, got]=Fill(SolidOptions, all);
    EXPECT_TRUE(row.empty()) << "everything stated: no default was taken, so no row";
}
