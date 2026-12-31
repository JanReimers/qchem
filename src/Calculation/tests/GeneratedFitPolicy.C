// File: Calculation/tests/GeneratedFitPolicy.C  Policy GeneratedCoulombFit: the starting table, a stated setting wins, the refusals, the RAM row;
// and the molecule setup's door to it.
#include "gtest/gtest.h"
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

import qchem.GeneratedFitPolicy;
import qchem.MoleculeSetup;
import qchem.MoleculeCalculation;
import qchem.AtomSetup;
import qchem.AuditFootprint;
import qchem.Policy;
import qchem.Reporting;
import qchem.StructureData;

using namespace qchem;
namespace rpt=qchem::report;

namespace
{
constexpr int kLMax=6;   // the M&D engine's

//! The rows \a body files under \a policy, read from the run it is given.
rpt::json RowOf(const std::string& policy, const std::function<void()>& body)
{
    rpt::Begin("GeneratedFitPolicy");
    body();
    const auto rows=policy::Rows(rpt::CurrentRunReport(), policy);
    rpt::End();
    return rows.empty() ? rpt::json() : rows.back();
}
void ExpectRefused(const std::function<void()>& body, const std::string& phrase)
{
    try { body(); ADD_FAILURE() << "accepted: " << phrase; }
    catch (const policy::Refused& e)
    {
        EXPECT_EQ(e.Name(), "GeneratedCoulombFit");
        EXPECT_NE(std::string(e.what()).find(phrase), std::string::npos) << e.what();
    }
}
ResourceRoom RoomOf(double ram, double swap)
{
    ResourceRoom r;
    r.limit={.bytes=ram,.source="test"}; r.live={.bytes=ram,.source="test"}; r.swap.bytes=swap;
    return r;
}
} //namespace

TEST(GeneratedFitPolicy, ATighterAccuracyNeverLoosensTheFit)
{
    auto last=policy::StartGeneratedFit(1e-3).recipe;
    for (double eps : {1e-4,1e-5,3e-6,1e-6,1e-7})
    {
        const auto now=policy::StartGeneratedFit(eps).recipe;
        EXPECT_LE(now.tau,last.tau) << eps;
        EXPECT_GE(now.lMax,last.lMax) << eps;
        EXPECT_EQ(now.addedL,1) << "the accuracy never moves it";
        EXPECT_LE(now.lMax,kLMax);
        last=now;
    }
    EXPECT_GT(policy::StartGeneratedFit(1e-4).recipe.tau, policy::StartGeneratedFit(1e-5).recipe.tau) << "a looser accuracy buys a smaller set";
    EXPECT_LT(policy::StartGeneratedFit(1e-4).recipe.lMax, policy::StartGeneratedFit(1e-5).recipe.lMax);
    EXPECT_GT(policy::StartGeneratedFit(1e-3).recipe.tau, policy::StartGeneratedFit(1e-4).recipe.tau);
    EXPECT_EQ(policy::StartGeneratedFit(1e-1).recipe, policy::StartGeneratedFit(1e-3).recipe) << "nothing looser was measured";
    EXPECT_GT(policy::StartGeneratedFit(9e-6).recipe.lMax, policy::StartGeneratedFit(1e-5).recipe.lMax) << "just under 1e-5 takes the next line, not the nearest";
}

TEST(GeneratedFitPolicy, AStatedSettingWinsAndTheRowSaysWhichIsWhich)
{
    GeneratedFitOptions r;
    const auto row=RowOf("GeneratedCoulombFit",[&]{ r=policy::ResolveGeneratedFit({.lMax=5,.addedL=2}, 1e-5, kLMax); });
    EXPECT_EQ(r.Recipe().lMax,5); EXPECT_EQ(r.Recipe().addedL,2);
    EXPECT_EQ(r.Recipe().tau, policy::StartGeneratedFit(1e-5).recipe.tau);
    EXPECT_EQ(row.at("verdict"),"choose");
    EXPECT_EQ(row.at("detail").at("lMaxStated"),true);
    EXPECT_EQ(row.at("detail").at("tauStated"),false);
}

TEST(GeneratedFitPolicy, BelowWhatWasMeasuredItWarns)
{
    EXPECT_EQ(RowOf("GeneratedCoulombFit",[]{ (void)policy::ResolveGeneratedFit({},1e-7,kLMax); }).at("verdict"),"warn");
    EXPECT_EQ(RowOf("GeneratedCoulombFit",[]{ (void)policy::ResolveGeneratedFit({},1e-6,kLMax); }).at("verdict"),"choose");
    EXPECT_EQ(RowOf("GeneratedCoulombFit",[]{ (void)policy::ResolveGeneratedFit({.tau=1e-8,.lMax=6},1e-7,kLMax); }).at("verdict"),"choose")
        << "nothing was chosen from the table";
}

TEST(GeneratedFitPolicy, WhatCannotRunIsRefusedByItsDeckKey)
{
    auto resolve=[](GeneratedFitOptions g, double eps){ return [=]{ (void)policy::ResolveGeneratedFit(g,eps,kLMax); }; };
    for (double tau : {0.0,-1e-6,std::numeric_limits<double>::quiet_NaN(),std::numeric_limits<double>::infinity()})
        ExpectRefused(resolve({.tau=tau},1e-5),"coulomb.generated.tau");
    ExpectRefused(resolve({.lMax=-1},1e-5),"coulomb.generated.lMax");
    ExpectRefused(resolve({.lMax=7},1e-5),"stop at l=6");
    ExpectRefused(resolve({.addedL=-1},1e-5),"coulomb.generated.addedL");
    ExpectRefused(resolve({.tau=1e-6},0.0),"accuracy 0");
    EXPECT_NO_THROW(resolve({.tau=1e-6,.lMax=4},0.0)()) << "both stated: no accuracy is needed";
    EXPECT_THROW((void)GeneratedFitOptions{}.Recipe(), std::logic_error);
}

TEST(GeneratedFitPolicy, TheThreeIndexTableIsJudgedAgainstTheMemory)
{
    const double raw=100.0*50*50*8, blocked=raw+100.0*(30*30+20*20)*8;
    auto verdict=[](size_t nBlocks, double ram, double swap)
    {
        const std::vector<size_t> blocks=nBlocks==1 ? std::vector<size_t>{50} : std::vector<size_t>{30,20};
        return RowOf("GeneratedCoulombFitMemory",[&]{ policy::GeneratedFitMemory(100,50,blocks,RoomOf(ram,swap)); });
    };
    EXPECT_EQ(verdict(1,1e12,0).at("cost").at("memoryBytes").get<double>(), raw);
    EXPECT_EQ(verdict(2,1e12,0).at("cost").at("memoryBytes").get<double>(), blocked) << "each symmetry block keeps its own copy beside the raw one";
    EXPECT_EQ(verdict(1,1e12,0).at("verdict"),"choose");
    EXPECT_EQ(verdict(1,0.5*raw,1e12).at("verdict"),"warn");
    rpt::Begin("GeneratedFitPolicy.refuse");
    EXPECT_THROW(policy::GeneratedFitMemory(100,50,{50},RoomOf(0.1*raw,0.0)), std::runtime_error);
    rpt::End();
}

TEST(GeneratedFitPolicy, AMoleculesSetupHoldsFinishedNumbers)
{
    const Molecule h2o=StructureData::GetMolecule("H2O");
    const RunOptions named{.model=Hamiltonian::Model::LDA, .coulomb={.auxBasis=kGeneratedCoulombFit}, .molecule={.basis="dzvp"}};
    const auto s=MoleculeSetup::Resolve(h2o,named);
    EXPECT_EQ(s->opts.generatedFit.Recipe(), policy::StartGeneratedFit(s->opts.accuracy.eps).recipe);
    EXPECT_EQ(s->opts.coulomb.fit, Hamiltonian::CoulombFit::Auxiliary);

    RunOptions implied=named; implied.coulomb.auxBasis.clear(); implied.generatedFit.lMax=5;   // a setting names the set
    const auto i=MoleculeSetup::Resolve(h2o,implied);
    EXPECT_EQ(i->opts.coulomb.auxBasis, kGeneratedCoulombFit);
    EXPECT_EQ(i->opts.generatedFit.Recipe().lMax, 5);

    RunOptions hf=named; hf.model=Hamiltonian::Model::HF;   // RI-J HF
    EXPECT_TRUE(MoleculeSetup::Resolve(h2o,hf)->opts.generatedFit.AllStated());

    const auto plain=MoleculeSetup::Resolve(h2o,{.model=Hamiltonian::Model::LDA, .coulomb={.fit=Hamiltonian::CoulombFit::Auxiliary}, .molecule={.basis="dzvp"}});
    EXPECT_EQ(plain->opts.coulomb.auxBasis,"A2_coul") << "an unnamed Auxiliary fit is still the file";
    EXPECT_FALSE(plain->opts.generatedFit.AnyStated());
}

TEST(GeneratedFitPolicy, TheSetupsRefuseWhatHasNoGeneratedFit)
{
    const Molecule h2o=StructureData::GetMolecule("H2O");
    const RunOptions named{.model=Hamiltonian::Model::LDA, .coulomb={.auxBasis=kGeneratedCoulombFit}, .molecule={.basis="dzvp"}};
    auto refused=[&](RunOptions o){ const auto r=MoleculeSetup::Admit(h2o,o); EXPECT_FALSE(r); return r ? std::string() : r.Error().policy+": "+r.Error().reason; };
    RunOptions spherical=named; spherical.molecule.angular=BasisSet::Gaussian::Angular::Spherical;
    EXPECT_TRUE(MoleculeSetup::Admit(h2o,spherical)) << "either angular form of the orbitals has one";
    RunOptions o=named; o.generatedFit.lMax=4; o.coulomb.auxBasis="A2_coul";
    EXPECT_NE(refused(o).find("GeneratedCoulombFit"),std::string::npos);
    o=named; o.model=Hamiltonian::Model::HF; o.seed=ChargeDensity::SeedStrategy::CoreGuess; o.molecule.engine=BasisSet::Gaussian::Engine::LibCint;
    EXPECT_NE(refused(o).find("MnD"),std::string::npos);
    o=named; o.coulomb.auxBasis.clear(); o.generatedFit.tau=1e-6; o.coulomb.fit=Hamiltonian::CoulombFit::Delta;
    EXPECT_NE(refused(o),"") << "the delta route has no fit basis";
    o.coulomb.fit=Hamiltonian::CoulombFit::Auto; o.coulomb.route=Hamiltonian::HartreeRoute::Exact;
    EXPECT_NE(refused(o),"") << "nor has the exact J";
}

// THE COULOMB-FIT CHECK (policy CoulombFitResidual) is the fit's exact error: the number coulombAudit gets from the four-centre J at the same D.
namespace
{
struct Checked { rpt::json seed, converged; double audited=0.0; bool nestedRun=false; };
Checked CheckOf(const RunOptions& o)
{
    Checked r;
    rpt::ClearGlobal();
    rpt::Begin("CoulombFitCheck");
    {
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(StructureData::GetMolecule("H2O"), o)).TakeValue();
        EXPECT_TRUE(calc->Converge());
        for (const auto& row : policy::Rows(rpt::CurrentRunReport(), "CoulombFitResidual"))
            (row.at("detail").at("when")=="seed" ? r.seed : r.converged)=row;
        for (auto it=rpt::GlobalReport().begin(); it!=rpt::GlobalReport().end(); ++it) r.nestedRun = r.nestedRun || it.key().starts_with("coulomb fit check");
        r.audited=calc->CoulombAudit({.route=Hamiltonian::HartreeRoute::Exact}).ΔE_H;
    }
    rpt::End();
    return r;
}
} //namespace

TEST(CoulombFitCheck, IsTheErrorAgainstTheFourCentreJ)
{
    const Hamiltonian::CoulombRoute a2{.fit=Hamiltonian::CoulombFit::Auxiliary}, generated{.auxBasis=kGeneratedCoulombFit};
    const auto lda=[](const Hamiltonian::CoulombRoute& c){return RunOptions{.model=Hamiltonian::Model::LDA, .coulomb=c, .molecule={.basis="dzvp"}};};
    RunOptions hf=lda(a2); hf.model=Hamiltonian::Model::HF;   // RI-J HF has no mesh, and the same check
    RunOptions spherical=lda(generated); spherical.molecule.angular=BasisSet::Gaussian::Angular::Spherical;
    struct Case { const char* name; RunOptions o; bool over; };
    for (const Case& c : {Case{"LDA, A2 file",lda(a2),true}, Case{"LDA, generated",lda(generated),false}, Case{"LDA, generated, spherical orbitals",spherical,false}, Case{"HF, A2 file",hf,true}})
    {
        SCOPED_TRACE(c.name);
        const Checked r=CheckOf(c.o);
        ASSERT_FALSE(r.seed.is_null()); ASSERT_FALSE(r.converged.is_null());
        EXPECT_FALSE(r.nestedRun) << "no reference Hamiltonian";
        const double error=r.converged.at("detail").at("error").get<double>();
        EXPECT_GT(error, 0.0);
        EXPECT_NEAR(error, std::fabs(r.audited), 2e-7) << "the probe may leave out 1e-7";
        for (const rpt::json* row : {&r.seed,&r.converged}) EXPECT_EQ(row->at("verdict"), c.over ? "warn" : "choose");
        EXPECT_EQ(r.converged.at("reason").get<std::string>().find("\"generated\"")!=std::string::npos, c.over) << "a tabulated set over the target is pointed at the generated one";
    }
}

TEST(CoulombFitCheck, AtAccuracyZeroItStatesTheErrorAndNoVerdict)
{
    RunOptions hf{.model=Hamiltonian::Model::HF, .coulomb={.fit=Hamiltonian::CoulombFit::Auxiliary}, .molecule={.basis="dzvp"}};
    hf.accuracy.eps=0.0;
    const Checked r=CheckOf(hf);
    ASSERT_FALSE(r.converged.is_null());
    EXPECT_EQ(r.converged.at("verdict"), "choose");
    EXPECT_NE(r.converged.at("reason").get<std::string>().find("no target"), std::string::npos);
}
