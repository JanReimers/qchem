// File: Calculation/tests/StatedSymmetry.C  The STATED SUBGROUP and the STATED PER-IRREP FILL (user ruling 2026-12-17, "(A) build both
// keys, for all kinds"): every refusal a setup files for a bad combination, kind by kind, and the deck's round trip of both keys.
// The SCF claims (a stated subgroup converging the Si-box triplet, a held fill aufbau would not choose) are integration gates:
// GPW_SiBox (Boxes.C), DZVP_O2 (M_Sym.C) and SL_C (A_PP.C).
#include <gtest/gtest.h>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <nlohmann/json.hpp>
import qchem.MoleculeCalculation;
import qchem.BasisCoverage;   // HighestL
import qchem.Policy;   // policy::Refused
import qchem.AtomCalculation;
import qchem.SolidCalculation;
import qchem.Lattice_3D;
import qchem.Structure;
import qchem.UnitCell;
import qchem.BasisSet;
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.Materials;
import qchem.Types;
import qchem.Deck;

using namespace qchem;

namespace
{
Molecule O2()
{
    Molecule m;
    m.Insert(Site{8, rvec3_t(0,0, 1.141)});
    m.Insert(Site{8, rvec3_t(0,0,-1.141)});
    return m;
}
RunOptions O2Options(int multiplicity)
{
    RunOptions o{.multiplicity=multiplicity, .model=Model::LDA, .molecule={.basis="dzvp"}};
    return o;
}
RunOptions::IrrepOccupation Occ(const std::string& irrep, int up, int down) {return {irrep, up, down};}
//! The O2 triplet's aufbau fill in its D2h blocks (all-electron: 9 up, 7 down; the pi* pair B2g, B3g holds the two unpaired).
std::vector<RunOptions::IrrepOccupation> O2TripletFill()
{
    return {Occ("Ag",3,3), Occ("B1u",2,2), Occ("B2u",1,1), Occ("B3u",1,1), Occ("B2g",1,0), Occ("B3g",1,0)};
}
template <class A> void ExpectRefused(const A& refused, const std::string& policy, const std::string& phrase)
{
    ASSERT_FALSE(refused) << "expected policy " << policy << " to refuse (" << phrase << ")";
    EXPECT_EQ(refused.Error().policy, policy) << refused.Error().reason;
    EXPECT_NE(refused.Error().reason.find(phrase), std::string::npos) << refused.Error().reason;
    EXPECT_NE(refused.Error().reason.find("To fix this, please"), std::string::npos) << "every refusal says how: " << refused.Error().reason;
}
} // namespace

//----------------------------------------------------------------------------------------------------------------------------------------
// MOLECULE
TEST(StatedSymmetry, AMoleculeAdmitsAStatedAbelianSubgroupAndItsFill)
{
    RunOptions o=O2Options(3);
    o.subgroup=RunOptions::StatedSubgroup{"C2v"};
    EXPECT_TRUE(MoleculeSetup::Admit(O2(), o)) << "C2v is a subgroup of O2's D-inf-h";
    RunOptions f=O2Options(3); f.imposeSymmetry=true; f.occupations=O2TripletFill();
    const auto s=MoleculeSetup::Admit(O2(), f);
    ASSERT_TRUE(s) << s.Error().reason;
    EXPECT_EQ((*s)->statedFill.at("B2g"), std::make_pair(1,0));
}

// The levels are those of the STATED group's irreps.  The energy cannot tell: the larger group's blocks give the same one.
TEST(StatedSymmetry, AMoleculesLevelsCarryTheStatedGroupsIrreps)
{
    Molecule h2o;
    h2o.Insert(Site{8, rvec3_t(0, 0,      0.2217)});
    h2o.Insert(Site{1, rvec3_t(0, 1.4309,-0.8867)});
    h2o.Insert(Site{1, rvec3_t(0,-1.4309,-0.8867)});
    for (const auto& [group, expected] : std::map<std::string,std::set<std::string>>{{"Cs",{"A'","A''"}}, {"C2v",{"A1","A2","B1","B2"}}})
    {
        RunOptions o{.model=Model::HF, .molecule={.basis="dzvp"}};
        o.subgroup=RunOptions::StatedSubgroup{.group=group, .z={}, .x={}};
        const auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(h2o, o)).TakeValue();
        ASSERT_TRUE(calc->Converge());
        std::set<std::string> found;
        for (const auto& level : calc->MakeLevels()) found.insert(level.label.substr(level.label.find_first_not_of("0123456789")));   // "2A'" is the second level of A'
        EXPECT_EQ(found, expected);
    }
}

TEST(StatedSymmetry, AMoleculeRefusesAGroupItDoesNotHaveAndOneBetweenTheAbelianOnesAndTheWhole)
{
    RunOptions o=O2Options(3);
    o.subgroup=RunOptions::StatedSubgroup{"D4h"};
    ExpectRefused(MoleculeSetup::Admit(O2(), o), "ImposedGroup", "neither the molecule's whole group, D∞h, nor one of the abelian groups");
    // A C2 about an axis the molecule does not have (x is perpendicular to O2's axis: a C2 there IS a symmetry; a tilted one is not).
    o.subgroup=RunOptions::StatedSubgroup{"C2", rvec3_t(1,0,1)};
    ExpectRefused(MoleculeSetup::Admit(O2(), o), "ImposedGroup", "is not a symmetry");
    o.subgroup=RunOptions::StatedSubgroup{"D2", rvec3_t(0,0,1), rvec3_t(1,0,1)};
    ExpectRefused(MoleculeSetup::Admit(O2(), o), "ImposedGroup", "not perpendicular");
}

//! The molecule's whole group: what runs with it, and one refusal for each thing that is not built for its blocks yet.
TEST(StatedSymmetry, AMoleculesWholeGroupIsAdmittedForHartreeFockAndNamesWhatItCannotDo)
{
    RunOptions o=O2Options(3);
    o.model=Model::HF;
    o.subgroup=RunOptions::StatedSubgroup{"Dinfh"};
    const auto s=MoleculeSetup::Admit(O2(), o);
    ASSERT_TRUE(s) << s.Error().reason;
    EXPECT_EQ((*s)->WholeGroupImposed(), "D∞h");
    {RunOptions d2h=o; d2h.subgroup=RunOptions::StatedSubgroup{"D2h"}; EXPECT_EQ(MoleculeSetup::Admit(O2(), d2h).Value()->WholeGroupImposed(), "");}

    auto refused=[&](auto&& change, const std::string& phrase) {RunOptions r=o; change(r); ExpectRefused(MoleculeSetup::Admit(O2(), r), "WholeGroup", phrase);};
    refused([](RunOptions& r) {r.model=Model::LDA;},         "density functional or hybrid");
    refused([](RunOptions& r) {r.model=Model::PBE0;},        "density functional or hybrid");
    refused([](RunOptions& r) {r.saveStateTo="state.h5";},   "saving the state");
    refused([](RunOptions& r) {r.minimumCheck=true;},        "the minimum check");
    refused([](RunOptions& r) {r.lambdaMinColumn=true;},     "lowest eigenvalue");
    for (const char* axis : {"x","z"})
    {
        RunOptions r=o;
        (axis[0]=='z' ? r.subgroup->z : r.subgroup->x)=rvec3_t(1,0,1);
        ExpectRefused(MoleculeSetup::Admit(O2(), r), "ImposedGroup", std::string("its axis ")+axis);
    }
    try {const MoleculeSession moves(*s, {}); ADD_FAILURE() << "moving the atoms";}
    catch (const policy::Refused& r) {EXPECT_EQ(r.Name(), "WholeGroup") << r.what();}
}

//! The turns of a linear molecule's group follow the highest l of its basis, which is read from the file for the molecule's own elements.
TEST(StatedSymmetry, TheHighestLOfABasisIsThatOfTheElementsAskedFor)
{
    EXPECT_EQ(HighestL("dzvp.bsd", {1}),                  0);
    EXPECT_EQ(HighestL("dzvp.bsd", {1,8}),                2);
    EXPECT_EQ(HighestL("dzvp_molopt_sr_gth.bsd", {74}),    3) << "tungsten, f functions";
    EXPECT_EQ(HighestL("dzvp_molopt_sr_gth.bsd", {74,92}), 4) << "uranium, g functions";
    EXPECT_EQ(HighestL("dzvp.bsd", {118}),                0) << "an element without a block";
}

//! A level of several equal orbitals is stated whole.
TEST(StatedSymmetry, AFillOfTheWholeGroupIsStatedInWholeLevels)
{
    RunOptions o=O2Options(3);
    o.model=Model::HF;
    o.subgroup=RunOptions::StatedSubgroup{"Dinfh"};
    o.occupations={Occ("Σg+",3,3), Occ("Σu+",2,2), Occ("Πu",2,2), Occ("Πg",2,0)};
    const auto s=MoleculeSetup::Admit(O2(), o);
    ASSERT_TRUE(s) << s.Error().reason;
    EXPECT_EQ((*s)->statedFill.at("Πg"), std::make_pair(2,0));
    o.occupations={Occ("Σg+",3,3), Occ("Σu+",2,2), Occ("Πu",3,2), Occ("Πg",1,0)};
    ExpectRefused(MoleculeSetup::Admit(O2(), o), "StatedOccupations", "please state 2 or 4 up");
    o.occupations={Occ("Σg+",3,3), Occ("Σu+",2,2), Occ("Πu",2,1), Occ("Πg",2,1)};
    ExpectRefused(MoleculeSetup::Admit(O2(), o), "StatedOccupations", "please state 2 down");
}

TEST(StatedSymmetry, AMoleculeRefusesAFillThatDoesNotAddUpOrNamesAMissingIrrep)
{
    RunOptions o=O2Options(3); o.imposeSymmetry=true;
    o.occupations={Occ("Ag",3,3)};
    ExpectRefused(MoleculeSetup::Admit(O2(), o), "StatedOccupations", "must add up");
    o.occupations=O2TripletFill(); o.occupations.push_back(Occ("Eu",0,0));
    ExpectRefused(MoleculeSetup::Admit(O2(), o), "StatedOccupations", "does not have");
    o.occupations=O2TripletFill(); o.occupations.push_back(Occ("Ag",0,0));
    ExpectRefused(MoleculeSetup::Admit(O2(), o), "StatedOccupations", "stated twice");
    RunOptions free=O2Options(3); free.occupations=O2TripletFill();
    ExpectRefused(MoleculeSetup::Admit(O2(), free), "StatedOccupations", "imposes no symmetry");
    RunOptions unpol{.multiplicity=1, .spin=SpinGroup::UnPolarized, .model=Model::LDA, .imposeSymmetry=true, .molecule={.basis="dzvp"}};
    unpol.occupations={Occ("Ag",3,3), Occ("B1u",2,2), Occ("B2u",1,1), Occ("B3u",1,1), Occ("B2g",2,0)};
    ExpectRefused(MoleculeSetup::Admit(O2(), unpol), "StatedOccupations", "unpolarized");
}

//----------------------------------------------------------------------------------------------------------------------------------------
// ATOM
TEST(StatedSymmetry, AnAtomAdmitsAFillPerMSetAndCompletesTheMissingM)
{
    RunOptions o{.model=Model::LDA, .pp="gth-lda-valence"};
    o.spin=SpinGroup::Polarized;
    o.occupations={Occ("s",1,1), Occ("p{1,0}",2,0)};   // C q4: the maximally stretched p pair p+1 p0
    const auto s=AtomSetup::Admit(Atom(6, 0.0), o);
    ASSERT_TRUE(s) << s.Error().reason;
    EXPECT_EQ((*s)->nUp, 3);
    EXPECT_EQ((*s)->nDown, 1);
    EXPECT_EQ((*s)->ec->GetIrreps().size(), 3u) << "s, p{1,0} and the completed empty p{-1}";
}

TEST(StatedSymmetry, AnAtomRefusesASubgroupAndABadFill)
{
    RunOptions sub{.model=Model::LDA, .pp="gth-lda-valence"};
    sub.subgroup=RunOptions::StatedSubgroup{"D2h"};
    ExpectRefused(AtomSetup::Admit(Atom(6, 0.0), sub), "ForeignOption", "no point group");
    RunOptions o{.model=Model::LDA, .pp="gth-lda-valence"}; o.spin=SpinGroup::Polarized;
    o.occupations={Occ("s",1,1), Occ("p{1,0}",1,0)};
    ExpectRefused(AtomSetup::Admit(Atom(6, 0.0), o), "StatedOccupations", "sum to 4");
    o.occupations={Occ("s",1,1), Occ("p{1,0}",1,0), Occ("p{0}",1,0)};
    ExpectRefused(AtomSetup::Admit(Atom(6, 0.0), o), "StatedOccupations", "in two blocks");
    o.occupations={Occ("s",1,1), Occ("p{2}",2,0)};
    ExpectRefused(AtomSetup::Admit(Atom(6, 0.0), o), "StatedOccupations", "outside -l..l");
    o.occupations={Occ("x",4,0)};
    ExpectRefused(AtomSetup::Admit(Atom(6, 0.0), o), "StatedOccupations", "l letter");
    o.occupations={Occ("s",1,1), Occ("p",2,0)}; o.atom.configuration="[He] 2s^2 2p^2";
    ExpectRefused(AtomSetup::Admit(Atom(6, 0.0), o), "StatedOccupations", "AND atom.configuration");
}

//----------------------------------------------------------------------------------------------------------------------------------------
// SOLID
namespace
{
struct SiBox { Materials::Material m; std::shared_ptr<const BasisSet::Real_BS> basis; };
SiBox MakeSiBox()
{
    SiBox b{Materials::Get("Si_box16"), nullptr};
    b.basis.reset(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::SIPP, b.m.cell.get(),
                                              BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    return b;
}
RunOptions SiBoxTriplet()
{
    RunOptions o{.multiplicity=3};
    o.solid.densityEcut=10.0;
    o.spins={1};
    return o;
}
}

TEST(StatedSymmetry, ACellAdmitsASubgroupOfItsGroupAndRefusesTheRest)
{
    const SiBox b=MakeSiBox();
    const Lattice_3D lat(*b.m.cell, ivec3_t(1,1,1));
    RunOptions o=SiBoxTriplet();
    o.subgroup=RunOptions::StatedSubgroup{"D2h"};
    const auto ok=SolidSetup::Admit(lat, b.basis, o);
    ASSERT_TRUE(ok) << ok.Error().reason;
    ASSERT_TRUE((*ok)->subgroup);
    EXPECT_EQ((*ok)->subgroup->symmetry->NumOps(), 8u);
    EXPECT_EQ((*ok)->KeptSymmetry(lat)->NumOps(), 8u) << "what a geometry step must keep";
    EXPECT_TRUE((*ok)->imposed) << "a stated subgroup imposes";
    o.subgroup=RunOptions::StatedSubgroup{"D2h", rvec3_t(1,1,0), rvec3_t(1,-1,0)};
    EXPECT_TRUE(SolidSetup::Admit(lat, b.basis, o)) << "the face-diagonal D2h is a subgroup of the cube's Oh too";
    o.subgroup=RunOptions::StatedSubgroup{"D4h"};
    ExpectRefused(SolidSetup::Admit(lat, b.basis, o), "ImposedGroup", "not one of the abelian groups");
    o.subgroup=RunOptions::StatedSubgroup{"C2", rvec3_t(1,2,0)};
    ExpectRefused(SolidSetup::Admit(lat, b.basis, o), "ImposedGroup", "does not map the lattice onto itself");
    RunOptions fill=SiBoxTriplet(); fill.subgroup=RunOptions::StatedSubgroup{"D2h"}; fill.occupations={Occ("B3u",1,0)};
    ExpectRefused(SolidSetup::Admit(lat, b.basis, fill), "StatedOccupations", "not split into point-group irreps");
    RunOptions noSpins=SiBoxTriplet(); noSpins.spins.clear(); noSpins.subgroup=RunOptions::StatedSubgroup{"D2h"};
    const auto r=SolidSetup::Admit(lat, b.basis, noSpins);
    ASSERT_FALSE(r) << "an imposed polarized run states its magnetic ordering";
    EXPECT_EQ(r.Error().policy, "StatedMagneticOrdering");
}

//----------------------------------------------------------------------------------------------------------------------------------------
// THE DECK: both keys round-trip, and an unstated pair writes nothing (an older record reloads unchanged).
TEST(StatedSymmetry, TheDeckReadsAndWritesBothKeys)
{
    const nlohmann::json j=nlohmann::json::parse(R"({"schema":2, "subgroup":{"group":"D2h","z":[0,0,1],"x":[1,0,0]},
        "occupations":[{"irrep":"B3u","up":1,"down":0},{"irrep":"Ag","up":2,"down":2}]})");
    RunOptions o;
    deck::FromJson(j, o);
    ASSERT_TRUE(o.subgroup);
    EXPECT_EQ(o.subgroup->group, "D2h");
    ASSERT_EQ(o.occupations.size(), 2u);
    EXPECT_EQ(o.occupations[0], Occ("B3u",1,0));
    RunOptions back;
    nlohmann::json written=deck::ToJson(o); written["schema"]=2;
    deck::FromJson(written, back);
    EXPECT_EQ(back.subgroup, o.subgroup);
    EXPECT_EQ(back.occupations, o.occupations);
    const nlohmann::json plain=deck::ToJson(RunOptions{});
    EXPECT_FALSE(plain.contains("subgroup"));
    EXPECT_FALSE(plain.contains("occupations"));
    RunOptions s;
    deck::FromJson(nlohmann::json::parse(R"({"schema":2, "subgroup":"C2v"})"), s);
    ASSERT_TRUE(s.subgroup);
    EXPECT_EQ(s.subgroup->group, "C2v") << "a bare name is the group";
}
