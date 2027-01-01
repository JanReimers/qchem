// File: IntegrationTests/M_WholeGroup.C  Hartree-Fock with the molecule's WHOLE group imposed (doc/SymmetryGroupTheory.md part F).
//
// One block stands for all equal orbitals of a level: a T2 level of CH4 is one block with three partners.  Each run must give what the run without symmetry gives:
// the energy, every level (d times), the forces, the density at a point.  The free run is the independent route.
//
// B(OH)3 (C3h) is here because its E' and E'' are pairs of complex irreps, which share one REAL block of double width.  C2H2 and the O2 triplet are linear: the
// group is infinite, and the run sorts by turns fine enough for the basis.
#include "gtest/gtest.h"
#include <cmath>
#include <numbers>
import std.compat;
import qchem.MoleculeCalculation;
import qchem.Structure;
import qchem.SCFIterator;
import qchem.Types;
import qchem.NanMax;
import qchem.Reporting;
import qchem.Tests.MoleculeHarness;   // kSymTight
using namespace qchem;
using namespace qchem::tests;

namespace
{
constexpr double kPi=std::numbers::pi;
void Ring(Molecule& m, int Z, int n, double r, double z, double phase=0.0)
{
    for (int k=0;k<n;k++) m.Insert(Site{Z, rvec3_t(r*std::cos(phase+2*kPi*k/n), r*std::sin(phase+2*kPi*k/n), z)});
}
Molecule MakeCH4(double stretch=0.0)
{
    const double c=(2.0541+stretch)/std::sqrt(3.0);   // C-H 1.087 Angstrom
    Molecule m;
    m.Insert(Site{6, rvec3_t(0,0,0)});
    for (const rvec3_t& r : {rvec3_t(c,c,c), rvec3_t(c,-c,-c), rvec3_t(-c,c,-c), rvec3_t(-c,-c,c)}) m.Insert(Site{1, r});
    return m;
}
Molecule MakeNH3() {Molecule m; m.Insert(Site{7, rvec3_t(0,0,0.1)}); Ring(m, 1, 3, 1.7716, -0.6211); return m;}
Molecule MakeBO3H3()
{
    Molecule m;
    m.Insert(Site{5, rvec3_t(0,0,0)});
    Ring(m, 8, 3, 2.592, 0.0);
    Ring(m, 1, 3, 3.637, 0.0, 0.4415);   // each H beside its O, all on the same side: no mirror through the axis
    return m;
}
Molecule MakeC2H2()
{
    Molecule m;
    for (const double s : {1.0,-1.0}) {m.Insert(Site{6, rvec3_t(0,0,s*1.1367)}); m.Insert(Site{1, rvec3_t(0,0,s*3.1445)});}
    return m;
}

RunOptions Options(const std::string& group, int multiplicity=1)
{
    RunOptions o{.multiplicity=multiplicity, .spin= multiplicity>1 ? SpinGroup::Polarized : SpinGroup::UnPolarized, .model=Model::HF, .scf=kSymTight, .molecule={.basis="dzvp"}};
    if (!group.empty()) o.subgroup=RunOptions::StatedSubgroup{.group=group, .z={}, .x={}};
    return o;
}
std::unique_ptr<MoleculeCalculation> Prepared(const Molecule& m, const RunOptions& o) {return MoleculeCalculation::Prepare(MoleculeSetup::Resolve(m, o)).TakeValue();}
std::unique_ptr<MoleculeCalculation> Ran     (const Molecule& m, const RunOptions& o)
{
    auto c=Prepared(m, o);
    const auto r=c->Converge();
    EXPECT_TRUE(r) << (r ? "" : r.Error().details);
    return c;
}
//! "2Πg↑" is the second level of Πg, for spin up.
std::string IrrepOf(std::string level)
{
    for (const std::string spin : {"↑","↓"}) if (level.ends_with(spin)) level.resize(level.size()-spin.size());
    return level.substr(level.find_first_not_of("0123456789"));
}
//! How many equal orbitals a level has, from the letter of its irrep.  In C3h the two orbitals of an E level are two levels of one block.
size_t EqualOrbitals(const std::string& irrep, const std::string& group)
{
    if (group.empty() || group=="C3h") return 1;
    if (irrep[0]=='T') return 3;
    const bool OneOrbital = irrep[0]=='A' || irrep[0]=='B' || irrep.starts_with("Σ");
    return OneOrbital ? 1 : 2;
}
//! Every orbital's energy, one entry for each of a level's equal orbitals: the blocks of a whole group and the free run's single one then compare.
std::vector<double> OrbitalEnergies(const MoleculeCalculation& c, Spin s, const std::string& group)
{
    std::vector<double> e;
    for (const auto& level : c.MakeLevels())
        if (level.spin==s) e.insert(e.end(), EqualOrbitals(IrrepOf(level.label), group), level.e);
    std::ranges::sort(e);
    return e;
}
//! The run with the whole group gives the energy and the levels of the free one.
void CheckWholeIsFree(const Molecule& m, const std::string& group, const std::vector<std::string>& irreps, int multiplicity=1)
{
    const auto free=Ran(m, Options("", multiplicity)), whole=Ran(m, Options(group, multiplicity));
    EXPECT_NEAR(whole->Energy(), free->Energy(), 1e-8);
    for (const Spin s : multiplicity>1 ? std::vector<Spin>{Spin::Up, Spin::Down} : std::vector<Spin>{Spin::None})
    {
        const auto a=OrbitalEnergies(*whole, s, group), b=OrbitalEnergies(*free, s, "");
        ASSERT_EQ(a.size(), b.size()) << "as many orbitals, the equal ones counted";
        double miss=0;
        for (size_t i=0;i<a.size();i++) miss=NanMax(miss, std::fabs(a[i]-b[i]));
        EXPECT_LT(miss, 1e-5) << "every level, virtual ones included";
    }
    std::set<std::string> found;
    for (const auto& level : whole->MakeLevels()) found.insert(IrrepOf(level.label));
    for (const auto& irrep : irreps) EXPECT_TRUE(found.contains(irrep)) << irrep;
}
//! The forces of the two runs, and along \a a direction the slope of the energy.
double LargestForceDifference(const MoleculeCalculation& a, const MoleculeCalculation& b)
{
    const rvec3vec_t A=a.MakeForces(), B=b.MakeForces();
    EXPECT_EQ(A.size(), B.size());
    double miss=0;
    for (size_t i=0;i<A.size();i++) miss=NanMax(miss, norm(A[i]-B[i]));
    return miss;
}
} // namespace

TEST(DZVP_CH4,   HF_Sub_eqFree) {CheckWholeIsFree(MakeCH4(),   "Td",  {"A1","T2"});}
TEST(DZVP_NH3,   HF_Sub_eqFree) {CheckWholeIsFree(MakeNH3(),   "C3v", {"A1","E"});}
TEST(DZVP_BO3H3, HF_Sub_eqFree) {CheckWholeIsFree(MakeBO3H3(), "C3h", {"A'","E'","A''","E''"});}
TEST(DZVP_C2H2,  HF_Sub_eqFree) {CheckWholeIsFree(MakeC2H2(),  "Dinfh", {"Σg+","Σu+","Πg","Πu"});}
TEST(DZVP_O2,    HF_Sub_M3_eqFree) {CheckWholeIsFree(MakeO2(), "Dinfh", {"Σg+","Σu+","Πg","Πu"}, 3);}

//! The force adds the partners in the energy-weighted density too; no energy test sees that.
TEST(DZVP_NH3, HF_Sub_ForceIsTheFreeRuns)
{
    EXPECT_LT(LargestForceDifference(*Ran(MakeNH3(), Options("C3v")), *Ran(MakeNH3(), Options(""))), 1e-6);
}
TEST(DZVP_CH4, HF_Sub_ForceIsTheEnergysSlope)
{
    const Molecule ch4=MakeCH4();
    const auto at=Ran(ch4, Options("Td"));
    const rvec3vec_t F=at->MakeForces();
    double along=0;
    for (size_t i=1;i<F.size();i++) {const rvec3_t r=ch4.Sites()[i].R; along+=F[i]*(r/norm(r));}
    const double h=5e-3, slope=(Ran(MakeCH4(h), Options("Td"))->Energy()-Ran(MakeCH4(-h), Options("Td"))->Energy())/(2*h);
    EXPECT_NEAR(along, -slope, 2e-5) << "the four H move out together";
    EXPECT_GT(std::fabs(slope), 1e-3) << "the geometry is off its minimum, or this would compare zeros";
    EXPECT_LT(LargestForceDifference(*at, *Ran(MakeCH4(), Options(""))), 1e-6);
}

//! A block's own functions are the first partner's.  Their density is wrong by a third at some points, and no energy shows it.
TEST(DZVP_CH4, HF_Sub_DensityAtAPointIsTheFreeRuns)
{
    const auto whole=Ran(MakeCH4(), Options("Td")), free=Ran(MakeCH4(), Options(""));
    std::mt19937 gen(11);
    std::uniform_real_distribution<double> u(-3.0, 3.0);
    rvec3vec_t pts(300);   // more than one batch
    for (auto& r : pts) {const double x=u(gen), y=u(gen); r=rvec3_t(x, y, u(gen));}
    const auto& a=whole->LastAttemptDensity(); const auto& b=free->LastAttemptDensity();
    const rvec_t A=a(pts), B=b(pts);
    double largest=0, miss=0, missOne=0, missGradient=0;
    for (size_t q=0;q<pts.size();q++)
    {
        largest=NanMax(largest, B[q]); miss=NanMax(miss, std::fabs(A[q]-B[q]));
        if (q%10==0) {missOne=NanMax(missOne, std::fabs(a(pts[q])-A[q])); missGradient=NanMax(missGradient, norm(a.Gradient(pts[q])-b.Gradient(pts[q])));}
    }
    EXPECT_GT(largest, 0.1);
    EXPECT_LT(miss, 1e-6);
    EXPECT_LT(missOne, 1e-13) << "one point, and a batch";
    EXPECT_LT(missGradient, 1e-5);
}

TEST(DZVP_NH3, HF_Sub_Stated_eqAufbau)
{
    RunOptions o=Options("C3v"); o.spin=SpinGroup::Polarized;
    o.occupations={{"A1",3,3},{"E",2,2}};
    EXPECT_NEAR(Ran(MakeNH3(), o)->Energy(), Ran(MakeNH3(), Options("C3v"))->Energy(), 1e-8);
}

//! CH4+ leaves a hole in the T2 level.  Its block can only share it among three orbitals, which is not the state Hartree-Fock wants: the run has no answer, and says which level.
TEST(DZVP_CH4_q1, HF_Sub_M2_APartlyFilledLevelFails)
{
    const Molecule ch4=MakeCH4();
    Molecule m;
    for (const Site& s : ch4.Sites()) m.Insert(s.Z==6 ? Site{6, s.R, 1.0} : s);
    const auto r=Prepared(m, Options("Td", 2))->Converge();
    ASSERT_FALSE(r);
    EXPECT_EQ(r.Error().why, SCFFailure::Why::PartlyFilledLevel) << r.Error().details;
    EXPECT_NE(r.Error().details.find("1T2↓ at "), std::string::npos) << r.Error().details;
    EXPECT_NE(r.Error().details.find("2 of 3"), std::string::npos) << r.Error().details;
}

//! In C3h the two orbitals of an E level are two levels of ONE block, so each is full or empty by itself: the run counts the block's electrons.
TEST(DZVP_BO3H3_q1, HF_Sub_M2_APartlyFilledPairFails)
{
    const Molecule neutral=MakeBO3H3();
    Molecule m;
    for (const Site& s : neutral.Sites()) m.Insert(s.Z==5 ? Site{5, s.R, 1.0} : s);
    const auto r=Prepared(m, Options("C3h", 2))->Converge();
    ASSERT_FALSE(r);
    EXPECT_EQ(r.Error().why, SCFFailure::Why::PartlyFilledLevel) << r.Error().details;
    EXPECT_NE(r.Error().details.find(" (down) holds "), std::string::npos) << r.Error().details;
    EXPECT_NE(r.Error().details.find("come in equal pairs"), std::string::npos) << r.Error().details;
}

//! The direct minimizer fills by whole electrons, and a level of a block with partners takes several at once.
TEST(DZVP_NH3, HF_Sub_GDM_eqFree)
{
    RunOptions o=Options("C3v"); o.accelerator=SCFAccelerators::Type::GDM;
    EXPECT_NEAR(Ran(MakeNH3(), o)->Energy(), Ran(MakeNH3(), Options(""))->Energy(), 1e-8);
}

//! \brief Under a pseudopotential the species fields and the projectors go through the blocks too.
//!
//! The whole group HOLDS the symmetric state, where PySCF's plain UHF also stops.  It is a saddle: a less symmetric state lies 0.235 mHa lower, which the free run reaches
//! through its minimum check (LOWQVB_O2.HF_M3_MatchesPySCF).  Here that check is not built yet, and the run says so.
TEST(LOWQVB_O2, HF_Sub_M3_MatchesPySCFsSymmetricState)
{
    RunOptions o{.multiplicity=3, .molecule={.basis="valence_lowq_vb"}};
    o.subgroup=RunOptions::StatedSubgroup{.group="Dinfh", .z={}, .x={}};
    qchem::report::Begin("whole group");
    EXPECT_NEAR(HFUnderPP(MakeO2(), o, "O2 triplet, whole group"), -31.3099453627, kHFPPvsPySCF);
    const std::string report=qchem::report::CurrentRunReport().dump();
    qchem::report::End();
    EXPECT_NE(report.find("the run imposes the whole group D∞h, and the orbital Hessian is not built yet"), std::string::npos) << "the minimum check's row";
}

//! What the blocks of a whole group cannot do yet, asked of a run that has converged: each is refused by name, and the run keeps its answer.
TEST(DZVP_NH3, HF_Sub_RefusesWhatIsNotBuiltForIt)
{
    const auto c=Ran(MakeNH3(), Options("C3v"));
    auto refused=[](auto&& ask, const std::string& phrase)
    {
        try {ask(); ADD_FAILURE() << phrase << " was not refused";}
        catch (const std::invalid_argument& e) {EXPECT_NE(std::string(e.what()).find(phrase+" with the whole group C3v imposed"), std::string::npos) << e.what();}
    };
    refused([&]{(void)c->StaticPolarizability();}, "the static polarizability");
    const std::string path=testing::TempDir()+"qchem_whole_group_state.h5";
    refused([&]{c->SaveState(path);}, "saving the state");
    EXPECT_FALSE(std::filesystem::exists(path));
    EXPECT_TRUE(c->Result());

    // A file of the abelian group's blocks, which the whole group's run must not read.
    RunOptions cs=Options(""); cs.imposeSymmetry=true;
    Ran(MakeNH3(), cs)->SaveState(path);
    const auto setup=MoleculeSetup::Resolve(MakeNH3(), Options("C3v"));
    const auto restarted=MoleculeCalculation::Restart(path, setup, kSymTight);
    ASSERT_FALSE(restarted);
    EXPECT_NE(restarted.Error().details.find("restarting from a saved state"), std::string::npos) << restarted.Error().details;
    const auto viewed=MoleculeCalculation::ViewState(path, setup);
    ASSERT_FALSE(viewed);
    EXPECT_NE(viewed.Error().details.find("viewing a saved state"), std::string::npos) << viewed.Error().details;
    std::filesystem::remove(path);
}
