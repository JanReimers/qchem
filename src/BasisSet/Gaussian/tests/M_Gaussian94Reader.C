// File: M_Gaussian94Reader.C  The Gaussian-94 basis reader names an element its file does not hold.
//
// Found 2026-10-21: TiO2 on VALENCE_LOWQ_VA (a file with no Ti).  FindAtom ran to EOF and reported "not found" through a bool every
// caller ignored, so the next ReadNext parsed whatever bytes it stood on and died as "'\xef' is not an angular-momentum label".
// FindAtom now THROWS, naming the element and the file.  The file here is written by the test, so no data-file edit can move it.

#include "gtest/gtest.h"
#include <set>
#include <sstream>
#include <algorithm>
#include <cmath>
#include <cctype>
#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;
import qchem.BasisSet.Gaussian.Point.Reader;    // ReadContractions
import qchem.BasisSet.Gaussian.ExponentSets;    // SameExponentSet / ExponentSetMismatch (the 0.1 % set rule)
import qchem.BasisSet.Gaussian.Point.Factory;   // FactoryFromFile -- the orbital bases end to end
import qchem.BasisSet.Gaussian.Point.BasisFiles; // BasisNames / BasisFileOfName / BasisFileChecksum (D-BASIS-REGISTRY)
import qchem.BasisSet;
import qchem.BasisSet.AoLMultipletSource;        // GetAoLMultiplets: an SP contraction is two multiplets
import qchem.Symmetry.Molecule.OperationRep;      // BuildOperationRep
import qchem.Symmetry.Molecule.LMultipletRep;     // nComponents, L, Names of a multiplet
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import qchem.Structure;
import qchem.Types;
import qchem.PeriodicTable;                      // the element of each header line
import qchem.Mesh;                               // qcMesh::MeshParams (the Vxc fit's factory takes one)
import qchem.Reporting;                          // the basis.elements rows ReadContractions files inside a "basis" section
import qchem.MeshFactory;   // MakeMeshMaker: the quadrature an A1 Vxc fit projects on (V-MESH-FACTORY step 4)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)

using namespace qchem;
using namespace qchem::BasisSet::Gaussian;
using namespace qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD;

namespace
{
//! A scratch basis file this test wrote: a PER-PROCESS name (sweeps run side by side, OpenWork §3J 2026-12-04), removed when the test
//! is done with it.  Bind it to a local before handing its path to a reader that opens the file later.
struct ScratchFile
{
    qchem::testsupport::ScratchDir scratch;   // the file's home, removed with the object (kept on failure); declared first: path is built in it
    std::filesystem::path path;
    ScratchFile(const std::string& stem, const std::string& text)
        : path(scratch.Path()/(stem+".bsd")) {std::ofstream(path) << text;}
    ScratchFile(const ScratchFile&)=delete;
    ScratchFile& operator=(const ScratchFile&)=delete;
    std::string string() const {return path.string();}
    operator const std::filesystem::path&() const {return path;}
};

//! A one-element (H) Gaussian-94 file: the "!" title block the reader seeks, one s Contraction, the "****" terminator.
ScratchFile HydrogenOnlyFile()
{
    return {"qchem_UT_Gaussian94Reader_H_only", "header text the reader skips\n!\nBASIS=\"UT: hydrogen only\"\n H   0\n S   1  1.00\n      1.0   1.0\n****\n"};
}
}

TEST(Gaussian94Reader, AnElementThatIsInTheFileIsFoundAndRead)
{
    const auto file=HydrogenOnlyFile();
    Gaussian94Reader reader(file.string());
    const Site H{1, Vector3D(0,0,0)};
    reader.FindAtom(H);
    std::unique_ptr<GaussianRF> rf{reader.ReadNext(H)};
    EXPECT_TRUE(rf) << "the H s Contraction";
}

TEST(Gaussian94Reader, AnElementThatIsNotInTheFileThrowsNamingTheElementAndTheFile)
{
    const auto file=HydrogenOnlyFile();
    Gaussian94Reader reader(file.string());
    const Site Ti{22, Vector3D(0,0,0)};
    try
    {
        reader.FindAtom(Ti);
        FAIL() << "FindAtom must throw for an element the file does not hold";
    }
    catch (const std::runtime_error& e)
    {
        const std::string what=e.what();
        EXPECT_NE(what.find("Ti"), std::string::npos) << what;
        EXPECT_NE(what.find(file.string()), std::string::npos) << what;
    }
}


// TWO CONTRACTIONS OF DIFFERENT l SHARING ONE EXPONENT ON ONE ATOM (OpenWork §3, fixed 2026-10-26).  GaussianRF::operator== ignores L, so
// the s and the p below are "the same radial"; the historical merge (kept for the density-fit bases) never added the new l and
// loaded ONE function where an orbital basis needs four.  Bit NiO's scan the same day: Ni p 0.30 beside the Ni d window starting
// at 0.30 loaded +2 functions, not +12.
namespace
{
ScratchFile SharedExponentFile()
{
    return {"qchem_UT_Gaussian94Reader_H_sp_shared", "header\n!\nBASIS=\"UT: H s + p at ONE exponent\"\n H   0\n S   1  1.00\n      1.0   1.0\n P   1  1.00\n      1.0   1.0\n****\n"};
}
}

TEST(Gaussian94Reader, ReadContractionsKeepsEachLOfASharedExponent)
{
    Molecule m; m.Insert(Site{1, Vector3D(0,0,0)});
    const auto file=SharedExponentFile();
    Gaussian94Reader reader(file.string());
    const auto sh=ReadContractions(reader, m, false);
    ASSERT_EQ(sh.size(), 2u) << "the s and the p are two blocks";
    EXPECT_EQ(sh[0].Ls, std::vector<int>{0});
    EXPECT_EQ(sh[1].Ls, std::vector<int>{1});
}

// AN SP CONTRACTION IS TWO MULTIPLETS.  Its s and p functions share one radial, and both extractors handed them over as ONE multiplet of
// l = 0, so whoever asks for the l of a function (a routing degree, a manifold, a label) read s for a p.  The fit files A1_*, A2_* have such
// sets.  The two must also differ in type, or an operation would send the one onto the other: the rotation test at the end sees that.
TEST(Gaussian94Reader, AnSPContractionIsAnSAndAPMultiplet)
{
    const ScratchFile file("qchem_UT_Gaussian94Reader_H_SP", "header\n!\nBASIS=\"UT: an SP contraction\"\n H   0\n SP   1  1.00\n      1.0   1.0   1.0\n****\n");
    Molecule h2;
    h2.Insert(Site{1, rvec3_t(0,0, 0.7)});
    h2.Insert(Site{1, rvec3_t(0,0,-0.7)});
    using BasisSet::Gaussian::Angular;
    for (Angular angular : {Angular::Cartesian, Angular::Spherical})
    {
        SCOPED_TRACE(angular==Angular::Cartesian ? "Cartesian" : "spherical");
        std::unique_ptr<BasisSet::Real_BS> bs(BasisSet::Gaussian::FactoryFromFile(file.string(), &h2, BasisSet::Gaussian::Engine::MnD, angular));
        const BasisSet::AoLMultipletSource* src=nullptr;
        for (auto b : bs->Iterate<BasisSet::Real_OIBS>()) src=dynamic_cast<const BasisSet::AoLMultipletSource*>(b);
        ASSERT_TRUE(src);
        const auto sets=src->GetAoLMultiplets();
        ASSERT_EQ(sets.size(), 4u) << "an s and a p on each atom";
        for (size_t i=0;i<4;i++)
        {
            EXPECT_EQ(sets[i].rep->L(), int(i%2));
            EXPECT_EQ(sets[i].nComponents(), i%2 ? 3u : 1u);
            EXPECT_EQ(sets[i].offset, i/2*4+i%2);
            EXPECT_EQ(sets[i].lMultipletType==sets[0].lMultipletType, i%2==0) << "set " << i;
        }
        // The mirror z -> -z exchanges the atoms: s goes to s, pz to -pz, px and py to themselves.
        const rmat_t M=Symmetry::Molecule::BuildOperationRep(sets, rmat3_t(1.0,0,0, 0,1.0,0, 0,0,-1.0), rvec3_t(0,0,0), 1e-6);
        ASSERT_EQ(M.rows(), 8u);
        const auto names=sets[1].rep->Names();
        for (size_t to=0;to<8;to++) for (size_t from=0;from<8;from++)
        {
            const double sign= from%4>0 && names[from%4-1]=="z" ? -1.0 : 1.0;
            EXPECT_NEAR(M(to,from), to==(from+4)%8 ? sign : 0.0, 1e-14) << to << " from " << from;
        }
    }
}

// TWO SITES CLOSER THAN 0.01 BOHR EACH KEEP THEIR BASIS (lane S 2026-12-19).  GaussianRF::operator== calls centres within 0.01 bohr the
// same, and the duplicate check scanned EVERY site read so far, so H 0.008 bohr apart lost the second H's functions: an imposed run
// segfaulted in the SALC build (a null image under the asserting BuildOperationRep), a free one ran on half the basis.  The duplicate
// check now stays on one site's entry.  Invariant: each site carries its file's Contractions, at its own centre.
TEST(Gaussian94Reader, TwoSitesCloserThanTheRadialMatchEachKeepTheirContractions)
{
    for (double d : {0.008, 1e-6, 0.0})   // under GaussianRF's 0.01 match, down to coincident (a singular S is the solver's to report)
    {
        Molecule h2;
        h2.Insert(Site{1, Vector3D(0.0,0.0, d/2)});
        h2.Insert(Site{1, Vector3D(0.0,0.0,-d/2)});
        Gaussian94Reader reader(BasisFile("dzvp.bsd"));
        const auto sh=ReadContractions(reader, h2, false);
        ASSERT_EQ(sh.size(), 4u) << "d=" << d << ": dzvp H has two s Contractions per site";
        for (size_t i=0; i<4; ++i)
            EXPECT_DOUBLE_EQ(sh[i].rf->GetCenter().z, i<2 ? d/2 : -d/2) << "d=" << d << ": Contraction " << i << " sits on its own site";
    }
}

// THE FIT BASES READ EVERY CONTRACTION (2026-10-31, OpenWork "The molecular FIT bases drop their D shells"): every A1 file puts SP and D
// Contractions on the SAME exponents, and the fit bases' old merge never added the new l -- N2's A1_coul loaded 32 functions, not 68, and
// the Coulomb fit sat 4-62 mHa low against PySCF's own A1_coul density fit.  Invariant: the fit basis has exactly the Cartesian
// functions of the file's Contractions for each atom, counted here from the file through the reader, independently of the basis.
TEST(Gaussian94Reader, TheFitBasesCarryEveryContractionOfTheirFile)
{
    Molecule n2;
    n2.Insert(Site{7, Vector3D(-1.03,0.0,0.0)});
    n2.Insert(Site{7, Vector3D( 1.04,0.0,0.0)});
    auto cartesianCount=[&](const std::string& file)
    {
        Gaussian94Reader reader(BasisFile(file));
        size_t n=0;
        for (const auto& sh : ReadContractions(reader, n2, false)) for (int l : sh.Ls) n+=size_t((l+1)*(l+2)/2);
        return n;
    };
    std::unique_ptr<BasisSet::Real_BS> bs(Factory(BasisSetData::DZVP, &n2));
    const qcMesh::MeshParams mp{};
    std::unique_ptr<BasisSet::rFIT_CD_ABS> cd(qchem::BasisSet::RequireDFT(&*bs, "test").CreateCDFitBasisSet(&n2, {.fitFile="A1_coul"}));
    const BasisSet::FitQuadrature quad=MakeMeshMaker(n2)->Make(mp, qcMesh::NoSymmetry());
    std::unique_ptr<BasisSet::rFIT_SF_ABS> sf(qchem::BasisSet::RequireDFT(&*bs, "test").CreateVxcFitBasisSet(&n2, BasisSet::VxcFit::Auto, {.quad=&quad, .fitFile="A1_exch"}));
    EXPECT_EQ(cd->GetNumFunctions(), cartesianCount("A1_coul.bsd")) << "the Coulomb fit basis dropped Contractions of its file";
    EXPECT_EQ(sf->GetNumFunctions(), cartesianCount("A1_exch.bsd")) << "the Vxc fit basis dropped Contractions of its file";
    // ...and the d LMultiplets are really there: a d LMultiplet on a shared exponent adds 6 Cartesian functions per atom
    Gaussian94Reader reader(BasisFile("A1_coul.bsd"));
    size_t nd=0; for (const auto& sh : ReadContractions(reader, n2, false)) for (int l : sh.Ls) if (l==2) ++nd;
    EXPECT_GT(nd, 0u) << "A1_coul N has d LMultiplets (on the SP exponents) -- else this test tests nothing";
}

// THE COULOMB (ρ) FIT IS 100% ANALYTIC (user 2026-11-11, "The rho fit should be 100% analytic, no grid"): its factory takes no mesh,
// its Norm is the analytic metric diagonal's (1 to roundoff: the LMultiplets are analytically normalised), and it has no points to project a
// field on, so that refuses with a reason.  A Gaussian fit has no OverlapDiagonal (R1.0: deleted, not corrected).  The Vxc fit
// keeps its projection mesh and answers <f_a|f> there.
TEST(Gaussian94Reader, TheCoulombFitIsAnalyticAndOwnsNoMesh)
{
    struct One : ScalarFunction<double>
    {
        double  operator()(const rvec3_t&) const override {return 1.0;}
    } one;
    Molecule n2;
    n2.Insert(Site{7, Vector3D(-1.03,0.0,0.0)});
    n2.Insert(Site{7, Vector3D( 1.04,0.0,0.0)});
    std::unique_ptr<BasisSet::Real_BS> bs(Factory(BasisSetData::DZVP, &n2));
    std::shared_ptr<BasisSet::rFIT_CD_ABS> cd(qchem::BasisSet::RequireDFT(&*bs, "test").CreateCDFitBasisSet(&n2, {.fitFile="A1_coul"}));
    const auto& asSF=dynamic_cast<const BasisSet::FIT_SF_NonOrtho&>(*cd);   // the Dunlap fitter's overlap-solve face
    const rvec_t& n=asSF.Norm();
    const rsmat_t S=asSF.Overlap().Ref();
    ASSERT_EQ(n.size(), cd->GetNumFunctions());
    for (size_t a=0; a<n.size(); a++)
    {
        EXPECT_EQ(n[a], 1.0/std::sqrt(S(a,a))) << "function " << a << ": the norm is the analytic metric's";
        EXPECT_NEAR(n[a], 1.0, 1e-12) << "function " << a << ": the LMultiplets are analytically normalised";
    }
    EXPECT_THROW((void)asSF.Overlap(one), std::logic_error) << "a Coulomb fit owns no mesh to project a field on";
    // R1.0: a non-orthogonal fit has NO diagonal-only metric to ask for: its metric dispatch lands on the solve, and the admission a
    // diagonal-metric consumer's factory makes refuses it by name.
    struct Which : BasisSet::FitMetricVisitor<double>
    {
        bool solve=false;
        void Diagonal(const BasisSet::rFIT_SF_Ortho&) override {}
        void Solve   (const BasisSet::FIT_SF_NonOrtho&) override {solve=true;}
    } which;
    asSF.AcceptMetric(which);
    EXPECT_TRUE(which.solve) << "a Gaussian fit's metric is the overlap solve";
    const std::shared_ptr<const BasisSet::rFIT_SF_ABS> sfShared(cd, &asSF);
    EXPECT_THROW((void)BasisSet::RequireDiagonalMetric(sfShared, "the test"), std::logic_error) << "R1.0: refused by the admission, by name";
    const qcMesh::MeshParams mesh{.radial=qcMesh::RadialKind::MHL, .nRadial=80, .mhl_m=3, .mhl_alpha=2.0, .angular=qcMesh::AngularKind::Lebedev,
                                 .angularDegree=29, .beckeOrder=2};   // the molecular entry rung
    const BasisSet::FitQuadrature quad=MakeMeshMaker(n2)->Make(mesh, qcMesh::NoSymmetry());
    std::unique_ptr<BasisSet::rFIT_SF_ABS> sf(qchem::BasisSet::RequireDFT(&*bs, "test").CreateVxcFitBasisSet(&n2, BasisSet::VxcFit::Auto, {.quad=&quad, .fitFile="A1_exch"}));
    const rvec_t p=sf->Overlap(one);   // the Vxc fit projects on its own mesh: <f_a|1> by quadrature, against the analytic Charge
    ASSERT_EQ(p.size(), sf->GetNumFunctions());
    const rvec_t q=sf->Charge();
    double worst=0.0; for (size_t a=0; a<p.size(); a++) worst=qchem::NanMax(worst, std::fabs(p[a]-q[a])/std::max(1.0,std::fabs(q[a])));
    EXPECT_LT(worst, 1e-4) << "the Vxc fit's projection of 1 is its charge, to the mesh's quadrature error";
}

TEST(Gaussian94Reader, AnOrbitalBasisLoadsEveryContractionOfASharedExponent)
{
    Molecule m; m.Insert(Site{1, Vector3D(0,0,0)});
    const auto scratch=SharedExponentFile();
    const std::string file=scratch.string();
    auto count=[&](Engine e, Angular a)
    {
        std::unique_ptr<qchem::BasisSet::tBasisSet<double>> bs(FactoryFromFile(file, &m, e, a));
        size_t n=0;
        for (auto ibs : bs->template Iterate<qchem::BasisSet::Real_OIBS>()) n+=ibs->GetNumFunctions();
        return n;
    };
    EXPECT_EQ(count(Engine::MnD,     Angular::Cartesian), 4u) << "1 s + 3 p";
    EXPECT_EQ(count(Engine::MnD,     Angular::Spherical), 4u);
    EXPECT_EQ(count(Engine::LibCint, Angular::Cartesian), 4u);
    EXPECT_EQ(count(Engine::LibCint, Angular::Spherical), 4u);
}

// C4 step 4 (D-BASIS-PP): a file's PP-PROVENANCE preamble line is checked against the run's {element, q}.  A q3 run on a q1
// block THROWS naming file, element and both q; an element or a file that declares nothing is accepted; the tag is invisible
// to the reader (it sits before the lone `!`).
TEST(PPProvenance, AQ3RunOnAQ1BlockThrowsNamingBoth)
{
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("provenance.bsd");
    {
        std::ofstream f(path);
        f<<"title\nPP-PROVENANCE LI=1 F=7\n\n!\nBASIS=\"t\"\n";
    }
    EXPECT_NO_THROW(CheckPPProvenance(path, {{"Li",1},{"F",7}}));
    EXPECT_NO_THROW(CheckPPProvenance(path, {{"Na",9}})) << "an element the file does not declare is accepted";
    try { CheckPPProvenance(path, {{"Li",3}}); FAIL() << "q3 on a q1 block must throw"; }
    catch (const std::runtime_error& e)
    {
        const std::string m=e.what();
        EXPECT_NE(m.find("Li"),std::string::npos) << m;
        EXPECT_NE(m.find("q1"),std::string::npos) << m;
        EXPECT_NE(m.find("q3"),std::string::npos) << m;
    }
    const std::string bare=scratch.File("noprov.bsd");
    { std::ofstream f(bare); f<<"title\n\n!\nBASIS=\"t\"\n"; }
    EXPECT_NO_THROW(CheckPPProvenance(bare, {{"Li",3}})) << "an untagged (legacy) file declares nothing";
}

// The angular view a block needs (2026-11-14): a file's `CARTESIAN-ONLY` preamble line names the elements whose block the spherical view
// would break; only the preamble counts, and the shipped SR file declares its Mn block (the deck's spherical refusal reads this).
TEST(CartesianOnly, ThePreambleNamesTheBlocksAndTheSRFileDeclaresItsMn)
{
    std::istringstream tagged("title\nPP-PROVENANCE MN=7 O=6\nCARTESIAN-ONLY Mn\n\n!\nCARTESIAN-ONLY O\nBASIS=\"t\"\n");
    EXPECT_EQ(CartesianOnlyElements(tagged), std::set<std::string>{"MN"}) << "upper-cased, and a line after the lone ! is not preamble";
    std::istringstream bare("title\n\n!\nBASIS=\"t\"\n");
    EXPECT_TRUE(CartesianOnlyElements(bare).empty());
    EXPECT_EQ(CartesianOnlyElements(std::string("valence_lowq_sr.bsd")), std::set<std::string>{"MN"});
    EXPECT_TRUE(CartesianOnlyElements(std::string("valence_lowq_va.bsd")).empty()) << "the exact-span file is spherical-safe";
}

// A basis file states its KIND (OpenWork row, lane G 2026-11-21): one preamble line, read by KindOfBasisFile; a malformed line
// THROWS with the four spellings; a line after the lone `!` is not preamble; no line reads Unstated.
TEST(BasisKind, TheKindLineIsReadAndAMalformedOneThrows)
{
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const auto file=[&scratch](const std::string& tag, const std::string& text)
    {
        const std::string path=scratch.File("kind_"+tag+".bsd");
        std::ofstream(path) << text;
        return path;
    };
    const BasisFileKind pp=KindOfBasisFile(file("pp", "title\nKIND pp-valence gth-lda-valence\nPP-PROVENANCE O=6\n\n!\nBASIS=\"t\"\n"));
    EXPECT_EQ(pp.kind, BasisKind::PPValence);
    EXPECT_EQ(pp.ppSet, "gth-lda-valence");
    EXPECT_EQ(KindOfBasisFile(file("ae", "title\nKIND all-electron\n!\n")).kind, BasisKind::AllElectron);
    EXPECT_EQ(KindOfBasisFile(file("fc", "title\nKIND fit-coulomb\n!\n")).kind, BasisKind::CoulombFit);
    EXPECT_EQ(KindOfBasisFile(file("fx", "title\nKIND fit-exchange\n!\n")).kind, BasisKind::ExchangeFit);
    const BasisFileKind none=KindOfBasisFile(file("none", "title\n\n!\nKIND all-electron\n"));
    EXPECT_EQ(none.kind, BasisKind::Unstated) << "a KIND after the lone ! is not preamble";
    EXPECT_TRUE(none.ppSet.empty());
    for (const auto& [tag,text] : std::vector<std::pair<std::string,std::string>>{
             {"unknown", "t\nKIND valence\n!\n"}, {"noset", "t\nKIND pp-valence\n!\n"}, {"aeset", "t\nKIND all-electron gth-lda-valence\n!\n"},
             {"twice", "t\nKIND all-electron\nKIND all-electron\n!\n"}, {"extra", "t\nKIND pp-valence gth-lda-valence x\n!\n"}})
    {
        try { (void)KindOfBasisFile(file(tag, text)); ADD_FAILURE() << tag << ": a malformed KIND line must throw"; }
        catch (const std::runtime_error& e) { EXPECT_NE(std::string(e.what()).find("To fix this"), std::string::npos) << e.what(); }
    }
    EXPECT_EQ(KindName(BasisKind::PPValence), "pp-valence");
    EXPECT_EQ(KindName(BasisKind::Unstated), "");
}

// EVERY SHIPPED .bsd STATES ITS KIND (the controller's gate, 2026-11-21): the menu and a run judge the file, so a file that says
// nothing would be judged by nobody.  The kinds are the ones each file is (the fit sets, the DGauss orbital sets, the GTH valence
// sets), and a file that declares PP-PROVENANCE is a pp-valence file.
TEST(BasisKind, EveryShippedFileStatesItsKind)
{
    const std::vector<std::string> names=BasisNames();
    ASSERT_GT(names.size(), 20u);
    for (const std::string& n : names)
    {
        const BasisFileKind k=KindOfBasisFile(n+".bsd");
        EXPECT_NE(k.kind, BasisKind::Unstated) << n << ".bsd states no KIND line";
        bool declaresQ=false;   // a PP-PROVENANCE line: CheckPPProvenance refuses an impossible q for some element it declares
        for (const char* el : {"H","Li","C","N","O","F","Na","Al","Si","Mn","Te"})
            try { CheckPPProvenance(n+".bsd", {{el, 999}}); } catch (const std::runtime_error&) { declaresQ=true; }
        if (declaresQ) EXPECT_EQ(k.kind, BasisKind::PPValence) << n << ".bsd declares PP-PROVENANCE but is " << KindName(k.kind);
    }
    EXPECT_EQ(KindOfBasisFile("dzvp.bsd").kind,    BasisKind::AllElectron);
    EXPECT_EQ(KindOfBasisFile("A1_coul.bsd").kind, BasisKind::CoulombFit);
    EXPECT_EQ(KindOfBasisFile("A1_exch.bsd").kind, BasisKind::ExchangeFit);
    for (const char* n : {"sipp.bsd", "sipp_sr.bsd", "dzvp_molopt_gth.bsd", "valence_lowq_va.bsd"})
        EXPECT_EQ(KindOfBasisFile(n).kind, BasisKind::PPValence) << n;
}

// D-BASIS-REGISTRY (CleanCode, 2026-10-30): a basis is NAMED by its file stem in the data directory -- every .bsd there is
// usable by name with no registration; the enum is only the C++ handle of the files code names directly, and each handle's
// name is a stem that is there.  A name that is not there throws, listing the names that are.
TEST(BasisNames, ABasisIsAFileStemAndEveryHandleNamesOneThatIsThere)
{
    const std::vector<std::string> names=BasisNames();
    auto has=[&](const std::string& n){ return std::find(names.begin(), names.end(), n)!=names.end(); };
    EXPECT_TRUE(has("valence_lowq_tm")) << "a file with no handle is still a name";
    for (BasisSetData d : {BasisSetData::DZVP, BasisSetData::DZVP2, BasisSetData::TZVP, BasisSetData::ORB, BasisSetData::ORB1,
                           BasisSetData::SIPP, BasisSetData::SIPP_SR, BasisSetData::VALENCE_LOWQ, BasisSetData::VALENCE_LOWQ_SR,
                           BasisSetData::VALENCE_LOWQ_SR2, BasisSetData::VALENCE_LOWQ_SPH, BasisSetData::VALENCE_LOWQ_VA,
                           BasisSetData::VALENCE_LOWQ_VB})
    {
        const std::string stem=BasisName(d);
        EXPECT_TRUE(has(stem)) << stem << ": a handle names a file that is not in the data directory";
        std::string upper=stem; for (char& c : upper) c=(char)std::toupper((unsigned char)c);
        BasisSetData back{};
        ASSERT_TRUE(RegisteredBasis(upper, back)) << upper;
        EXPECT_EQ(back, d) << "the handle's name, in any case, gives the handle back";
    }
    BasisSetData unused{};
    EXPECT_FALSE(RegisteredBasis("valence_lowq_tm", unused));
    EXPECT_EQ(BasisFileOfName("Valence_LowQ_TM"), "valence_lowq_tm.bsd") << "any case";
    try { (void)BasisFileOfName("valence_lowq_typo"); FAIL() << "an unknown name must throw"; }
    catch (const std::runtime_error& e)
    {
        const std::string m=e.what();
        EXPECT_NE(m.find("valence_lowq_typo"), std::string::npos) << m;
        EXPECT_NE(m.find("valence_lowq_tm"),   std::string::npos) << "the names that ARE there are listed: " << m;
    }
    // A name builds through its file: one H atom on the dzvp file, by stem (the deck's route since the json door retired).
    Molecule m; m.Insert(Site{1, Vector3D(0,0,0)});
    std::unique_ptr<qchem::BasisSet::tBasisSet<double>> bs(FactoryFromFile(BasisFileOfName("DZVP"), &m));
    EXPECT_GT(bs->GetNumFunctions(), 0u);
    // The checksum is of the CONTENTS: stable, and different for a different file.
    EXPECT_EQ(BasisFileChecksum("dzvp.bsd"), BasisFileChecksum("dzvp.bsd"));
    EXPECT_NE(BasisFileChecksum("dzvp.bsd"), BasisFileChecksum("dzvp2.bsd"));
    EXPECT_EQ(BasisFileChecksum("dzvp.bsd").size(), 16u);
}

// THE BODY IS LOCATED BY ITS HEADER (lane G 2026-11-10, OpenWork §3): the reader once stopped at the first "!" TOKEN, skipped two lines
// and then to the next "****" -- a preamble opening with its own "!" lines silently cost the file its FIRST block (decks/panel/
// MnO2_control.bsd lost F).  Now the body starts after BASIS=, every block is found, the historical "!"+title layout still reads, and
// a file with neither is refused by name.
namespace
{
ScratchFile Wrote(const std::string& name, const std::string& text) {return {"qchem_UT_Gaussian94Reader_"+name, text};}
size_t Count(const std::filesystem::path& f, int Z)
{
    Molecule m; m.Insert(Site{Z, Vector3D(0,0,0)});
    std::unique_ptr<qchem::BasisSet::tBasisSet<double>> bs(FactoryFromFile(f.string(), &m, Engine::MnD, Angular::Cartesian));
    return bs->GetNumFunctions();
}
const char* kTwoBlocks=" F   0\n S   1  1.00\n   1.0   1.0\n ****\n O   0\n S   1  1.00\n   2.0   1.0\n P   1  1.00\n   1.0   1.0\n ****\n";
}

TEST(Gaussian94Reader, APreambleThatOpensWithBangLinesLosesNoBlock)
{
    const auto f=Wrote("bang_preamble", std::string("!\n! a note\nfree text\n!\nBASIS=\"t\"\n")+kTwoBlocks);
    EXPECT_EQ(Count(f, 9), 1u) << "the FIRST block (F) is found";
    EXPECT_EQ(Count(f, 8), 4u);
}

TEST(Gaussian94Reader, TheHistoricalBangTitleLayoutStillReads)
{
    const auto f=Wrote("bang_title", std::string("free text\n!\nA title, no BASIS= line\n")+kTwoBlocks);
    EXPECT_EQ(Count(f, 9), 1u);
    EXPECT_EQ(Count(f, 8), 4u);
}

TEST(Gaussian94Reader, AFileWithNoLocatableBodyIsRefusedByName)
{
    const auto f=Wrote("no_body", std::string("<pre>! not a marker\n<p>BASIS=\"t\"\n")+kTwoBlocks);
    try { (void)Count(f, 8); FAIL() << "a file with no BASIS= line and no \"!\" line was read"; }
    catch (const std::runtime_error& e) { EXPECT_NE(std::string(e.what()).find("cannot be located"), std::string::npos) << e.what(); }
}

// operator>> reads the word "nan" as a number, and leaves a 0 behind an unreadable one: both are refused, naming the field and the text.
TEST(Gaussian94Reader, AnEntryThatIsNoNumberIsRefusedByName)
{
    auto why=[](const std::string& name, const std::string& block)
    {
        const auto f=Wrote(name, "BASIS=\"t\"\n H   0\n"+block+" ****\n");
        try { (void)Count(f, 1); return std::string("ACCEPTED"); }
        catch (const std::runtime_error& e) { return std::string(e.what()); }
    };
    EXPECT_NE(why("nan_exponent",    " S   1  1.00\n   nan   1.0\n").find("lists the exponent 'nan'"), std::string::npos);
    EXPECT_NE(why("nan_coefficient", " S   2  1.00\n   2.0   1.0\n   1.0   nan\n").find("lists the contraction coefficient 'nan'"), std::string::npos);
    EXPECT_NE(why("fortran_exponent"," S   1  1.00\n   1.0D+00   1.0\n").find("lists the exponent '1.0D+00'"), std::string::npos);
    EXPECT_EQ(why("clean",           " S   2  1.00\n   2.0   1.0\n   1.0   0.5\n"), "ACCEPTED");
}

TEST(Gaussian94Reader, EveryShippedFileReadsEveryBlockItHolds)
{
    for (const std::string& name : BasisNames())
    {
        std::ifstream in(BasisFile(name+".bsd"));
        std::string line; bool body=false;
        for (; std::getline(in, line);)
        {
            std::istringstream is(line); std::string a, b, extra;
            if (line.find("BASIS=")!=std::string::npos) { body=true; continue; }
            if (!body || !(is >> a >> b) || (is >> extra) || b!="0") continue;
            std::string sym=a; for (char& c : sym) c=(char)std::tolower((unsigned char)c);
            sym[0]=(char)std::toupper((unsigned char)sym[0]);
            const int Z=int(thePeriodicTable().GetZ(sym));
            if (Z==0) continue;
            Gaussian94Reader reader(BasisFile(name+".bsd"));
            EXPECT_NO_THROW(reader.FindAtom(Site{Z, Vector3D(0,0,0)})) << name << ": " << a;
        }
    }
}

// THE BASIS REPORT'S PER-ELEMENT CONTRACTIONS (OpenWork "The basis report has nFunctions per irrep but no shells per element", lane B
// 2026-11-18): an orbital basis built inside a "basis" section files one basis.elements row per element.  Invariants over EVERY row
// (no count pins): its atoms are the structure's count of that element, its contractions string agrees with its per-atom function count
// under the basis's angular kind, and the rows' functions times atoms add up to the basis the factory built; built OUTSIDE a "basis"
// section (a fit basis under "hamiltonian", a bare unit test) the same loop files nothing.
TEST(Gaussian94Reader, AnOrbitalBuildFilesItsContractionsPerElement)
{
    Molecule h2o;
    h2o.Insert(Site{8, Vector3D( 0.0, 0.0, 0.0)});
    h2o.Insert(Site{1, Vector3D( 1.4, 1.1, 0.0)});
    h2o.Insert(Site{1, Vector3D(-1.4, 1.1, 0.0)});
    auto functionsOf=[](const std::string& contractions, bool spherical)   // "3s 2p 1d" -> functions per atom
    {
        std::istringstream is(contractions); std::string tok; size_t n=0;
        while (is>>tok)
        {
            const int l=int(std::string("spdfghik").find(tok.back()));
            n+=size_t(std::stoi(tok.substr(0,tok.size()-1)))*(spherical ? size_t(2*l+1) : size_t((l+1)*(l+2)/2));
        }
        return n;
    };
    for (const auto angular : {Angular::Cartesian, Angular::Spherical})
    {
        const bool spherical=(angular==Angular::Spherical);
        qchem::report::Run run("basis.elements");
        std::unique_ptr<BasisSet::Real_BS> bs;
        { qchem::report::Scope basis("basis"); bs.reset(Factory(BasisSetData::DZVP, &h2o, Engine::MnD, angular)); }
        std::unique_ptr<BasisSet::rFIT_CD_ABS> fit(qchem::BasisSet::RequireDFT(&*bs, "test").CreateCDFitBasisSet(&h2o, {.fitFile="A1_coul"}));   // outside the section: no rows
        const auto& doc=qchem::report::CurrentRunReport();
        ASSERT_TRUE(doc.contains("basis") && doc["basis"].contains("elements")) << "no basis.elements rows";
        const auto& rows=doc["basis"]["elements"];
        std::set<long> seen;
        size_t total=0;
        for (const auto& r : rows)
        {
            const long Z=r["Z"].get<long>();
            EXPECT_TRUE(seen.insert(Z).second) << "two rows for Z=" << Z;
            size_t atoms=0; for (const Site& s : h2o.Sites()) if (s.Z==Z) ++atoms;
            EXPECT_EQ(r["atoms"].get<long>(), long(atoms)) << r.dump();
            EXPECT_EQ(r["element"].get<std::string>(), thePeriodicTable().GetSymbol(int(Z))) << r.dump();
            EXPECT_EQ(functionsOf(r["contractions"].get<std::string>(), spherical), size_t(r["nFunctions"].get<long>())) << r.dump();
            total+=atoms*size_t(r["nFunctions"].get<long>());
        }
        for (const Site& s : h2o.Sites()) EXPECT_TRUE(seen.count(s.Z)) << "no row for Z=" << s.Z;
        EXPECT_EQ(total, bs->GetNumFunctions()) << "the rows do not add up to the basis built";
    }
}

// THE 0.1 % EXPONENT-SET MERGE, over EVERY basis file in the repo (ExponentSet note step S1, lane S 2026-12-08; user ruling the same day,
// "Keep 0.1 % merge").  Invariant, per file and element: two contractions on one site whose exponent lists agree to 0.1 % carry the SAME
// list, bit for bit (the later one was rebuilt on the set's first-read list), so every engine's ExponentSetTable (bitwise) sees one set.
// Example the census found (2026-12-08, the only one in BasisSetData): A1_exch Sr, SP 0.25 beside D 0.2502 -> the D takes 0.25.
TEST(Gaussian94Reader, NearEqualExponentListsOnOneSiteBecomeOneSetInEveryBasisFile)
{
    const std::filesystem::path dir=std::filesystem::path(BasisFile("dzvp_molopt_gth.bsd")).parent_path();
    size_t files=0, elements=0;
    std::set<std::string> unreadable;                                // "file El": an entry the library refuses (a data defect)
    for (const auto& entry : std::filesystem::directory_iterator(dir))
    {
        if (entry.path().extension()!=".bsd") continue;
        ++files;
        size_t here=0;
        std::ifstream in(entry.path());
        std::string line; bool body=false;
        std::set<int> zs;                                            // the elements the file holds (its "Xx 0" headers)
        for (; std::getline(in, line);)
        {
            std::istringstream is(line); std::string a, b, extra;
            if (line.find("BASIS=")!=std::string::npos) { body=true; continue; }
            if (!body || !(is >> a >> b) || (is >> extra) || b!="0") continue;
            std::string sym=a; for (char& c : sym) c=(char)std::tolower((unsigned char)c);
            sym[0]=(char)std::toupper((unsigned char)sym[0]);
            if (const int Z=int(thePeriodicTable().GetZ(sym)); Z>0) zs.insert(Z);
        }
        for (const int Z : zs)
        {
            Molecule m; m.Insert(Site{Z, Vector3D(0,0,0)});
            Gaussian94Reader reader(entry.path().string());
            std::vector<ReadContraction> sh;
            try { sh=ReadContractions(reader, m, false); }
            catch (const std::exception&) { unreadable.insert(entry.path().filename().string()+" "+thePeriodicTable().GetSymbol(Z)); continue; }
            ++here; ++elements;
            for (size_t a=0;a<sh.size();a++)
                for (size_t b=a+1;b<sh.size();b++)
                {
                    const rvec_t ea=sh[a].rf->GetExponents(), eb=sh[b].rf->GetExponents();
                    if (!SameExponentSet(ea, eb)) continue;
                    EXPECT_EQ(ExponentSetMismatch(ea, eb), 0.0) << entry.path().filename() << " Z=" << Z << ": contractions " << a << " and " << b
                                                                << " agree to 0.1 % but carry different exponent lists";
                }
        }
        EXPECT_GT(here, 0u) << entry.path().filename() << ": no element read (else this file tests nothing)";
    }
    EXPECT_GT(files, 0u);
    std::printf("  [exponent sets] %zu basis files, %zu element entries checked\n", files, elements);
    // Every entry reads.  The one known data defect this census found (2026-12-08: dzvp2.bsd S, exponents 0.0 and -0.2794 from misaligned
    // columns) was corrected from the BSE copy on 2026-12-20 (lane G aad7197e6; the BasisDataCensus ctest now guards every entry).
    EXPECT_EQ(unreadable, (std::set<std::string>{})) << "a basis entry the library refuses: a data defect (check it against its source)";
    // The example: Sr's d at 0.2502 joins the SP set at 0.25 in the exchange fit basis, and the merge is reported.
    Molecule sr; sr.Insert(Site{38, Vector3D(0,0,0)});
    Gaussian94Reader reader(BasisFile("A1_exch.bsd"));
    qchem::report::Run run("ExponentSet merge census");
    std::vector<ReadContraction> sh;
    {
        qchem::report::Scope basis("basis");
        sh=ReadContractions(reader, sr, false);
    }
    bool dOnSet=false, d2502=false;
    for (const auto& c : sh)
        if (c.Ls==std::vector<int>{2})
            for (double e : c.rf->GetExponents()) { if (e==0.25) dOnSet=true; if (e==0.2502) d2502=true; }
    EXPECT_TRUE(dOnSet) << "Sr's d at 0.2502 must take the SP set's 0.25";
    EXPECT_FALSE(d2502) << "Sr's d kept its own 0.2502: the merge did not fire";
    const auto& r=qchem::report::CurrentRunReport();
    ASSERT_TRUE(r.contains("basis") && r.at("basis").contains("exponentSetMerges")) << "the merge must be reported in the basis section";
    EXPECT_EQ(r.at("basis").at("exponentSetMerges").at(0).at("element").get<std::string>(), "Sr");
}

// THE EXPONENTSET TABLE's PARTITION (ExponentSet note step S1): sets by centre and exponent list (bit for bit, any l, anywhere in the
// basis order), L-contraction groups = maximal CONSECUTIVE runs in one set with one component list.  Invariants over every entry.
TEST(ExponentSetTable, SetsAreByCentreAndExponentsAndGroupsAreConsecutiveRunsOfOneComponentList)
{
    rvec_t e7(3), e1(1), e7b(3);
    e7[0]=10.0; e7[1]=1.0; e7[2]=0.1; e1[0]=0.5; e7b=e7; e7b[2]=0.1000001;   // e7b: NOT the same set (bitwise rule; the reader merges)
    const rvec3_t O(0,0,0), H(1.0,0,0);
    const std::vector<int> s{0,0,0}, p{1,0,0, 0,1,0, 0,0,1};
    // contractions, basis order: O s, O s, O p, H s, O p (non-consecutive with the first O p), O s on e1, O s on e7b, H s
    std::vector<ContractionInput> in{{O,e7,0,1,s},{O,e7,1,2,s},{O,e7,2,5,p},{H,e7,5,6,s},{O,e7,6,9,p},{O,e1,9,10,s},{O,e7b,10,11,s},{H,e7,11,12,s}};
    const ExponentSetTable t(in);
    ASSERT_EQ(t.NumContractions(), in.size());
    for (size_t a=0;a<in.size();a++)
        for (size_t b=0;b<in.size();b++)
        {
            const bool same=in[a].centre.x==in[b].centre.x && in[a].exponents.size()==in[b].exponents.size()
                         && ExponentSetMismatch(in[a].exponents,in[b].exponents)==0.0;
            EXPECT_EQ(t.SetOf(a)==t.SetOf(b), same) << a << "," << b;
        }
    size_t next=0;
    for (const auto& [g0,g1] : t.LContractionGroups())
    {
        EXPECT_EQ(g0, next) << "the groups must tile the contractions in order";
        next=g1;
        for (size_t c=g0;c<g1;c++)
        {
            EXPECT_EQ(t.SetOf(c), t.SetOf(g0));
            EXPECT_EQ(in[c].components, in[g0].components);
        }
        if (g1<in.size()) EXPECT_FALSE(t.SetOf(g1)==t.SetOf(g1-1) && in[g1].components==in[g1-1].components) << "a group stopped short at " << g1;
    }
    EXPECT_EQ(next, in.size());
    for (const auto& m : t.Members()) for (size_t c : m) EXPECT_EQ(t.Exponents(t.SetOf(c)).size(), in[c].exponents.size());
    // a non-contiguous function range is a broken invariant of the flattened basis
    std::vector<ContractionInput> gap{{O,e7,0,1,s},{O,e7,2,3,s}};
    EXPECT_THROW(ExponentSetTable{gap}, std::logic_error);
}

// A Gaussian basis has no fit set of its own to fall back on, so a recipe that names none, or a Coulomb recipe that names two, throws; the named file is the
// one read, whichever it is.
TEST(FitRecipe, AGaussianSetReadsTheFitThatIsNamedAndNoOther)
{
    Molecule n2;
    n2.Insert(Site{7, rvec3_t(-1.0,0,0)});
    n2.Insert(Site{7, rvec3_t( 1.0,0,0)});
    qcMesh::MeshParams mesh{.radial=qcMesh::RadialKind::MHL, .nRadial=10, .mhl_m=2, .mhl_alpha=2.0, .angular=qcMesh::AngularKind::Lebedev, .angularDegree=9};
    BasisSet::FitQuadrature quad=MakeMeshMaker(n2)->Make(mesh, qcMesh::NoSymmetry());
    for (auto angular : {Angular::Cartesian, Angular::Spherical})
    {
        const std::unique_ptr<const BasisSet::Real_BS> bs(Factory(BasisSetData::DZVP, &n2, Engine::MnD, angular));
        const auto& set=BasisSet::RequireDFT(&*bs, "test");
        const auto coulomb=[&](const BasisSet::FitRecipe_CD& r) {return std::unique_ptr<const BasisSet::rFIT_CD_ABS>(set.CreateCDFitBasisSet(&n2, r));};
        EXPECT_THROW((void)coulomb({}), std::invalid_argument);
        EXPECT_THROW((void)coulomb({.generated=BasisSet::AtomicCholeskyRecipe{.tau=1e-3}, .fitFile="A1_coul"}), std::invalid_argument);
        const auto a1=coulomb({.fitFile="A1_coul"}), a2=coulomb({.fitFile="A2_coul"});
        EXPECT_EQ(a1->Name(), "A1_coul");
        EXPECT_EQ(a2->Name(), "A2_coul");
        EXPECT_LT(a1->GetNumFunctions(), a2->GetNumFunctions());

        const auto vxc=[&](const BasisSet::FitRecipe_Vxc& r, BasisSet::VxcFit fit=BasisSet::VxcFit::Auxiliary)
            {return std::unique_ptr<const BasisSet::rFIT_SF_ABS>(set.CreateVxcFitBasisSet(&n2, fit, r));};
        EXPECT_THROW((void)vxc({.quad=&quad}), std::invalid_argument);
        EXPECT_EQ(vxc({.quad=&quad, .fitFile="A1_exch"})->Name(), "A1_exch");
        EXPECT_THROW((void)vxc({.quad=&quad, .fitFile="A1_exch"}, BasisSet::VxcFit::Delta), std::invalid_argument) << "a fit that reads no file";
    }
}
