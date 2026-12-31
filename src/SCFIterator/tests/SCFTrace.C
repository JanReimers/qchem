// File SCFTrace.C  The SCF iteration TRACE LAYOUT -- which columns each kind of run prints.
//
// WHY THIS FILE EXISTS (V1.27).  The per-iteration trace was, until now, entirely unasserted: no test
// looked at a single column header, so dropping a column, mis-selecting a layout or breaking the UTF-8
// padding sailed through the whole suite.  That mattered most for the one layout NO enabled test even
// emitted -- the solid/GPW one, whose only Verbose runs are DISABLED_ -- which is exactly the layout the
// lattice work reads every run.
//
// It matters more now because the trace is about to be REFACTORED into column mixins, so that all four
// combos of {Molecular,Solid} x {PP,Non-PP} become expressible (user ruling 2026-08-10).  These tests are
// the specification of those four column sets, written BEFORE the refactor so it has something to be
// correct against.
//
// The assertions are deliberately on COLUMN PRESENCE, not on exact spacing: the widths are cosmetic and
// re-tuned freely, whereas "does a PP run still print a virial it has no right to?" is physics.
#include "gtest/gtest.h"
#include <optional>   // std::nullopt: an OFF SCF gate
#include <sstream>
#include <ostream>
#include <iostream>
#include <string>
#include <functional>
#include <stdexcept>
#include <algorithm>
#include <cmath>
#include <vector>
#include <regex>
#include <limits>
#include <type_traits>
import qchem.AtomCalculation;        // AtomCalculation, AtomType, BasisSetAccuracy, SpinGroup
import qchem.ElectronConfiguration;
import qchem.SCFCap;                 // BoundedSCF (the trace test runs a deliberately bounded SCF)
import qchem.SolidCalculation;       // SolidCalculation -- the NAMED periodic front door (Step 4)
import qchem.Structure;              // FCCUnitCell
import qchem.StructureData;          // GetMolecule("H2O") -- the Ladder hand-off gate
import qchem.Lattice_3D;             // Lattice_3D
import qchem.BasisSet;               // Real_BS
import qchem.BasisSet.Gaussian.Point.Factory;  // Gaussian::Factory, BasisSetData/Engine/Angular
import qchem.Types;                  // ivec3_t
import qchem.SCFIterator;            // SCFParams
import qchem.SCFIterator.Internal.Occupations;   // AnElectronMoved -- the cfg '*' comparison (unit tests may import Internal)
import qchem.MoleculeCalculation;            // the molecular facade (the golden molecular trace)
import qchem.Reporting;                      // the error/epsilon rows in the run report
using namespace qchem;
using enum BasisSetAccuracy;

// V-STRUCTURE-CELL-PROBE: a solid iterator cannot be built without its cell, and a bare Structure is not one.
using SolidIterator=SCFIterator::SolidSCFIterator;
static_assert(!std::is_constructible_v<SolidIterator, const BasisSet::tBasisSet<dcmplx>*, const ElectronConfiguration*,
                                       Hamiltonian::tHamiltonian<dcmplx>*, SCFAccelerators::SCFAccelerator*>);
static_assert(!std::is_constructible_v<SolidIterator, const BasisSet::tBasisSet<dcmplx>*, const ElectronConfiguration*,
                                       Hamiltonian::tHamiltonian<dcmplx>*, SCFAccelerators::SCFAccelerator*, const Structure&>);

namespace {

// Run \a body with std::cout redirected, and hand back everything it printed.  The trace goes to cout
// (SCFIterator writes it directly), so this is the only way to see the layout from a test.
std::string CapturedTrace(const std::function<void()>& body)
{
    std::ostringstream sink;
    std::streambuf* saved = std::cout.rdbuf(sink.rdbuf());
    try { body(); } catch (...) { std::cout.rdbuf(saved); throw; }
    std::cout.rdbuf(saved);
    return sink.str();
}

// The HEADER line of the trace -- the one carrying the column labels ("#  E_T | E_KS  [F,D] ...").
// Returned empty when the run printed no trace at all, which is itself a failure worth seeing.
std::string HeaderLine(const std::string& trace)
{
    std::istringstream is(trace);
    for (std::string line; std::getline(is, line); )
        if (line.find("E_T | E_KS") != std::string::npos) return line;
    return {};
}

bool Has(const std::string& line, const std::string& col) {return line.find(col) != std::string::npos;}

} //anon namespace

// ---------------------------------------------------------------------------------------------------
// Combo 1 of 4: MOLECULAR/ATOMIC x NON-PP.  The virial theorem holds, so the run must show the 2+V/K
// column.  (He, Slater/Low: the cheapest all-electron closed shell that converges.)
TEST(SCFTrace, MolecularNonPP_ShowsTheVirialColumn)
{
    std::string trace = CapturedTrace([]{
        auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(2, 0, {.scf={.NMaxIter = 40, .MinΔρPerElectron = 1e-6, .MinΔFD = 1e-6, .MinVirial = std::nullopt,
             .MinFD = 2e-7, .StartingRelaxRo = 0.5, .MergeTol = 1e-7, .Verbose = true},.atom={.type=AtomType::Slater, .basisPool=Low}})).TakeValue(); (void)calc->Converge();
        calc->Energy();
    });
    const std::string h = HeaderLine(trace);
    ASSERT_FALSE(h.empty()) << "no trace was printed at all:\n" << trace;
    EXPECT_TRUE(Has(h,"E_T | E_KS")) << h;
    EXPECT_TRUE(Has(h,"[F,D]")) << h;
    EXPECT_TRUE(Has(h,"V/K"))   << "an all-electron run must show the virial column: " << h;
    EXPECT_FALSE(Has(h,"ρ_lost")) << "the grid-charge leak is a collocation column: " << h;
}

// A Hamiltonian with no real-space quadrature measures the S-metric size of ΔD and says so: no mesh exists for this column, and it is
// not the Δρ of a DFT run (user 2026-11-04: "HF should have no mesh!").
TEST(SCFTrace, HartreeFockShowsTheDensityMatrixNormNotDeltaRho)
{
    std::string trace = CapturedTrace([]{
        auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(2, 0, {.scf=// the default model is HF
            {.NMaxIter = 40, .MinΔρPerElectron = 1e-6, .MinΔFD = 1e-6, .MinVirial = std::nullopt,
             .MinFD = 2e-7, .StartingRelaxRo = 0.5, .MergeTol = 1e-7, .Verbose = true},.atom={.type=AtomType::Slater, .basisPool=Low}})).TakeValue(); (void)calc->Converge();
        calc->Energy();
    });
    const std::string h = HeaderLine(trace);
    ASSERT_FALSE(h.empty()) << "no trace was printed at all:\n" << trace;
    EXPECT_TRUE(Has(h,"‖ΔD‖")) << h;
    EXPECT_FALSE(Has(h,"Δρ"))  << h;
    EXPECT_EQ(trace.find("residualMesh"), std::string::npos) << "a mesh built for the gate alone";
    // V-NONLINEAR-MESH (user ruling 2026-11-20 1(a)): the Hamiltonian holds a nonlinear mesh only when a term needs one; HF needs none.
    EXPECT_EQ(trace.find("nonlinearMesh"), std::string::npos) << "an HF run built a nonlinear integration mesh";
}

// Combo 2 of 4: MOLECULAR/ATOMIC x PP.  A pseudopotential is not Coulombic, so the virial theorem does
// NOT hold and the column must be ABSENT -- this is V1.27's landed half (IsVirialValid), pinned.  Before
// it, a molecular PP run printed a virial the tree's own docs call invalid for it.
TEST(SCFTrace, MolecularPP_HidesTheVirialColumn)
{
    std::string trace = CapturedTrace([]{
        auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(14, 0, {.pp="gth-lda-valence", .species={{"Si",4}}, .scf={.NMaxIter = 60, .MinΔρPerElectron = 1e-6, .MinΔFD = 1e-6, .MinVirial = std::nullopt,
             .MinFD = 2e-7, .StartingRelaxRo = 0.5, .MergeTol = 1e-7, .Verbose = true},.atom={.type=AtomType::Slater, .basisPool=Medium}})).TakeValue(); (void)calc->Converge();
        calc->Energy();
    });
    const std::string h = HeaderLine(trace);
    ASSERT_FALSE(h.empty()) << "no trace was printed at all:\n" << trace;
    EXPECT_TRUE (Has(h,"E_T | E_KS")) << h;
    EXPECT_FALSE(Has(h,"V/K")) << "a PP run must NOT show a virial column (V1.27): " << h;
}

// The threshold sub-line tracks the columns: drop a column and its (tolerance) must go with it, or the
// two lines stop lining up.  Pinned separately because it is the half most easily forgotten.
TEST(SCFTrace, ThresholdSubLineMatchesTheColumns)
{
    std::string trace = CapturedTrace([]{
        auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(14, 0, {.pp="gth-lda-valence", .species={{"Si",4}}, .scf={.NMaxIter = 60, .MinΔρPerElectron = 1e-6, .MinΔFD = 1e-6, .MinVirial = std::nullopt,
             .MinFD = 2e-7, .StartingRelaxRo = 0.5, .MergeTol = 1e-7, .Verbose = true},.atom={.type=AtomType::Slater, .basisPool=Medium}})).TakeValue(); (void)calc->Converge();
        calc->Energy();
    });
    std::istringstream is(trace);
    std::string head, thresh;
    for (std::string line; std::getline(is, line); )
        if (line.find("E_T | E_KS") != std::string::npos) { head=line; std::getline(is,thresh); break; }
    ASSERT_FALSE(head.empty());
    // A PP run shows 3 gated columns ([F,D], Δ[F,D], Δρ) and no virial, so 3 (tolerance) cells.
    size_t n=0; for (size_t p=thresh.find('('); p!=std::string::npos; p=thresh.find('(',p+1)) ++n;
    EXPECT_EQ(n, 3u) << "threshold cells do not match the un-gated column set\n" << head << "\n" << thresh;
}

// ---------------------------------------------------------------------------------------------------
// Combo 3 of 4: SOLID x PP.  The layout that, until this test, NO enabled test emitted -- the only two
// GPW runs with Verbose=true are both DISABLED_ -- even though it is what the lattice work reads on every
// run.  Driven through SolidCalculation (the named periodic front door) rather than GPW_SCF_UT.C's
// file-local RunGPW: the facade is the thing tests should dogfood, and it keeps this file independent of
// the parallel campaign's working file.  NMaxIter is tiny on purpose -- the trace HEADER is the subject,
// so there is no reason to pay for convergence.
TEST(SCFTrace, SolidPP_ShowsGridColumnsAndNoVirial)
{
    std::string trace = CapturedTrace([]{
        FCCUnitCell cell(10.26);                       // Si diamond, 2-atom basis (the SiGamma anchor cell)
        cell.AddAtom(14, {0,0,0});
        cell.AddAtom(14, {0.25,0.25,0.25});
        Lattice_3D lat(cell, ivec3_t(1,1,1));
        auto mol = std::shared_ptr<const BasisSet::Real_BS>(
            BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::SIPP_SR, &cell,
                                        BasisSet::Gaussian::Engine::MnD,
                                        BasisSet::Gaussian::Angular::Cartesian));
        SCFParams par;
        par.NMaxIter=2; par.MinΔρPerElectron=1e-3; par.MinΔE=1e-6; par.MinΔFD=std::nullopt;
        par.MinVirial=std::nullopt; par.MinFD=std::nullopt; par.StartingRelaxRo=0.3; par.MergeTol=1e-4; par.Verbose=true;
        qchem::BoundedSCF bounded("the trace's columns are the subject: 2 iterations print them");
        auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(lat, mol, {.Nelec=8, .species={{"Si",4}}, .scf=par, .solid={.densityEcut=20.0}})).TakeValue(); (void)calc->Converge();
        (void)calc->Result();   // NMaxIter=2: this deliberately does NOT converge -- the trace is the subject
    });
    const std::string h = HeaderLine(trace);
    ASSERT_FALSE(h.empty()) << "the solid layout printed no trace at all:\n" << trace;
    EXPECT_TRUE (Has(h,"ΔE/E"))   << "a collocation SCF is gated on ΔE, not Δ[F,D]: " << h;
    EXPECT_TRUE (Has(h,"ρ_lost")) << "the grid-charge leak is a permanent solid health column: " << h;
    EXPECT_TRUE (Has(h,"gap"))    << "solids show the frontier gap permanently, not behind ReportBandGap: " << h;
    EXPECT_FALSE(Has(h,"V/K"))    << "a pseudopotential run must NOT show a virial column: " << h;
}

// Combo 4 of 4, SOLID x NON-PP (an all-electron periodic run), has no test: no all-electron solid path exists to build one.  Its
// placeholder (an empty DISABLED_ body) was deleted 2026-11-09 under the DISABLED_ rule; its worry -- that SolidSCFIterator hard-codes
// the virial's absence -- is gone: SolidSCFIterator::AccumulateColumns calls the base layout, which adds the virial exactly when
// IsVirialValid().

// R2.7: a live [F,D] gate reading exactly 0 at convergence throws (the G3 shape: the Null accelerator's [F,D] = 0); a gate that is
// off may read 0, and a tiny but COMPUTED value is a verdict, not an absence.
TEST(SCFTrace, R2_7_ADeadGateThrows)
{
    using qchem::SCFIterator::RequireLiveGates;
    EXPECT_NO_THROW(RequireLiveGates(3e-7, 1e-5, 12));
    EXPECT_NO_THROW(RequireLiveGates(1e-300, 1e-5, 12));   // computed, just small
    EXPECT_NO_THROW(RequireLiveGates(0.0, std::nullopt, 12)); // [F,D] gate off
    EXPECT_THROW(RequireLiveGates(0.0, 1e-5, 12), std::logic_error);   // G3
}

// An unmeasured [F,D] (SCFAccelerator::Reading has none, lane B 2026-12-20) is a live gate with NO verdict: the
// last-iterate text says "not measured", never "met", and an off gate still prints nothing.
TEST(SCFTrace, AnUnmeasuredFDGateSaysNotMeasuredNeverMet)
{
    using qchem::SCFIterator::IterationRow;
    using qchem::SCFIterator::IterationCell;
    IterationRow row{1, {IterationCell{"[F,D]", 1e-6, std::nullopt, "unmeas.", IterationCell::Scale::Log, true},
                         IterationCell{"Δρ", 1e-5, 2e-6, "2.00e-06", IterationCell::Scale::Log, true},
                         IterationCell{"ΔE/E", std::nullopt, 1e-9, "1.00e-09", IterationCell::Scale::Log, true}}, {}, {}};
    const std::string t=row.GatesText();
    EXPECT_NE(t.find("[F,D] not measured"), std::string::npos) << t;
    EXPECT_EQ(t.find("[F,D] nan"), std::string::npos) << t;
    EXPECT_NE(t.find("Δρ 2.00e-06 < 1.00e-05 (met)"), std::string::npos) << t;
    EXPECT_EQ(t.find("ΔE/E"), std::string::npos) << t;   // off: nothing to say
    const auto g=row.Gates();
    ASSERT_EQ(g.front().title, "[F,D]");
    EXPECT_FALSE(g.front().met.has_value());
}

// ---------------------------------------------------------------------------------------------------
// THE CONSOLE IS BYTE-IDENTICAL (2026-10-31, the one-home IterationRow): the trace block -- header, tolerance line, every row,
// and the breakdown / level tables printed after it (they inherit the stream state the rows leave) -- of one molecular and one
// solid run, captured from the code BEFORE the row refactor.  Wall-clock lines ("[t=...]") are the only ones dropped.  A
// legitimate numeric change re-captures these; a layout change must not happen silently.
namespace {
std::string TraceBlock(const std::string& trace)
{
    std::istringstream is(trace); std::string out; bool in=false;
    for (std::string line; std::getline(is, line); )
    {
        if (!in && line.find("E_T | E_KS")!=std::string::npos) in=true;
        // The run's timing breakdown closes it (restored 2026-11-22): wall seconds, never byte-reproducible, so the golden ends before it.
        if (in && line.rfind("[timing]",0)==0) break;
        if (in && line.find("[t=")==std::string::npos) out+=line+"\n";
    }
    while (out.size()>=2 && out.compare(out.size()-2, 2, "\n\n")==0) out.pop_back();   // ...and the blank line the breakdown opens with
    return out;
}
// WHAT THE GOLDEN TRACES CLAIM (lane S 2026-11-29; OpenWork "MolecularConsoleIsByteIdentical fails on another CPU"): the console LAYOUT
// and the run SEQUENCE are deterministic -- every column, header, label, handoff line and table cell byte for byte, every integer
// (iteration, DIIS count, occupation, gate label) exactly -- and every printed NUMBER is the golden's to its last printed digit.  NOT
// bit-identical digits across CPUs: under -march=native a sum's order moves its roundoff (CLAUDE.md, tests tolerate thread count and
// CPU; gates absorb ROUNDOFF only), and the cloud cpx62 (AMD Genoa) moved Etotal by one unit in its 12th decimal, ΔE/E at 1e-15 and
// svMin at 1e-17 on the O2 trace.  So a number with decimals may differ by ONE UNIT in its last printed place (it straddled a rounding
// edge), and two numbers both under kTraceNoiseFloor agree: those are roundoff of O(10^2) Ha sums (ΔE/E past convergence ~1e-15, the
// DIIS svMin ~1e-17), far below every gate these runs print (MinFD 1e-6, MinΔFD 1e-8, MinΔρ 1e-6), so the floor hides no gated value.
// A layout change, a new or missing line, an extra iteration, a different accelerator or a moved number still fails.
constexpr double kTraceNoiseFloor = 1e-12;

//! A printed number: digits with optional decimals and exponent, with its sign -- or, unsigned, the one blank right-aligned printing
//! leaves in a sign's place, so a sign flip at roundoff (-3.80e-16 / 3.80e-16) keeps the same span.
const std::regex& PrintedNumber()
{
    static const std::regex re(R"((?:-| (?=\d))?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)");   // a cache of a fixed pattern (CLAUDE.md statics)
    return re;
}

//! One unit in the last printed place of \a t ("-1.23e-04" -> 1e-6, "-149.604239974139" -> 1e-12).
double LastPlace(const std::string& t)
{
    const size_t dot=t.find('.'), e=t.find_first_of("eE");
    const size_t decimals=(e==std::string::npos ? t.size() : e)-dot-1;
    const int exponent = e==std::string::npos ? 0 : std::stoi(t.substr(e+1));
    return std::pow(10.0, exponent-int(decimals));
}

bool SameNumber(const std::string& a, const std::string& b)
{
    if (a==b) return true;
    const bool decimal = a.find('.')!=std::string::npos && b.find('.')!=std::string::npos;
    if (!decimal) return false;   // integers and gate labels ("1e-06") are exact
    const double x=std::stod(a), y=std::stod(b);
    if (std::fabs(x)<=kTraceNoiseFloor && std::fabs(y)<=kTraceNoiseFloor) return true;
    // One unit, and the rounding of x and y themselves: at 149.02222535958 a double is good to 3e-14, so their difference is not 1e-11 exactly.
    return std::fabs(x-y) <= 1.000001*LastPlace(b)+2.0*std::numeric_limits<double>::epsilon()*std::fabs(y);
}

//! \a got against \a golden line by line: the layout (each number masked to '#' over its span) byte for byte, then each number by
//! SameNumber.  Returns every line that differs, with both lines; EMPTY = the same trace.
std::string TraceDifferences(const std::string& got, const std::string& golden)
{
    auto lines=[](const std::string& s){ std::vector<std::string> v; std::istringstream is(s); for (std::string l; std::getline(is, l); ) v.push_back(l); return v; };
    auto mask=[](const std::string& l, std::vector<std::string>& nums)
    {
        std::string m=l;
        for (auto it=std::sregex_iterator(l.begin(), l.end(), PrintedNumber()); it!=std::sregex_iterator(); ++it)
        {
            nums.push_back(it->str());
            std::fill(m.begin()+it->position(), m.begin()+it->position()+it->length(), '#');
        }
        return m;
    };
    const auto g=lines(got), w=lines(golden);
    if (g.size()!=w.size())
        return "a line was added or lost ("+std::to_string(g.size())+" lines, the golden "+std::to_string(w.size())+")\n--- got:\n"+got+"--- golden:\n"+golden;
    std::string diff;
    for (size_t i=0; i<g.size(); ++i)
    {
        std::vector<std::string> gn, wn;
        const bool sameLayout = mask(g[i], gn)==mask(w[i], wn) && gn.size()==wn.size();
        bool sameNumbers=sameLayout;
        for (size_t k=0; sameNumbers && k<gn.size(); ++k) sameNumbers=SameNumber(gn[k], wn[k]);
        if (!(sameLayout && sameNumbers))
            diff+="line "+std::to_string(i+1)+(sameLayout ? " (a number moved past its last printed place)" : " (the layout)")
                 +"\n  got:    "+g[i]+"\n  golden: "+w[i]+"\n";
    }
    return diff;
}

// RE-BANKED 2026-11-11 (lane A, the molecular DIIS prune scale-free + no downward mixer move while DIIS extrapolates; user ruling "Yes,
// both"): iterations 1-9 unchanged; at 10 the old ABSOLUTE prune (svTol 5e-9) purged DIIS and the tail ran Lin 0.50 to 20 iterations,
// now DIIS keeps extrapolating to 16.  E_tot identical to 1e-13; orbital energies move <= 2e-8 (the gate's level); one [handoff] line.
// Regenerated on the tree merged with main b621dbf4 (lane H's ERI4 LMultiplet-block re-bank): rows 1-9 are main's, byte for byte.
// RE-BANKED 2026-11-11 (lane A, a damped step under DIIS starts from the EXTRAPOLATED input, SCFAccelerator::ExtrapolationWeights):
// rows 1-4 unchanged; DIIS engages at a step 0.97 and 0.99, so rows 5-16 move in the 4th digit (the base was this step's D_in);
// still 16 iterations, E_tot identical, the breakdown terms <= 2e-10; the [handoff] line names the extrapolated base.
const char* const kMolecularGolden = R"G(  #           E_T | E_KS      [F,D]   [F,D]max       ΔE/E     Δ[F,D]      ‖ΔD‖      2+V/K  ρ_mix         accel   svMin    cfg       m_site
         T: E_T  K: E_KS    (2e-07)                          (1e-08)   (1e-06)    (1e+02)
----------------------------------------------------------------------------------------------------
  1  -150.860672827542 T   8.91e-01   3.70e+00  -1.00e+00  -1.00e+10  2.15e-01   1.60e-01  Lin 0.50      ----    ----                 ----
  2  -149.253865566251 T   2.83e-01   1.21e+00   1.08e-02  -2.49e+00  8.32e-02   5.66e-02  Lin 0.81      ----    ----                 ----
  3  -149.604239974139 T   7.24e-02   2.96e-01  -2.34e-03  -9.11e-01  2.12e-02   5.55e-04  Lin 0.93      ----    ----                 ----
[handoff] iteration 4: Lin adaptive step -> DIIS extrapolation (the Fock accelerator extrapolates: the D mixer's step 0.972136 makes no downward move (no late cap, no retraction), damped from the extrapolated input; it may grow toward the ceiling 1)
  4  -149.628364092134 T   1.85e-02   7.86e-02  -1.61e-04  -2.17e-01  3.71e-03  -1.89e-03  Lin 0.97      DIIS:2  8.1e-02              ----
  5  -149.629386623215 T   5.59e-03   2.30e-02  -6.83e-06  -5.57e-02  1.56e-03  -4.16e-03  Lin 0.99      DIIS:3  3.6e-03              ----
  6  -149.629544838702 T   8.72e-04   4.20e-03  -1.06e-06  -1.88e-02  2.09e-04  -4.01e-03  Lin 1.00      DIIS:4  8.4e-05              ----
  7  -149.629546790370 T   2.89e-04   1.34e-03  -1.30e-08  -2.85e-03  5.95e-05  -4.10e-03  Lin 1.00      DIIS:4  1.2e-05              ----
  8  -149.629546987104 T   6.24e-05   2.65e-04  -1.31e-09  -1.08e-03  1.87e-05  -4.08e-03  Lin 1.00      DIIS:4  3.8e-07              ----
  9  -149.629547021026 T   2.06e-05   8.80e-05  -2.27e-10  -1.77e-04  8.31e-06  -4.08e-03  Lin 1.00      DIIS:4  2.2e-08              ----
 10  -149.629547027594 T   2.34e-06   1.07e-05  -4.39e-11  -7.73e-05  7.44e-07  -4.08e-03  Lin 1.00      DIIS:4  8.1e-10              ----
 11  -149.629547027645 T   3.50e-07   1.59e-06  -3.40e-13  -9.08e-06  7.57e-08  -4.08e-03  Lin 1.00      DIIS:4  1.6e-11              ----
 12  -149.629547027645 T   1.04e-07   4.92e-07  -4.18e-15  -1.10e-06  2.83e-08  -4.08e-03  Lin 1.00      DIIS:3  7.4e-13              ----
 13  -149.629547027645 T   2.28e-08   1.15e-07   3.80e-16  -3.77e-07  5.59e-09  -4.08e-03  Lin 1.00      DIIS:4  3.3e-14              ----
 14  -149.629547027645 T   7.68e-09   3.57e-08   5.70e-16  -7.92e-08  1.88e-09  -4.08e-03  Lin 1.00      DIIS:4  4.7e-15              ----
 15  -149.629547027645 T   2.43e-09   1.15e-08  -3.80e-16  -2.43e-08  7.45e-10  -4.08e-03  Lin 1.00      DIIS:4  5.3e-16              ----
 16  -149.629547027645 T   7.14e-10   2.99e-09  -7.60e-16  -8.47e-09  2.35e-10  -4.08e-03  Lin 1.00      DIIS:4  2.0e-18              ----
[energy] final E_KS[D_out] = -149.6295470276  (the trace's first-order E_T: |E_T - E_KS| = 5.68e-14 Ha, second order)
[F,D] at stop: 2.022e-10 per occupied orbital at the returned state (gate 2.0e-07), 9.241e-10 worst block; the last row read 7.144e-10 before its step
----------------------------------------------------------------------------------------------------------
Energy    Breakdown  Total:    -149.629547028  Kinetic:     149.022225360  Potential:    -298.651772387
Potential Breakdown  Een  :    -410.569585400  Eee    :     100.155759300  Eex      :     -16.283520345
Virial               V/K  :    -2.00407537645  Eee/Exc:      -6.150743646  
+-------------+--------------+--------------+-------------+--------------+-------------+
| Occ/Degen ↑ |      ϵ↑ (au) |  n,Symmetry  | Occ/Degen ↓ |      ϵ↓ (au) |  ϵ↑-ϵ↓ (au) |
+-------------+--------------+--------------+-------------+--------------+-------------+
|     1/1     | -20.74077336 | 1No Symmetry |     1/1     | -20.68244049 | -0.05833287 |
|     1/1     | -20.74026625 | 2No Symmetry |     1/1     | -20.68139777 | -0.05886848 |
|     1/1     |  -1.72418593 | 3No Symmetry |     1/1     |  -1.59095404 | -0.13323189 |
|     1/1     |  -1.20560394 | 4No Symmetry |     1/1     |  -0.99571702 | -0.20988692 |
|     2/2     |  -0.84776689 | 5No Symmetry |     2/2     |  -0.57794358 | -0.26982331 |
|     1/1     |  -0.76809811 | 7No Symmetry |     1/1     |  -0.70332218 | -0.06477593 |
|     2/2     |  -0.55935105 | 8No Symmetry |     0/2     |   0.09995070 | -0.65930175 |
+-------------+--------------+--------------+-------------+--------------+-------------+
[molecule] CONVERGED iters=16 charge=16.00000000000 Eelec=-177.67512108549 Etot=-149.6295470276  (Ekin=149.02222535958 Een=-410.56958539988 Eee=100.15575929952 Exc=-16.28352034471 Enn=28.04557405784)
)G";
// RE-JUDGED 2026-11-10 (lane B, the 1E lattice-sum screen on each kernel's own bound): E_KS -7.115054455314 -> -7.115054417 (+38 nHa,
// the Si Γ anchors' move).  Pin 10's independent route, only the S / T / <chi|g> series at screenEps x 1e-6: -7.115054416154.
// RE-JUDGED 2026-11-27 (lane A, the XC feed): E_KS -7.115057060936 -> -7.11504698718 (+10.1 uHa, Exc +1.1e-5): the completion rung's
// pairs are now sampled EXACTLY at L0's points instead of band-dropped onto it.  Pin 10's independent route: GPW_XC.RawRungFeedsAgree
// (this Si cell: both feeds against rho[D] evaluated pointwise from the orbitals at L0's points, 1e-10) and the RungFeedsAgree gates.
// RE-JUDGED 2026-12-11 (lane A, the static V_long route's quadrature floor on the absolute pair bound): E_KS -7.11504698718 ->
// -7.115046167897 (+0.82 uHa, mostly Eloc).  Pin 10's independent route: this Si Gamma on the deck defaults with vlocEps and pairRoutingEps
// 1e-12 reads -7.115057574 against the new -7.115057565 (9 nHa) and the old -7.11507134 (13.8 uHa): the old relative floor left V_long lean.
// RE-JUDGED 2026-12-18 (lane A, the geometry-only collocation default; policy.dAwareScreen off, user "1. yes, build A"): E_KS
// -7.115046167897 -> -7.115046165626 (+2.3 nHa, Eee +1.1e-9, Exc +1.2e-9).  The D-aware box truncated rho[D] by an amount that moved with D;
// the geometry-only boxes are its superset (each at the floor tolerance).  Pin 10 on this route is the fixed-D gates' screening route
// (densityEps tightened at the same D): it now reads within 1e-9 on MnO, MnO2 and NiO, where MnO's read -6.4e-7 under the D-aware screen.
// RE-JUDGED 2026-12-22 (lane H, the l-aware pair routing, SpectralReach): E_KS -7.115046165626 -> -7.115046154833 (+10.8 nHa).  The
// setup is pre-built (no recipe), so PairRoutingNearNull cannot switch it: the move is the evaluator seating l > 0 pairs on their own
// spectral reach.  Pin 10, this Si Gamma's deck converged (densityEcut 20, SIPP_SR): pairRoutingEps 1e-12 reads -7.1150606837, the new
// default -7.1150611215 (4.4e-7 below it), main's ~8.3e-7 below: the l > 0 seating moves the default UP toward the tight route, as here.
// ~/Code/qchem6-runs/anchors/lane-h-lroute/Si.{def,stated,tight}.log.
// 2026-12-29 (lane S): err/ε joins after samp/τ; every other character is the old trace's.
const char* const kSolidGolden = R"G(  #           E_T | E_KS      [F,D]   [F,D]max       ΔE/E        Δρ   ρ_lost/N    XC ρ    samp/τ          err/ε  ρ_mix         accel   svMin    cfg       gap  
         T: E_T  K: E_KS                          (1e-06)   (1e-03)
----------------------------------------------------------------------------------------------------
  1    -7.116172361876 T   4.77e-02   2.70e-01  -1.00e+00  5.12e-02   3.95e-10      DM      ----    6.8e-05 J∫ρ  PulD 0.45     ----    ----          6.69e-02  
  2    -7.115342427219 T   2.17e-03   1.23e-02   1.17e-04  2.60e-02  -9.69e-11      DM      ----    9.1e-05 J∫ρ  PulD 0.45     ----    ----          6.83e-02  
  3    -7.115133106376 T   1.14e-03   6.46e-03   2.94e-05  1.34e-02  -3.50e-10      DM      ----    1.0e-04 J∫ρ  PulD 0.45     ----    ----          6.90e-02  
  4    -7.115080433178 T   7.01e-04   3.97e-03   7.40e-06  7.18e-03  -4.79e-10      DM      ----    1.1e-04 J∫ρ  PulD 0.45     ----    ----          6.93e-02  
[energy] final E_KS[D_out] = -7.115046154833  (the trace's first-order E_T: |E_T - E_KS| = 3.43e-05 Ha, second order)
[F,D] at stop: 7.015e-04 per occupied orbital on the last row, before its step, 3.968e-03 worst block
----------------------------------------------------------------------------------------------------------
Energy    Breakdown  Total:  -7.11504615483  Kinetic:   4.36164455736  Potential: -11.47669071219
Potential Breakdown  Een  :  -1.13820981203  Eee    :   0.90114140667  Eex      :  -2.54426475485
Een       Breakdown  Eloc :  -2.86253641345  EenNL  :   1.72432660142
Virial               V/K  :  -2.63127601556  Eee/Exc:  -0.35418539087  
+-----------+-------------+----------+
| Occ/Degen |      ϵ (au) | Symmetry |
+-----------+-------------+----------+
|    2/2    | -0.11636222 | 2(0,0,0) |
|    6/6    |  0.32414676 | 3(0,0,0) |
+-----------+-------------+----------+
[gpw] NOT converged iters=4 charge=8.00000000000 Eelec=1.58031139716 Etot=-7.1150461548  (Ekin=4.36164455736 Een=-1.13820981203 Eee=0.90114140667 Exc=-2.54426475485 Enn=-8.40046478619 E_alphaZ=-0.29489276580)
[gpw] Hartree mesh charge error=-1.016e-08 energy=-2.288e-09
[gpw raster pilot] SKIPPED: the SCF did not converge, so there is no D to audit -- the rasters stay the ball's own
)G";
}

//! The molecular layout (O2 HF triplet, polarized: m_site; virial; the cfg column; DIIS counts and svMin).  No cfg '*': one
//! no-symmetry block per spin always fills its lowest orbitals.  (Iterations 2 and 3 used to flag, an ↑ level crossing a ↓ level in an
//! energy-ordered label string -- OpenWork cfg row, 2026-11-03.)
TEST(SCFTrace, MolecularConsoleIsTheGoldenTrace)
{
    const std::string got=TraceBlock(CapturedTrace([]{
        Molecule o2;
        o2.Insert(Site{8, Vector3D<double>(0, 0,  1.141)});
        o2.Insert(Site{8, Vector3D<double>(0, 0, -1.141)});
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(o2, {.multiplicity=3, .model=Model::HF, .scf={.NMaxIter = 80, .MinΔρPerElectron = 1e-6, .MinΔFD = 1e-8, .MinVirial = 1e2, .MinFD = 2e-7,
                          .StartingRelaxRo = 0.5, .MergeTol = 1e-4, .Verbose = true}, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
        (void)calc->Result();
    }));
    EXPECT_EQ(TraceDifferences(got, kMolecularGolden), "");
}

//! The solid layout (Si Γ, 4 bounded iterations: ΔE/E, ρ_lost/N, XC ρ, samp/τ ("----": D mixing samples no ρ̃), err/ε, the permanent gap,
//! PulD mixing, the Null accelerator).
TEST(SCFTrace, SolidConsoleIsTheGoldenTrace)
{
    // The bounded scope wraps the CAPTURE, so its own markers ([bounded SCF] ... [bounded SCF end]) stay out of the golden trace.
    qchem::BoundedSCF bounded("the golden trace: 4 iterations print every solid column");
    const std::string got=TraceBlock(CapturedTrace([]{
        FCCUnitCell cell(10.26);
        cell.AddAtom(14, {0,0,0});
        cell.AddAtom(14, {0.25,0.25,0.25});
        Lattice_3D lat(cell, ivec3_t(1,1,1));
        auto mol = std::shared_ptr<const BasisSet::Real_BS>(
            BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::SIPP_SR, &cell,
                                        BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
        SCFParams par;
        par.NMaxIter=4; par.MinΔρPerElectron=1e-3; par.MinΔE=1e-6; par.MinΔFD=std::nullopt;
        par.MinVirial=std::nullopt; par.MinFD=std::nullopt; par.StartingRelaxRo=0.3; par.MergeTol=1e-4; par.Verbose=true;
        auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(lat, mol, {.Nelec=8, .species={{"Si",4}}, .scf=par, .solid={.densityEcut=20.0}})).TakeValue(); (void)calc->Converge();
        (void)calc->Result();
    }));
    EXPECT_EQ(TraceDifferences(got, kSolidGolden), "");
}

//! THE ERROR/EPSILON COLUMNS (user 2026-12-29), a finite structure's: a delta-fit DFT run on a coarse mesh shows its three, the Hartree count
//! over its target and flagged; the same run on a fine mesh is under it.  HF makes none of these approximations and shows none, and a run
//! with no target (accuracy 0) has nothing to divide by.
TEST(SCFTrace, TheErrorColumnsFlagACoarseMeshAndOnlyShowWhatTheRunApproximates)
{
    auto run=[](RunOptions o)
    {
        Molecule h2o;
        h2o.Insert(Site{8, Vector3D<double>(0, 0, 0)});
        h2o.Insert(Site{1, Vector3D<double>(0,  1.431, 1.107)});
        h2o.Insert(Site{1, Vector3D<double>(0, -1.431, 1.107)});
        o.molecule.basis="dzvp";
        o.scf.Verbose=true;
        std::optional<SCFIterator::IterationRow> last;
        const report::Run open("error columns");
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(h2o, o), [&last](const SCFIterator::IterationRow& r){last=r;}).TakeValue();
        const std::string trace=CapturedTrace([&]{(void)calc->Converge();});
        return std::tuple(trace, last.value(), report::CurrentRunReport());
    };
    auto dft=[](int nRadial, int degree, double eps)
    {
        RunOptions o{.model=Model::LDA};
        o.coulomb={.route=Hamiltonian::HartreeRoute::Fit, .fit=Hamiltonian::CoulombFit::Delta, .lMax=8};   // a low cut keeps it cheap
        o.quadratureMesh=qcMesh::MeshParams{.radial=qcMesh::RadialKind::MHL, .nRadial=nRadial, .mhl_m=3, .mhl_alpha=2.0,
                                            .angular=qcMesh::AngularKind::GaussLegendre, .angularDegree=degree, .beckeOrder=2};
        o.accuracy.eps=eps;
        return o;
    };
    const auto [coarse,rowCoarse,reportCoarse]=run(dft(40,17,1e-5));
    const auto [fine,  rowFine,  reportFine  ]=run(dft(80,29,1e-5));
    const EnergyBreakdown &ebCoarse=rowCoarse.eb, &ebFine=rowFine.eb;
    // The console's row carries the largest, named; the observer's row and the report's rows carry each.
    EXPECT_NE(coarse.find("err/ε"), std::string::npos);
    const report::json& rows=reportCoarse.at("errorOverEpsTrace");
    EXPECT_EQ(rows.size(), rowCoarse.iteration) << "one a row";
    double worst=0.0;
    for (const char* title : {"XC∫ρ/ε","J∫ρ/ε","lMax/ε"})
    {
        EXPECT_EQ(coarse.find(title), std::string::npos) << title << " is not on the console's row";
        EXPECT_EQ(rows.back().at(title).get<double>(), rowCoarse.ValueOf(title)) << title;
        worst=std::max(worst, rowCoarse.ValueOf(title).value());
    }
    EXPECT_EQ(rowCoarse.ValueOf("err/ε"), worst);
    EXPECT_EQ(rowCoarse.ValueOf(rows.back().at("worst").get<std::string>()+"/ε"), worst);
    EXPECT_FALSE(rows.back().contains("ball/ε")) << "a molecule has no density ball";
    EXPECT_EQ(reportCoarse.at("errorOverEps").at("final").size(), 3u);
    const double target=3*1e-5;   // eps x atoms
    EXPECT_GT(ebCoarse.ErrorEstimate(ErrorSource::HartreeMesh).value(), target);
    EXPECT_LT(ebFine  .ErrorEstimate(ErrorSource::HartreeMesh).value(), target);
    EXPECT_LT(ebFine  .ErrorEstimate(ErrorSource::XCMesh     ).value(), ebCoarse.ErrorEstimate(ErrorSource::XCMesh).value());
    EXPECT_GT(ebFine  .ErrorEstimate(ErrorSource::HartreeLMax).value(), 0.0);
    EXPECT_NE(coarse.find('!'), std::string::npos) << "over the target is flagged";

    // the Gaussian Coulomb fit's own error takes the place of the δ route's two; the A2 set's is far over ε, so it is the one on the row
    RunOptions gaussian=dft(80,29,1e-5);
    gaussian.coulomb={.route=Hamiltonian::HartreeRoute::Fit, .fit=Hamiltonian::CoulombFit::Auxiliary};
    const auto [fitted,rowFitted,reportFitted]=run(gaussian);
    EXPECT_NE(fitted.find("! fit"), std::string::npos) << "the largest, over the target, named";
    EXPECT_GT(rowFitted.eb.ErrorEstimate(ErrorSource::CoulombFit).value(), target);
    EXPECT_EQ(reportFitted.at("errorOverEps").at("final").size(), 2u) << "the XC mesh's and the fit's";
    EXPECT_FALSE(rowFine.eb.ErrorEstimate(ErrorSource::CoulombFit)) << "the delta route has no Gaussian fit";
    // RI-J Hartree-Fock has no mesh, and the same fit
    RunOptions rijHF{.model=Model::HF};
    rijHF.coulomb.fit=Hamiltonian::CoulombFit::Auxiliary;
    rijHF.accuracy.eps=1e-5;
    const auto [rij,rowRij,reportRij]=run(rijHF);
    EXPECT_NE(rij.find("err/ε"), std::string::npos);
    EXPECT_GT(rowRij.eb.ErrorEstimate(ErrorSource::CoulombFit).value(), target);
    EXPECT_EQ(reportRij.at("errorOverEps").at("final").size(), 1u);

    EXPECT_EQ(std::get<0>(run({.model=Model::HF})).find("/ε"), std::string::npos) << "HF: no mesh, no fit";
    EXPECT_EQ(std::get<0>(run(dft(40,17,0.0))).find("/ε"), std::string::npos) << "no target, no ratio";
}

// THE COMPARATOR ITSELF: the cloud cpx62's O2 rows (roundoff in the last place, ΔE/E and svMin under the floor, a sign flip at 1e-16)
// agree with the golden's; a DIIS count, a number two units off in its last place, a gated value above the floor, a widened column and
// a lost line each differ.
TEST(SCFTrace, TheGoldenComparatorAbsorbsRoundoffAndCatchesAChange)
{
    const std::string golden=
        "  3    -149.604239974139   2.96e-01  -2.34e-03  -9.11e-01  2.12e-02   5.55e-04  Lin 0.93      ----    ----                 ----\n"
        " 13    -149.629547027645   1.15e-07   3.80e-16  -3.77e-07  5.59e-09  -4.08e-03  Lin 1.00      DIIS:4  3.3e-14              ----\n"
        " 16    -149.629547027645   2.99e-09  -7.60e-16  -8.47e-09  2.35e-10  -4.08e-03  Lin 1.00      DIIS:4  2.0e-18              ----\n";
    const std::string cloud=
        "  3    -149.604239974138   2.96e-01  -2.34e-03  -9.11e-01  2.12e-02   5.55e-04  Lin 0.93      ----    ----                 ----\n"
        " 13    -149.629547027645   1.15e-07  -3.80e-16  -3.77e-07  5.59e-09  -4.08e-03  Lin 1.00      DIIS:4  3.3e-14              ----\n"
        " 16    -149.629547027646   2.99e-09  -1.33e-15  -8.47e-09  2.35e-10  -4.08e-03  Lin 1.00      DIIS:4  2.4e-17              ----\n";
    EXPECT_EQ(TraceDifferences(cloud, golden), "") << "the cloud CPU's roundoff is the same trace";
    EXPECT_EQ(TraceDifferences("Ekin=149.02222535957", "Ekin=149.02222535958"), "") << "one unit, though the two doubles are 1e-11 apart only to their own rounding";
    EXPECT_NE(TraceDifferences("Ekin=149.02222535956", "Ekin=149.02222535958"), "") << "two units";
    auto with=[&](const std::string& from, const std::string& to){ std::string t=golden; t.replace(t.find(from), from.size(), to); return t; };
    for (const std::string& changed : {with("DIIS:4  3.3e-14", "DIIS:3  3.3e-14"),        // the accelerator's history
                                       with("-149.604239974139", "-149.604239974137"),     // two units in the last place
                                       with("2.35e-10", "2.37e-10"),                       // a small value above the floor
                                       with("Lin 0.93 ", "Lin 0.930"),                     // a widened column
                                       golden.substr(0, golden.rfind('\n', golden.size()-2)+1)})   // a lost line
        EXPECT_NE(TraceDifferences(changed, golden), "") << changed;
}

// THE cfg '*' IS AN OCCUPATION CHANGE, NOT A REORDERING (OpenWork cfg row, 2026-11-03): CH₄ HF in C2v puts t2 on a₁ + b₁ + b₂, three
// exactly degenerate levels of DIFFERENT irreps, all full.  Their energy order reshuffles on noise every iteration; the occupations never
// move, so no row may flag.  (The energy-ordered label string flagged most rows here.)
TEST(SCFTrace, ADegenerateFullLevelAcrossIrrepsNeverFlagsCfg)
{
    const double a=1.18816;   // 1.089 Å
    Molecule ch4;
    ch4.Insert(Site{6, Vector3D<double>( 0, 0, 0)});
    ch4.Insert(Site{1, Vector3D<double>( a, a, a)});
    ch4.Insert(Site{1, Vector3D<double>(-a,-a, a)});
    ch4.Insert(Site{1, Vector3D<double>(-a, a,-a)});
    ch4.Insert(Site{1, Vector3D<double>( a,-a,-a)});
    std::vector<double> cfg;
    auto sink=[&cfg](const SCFIterator::IterationRow& r){ cfg.push_back(r.ValueOf("cfg").value()); };
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(ch4, {.model=Model::HF, .imposeSymmetry=true, .scf={.NMaxIter = 80, .Verbose = false}, .molecule={.basis="dzvp"}}), sink).TakeValue(); (void)calc->Converge();
    (void)calc->Result();
    ASSERT_GT(cfg.size(), 3u);
    for (size_t i=0;i<cfg.size();++i) EXPECT_EQ(cfg[i], 0.0) << "iteration " << i+1 << " flagged an occupation change";
}

// ...and a REAL occupation change still flags: NO (doublet, C2v) seeds from a cylindrically symmetric density, and its π* electron
// moves between the b₁ / b₂ blocks on iterations 2 and 3 (the aufbau's per-block counts change), so those rows flag.  Bounded: the
// change is the subject, not convergence.  (A metal does not serve: the solid fills every k-block with the same count.)
TEST(SCFTrace, AnElectronMovingBetweenIrrepsFlagsCfg)
{
    Molecule no;
    no.Insert(Site{7, Vector3D<double>(0, 0,  1.0865)});   // 1.15 Å
    no.Insert(Site{8, Vector3D<double>(0, 0, -1.0865)});
    qchem::BoundedSCF bounded("six iterations of NO: the π* electron's move between irreps is the subject");
    std::vector<double> cfg;
    auto sink=[&cfg](const SCFIterator::IterationRow& r){ cfg.push_back(r.ValueOf("cfg").value()); };
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(no, {.multiplicity=2, .model=Model::HF, .imposeSymmetry=true, .scf={.NMaxIter = 6, .Verbose = false}, .molecule={.basis="dzvp"}}), sink).TakeValue(); (void)calc->Converge();
    (void)calc->Result();
    ASSERT_EQ(cfg.size(), 6u);
    EXPECT_EQ(cfg[0], 0.0) << "iteration 1 has no previous configuration to differ from";
    EXPECT_GT(std::count(cfg.begin(), cfg.end(), 1.0), 0) << "the π* electron moved between irreps and no row flagged it";
}

// ...but a SHARED level sitting at a half-integer is not a move (lane A, 2026-11-04): a pair of degenerate orbitals sharing one
// electron sits at ½ + ½, and noise of ~1e-13 tips each side of ½ from one iteration to the next.  Rounding each occupation (lround)
// flipped the pair between (1,0) and (0,1) and flagged on noise.  Driven on the comparison itself: no natural molecular run tried
// holds an exact ½ (smeared NO's π*↑ breaks the b₁ / b₂ pair self-consistently, kT 1e-3 to 5e-2).
TEST(SCFTrace, AHalfIntegerShareOnNoiseIsNotAMove)
{
    using SCFIterator::OccupiedConfiguration;
    const double eps=1e-13;
    const OccupiedConfiguration before{{0,{2.0,2.0,0.5+eps}}, {2,{2.0,0.5-eps}}};
    const OccupiedConfiguration after {{0,{2.0,2.0,0.5-eps}}, {2,{2.0,0.5+eps}}};
    EXPECT_FALSE(SCFIterator::AnElectronMoved(before, after)) << "a ½ + ½ share on 1e-13 noise flagged";
    // a smeared run's continuous drift below half an electron is not a move either
    const OccupiedConfiguration drift{{0,{2.0,1.99,0.7}}, {2,{2.0,0.31}}};
    EXPECT_FALSE(SCFIterator::AnElectronMoved(before, drift));
}

// ...and the same comparison still sees every real move: an electron between blocks, within a block, and into a block (or orbital)
// the other configuration does not list.
TEST(SCFTrace, AnElectronMovingIsAMoveWhereverItGoes)
{
    using SCFIterator::OccupiedConfiguration;
    const OccupiedConfiguration base{{0,{2.0,1.0}}, {2,{2.0}}};
    EXPECT_FALSE(SCFIterator::AnElectronMoved(base, base));
    EXPECT_TRUE (SCFIterator::AnElectronMoved(base, OccupiedConfiguration{{0,{2.0}},        {2,{2.0,1.0}}})) << "between blocks";
    EXPECT_TRUE (SCFIterator::AnElectronMoved(base, OccupiedConfiguration{{0,{2.0,0.0,1.0}}, {2,{2.0}}}))     << "within a block";
    EXPECT_TRUE (SCFIterator::AnElectronMoved(base, OccupiedConfiguration{{0,{2.0}},        {2,{2.0}}, {5,{1.0}}})) << "into a new block";
}

// THE ROW SINK'S EXCEPTION IS THE CALLER'S (2026-11-02): an observer that throws -- a GUI's cancel, a sink that fails to write --
// stops the run, and its exception leaves Converge (via the constructor's run, and Result) as itself: same type, same message.  No
// facade layer catches it, re-wraps it, or turns it into a failed Outcome.
namespace {
struct SinkStop : std::runtime_error { using std::runtime_error::runtime_error; };
}
TEST(SCFTrace, AnObserverExceptionLeavesConvergeUntouched)
{
    auto throwAt2=[](const SCFIterator::IterationRow& r){ if (r.iteration==2) throw SinkStop("the sink stopped at iteration 2"); };
    try
    {
        Molecule o2;
        o2.Insert(Site{8, Vector3D<double>(0, 0,  1.141)});
        o2.Insert(Site{8, Vector3D<double>(0, 0, -1.141)});
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(o2, {.multiplicity=3, .model=Model::HF, .scf={.NMaxIter = 80, .Verbose = false}, .molecule={.basis="dzvp"}}), throwAt2).TakeValue(); (void)calc->Converge();
        (void)calc->Result();
        ADD_FAILURE() << "the molecular run did not stop";
    }
    catch (const SinkStop& e) { EXPECT_STREQ(e.what(), "the sink stopped at iteration 2"); }
    try
    {
        FCCUnitCell cell(10.26);
        cell.AddAtom(14, {0,0,0});
        cell.AddAtom(14, {0.25,0.25,0.25});
        Lattice_3D lat(cell, ivec3_t(1,1,1));
        auto mol = std::shared_ptr<const BasisSet::Real_BS>(
            BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::SIPP_SR, &cell,
                                        BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
        SCFParams par; par.NMaxIter=4; par.Verbose=false;
        auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(lat, mol, {.Nelec=8, .species={{"Si",4}}, .scf=par, .solid={.densityEcut=20.0}}), throwAt2).TakeValue(); (void)calc->Converge();
        (void)calc->Result();
        ADD_FAILURE() << "the solid run did not stop";
    }
    catch (const SinkStop& e) { EXPECT_STREQ(e.what(), "the sink stopped at iteration 2"); }
}

// THE MOLECULAR LADDER LADDERS (2026-11-02, the user's "Ladder is not laddering"): its tail hand-off was OFF (the json door's switchat 0),
// so a converging DIIS -- which never stalls -- kept the Ladder plain DIIS to the end (lane G: water and ethene LDA/dzvp, GDM never
// engaged).  The default now hands off at |ΔE/E| < 1e-6 (CLAUDE.md's rule): once a row reads |ΔE/E| below it, a GDM row follows.
TEST(SCFTrace, AMolecularLadderHandsOffToGDMBelowTheEnergyTail)
{
    std::vector<SCFIterator::IterationRow> rows;
    (void)CapturedTrace([&rows]{
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=qchem::Model::LDA, .accelerator=qchem::SCFAccelerators::Type::Ladder, .scf={.NMaxIter = 80, .Verbose = true}, .molecule={.basis="dzvp"}}), [&rows](const SCFIterator::IterationRow& r){ rows.push_back(r); }).TakeValue(); (void)calc->Converge();
        (void)calc->Result();
    });
    auto accel=[](const SCFIterator::IterationRow& r)
    {
        for (const auto& c : r.cells) if (c.title=="accel") return c.text;
        return std::string();
    };
    size_t below=rows.size(), gdm=rows.size();
    for (size_t i=0; i<rows.size(); i++)
    {
        if (below==rows.size() && std::abs(rows[i].ValueOf("ΔE/E").value())<1e-6) below=i;
        if (gdm==rows.size() && accel(rows[i]).rfind("GDM",0)==0) gdm=i;
    }
    ASSERT_LT(below, rows.size()) << "the run never reached |ΔE/E| < 1e-6";
    ASSERT_LT(gdm, rows.size()) << "no GDM row: the Ladder never handed off (" << rows.size() << " rows, |ΔE/E| < 1e-6 at row " << below+1 << ")";
    EXPECT_GT(gdm, below) << "the hand-off follows the energy tail, it does not precede it";
    for (size_t i=0; i<below; i++) EXPECT_EQ(accel(rows[i]).rfind("GDM",0), std::string::npos) << "row " << i+1 << " is GDM before the tail";
    // EACH ROW SAYS WHAT ITS ENERGY IS (user 2026-12-18): a geodesic GDM row is the line search's exact E_KS[D_out] (K), and every
    // row's console cell carries its letter.  (This run's DIIS rows step 1.0, which passes D_out through, so they are exact too; the
    // golden O2 trace above holds the first-order E_T rows, T.)
    auto mix=[](const SCFIterator::IterationRow& r){ for (const auto& c : r.cells) if (c.title=="ρ_mix") return c.text; return std::string(); };
    for (const auto& r : rows)
    {
        if (mix(r)=="----") EXPECT_FALSE(r.energyIsTaylor) << "row " << r.iteration << ": a geodesic step's energy is the line search's exact E_KS";
        EXPECT_NE(r.cells.front().text.find(r.energyIsTaylor ? " T" : " K"), std::string::npos) << r.cells.front().text;
    }
}

// THE LINE MINIMUM (doc/SCFRobustnessPlan.md B6(a), lane A 2026-11-13).  A halving line search that rejected 2t and accepted t holds
// three energies E(0) > E(t) < E(2t); the parabola through them names the line minimum t*.  Exact on a parabola; refused (the caller
// keeps t) when the points are not convex or the vertex is outside the bracket (0, 2t).
TEST(SCFTrace, ParabolicLineMinimumNamesTheVertexOfABracket)
{
    auto E=[](double t){ return 3.0*(t-0.37)*(t-0.37) - 30.0; };   // a line minimum at t* = 0.37
    const SCFIterator::LineMinimum m=SCFIterator::ParabolicLineMinimum(E(0.0), 0.5, E(0.5), E(1.0));
    EXPECT_TRUE(m.ok);
    EXPECT_NEAR(m.t, 0.37, 1e-12);
    // the same bracket one halving deeper (t = 0.25, 2t = 0.5): t* = 0.37 is still inside (0, 0.5)
    const SCFIterator::LineMinimum d=SCFIterator::ParabolicLineMinimum(E(0.0), 0.25, E(0.25), E(0.5));
    EXPECT_TRUE(d.ok);
    EXPECT_NEAR(d.t, 0.37, 1e-12);
    // NOT CONVEX (curvature <= 0): no minimum to name
    EXPECT_FALSE(SCFIterator::ParabolicLineMinimum(0.0, 0.5, -1.0, -3.0).ok);
    EXPECT_FALSE(SCFIterator::ParabolicLineMinimum(0.0, 0.5, -1.0, -2.0).ok);   // collinear
    // OUTSIDE THE BRACKET: E rises from t = 0, so the vertex sits at t < 0
    auto R=[](double t){ return (t+0.5)*(t+0.5); };
    EXPECT_FALSE(SCFIterator::ParabolicLineMinimum(R(0.0), 0.5, R(0.5), R(1.0)).ok);
    // a degenerate bracket
    EXPECT_FALSE(SCFIterator::ParabolicLineMinimum(1.0, 0.0, 0.5, 2.0).ok);
}

// GDM'S ENERGY FLOOR, the rigorous half (OpenWork 3D, lane B 2026-12-02): below G = sqrt(2 g Delta sigmaE) no step can lower E by more than
// sigmaE (dE_max = G^2/(2 g Delta)), so a line search judging on E decides on noise.  At the floor the bound's own decrease IS sigmaE; a
// gapless or non-aufbau block (Delta <= 0) has no floor.  The NaF Gamma case (g 2, Delta 0.231 Ha, sigmaE 80 eps x 24.43 Ha = 4.3e-13 Ha)
// sits at 6.3e-7, inside the measured plateau (2e-7..2e-6) and above the 1e-7 gate.
TEST(SCFTrace, GDMEnergyFloorIsWhereTheLargestDecreaseMeetsTheNoise)
{
    const double g=2.0, gap=0.231, sigma=80.0*2.220446049250313e-16*24.431;
    const double G=SCFIterator::GDMEnergyFloorFD(g, gap, sigma);
    EXPECT_NEAR(G*G/(2.0*g*gap), sigma, 1e-12*sigma) << "at the floor the largest decrease equals sigmaE";
    EXPECT_GT(G, 1e-7) << "the NaF case: the floor is above the 1e-7 gate";
    EXPECT_LT(G, 2e-6) << "...and inside the measured plateau";
    EXPECT_NEAR(SCFIterator::GDMEnergyFloorFD(1.0, gap, sigma), G/std::sqrt(2.0), 1e-15) << "a spin channel (g 1) holds half the curvature";
    EXPECT_EQ(SCFIterator::GDMEnergyFloorFD(g, 0.0, sigma), 0.0) << "no gap, no floor";
    EXPECT_EQ(SCFIterator::GDMEnergyFloorFD(g, -0.1, sigma), 0.0) << "a non-aufbau fill, no floor";
    EXPECT_EQ(SCFIterator::GDMEnergyFloorFD(g, gap, 0.0), 0.0) << "GDMEnergyNoise 0: the switch is off";
}

// ...and the trace SHOWS it: a run that may line-search has a t_ls column; every committed geodesic row carries its t, and every other
// row reads "----" (no number).  The bound depends on which path judged the step: E (a fallback 'h' is a halving t) never goes past the
// model step, t in (0, 1]; [F,D] below the energy floor (flagged 'f') may extrapolate past it, t in (0, GDMMaxFloorT] (lane A
// 2026-12-23: an L-BFGS run committed a floor step at t 1.41, which the old (0, 1] bound, written before the floor path, refused).
// Returns the number of floor-path rows, so a case that states a direction reaching the floor can say it did.
static size_t CheckEachGeodesicStepsT(const qchem::AcceleratorOptions& acc)
{
    std::vector<SCFIterator::IterationRow> rows;
    (void)CapturedTrace([&rows, &acc]{
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=qchem::Model::LDA, .accelerator=qchem::SCFAccelerators::Type::Ladder, .scf={.NMaxIter = 80, .Verbose = true}, .molecule={.basis="dzvp"}}, acc), [&rows](const SCFIterator::IterationRow& r){ rows.push_back(r); }).TakeValue(); (void)calc->Converge();
        (void)calc->Result();
    });
    EXPECT_FALSE(rows.empty());
    auto text=[](const SCFIterator::IterationRow& r, const char* title)
    {
        for (const auto& c : r.cells) if (c.title==title) return c.text;
        return std::string("<no column>");
    };
    size_t geodesic=0, floorRows=0;
    for (size_t i=0; i<rows.size(); i++)
    {
        EXPECT_NE(text(rows[i],"t_ls"), "<no column>") << "a Ladder may line-search, so its rows carry t_ls";
        const std::optional<double> t=rows[i].ValueOf("t_ls");
        if (text(rows[i],"accel").rfind("GDM",0)==0)
        {
            ++geodesic;
            EXPECT_TRUE(t) << "row " << i+1;
            if (!t) continue;
            EXPECT_GT(*t, 0.0) << "row " << i+1;
            const bool onFloor = text(rows[i],"t_ls").ends_with("f");
            if (onFloor) ++floorRows;
            EXPECT_LE(*t, onFloor ? SCFIterator::GDMMaxFloorT : 1.0) << "row " << i+1 << (onFloor ? " ([F,D] judged it: the floor path)" : " (E judged it)");
        }
        else EXPECT_FALSE(t) << "row " << i+1 << " took no geodesic but shows t " << t.value_or(0.0);
    }
    EXPECT_GT(geodesic, 0u) << "the Ladder never took a geodesic step";
    return floorRows;
}
// Each direction model is STATED (a cold stage's default is L-BFGS since the user's ruling of 2026-12-23), so both run whatever the
// default is.  PR-CG:
TEST(SCFTrace, ALineSearchingRunShowsEachGeodesicStepsT_PRCG)
{
    qchem::AcceleratorOptions acc; acc.ladder.gdm.direction=SCFAccelerators::GDMParams::Direction::PolakRibiereCG;
    (void)CheckEachGeodesicStepsT(acc);
}
// ...the same run with the Ladder's GDM rung on L-BFGS reaches GDM's energy floor and commits a floor step past the model step (t 1.41,
// [F,D] x 0.034, lane A 2026-12-23), so the floor path's own bound runs in the short tier.
TEST(SCFTrace, ALineSearchingRunShowsEachGeodesicStepsT_LBFGS)
{
    qchem::AcceleratorOptions acc; acc.ladder.gdm.direction=SCFAccelerators::GDMParams::Direction::LBFGS;
    EXPECT_GT(CheckEachGeodesicStepsT(acc), 0u) << "L-BFGS's run took no floor step: the floor path's bound went unchecked";
}

// ...and on a SYMMETRY-BLOCKED molecule whose electrons span several irreps (OpenWork, user 2026-11-03): CH4 C2v HF, a1 holding 3
// occupied orbitals, b1 and b2 one each, a2 none -- of ONE 10-electron reservoir.  GDM used to expect the reservoir's 5 orbitals in every
// block and declined everywhere (retreating to DIIS); then its trials refilled every block with all 10 electrons.  Now: it engages
// after the tail, never retreats, and lands on the DIIS fixed point.
TEST(SCFTrace, AMolecularLadderEngagesGDMOnASymmetryBlockedMolecule)
{
    const double a=1.18816;   // 1.089 Å
    Molecule ch4;
    ch4.Insert(Site{6, Vector3D<double>( 0, 0, 0)});
    ch4.Insert(Site{1, Vector3D<double>( a, a, a)});
    ch4.Insert(Site{1, Vector3D<double>(-a,-a, a)});
    ch4.Insert(Site{1, Vector3D<double>(-a, a,-a)});
    ch4.Insert(Site{1, Vector3D<double>( a,-a,-a)});
    auto run=[&ch4](const char* accel, std::vector<SCFIterator::IterationRow>& rows)
    {
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(ch4, {.model=Model::HF, .accelerator=AcceleratorTypeByName(accel, "the test"), .imposeSymmetry=true, .scf={.NMaxIter = 80, .Verbose = false}, .molecule={.basis="dzvp"}}), [&rows](const SCFIterator::IterationRow& r){ rows.push_back(r); }).TakeValue(); (void)calc->Converge();
        auto r=calc->Result();
        EXPECT_TRUE(r) << accel << " did not converge";
        return r ? r->Energy() : 0.0;
    };
    std::vector<SCFIterator::IterationRow> ladder, diis;
    const double El=run("Ladder", ladder), Ed=run("DIIS", diis);
    auto accel=[](const SCFIterator::IterationRow& r)
    {
        for (const auto& c : r.cells) if (c.title=="accel") return c.text;
        return std::string();
    };
    size_t gdm=ladder.size();
    for (size_t i=0; i<ladder.size(); i++) if (gdm==ladder.size() && accel(ladder[i]).rfind("GDM",0)==0) gdm=i;
    ASSERT_LT(gdm, ladder.size()) << "the Ladder never handed off to GDM";
    for (size_t i=gdm; i<ladder.size(); i++) EXPECT_EQ(accel(ladder[i]).rfind("GDM",0), 0u) << "row " << i+1 << " retreated off GDM";
    // ...and STEPS on the iteration right after the hand-off: the hand-off row (the first GDM row) seeds the rung; every later row is a
    // geodesic (a t_ls).  The empty a2 block reads D' = 0 beside occupied blocks that do not, so it must not hold the rung back (lane B's
    // review 2026-12-07: a per-block "no density" verdict cost row 10 a mixed step -- this assertion failed there).
    for (size_t i=gdm+1; i<ladder.size(); i++)
        EXPECT_TRUE(ladder[i].ValueOf("t_ls")) << "row " << i+1 << " (the hand-off is row " << gdm+1 << "): the GDM rung took no geodesic";
    for (size_t i=gdm+1; i<ladder.size(); i++)
        EXPECT_LE(ladder[i].eb.GetTotalEnergy(), ladder[i-1].eb.GetTotalEnergy()+1e-12) << "row " << i+1 << ": GDM must descend";
    EXPECT_NEAR(El, Ed, 1e-8) << "GDM and DIIS reach the same fixed point";
}

// THE OBSERVER RECEIVES THE CONSOLE'S ROW (2026-10-31): the same columns, titled as the header titles them and in its order,
// and each cell's text where the console prints it -- built from the ONE column list, so a column cannot reach one and not the
// other.  On the molecular polarized run (the frame, the variable columns and m_site).
TEST(SCFTrace, TheObserverReceivesTheConsoleRow)
{
    std::vector<SCFIterator::IterationRow> rows;
    const std::string trace=CapturedTrace([&rows]{
        Molecule o2;
        o2.Insert(Site{8, Vector3D<double>(0, 0,  1.141)});
        o2.Insert(Site{8, Vector3D<double>(0, 0, -1.141)});
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(o2, {.multiplicity=3, .model=Model::HF, .scf={.NMaxIter = 80, .MinΔρPerElectron = 1e-6, .MinΔFD = 1e-8, .MinVirial = 1e2, .MinFD = 2e-7,
                          .StartingRelaxRo = 0.5, .MergeTol = 1e-4, .Verbose = true}, .molecule={.basis="dzvp"}}), [&rows](const SCFIterator::IterationRow& r){ rows.push_back(r); }).TakeValue(); (void)calc->Converge();
        (void)calc->Result();
    });
    ASSERT_FALSE(rows.empty());
    std::istringstream is(trace); std::vector<std::string> lines; for (std::string l; std::getline(is,l); ) lines.push_back(l);
    const std::string header=HeaderLine(trace);
    // titles: in the header, in order
    // The energy cell keeps its KEY "Etotal" (what a front end reads), while its header names what the rows hold, E_T | E_KS,
    // and each row says which with its T / K (user 2026-12-18); every other cell's title is its header label.
    EXPECT_NE(header.find("E_T | E_KS"), std::string::npos) << header;
    size_t at=0;
    for (const auto& c : rows.front().cells)
    {
        if (c.title=="Etotal") continue;
        const size_t p=header.find(c.title, at);
        ASSERT_NE(p, std::string::npos) << "cell '" << c.title << "' is not a header column (in order): " << header;
        at=p+c.title.size();
    }
    EXPECT_EQ(rows.front().cells.front().title, "Etotal");
    EXPECT_TRUE (rows.front().ValueOf("[F,D]"));
    EXPECT_FALSE(rows.front().ValueOf("ρ_lost/N")) << "a molecular layout has no grid column";
    // every row's cell texts, in order, in that iteration's console line
    for (const auto& r : rows)
    {
        const auto line=std::find_if(lines.begin(), lines.end(), [&](const std::string& l)
            { std::istringstream ls(l); size_t n=0; return (ls >> n) && n==r.iteration && l.find("e")!=std::string::npos; });
        ASSERT_NE(line, lines.end()) << "no console row for iteration " << r.iteration;
        size_t pos=0;
        for (const auto& c : r.cells)
        {
            if (c.text.empty()) continue;                     // a blank cfg
            const size_t p=line->find(c.text, pos);
            ASSERT_NE(p, std::string::npos) << "iteration " << r.iteration << ": cell " << c.title << " '" << c.text << "' not in: " << *line;
            pos=p+c.text.size();
        }
        EXPECT_NEAR(r.ValueOf("Etotal").value(), r.eb.GetTotalEnergy(), 0.0);
        // the row's kind is the console's letter: this O2 run mixes D (Lin), so every row is the first-order E_T
        EXPECT_TRUE(r.energyIsTaylor) << "iteration " << r.iteration;
        EXPECT_NE(r.cells.front().text.find(r.energyIsTaylor ? " T" : " K"), std::string::npos) << r.cells.front().text;
    }
}
