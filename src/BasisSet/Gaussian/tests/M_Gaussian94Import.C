// File: M_Gaussian94Import.C  A basis from the Basis Set Exchange, translated into the BasisSetData layout, is what the
// Gaussian94Reader builds; what the library cannot represent is refused by name (OpenWork §2 BSE row, lane G 2026-11-10).
//
// The two inputs are the Exchange's own "gaussian94" output, verbatim (cc-pVDZ H and O; 6-31G O), fetched 2026-11-10 from
// https://www.basissetexchange.org/api/basis/<name>/format/gaussian94/ -- the D exponents, the mixed-case and "!" header, and
// the Pople SP shells whose S and P coefficients differ are exactly what the translator exists for.
#include "gtest/gtest.h"
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94Import;
import qchem.BasisSet.Gaussian.Point.Factory;   // FactoryFromFile: the translated file builds
import qchem.BasisSet;
import qchem.Structure;
import qchem.Types;
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)

using namespace qchem;
using namespace qchem::BasisSet::Gaussian;

namespace
{
const char* kCCpVDZ_HO = R"(!----------------------------------------------------------------------
! Basis Set Exchange
! Version 0.12
! https://www.basissetexchange.org
!----------------------------------------------------------------------
!   Basis set: cc-pVDZ
! Description: cc-pVDZ
!        Role: orbital
!     Version: 1  (Data from ccRepo/Grant Hill)
!----------------------------------------------------------------------


H     0
S    4   1.00
      1.301000D+01           1.968500D-02
      1.962000D+00           1.379770D-01
      4.446000D-01           4.781480D-01
      1.220000D-01           5.012400D-01
S    1   1.00
      1.220000D-01           1.000000D+00
P    1   1.00
      7.270000D-01           1.0000000
****
O     0
S    9   1.00
      1.172000D+04           7.100000D-04
      1.759000D+03           5.470000D-03
      4.008000D+02           2.783700D-02
      1.137000D+02           1.048000D-01
      3.703000D+01           2.830620D-01
      1.327000D+01           4.487190D-01
      5.025000D+00           2.709520D-01
      1.013000D+00           1.545800D-02
      3.023000D-01          -2.585000D-03
S    9   1.00
      1.172000D+04          -1.600000D-04
      1.759000D+03          -1.263000D-03
      4.008000D+02          -6.267000D-03
      1.137000D+02          -2.571600D-02
      3.703000D+01          -7.092400D-02
      1.327000D+01          -1.654110D-01
      5.025000D+00          -1.169550D-01
      1.013000D+00           5.573680D-01
      3.023000D-01           5.727590D-01
S    1   1.00
      3.023000D-01           1.000000D+00
P    4   1.00
      1.770000D+01           4.301800D-02
      3.854000D+00           2.289130D-01
      1.046000D+00           5.087280D-01
      2.753000D-01           4.605310D-01
P    1   1.00
      2.753000D-01           1.000000D+00
D    1   1.00
      1.185000D+00           1.0000000
****

)";

const char* k631G_O = R"(!----------------------------------------------------------------------
! Basis Set Exchange
!   Basis set: 6-31G
!----------------------------------------------------------------------


O     0
S    6   1.00
      0.5484671660D+04       0.1831074430D-02
      0.8252349460D+03       0.1395017220D-01
      0.1880469580D+03       0.6844507810D-01
      0.5296450000D+02       0.2327143360D+00
      0.1689757040D+02       0.4701928980D+00
      0.5799635340D+01       0.3585208530D+00
SP   3   1.00
      0.1553961625D+02      -0.1107775495D+00       0.7087426823D-01
      0.3599933586D+01      -0.1480262627D+00       0.3397528391D+00
      0.1013761750D+01       0.1130767015D+01       0.7271585773D+00
SP   1   1.00
      0.2700058226D+00       0.1000000000D+01       0.1000000000D+01
****
)";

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
ScratchFile Written(const std::string& name, const std::string& text) {return {"qchem_UT_Gaussian94Import_"+name, text};}

size_t Functions(const std::filesystem::path& file, const Structure& st)
{
    std::unique_ptr<qchem::BasisSet::tBasisSet<double>> bs(FactoryFromFile(file.string(), &st, Engine::MnD, Angular::Cartesian));
    return bs->GetNumFunctions();
}

Molecule Water()
{
    Molecule w;
    w.Insert(Site{8, Vector3D(0.0, 0.0, 0.0)});
    w.Insert(Site{1, Vector3D(0.0, 1.431, 1.107)});
    w.Insert(Site{1, Vector3D(0.0, -1.431, 1.107)});
    return w;
}
}

TEST(Gaussian94Import, AnExchangeCCpVDZBuildsWaterWithEveryContractionOfTheFile)
{
    const auto r=ImportGaussian94(kCCpVDZ_HO, "cc-pVDZ", {"source: Basis Set Exchange", "version: 1"});
    ASSERT_TRUE(r) << r.Error();
    EXPECT_EQ(r->elements, (std::vector<std::string>{"H", "O"}));
    EXPECT_EQ(r->maxL, 2);
    EXPECT_NE(r->bsd.find("BASIS=\"cc-pVDZ\""), std::string::npos);
    EXPECT_NE(r->bsd.find("version: 1"), std::string::npos) << "the provenance rides in the preamble";
    const std::string blocks=r->bsd.substr(r->bsd.find("BASIS="));
    EXPECT_EQ(blocks.find("D+"), std::string::npos) << "a Fortran D exponent survived";
    EXPECT_EQ(blocks.find("D-"), std::string::npos) << "a Fortran D exponent survived";
    EXPECT_NE(blocks.find("1.301000E+01"), std::string::npos) << "the digits are the file's own, D -> E only";
    // Cartesian: O 3s 2p 1d = 3 + 6 + 6, each H 2s 1p = 2 + 3
    EXPECT_EQ(Functions(Written("ccpvdz", r->bsd), Water()), 25u);
}

//! A set that pairs SOME elements with an ECP (def2-SVP's shape: Rb onward), in the Exchange's gaussian94 layout -- the orbital blocks,
//! then each ECP section opening with its own "<symbol> 0" and "<SYM>-ECP <lmax> <ncore>", lmax + 1 potentials of (label, count,
//! terms).  The H and O blocks are cc-pVDZ's above; the Rb block and its ECP are SHAPED like def2-SVP's (the numbers are not
//! def2's: the importer only reads an ECP's layout, never its values).
const std::string kSetWithAnRbECP = std::string(kCCpVDZ_HO) + R"(RB     0
S    2   1.00
      0.5000000D+01          0.4000000D+00
      0.1500000D+01          0.6000000D+00
S    1   1.00
      0.4000000D-01          1.0000000
P    1   1.00
      0.8000000D-01          1.0000000
****

RB     0
RB-ECP     2     28
d-ul potential
  1
2      1.0000000              0.0000000
s-ul potential
  2
2      4.4166000             89.5001980
2      3.8873000             -6.2096630
p-ul potential
  2
2      4.0942000             58.5302410
2      3.4219000             -3.5641860
)";

TEST(Gaussian94Import, AnElementPairedWithAnECPIsLeftOutAndTheRestImports)
{
    const auto r=ImportGaussian94(kSetWithAnRbECP, "def2-SVP-shaped");
    ASSERT_TRUE(r) << r.Error();
    EXPECT_EQ(r->elements, (std::vector<std::string>{"H", "O"})) << "water's elements import";
    EXPECT_EQ(r->ecpOmitted, (std::vector<std::string>{"RB"})) << "Rb is left out, whole";
    EXPECT_EQ(r->bsd.find(" RB   0"), std::string::npos) << "no Rb block is written: a valence basis without its ECP is a wrong model";
    EXPECT_EQ(EcpOmittedElements(r->bsd), (std::vector<std::string>{"RB"})) << "the preamble says so, for the coverage refusal";
    bool said=false;
    for (const std::string& n : r->notes) said = said || n.find("left out")!=std::string::npos;
    EXPECT_TRUE(said) << "a note names what was left out";
    EXPECT_EQ(Functions(Written("ecp_water", r->bsd), Water()), 25u) << "water builds on the rest, exactly as on cc-pVDZ";
    // a SUBSET keeps the preamble, the ECP-OMITTED line included
    const auto o=SubsetBasis(r->bsd, {"O"});
    ASSERT_TRUE(o) << o.Error();
    EXPECT_EQ(EcpOmittedElements(*o), (std::vector<std::string>{"RB"}));
}

TEST(Gaussian94Import, ASetWhoseEveryElementHasAnECPImportsNothing)
{
    const std::string rbOnly = std::string(kSetWithAnRbECP).substr(std::string(kSetWithAnRbECP).find("RB     0"));
    const auto r=ImportGaussian94(rbOnly, "t");
    ASSERT_FALSE(r);
    EXPECT_NE(r.Error().find("every element of the set is paired with an effective core potential"), std::string::npos) << r.Error();
    // a malformed ECP section is refused by name, never skipped
    const auto bad=ImportGaussian94("RB     0\nRB-ECP     x     28\n", "t");
    ASSERT_FALSE(bad);
    EXPECT_NE(bad.Error().find("ECP header"), std::string::npos) << bad.Error();
    const auto shortTerm=ImportGaussian94(std::string(kCCpVDZ_HO)+"RB     0\nRB-ECP     0     28\ns-ul potential\n  1\n2   1.0\n", "t");
    ASSERT_FALSE(shortTerm);
    EXPECT_NE(shortTerm.Error().find("an ECP term needs 3 numbers"), std::string::npos) << shortTerm.Error();
}

//! The source's own comment lines ride in the preamble; one that would read as OUR preamble key (KIND, ECP-OMITTED) is set off, so an
//! untrusted file cannot state its kind or its omissions for the library.
TEST(Gaussian94Import, ASourceCommentCannotStateAPreambleKey)
{
    const auto r=ImportGaussian94("! KIND pp-valence GTH\n! ECP-OMITTED H\n"+std::string(kCCpVDZ_HO), "t");
    ASSERT_TRUE(r) << r.Error();
    EXPECT_TRUE(EcpOmittedElements(r->bsd).empty());
    EXPECT_NE(r->bsd.find("# KIND pp-valence GTH"), std::string::npos);
    EXPECT_NE(r->bsd.find("# ECP-OMITTED H"), std::string::npos);
}

TEST(Gaussian94Import, APopleSPExponentSetIsItsSAndItsPContractionsOnTheSameExponents)
{
    const auto r=ImportGaussian94(k631G_O, "6-31G");
    ASSERT_TRUE(r) << r.Error();
    ASSERT_EQ(r->notes.size(), 2u);
    EXPECT_NE(r->notes[0].find("2 shared-exponent shell(s) (SP)"), std::string::npos) << r->notes[0];
    Molecule o; o.Insert(Site{8, Vector3D(0.0, 0.0, 0.0)});
    // 1s(6) + SP(3) + SP(1): s 3, p 2 -> 3 + 6 Cartesian functions, read without the reader's shared-radial refusal
    EXPECT_EQ(Functions(Written("631g", r->bsd), o), 9u);
}

TEST(Gaussian94Import, WhatTheLibraryCannotRepresentIsRefusedByName)
{
    auto why=[](const std::string& text){ auto r=ImportGaussian94(text, "t"); return r ? std::string("ACCEPTED") : r.Error(); };
    const std::string h="H     0\nS    1   1.00\n      1.0D+00   1.0D+00\n****\n";
    EXPECT_NE(why(h+"FE     0\nFE-ECP     3     10\n").find("ECP"), std::string::npos);
    EXPECT_NE(why("H     0\nS    1   2.00\n      1.0   1.0\n****\n").find("scale factor"), std::string::npos);
    EXPECT_NE(why("H     0\nK    1   1.00\n      1.0   1.0\n****\n").find("angular label 'K'"), std::string::npos);
    EXPECT_NE(why(h+h).find("appears twice"), std::string::npos);
    EXPECT_NE(why("H     0\nS    1   1.00\n      1.0   1.0\n").find("terminator"), std::string::npos);
    EXPECT_NE(why("Xx     0\n").find("not an element"), std::string::npos);
    EXPECT_NE(why("H     0\nS    2   1.00\n      1.0   1.0\n****\n").find("needs 2 numbers"), std::string::npos) << "a short Contraction is named";
    EXPECT_NE(why("H     0\nS    1   1.00\n      nan   1.0\n****\n").find("'nan' is not a number"), std::string::npos) << "strtod reads the word nan";
    EXPECT_NE(why("! only comments\n").find("no element block"), std::string::npos);
    EXPECT_EQ(why(h), "ACCEPTED");
}

TEST(Gaussian94Import, ASubsetKeepsThePreambleAndOnlyTheNamedElements)
{
    const auto r=ImportGaussian94(kCCpVDZ_HO, "cc-pVDZ", {"attribution: Basis Set Exchange, version 1"});
    ASSERT_TRUE(r) << r.Error();
    const auto o=SubsetBasis(r->bsd, {"o"});
    ASSERT_TRUE(o) << o.Error();
    EXPECT_NE(o->find("attribution: Basis Set Exchange"), std::string::npos);
    EXPECT_NE(o->find(" O   0"), std::string::npos);
    EXPECT_EQ(o->find(" H   0"), std::string::npos);
    Molecule m; m.Insert(Site{8, Vector3D(0.0, 0.0, 0.0)});
    EXPECT_EQ(Functions(Written("ccpvdz_O", *o), m), 15u) << "the O block whole";
    const auto fe=SubsetBasis(r->bsd, {"O", "Fe"});
    ASSERT_FALSE(fe);
    EXPECT_NE(fe.Error().find("no block for FE"), std::string::npos) << fe.Error();
}

// A preamble that opens with its own "!" lines (decks/panel/MnO2_control.bsd) once cost the reader the file's FIRST block; a subset
// puts a NEEDED element first, so the subset of such a file is the case that caught it (EveryShippedDeckVets, 2026-11-10).  Read through.
TEST(Gaussian94Import, ASubsetOfAFileWhosePreambleOpensWithBangKeepsItsFirstBlockReadable)
{
    const std::string file="!\n! a note that starts with a bang\nfree text\n!\nBASIS=\"t\"\n"
                           " H   0\n S   1  1.00\n   1.0   1.0\n ****\n"
                           " O   0\n S   1  1.00\n   2.0   1.0\n P   1  1.00\n   1.0   1.0\n ****\n";
    const auto o=SubsetBasis(file, {"O"});
    ASSERT_TRUE(o) << o.Error();
    EXPECT_NE(o->find("a note that starts with a bang"), std::string::npos) << "the text stays";
    Molecule m; m.Insert(Site{8, Vector3D(0.0, 0.0, 0.0)});
    EXPECT_EQ(Functions(Written("bang_O", *o), m), 4u) << "O, the subset's first block, is read (1 s + 3 p)";
}
