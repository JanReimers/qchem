// File: PeriodicTable.C  Test the periodic table class, or database.
#include "gtest/gtest.h"
#include <stdexcept>
#include <vector>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <nlohmann/json.hpp>
#include <ranges>

import qchem.PeriodicTable;

class PeriodicTableTests : public ::testing::Test
{};

struct ElementRecord
    {
        size_t      Z;
        std::string Symbol;
        size_t      NUnpaired;
        size_t      MaxL;
        size_t      ValConfig[4]; //spdf
        double      EnergyHF;     //Saito, Shiro L. Hartree–Fock–Roothaan energies and expectation values for the neutral atoms He to Uuo: The B-spline expansion method, Atomic Data and Nuclear Data Tables, 95,6, 836--870
        double      EnergyDFT;    //NIST https://math.nist.gov/DFTdata/atomdata/tables/ptable.html
    };

TEST_F(PeriodicTableTests,DumpToCSV)
{
    qchem::PeriodicTable pt;
    std::vector<ElementRecord> recs;
    for (size_t Z:std::views::iota(size_t{1},size_t{92+1}))
    {
        size_t NUnp=static_cast<size_t>(pt.GetNumUnpairedElectrons(Z));
        size_t MaxL=static_cast<size_t>(pt.GetMaxL(Z));
        auto vc=pt.GetValanceConfiguration(Z);
        ElementRecord rec={Z,pt.GetSymbol(Z),NUnp,MaxL
            ,{static_cast<size_t>(vc[0])
            ,static_cast<size_t>(vc[1])
            ,static_cast<size_t>(vc[2])
            ,static_cast<size_t>(vc[3])}
            ,pt.GetEnergyHF(Z),pt.GetEnergyDFT(Z)};
        recs.push_back(rec);
    }

    std::ofstream of("PeriodicTable.csv"); 
    of << "Z,Symbol,NUnpaired,MaxL,s,p,d,f,E_HF,E_DFT" << std::endl;
    for (auto rec:recs)
    {
        of << rec.Z << "," << rec.Symbol << "," << rec.NUnpaired << "," << rec.MaxL << ",";
        for (auto v:rec.ValConfig) of << v << ",";
        of << std::setprecision(13) << rec.EnergyHF << "," << rec.EnergyDFT;
        of << std::endl;
    }
}


TEST_F(PeriodicTableTests,Electronegativity)
{
    const qchem::PeriodicTable& pt = qchem::thePeriodicTable();
    // Spot-check the Z-indexing alignment across the table (a shift would misplace these).
    EXPECT_NEAR(pt.GetElectronegativity(1),  2.20, 1e-9);   // H
    EXPECT_NEAR(pt.GetElectronegativity(9),  3.98, 1e-9);   // F  (most electronegative)
    EXPECT_NEAR(pt.GetElectronegativity(11), 0.93, 1e-9);   // Na
    EXPECT_NEAR(pt.GetElectronegativity(17), 3.16, 1e-9);   // Cl
    EXPECT_NEAR(pt.GetElectronegativity(53), 2.66, 1e-9);   // I
    EXPECT_NEAR(pt.GetElectronegativity(55), 0.79, 1e-9);   // Cs (least electronegative tabulated)
    EXPECT_NEAR(pt.GetElectronegativity(82), 2.33, 1e-9);   // Pb
    EXPECT_EQ  (pt.GetElectronegativity(10), 0.0);          // Ne (noble gas: no ion)
    // F is the most electronegative; Cs/Fr-region the least -- the ordering the IonicSAD heuristic relies on.
    EXPECT_GT(pt.GetElectronegativity(9), pt.GetElectronegativity(11));   // F > Na  => F-, Na+
    EXPECT_GT(pt.GetElectronegativity(53), pt.GetElectronegativity(55));  // I > Cs  => I-, Cs+
}

TEST_F(PeriodicTableTests,ReadSaito)
{
    // The Saito records are read by the table's own reader (the json format is the Imp's since V-JSON-AT-THE-EDGE): every element is there,
    // in Z order, with its symbol, its reverse lookup and a negative HF energy.
    const qchem::PeriodicTable pt;
    ASSERT_GE(pt.GetNumElements(), 100u);
    for (size_t Z=1; Z<=pt.GetNumElements(); ++Z)
    {
        EXPECT_EQ(pt.GetZ(pt.GetSymbol(Z)), Z) << pt.GetSymbol(Z);
        if (Z>1) EXPECT_LT(pt.GetEnergyHF(Z), 0.0) << pt.GetSymbol(Z);
    }

}

// A few elements whose values are in every textbook, so a column or a row read one off shows.
TEST_F(PeriodicTableTests,EachColumnIsWhatItSaysItIs)
{
    const qchem::PeriodicTable& pt=qchem::thePeriodicTable();
    EXPECT_EQ(pt.GetZ("Fe"), 26u);
    EXPECT_EQ(pt.GetSymbol(26), "Fe");
    EXPECT_EQ(pt.GetZ("Xx"), 0u) << "no such element";
    // neon: Hartree-Fock, local density and Dirac-Hartree-Fock, hartree
    EXPECT_NEAR(pt.GetEnergyHF (10), -128.5471, 1e-4);
    EXPECT_NEAR(pt.GetEnergyDFT(10), -128.2335, 1e-4);
    EXPECT_NEAR(pt.GetEnergyDHF(10), -128.692,  1e-3);
    // iron 4s2 3d6, a quintet; gadolinium 4f7 5d1 6s2, a nonet
    EXPECT_EQ(pt.GetNumUnpairedElectrons(26), 4);
    EXPECT_EQ(pt.GetNumUnpairedElectrons(64), 8);
    EXPECT_EQ(pt.GetMaxL(1), 0);
    EXPECT_EQ(pt.GetMaxL(8), 1);
    EXPECT_EQ(pt.GetMaxL(26), 2);
    EXPECT_EQ(pt.GetMaxL(64), 3);
    auto is=[&pt](size_t Z, std::vector<size_t> v) {return std::vector<size_t>(pt.GetValanceConfiguration(Z), pt.GetValanceConfiguration(Z)+4)==v;};
    EXPECT_TRUE(is(8,  {2,4,0,0}));
    EXPECT_TRUE(is(26, {2,0,6,0}));
    EXPECT_TRUE(is(64, {2,0,1,7}));
    EXPECT_TRUE(is(10, {0,0,0,0})) << "a noble gas has no valence";
    // X-alpha: hydrogen and calcium are the ends of the table, scandium is past it
    EXPECT_EQ(pt.GetSlaterAlpha(1),  0.77679);
    EXPECT_EQ(pt.GetSlaterAlpha(20), 0.7220);
    EXPECT_EQ(pt.GetSlaterAlpha(21), 0.70);
    // Bragg-Slater: hydrogen 0.35 and carbon 0.70 angstrom, in bohr
    ASSERT_TRUE(pt.GetBraggSlaterRadius(1) && pt.GetBraggSlaterRadius(6));
    EXPECT_NEAR(*pt.GetBraggSlaterRadius(1), 0.35/0.529177, 1e-4);
    EXPECT_NEAR(*pt.GetBraggSlaterRadius(6), 0.70/0.529177, 1e-4);
    EXPECT_FALSE(pt.GetBraggSlaterRadius(10)) << "not tabulated";
    EXPECT_FALSE(pt.GetBraggSlaterRadius(0));
    EXPECT_FALSE(pt.GetBraggSlaterRadius(500));
}

TEST_F(PeriodicTableTests,AnElementOutsideTheTableThrows)
{
    const qchem::PeriodicTable& pt=qchem::thePeriodicTable();
    for (size_t Z : {size_t(0),pt.GetNumElements()+1})
    {
        EXPECT_THROW((void)pt.GetSymbol(Z), std::out_of_range) << Z;
        EXPECT_THROW((void)pt.GetEnergyHF(Z), std::out_of_range) << Z;
    }
    EXPECT_THROW((void)pt.GetSlaterAlpha(0), std::out_of_range);
    EXPECT_THROW((void)pt.GetElectronegativity(0), std::out_of_range);
}
