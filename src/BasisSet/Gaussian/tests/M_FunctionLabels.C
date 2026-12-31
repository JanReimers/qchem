// File: BasisSet/Gaussian/tests/M_FunctionLabels.C  The names that the basis report gives the functions of a block.
#include "gtest/gtest.h"
import std.compat;
import qchem.BasisSet.FunctionLabels;
import qchem.Symmetry.Molecule.LMultipletRep;
import qchem.Types;
using namespace qchem;

// One rule names a function, whichever kind of set it is in: the d function z2 was "Y2" here and "z2" in the +U table.
TEST(FunctionLabels, AFunctionIsNamedForWhatItIs)
{
    using Symmetry::Molecule::AoLMultiplet;
    using Symmetry::Molecule::CartesianRepFactory;
    using Symmetry::Molecule::SphericalRepFactory;
    auto at=[](size_t offset, Symmetry::Molecule::lrep_t rep)
    {
        return AoLMultiplet{.lMultipletType=0, .center={0,0,1}, .norm=rvec_t(rep->nComponents(),1.0), .offset=offset, .rep=rep, .exponents={0.5}, .coefficients={1.0}};
    };
    const auto labels=BasisSet::LabelsFromAoLMultiplets({at(0,SphericalRepFactory(0)), at(1,CartesianRepFactory({{1,0,0},{0,1,0},{0,0,1}})), at(4,SphericalRepFactory(2)),
                                                         at(9,CartesianRepFactory({{2,0,0},{1,1,0},{1,0,1},{0,2,0},{0,1,1},{0,0,2}}))});
    const std::vector<std::string> names={"", "x","y","z", "xy","yz","z2","xz","x2-y2", "xx","xy","xz","yy","yz","zz"};
    ASSERT_EQ(labels.size(), names.size());
    for (size_t i=0;i<names.size();i++)
    {
        EXPECT_EQ(labels[i].component, names[i]) << "function " << i;
        EXPECT_EQ(labels[i].l, i<1 ? 0 : i<4 ? 1 : 2);
    }
}
