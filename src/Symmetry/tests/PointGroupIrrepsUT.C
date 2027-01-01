// File: Symmetry/tests/PointGroupIrrepsUT.C  The irreps of a point group, against the usual tables' names and the rules every irrep obeys.
#include <gtest/gtest.h>
#include <cmath>
#include <map>
#include <sstream>
#include <string>
#include <vector>
import qchem.Symmetry.Molecule.Internal.PointGroupIrreps;
import qchem.Symmetry.Molecule.Internal.PointGroup;   // Op
import qchem.Vector3D;
import qchem.Constants;   // π
import qchem.NanMax;
import qchem.Blaze;

using namespace qchem;
using namespace qchem::Symmetry::Molecule;

namespace
{
double Apart(const rmat3_t& a, const rmat3_t& b) {double d=0; for (int i=0;i<3;i++) for (int j=0;j<3;j++) d=std::max(d,std::fabs(a(i,j)-b(i,j))); return d;}

//! Every product of the generators.
std::vector<rmat3_t> Generated(const std::vector<rmat3_t>& by)
{
    std::vector<rmat3_t> G{Op::E().W};
    for (size_t i=0;i<G.size() && G.size()<=200;i++)
        for (const auto& g : by)
        {
            const rmat3_t p=g*G[i];
            if (std::ranges::none_of(G, [&](const rmat3_t& q) {return Apart(p,q)<1e-6;})) G.push_back(p);
        }
    return G;
}

struct Axes {rvec3_t x, y, z;};
//! On no axis of the frame.
Axes Tilted()
{
    const rmat3_t Q=Op::Cn(rvec3_t(1,2,3), 1000, 77).W;
    return {Q*rvec3_t(1,0,0), Q*rvec3_t(0,1,0), Q*rvec3_t(0,0,1)};
}
std::vector<rmat3_t> Group(const std::string& name, const Axes& a)
{
    const auto at=[&](double x, double y, double z) {return x*a.x+y*a.y+z*a.z;};
    const rmat3_t i=Op::Inversion().W, sh=Op::Sigma(a.z).W, sv=Op::Sigma(a.y).W, c2x=Op::Cn(a.x,2).W;
    const std::vector<rmat3_t> T{Op::Cn(at(1,1,1),3).W, Op::Cn(a.z,2).W};
    auto with=[](std::vector<rmat3_t> g, const std::vector<rmat3_t>& more) {g.append_range(more); return Generated(g);};
    if (name=="C1") return Generated({});
    if (name=="Cs") return Generated({sh});
    if (name=="Ci") return Generated({i});
    if (name=="T")  return Generated(T);
    if (name=="Th") return with(T, {i});
    if (name=="Td") return with(T, {Op::Sigma(at(1,1,0)).W});
    if (name=="O")  return with(T, {Op::Cn(a.z,4).W});
    if (name=="Oh") return with(T, {Op::Cn(a.z,4).W, i});
    const rmat3_t five=Op::Cn(at(0,1,(1+std::sqrt(5.0))/2),5).W;
    if (name=="I")  return with(T, {five});
    if (name=="Ih") return with(T, {five, i});

    const int n=std::stoi(name.substr(1));
    const std::string kind=name.substr(0,1)+name.substr(1+std::to_string(n).size());
    const rmat3_t cn=Op::Cn(a.z,n).W;
    if (kind=="C")  return Generated({cn});
    if (kind=="Cv") return Generated({cn, sv});
    if (kind=="Ch") return Generated({cn, sh});
    if (kind=="D")  return Generated({cn, c2x});
    if (kind=="Dh") return Generated({cn, c2x, sh});
    if (kind=="Dd") return Generated({Op::Sn(a.z,2*n).W, c2x});
    if (kind=="S")  return Generated({Op::Sn(a.z,n).W});
    throw std::invalid_argument(name);
}
}

//! An asterisk marks a pair of conjugate irreps.
TEST(PointGroupIrreps, TheNamesOfTheUsualTables)
{
    const std::vector<std::pair<std::string,std::string>> tables
    {
        {"C1","A"}, {"Cs","A' A''"}, {"Ci","Ag Au"}, {"C2","A B"}, {"C2v","A1 A2 B1 B2"}, {"C2h","Ag Bg Au Bu"}, {"D2","A B1 B2 B3"}, {"D2h","Ag B1g B2g B3g Au B1u B2u B3u"},
        {"D2d","A1 A2 B1 B2 E"}, {"C3","A E*"}, {"C3v","A1 A2 E"}, {"C3h","A' E'* A'' E''*"}, {"D3","A1 A2 E"}, {"D3h","A1' A2' E' A1'' A2'' E''"}, {"D3d","A1g A2g Eg A1u A2u Eu"},
        {"C4","A B E*"}, {"C4v","A1 A2 B1 B2 E"}, {"C4h","Ag Bg Eg* Au Bu Eu*"}, {"D4","A1 A2 B1 B2 E"}, {"D4h","A1g A2g B1g B2g Eg A1u A2u B1u B2u Eu"}, {"D4d","A1 A2 B1 B2 E1 E2 E3"},
        {"C5","A E1* E2*"}, {"C5v","A1 A2 E1 E2"}, {"C5h","A' E1'* E2'* A'' E1''* E2''*"}, {"D5h","A1' A2' E1' E2' A1'' A2'' E1'' E2''"}, {"D5d","A1g A2g E1g E2g A1u A2u E1u E2u"},
        {"C6","A B E1* E2*"}, {"C6v","A1 A2 B1 B2 E1 E2"}, {"C6h","Ag Bg E1g* E2g* Au Bu E1u* E2u*"}, {"D6h","A1g A2g B1g B2g E1g E2g A1u A2u B1u B2u E1u E2u"}, {"D6d","A1 A2 B1 B2 E1 E2 E3 E4 E5"},
        {"S4","A B E*"}, {"S6","Ag Eg* Au Eu*"}, {"S8","A B E1* E2* E3*"},
        {"T","A E* T"}, {"Th","Ag Eg* Tg Au Eu* Tu"}, {"Td","A1 A2 E T1 T2"}, {"O","A1 A2 E T1 T2"}, {"Oh","A1g A2g Eg T1g T2g A1u A2u Eu T1u T2u"},
        {"Ih","Ag T1g T2g Gg Hg Au T1u T2u Gu Hu"}
    };
    const Axes a=Tilted();
    for (const auto& [group, expected] : tables)
    {
        std::string names;
        for (const NamedIrrep& i : PointGroupIrreps(Group(group,a), a.z, a.x)) names+=(names.empty() ? "" : " ")+i.name+(i.matrices.conjugatePair ? "*" : "");
        EXPECT_EQ(names, expected) << group;
    }
}

//! The matrices multiply as the operations do, different irreps have orthogonal characters, and the squares of the dimensions add up to the number of operations.
TEST(PointGroupIrreps, TheMatricesAreTheGroupsIrreps)
{
    const Axes a=Tilted();
    for (const std::string group : {"C2v","D2h","C3h","C4v","D3d","D6h","S4","D10h","C12v","Th","Td","Oh","I","Ih"})
    {
        const std::vector<rmat3_t> G=Group(group,a);
        const auto irreps=PointGroupIrreps(G, a.z, a.x);
        const double h=double(G.size());
        double squares=0, notMultiplied=0, notOrthogonal=0, overlap=0;
        for (const NamedIrrep& i : irreps)
        {
            const auto& D=i.matrices.D;
            ASSERT_EQ(D.size(), G.size());
            const double norm=i.matrices.conjugatePair ? 2 : 1;
            squares+=double(i.matrices.Dimension()*i.matrices.Dimension())/norm;
            for (const NamedIrrep& j : irreps)
                overlap=NanMax(overlap, std::fabs(blazem::dot(i.matrices.characters, j.matrices.characters)/h-(&i==&j ? norm : 0.0)));
            for (size_t p=0;p<G.size();p++)
            {
                const rmat_t one=blazem::trans(D[p])*D[p];
                for (size_t r=0;r<one.rows();r++) for (size_t c=0;c<one.columns();c++) notOrthogonal=NanMax(notOrthogonal, std::fabs(one(r,c)-(r==c)));
                const size_t q=(7*p+3)%G.size();   // one partner for each: all pairs of Ih are many
                const size_t pq=size_t(std::ranges::find_if(G, [&](const rmat3_t& g) {return Apart(g, G[p]*G[q])<1e-6;})-G.begin());
                const rmat_t off=D[p]*D[q]-D.at(pq);
                for (size_t r=0;r<off.rows();r++) for (size_t c=0;c<off.columns();c++) notMultiplied=NanMax(notMultiplied, std::fabs(off(r,c)));
            }
        }
        EXPECT_NEAR(squares, h, 1e-9) << group;
        EXPECT_LT(overlap,       1e-10) << group;
        EXPECT_LT(notOrthogonal, 1e-10) << group;
        EXPECT_LT(notMultiplied, 1e-10) << group;
    }
}

//! The same irreps, each with the same characters on the same operations, whatever the directions in space and the order of the operations.
TEST(PointGroupIrreps, TheNamesBelongToTheGroupsOwnAxes)
{
    const Axes own{{1,0,0},{0,1,0},{0,0,1}}, a=Tilted();
    for (const std::string group : {"C2v","D2","D2h","C2h","C4v","D3h","D4d","Oh"})
    {
        const auto straight=PointGroupIrreps(Group(group,own), own.z, own.x);
        std::vector<rmat3_t> turned=Group(group,a);
        std::ranges::reverse(turned);
        const auto other=PointGroupIrreps(turned, a.z, a.x);
        ASSERT_EQ(straight.size(), other.size());
        const size_t h=turned.size();
        for (size_t i=0;i<other.size();i++)
        {
            EXPECT_EQ(straight[i].name, other[i].name);
            for (size_t g=0;g<h;g++) EXPECT_NEAR(straight[i].matrices.characters[g], other[i].matrices.characters[h-1-g], 1e-9) << group << " " << other[i].name;
        }
    }
    // B1 of C2v keeps its sign in the mirror that holds x, and B1g of D2h in the half turn about z.
    const auto c2v=PointGroupIrreps({Op::E().W, Op::Cn(own.z,2).W, Op::Sigma(own.y).W, Op::Sigma(own.x).W}, own.z, own.x);
    EXPECT_EQ(c2v[2].name, "B1"); EXPECT_EQ(c2v[2].matrices.characters, (rvec_t{1,-1,1,-1}));
}

TEST(PointGroupIrreps, WhatIsNoGroupOrNotItsAxesIsRefused)
{
    const rvec3_t x(1,0,0), y(0,1,0), z(0,0,1);
    EXPECT_THROW((void)PointGroupIrreps({Op::E().W, Op::Cn(z,3).W}, z, x), std::logic_error) << "not closed";
    EXPECT_THROW((void)PointGroupIrreps({Op::E().W, Op::Cn(z,2).W}, x, y), std::logic_error) << "z across the axis: two irreps of one name";
}
