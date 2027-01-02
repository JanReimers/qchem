// File: Symmetry/tests/PointGroupIrrepsUT.C  The irreps of a point group, against the usual tables' names and the rules every irrep obeys.
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <complex>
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

//! \brief The number about the main axis, against functions whose \f$m_l\f$ is known: \f$\cos m\phi\f$ and \f$\sin m\phi\f$, even or odd in z.
//!
//! Projected on an irrep, such a function is zero unless \f$m\f$ is Λ, n-Λ or n+Λ, and unless the inversion and the mirror do to it what the numbers say.
TEST(PointGroupIrreps, TheAxialNumberIsTheFunctionsOwn)
{
    const Axes a=Tilted();
    auto f=[&](int m, bool odd, bool sine, const rvec3_t& r)   // r^m cos or sin of m phi, times z or not
    {
        const std::complex<double> w=std::pow(std::complex<double>(r*a.x, r*a.y), m);
        return (sine ? w.imag() : w.real())*(odd ? r*a.z : 1.0);
    };
    const std::vector<std::pair<std::string,int>> groups={{"C1",1},{"Ci",1},{"C2v",2},{"C3v",3},{"C4v",4},{"C5",5},{"C6",6},{"C6h",6},{"D3",3},{"D3d",3},{"D6h",6},{"D10h",10},{"C12v",12}};
    for (const auto& [group, n] : groups)
    {
        const std::vector<rmat3_t> G=Group(group,a);
        const auto irreps=PointGroupIrreps(G, a.z, a.x);
        const bool AMirrorHoldsX= group.ends_with("v") || (group.starts_with("D") && group.ends_with("h"));   // in D3d x is a two-fold axis between the mirrors
        std::vector<bool> met(irreps.size());
        for (int m=0;m<=n;m++) for (const bool odd : {false,true}) for (const bool sine : {false,true})
        {
            if (m==0 && sine) continue;
            const rvec3_t r=0.3*a.x+0.5*a.y+0.7*a.z;
            for (size_t i=0;i<irreps.size();i++)
            {
                double size=0;   // how much of the function belongs to the irrep, at three points
                for (const rvec3_t& p : {r, rvec3_t(0.9*a.x-0.2*a.y+0.4*a.z), rvec3_t(-0.1*a.x+0.8*a.y+0.6*a.z)})
                {
                    double part=0;
                    for (size_t g=0;g<G.size();g++) part+=irreps[i].matrices.characters[g]*f(m, odd, sine, G[g]*p);
                    size=std::max(size, std::fabs(part)/double(G.size()));
                }
                if (size<1e-9) continue;
                met[i]=true;
                ASSERT_TRUE(irreps[i].axial);
                const AxialNumber& x=*irreps[i].axial;
                EXPECT_TRUE((m-x.Λ)%n==0 || (m+x.Λ)%n==0) << group << " " << irreps[i].name << ": Λ=" << x.Λ << " holds m=" << m;
                EXPECT_LE(2*x.Λ, n) << group << " " << irreps[i].name;
                EXPECT_EQ(x.even.has_value(), group.ends_with("h") || group=="Ci" || group=="D3d") << group;
                if (x.even) EXPECT_EQ(*x.even, (m+odd)%2==0) << group << " " << irreps[i].name;
                EXPECT_EQ(x.mirrors.has_value(), AMirrorHoldsX && irreps[i].matrices.Dimension()==1) << group << " " << irreps[i].name;
                if (x.mirrors) EXPECT_EQ(*x.mirrors, !sine) << group << " " << irreps[i].name << ": the mirror through x keeps the cosine";
            }
        }
        for (size_t i=0;i<irreps.size();i++) EXPECT_TRUE(met[i]) << group << " " << irreps[i].name << " holds none of the functions";
    }
    for (const std::string group : {"T","Td","Oh","Ih"}) for (const NamedIrrep& i : PointGroupIrreps(Group(group,a), a.z, a.x)) EXPECT_FALSE(i.axial) << group << " has no main axis";
}

//! S4 turns only together with a reflection.  The number counts that operation: z is reversed by it, so z has Λ = 2, and x and y still have 1.
TEST(PointGroupIrreps, TheAxialNumberOfAnAxisThatAlsoReflects)
{
    const Axes a=Tilted();
    for (const std::string group : {"S4","D2d"})
        for (const NamedIrrep& i : PointGroupIrreps(Group(group,a), a.z, a.x))
            EXPECT_EQ(i.axial.value().Λ, i.name[0]=='A' ? 0 : i.name[0]=='B' ? 2 : 1) << group << " " << i.name;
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

//! The usual tables' signs, typed in by hand: a name that stood for another irrep would make a saved state's blocks change places.  An irrep of one dimension has 1 and -1
//! exactly, without roundoff.
TEST(PointGroupIrreps, EachNameStandsForTheIrrepOfTheUsualTables)
{
    using V=std::vector<double>;
    const Axes a{{1,0,0},{0,1,0},{0,0,1}};
    const rmat3_t E=Op::E().W, i=Op::Inversion().W, c2x=Op::Cn(a.x,2).W, c2y=Op::Cn(a.y,2).W, c2z=Op::Cn(a.z,2).W, c3=Op::Cn(a.z,3).W, c4=Op::Cn(a.z,4).W,
                  sxy=Op::Sigma(a.z).W, sxz=Op::Sigma(a.y).W, syz=Op::Sigma(a.x).W;
    struct Table {std::string group; std::vector<rmat3_t> on; std::map<std::string,V> signs;};
    const std::vector<Table> tables
    {
        {"Cs",  {E,sxy},         {{"A'",{1,1}}, {"A''",{1,-1}}}},
        {"Ci",  {E,i},           {{"Ag",{1,1}}, {"Au", {1,-1}}}},
        {"C2",  {E,c2z},         {{"A", {1,1}}, {"B",  {1,-1}}}},
        {"C2v", {E,c2z,sxz,syz}, {{"A1",{1,1,1,1}}, {"A2",{1,1,-1,-1}}, {"B1",{1,-1,1,-1}}, {"B2",{1,-1,-1,1}}}},
        {"C2h", {E,c2z,i,sxy},   {{"Ag",{1,1,1,1}}, {"Bg",{1,-1,1,-1}}, {"Au",{1,1,-1,-1}}, {"Bu",{1,-1,-1,1}}}},
        {"D2",  {E,c2z,c2y,c2x}, {{"A", {1,1,1,1}}, {"B1",{1,1,-1,-1}}, {"B2",{1,-1,1,-1}}, {"B3",{1,-1,-1,1}}}},
        {"D2h", {E,c2z,c2y,c2x,i,sxy,sxz,syz},
                {{"Ag",{1,1,1,1, 1, 1, 1, 1}}, {"B1g",{1,1,-1,-1, 1, 1,-1,-1}}, {"B2g",{1,-1,1,-1, 1,-1, 1,-1}}, {"B3g",{1,-1,-1,1, 1,-1,-1, 1}},
                 {"Au",{1,1,1,1,-1,-1,-1,-1}}, {"B1u",{1,1,-1,-1,-1,-1, 1, 1}}, {"B2u",{1,-1,1,-1,-1, 1,-1, 1}}, {"B3u",{1,-1,-1,1,-1, 1, 1,-1}}}},
        {"D3h", {E,c3,c2x,sxy,sxz}, {{"A1'",{1,1,1,1,1}}, {"A2'",{1,1,-1,1,-1}}, {"A1''",{1,1,1,-1,-1}}, {"A2''",{1,1,-1,-1,1}}}},
        {"C4v", {E,c4,c2z,sxz},  {{"A1",{1,1,1,1}}, {"A2",{1,1,1,-1}}, {"B1",{1,-1,1,1}}, {"B2",{1,-1,1,-1}}}},
        {"D4h", {E,c4,c2x,i},    {{"A1g",{1,1,1,1}}, {"A2g",{1,1,-1,1}}, {"B1g",{1,-1,1,1}}, {"B2g",{1,-1,-1,1}}, {"A1u",{1,1,1,-1}}, {"A2u",{1,1,-1,-1}}, {"B1u",{1,-1,1,-1}}, {"B2u",{1,-1,-1,-1}}}},
    };
    for (const auto& [group, on, signs] : tables)
    {
        const std::vector<rmat3_t> G=Group(group,a);
        std::map<std::string,V> found;
        for (const NamedIrrep& irrep : PointGroupIrreps(G, a.z, a.x))
            if (irrep.matrices.Dimension()==1)
                for (const rmat3_t& W : on)
                    found[irrep.name].push_back(irrep.matrices.characters[size_t(std::ranges::find_if(G, [&](const rmat3_t& g) {return Apart(g,W)<1e-6;})-G.begin())]);
        EXPECT_EQ(found, signs) << group;
    }
}

TEST(PointGroupIrreps, WhatIsNoGroupOrNotItsAxesIsRefused)
{
    const rvec3_t x(1,0,0), y(0,1,0), z(0,0,1);
    EXPECT_THROW((void)PointGroupIrreps({Op::E().W, Op::Cn(z,3).W}, z, x), std::logic_error) << "not closed";
    EXPECT_THROW((void)PointGroupIrreps({Op::E().W, Op::Cn(z,2).W}, x, y), std::logic_error) << "z across the axis: two irreps of one name";
}
