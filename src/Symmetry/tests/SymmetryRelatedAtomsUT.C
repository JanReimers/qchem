// File: Symmetry/tests/SymmetryRelatedAtomsUT.C  Each atom's image under a group, what follows from it, and the refusals.
//
// The crystals: diamond (a glide, so the images need lattice shifts) in the skewed fcc cell, and hcp (a screw axis, and axes that are not orthogonal, so a wrong
// Cartesian rotation shows).  The molecule: ammonia, whose mirrors do not commute, so an average that uses W where it needs its transpose shows.
#include <gtest/gtest.h>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <vector>
import qchem.Symmetry.StructureSymmetry;
import qchem.Symmetry.Lattice_3D.SpaceGroup;
import qchem.Blaze;
import qchem.Vector3D;
import qchem.FPTrap;   // a NaN input is one check's SUBJECT

using namespace qchem;
using Symmetry::SymOp;
using Symmetry::StructureSymmetry;
using Symmetry::StructureSymmetryPtr;
namespace SL=qchem::Symmetry::Lattice_3D;

namespace
{
struct Crystal { rmat3_t A; std::vector<int> Z; std::vector<rvec3_t> f; std::vector<SymOp> ops; };
Crystal Detected(const rmat3_t& A, const std::vector<int>& Z, const std::vector<rvec3_t>& f)
{
    std::vector<SL::AtomSite> s;
    for (size_t a=0;a<Z.size();a++) s.push_back({Z[a], f[a]});
    return {A, Z, f, SL::SpaceGroup::DetectWithin(A, s, 1e-6).Ops()};
}
Crystal Diamond() {return Detected(rmat3_t(0,5.13,5.13, 5.13,0,5.13, 5.13,5.13,0), {14,14}, {rvec3_t(0,0,0), rvec3_t(0.25,0.25,0.25)});}
Crystal Hcp()
{
    const double a=6.0, c=9.7;
    return Detected(rmat3_t(a,-0.5*a,0, 0,0.5*std::sqrt(3.0)*a,0, 0,0,c), {12,12}, {rvec3_t(1.0/3,2.0/3,0.25), rvec3_t(2.0/3,1.0/3,0.75)});
}
//! NH3 with its axis along z: C3v, six operations, three of them mirrors that do not commute with the turns.
struct Mol { std::vector<int> Z; std::vector<rvec3_t> r; std::vector<SymOp> ops; };
Mol Ammonia()
{
    Mol m{{7,1,1,1}, {rvec3_t(0,0,0.2)}, {}};
    const double t=2.0*std::acos(-1.0)/3.0;
    for (int i=0;i<3;i++) m.r.push_back(rvec3_t(1.8*std::cos(i*t), 1.8*std::sin(i*t), -0.5));
    for (int i=0;i<3;i++)
    {
        const double c=std::cos(i*t), s=std::sin(i*t);
        m.ops.push_back({rmat3_t(c,-s,0, s,c,0, 0,0,1), rvec3_t(0,0,0)});
        m.ops.push_back({rmat3_t(c,s,0, s,-c,0, 0,0,1), rvec3_t(0,0,0)});
    }
    return m;
}
StructureSymmetryPtr Find(const Crystal& x) {auto f=StructureSymmetry::Detect(x.A, x.Z, x.f, x.ops, 1e-6); if (!f) throw std::runtime_error(f.Error()); return f.TakeValue();}
StructureSymmetryPtr Find(const Mol& m)     {auto f=StructureSymmetry::Detect(m.Z, m.r, m.ops, 1e-6);      if (!f) throw std::runtime_error(f.Error()); return f.TakeValue();}
double Max(const rmat3_t& a, const rmat3_t& b) {double d=0; for (int i=0;i<3;i++) for (int j=0;j<3;j++) d=std::max(d,std::abs(a(i,j)-b(i,j))); return d;}
}

//! W f + tau = f' + n for every atom and operation, with n the lattice shift, and the same statement in Cartesian axes with the rotation.
TEST(SymmetryRelatedAtoms, TheImageTheShiftAndTheRotationAgree)
{
    for (const Crystal& x : {Diamond(), Hcp()})
    {
        const auto atoms=Find(x);
        ASSERT_EQ(atoms->NumAtoms(), 2u);
        ASSERT_EQ(atoms->NumOps(), x.ops.size());
        ASSERT_EQ(atoms->Rotations().size(), x.ops.size());
        bool shifted=false, swapped=false;
        for (size_t k=0;k<x.ops.size();k++)
            for (size_t a=0;a<2;a++)
            {
                const size_t b=atoms->ImageOf(k,a); const ivec3_t n=atoms->LatticeShift(k,a);
                const rvec3_t want=x.f[b]+rvec3_t(n.x,n.y,n.z);
                EXPECT_NEAR(norm(x.ops[k].W*x.f[a]+x.ops[k].tau-want), 0.0, 1e-9) << "op " << k << " atom " << a;
                EXPECT_NEAR(norm(atoms->Rotations()[k]*(x.A*x.f[a])+x.A*x.ops[k].tau-x.A*want), 0.0, 1e-8) << "op " << k << " atom " << a;
                shifted = shifted || !(n==ivec3_t(0,0,0));
                swapped = swapped || b!=a;
            }
        EXPECT_TRUE(shifted && swapped) << "the test needs operations with a lattice shift and operations that exchange the atoms";
    }
}

TEST(SymmetryRelatedAtoms, OrbitsAndTheRotationsAboutAnAtom)
{
    const auto si=Find(Diamond());
    EXPECT_EQ(si->RepresentativeOf(1), 0u);
    EXPECT_EQ(si->RotationsAbout(0).size(), 24u) << "Td";
    EXPECT_EQ(si->RotationsAbout(1).size(), 24u);
    const auto mg=Find(Hcp());
    EXPECT_EQ(mg->RotationsAbout(1).size(), 12u) << "D3h";
    for (const auto& atoms : {si, mg})
        for (const rmat3_t& R : atoms->RotationsAbout(1)) EXPECT_LT(Max(R*Transpose(R), rmat3_t()), 1e-12) << "a rotation in Cartesian axes is orthogonal";

    const Mol m=Ammonia();
    const auto nh3=Find(m);
    EXPECT_EQ(nh3->RepresentativeOf(0), 0u);
    EXPECT_EQ(nh3->RotationsAbout(0).size(), 6u);
    for (size_t h=1;h<4;h++)
    {
        EXPECT_EQ(nh3->RepresentativeOf(h), 1u);
        EXPECT_EQ(nh3->RotationsAbout(h).size(), 2u);
        EXPECT_NEAR(norm(nh3->RotationFromRepresentative(h)*m.r[1]-m.r[h]), 0.0, 1e-12) << "from the representative TO the atom";
        for (size_t k=0;k<6;k++) EXPECT_TRUE(nh3->LatticeShift(k,h)==ivec3_t(0,0,0)) << "a molecule has no translations";
    }
}

//! A field that has the symmetry is unchanged; any field becomes one that has it: g at the image is the rotated g.
TEST(SymmetryRelatedAtoms, TheAverageHasTheSymmetryAndKeepsWhatHasIt)
{
    const Mol m=Ammonia();
    const auto nh3=Find(m);
    rvec3vec_t g(4), radial(4);
    for (size_t a=0;a<4;a++) {g[a]=rvec3_t(0.3+a, -0.7*a*a, 0.1-a); radial[a]=m.r[a];}
    rvec3vec_t kept=radial;
    nh3->Average(kept);
    for (size_t a=0;a<4;a++) EXPECT_NEAR(norm(kept[a]-radial[a]), 0.0, 1e-14);
    nh3->Average(g);
    EXPECT_GT(norm(g[1]), 0.1);
    for (size_t k=0;k<6;k++)
        for (size_t a=0;a<4;a++) EXPECT_NEAR(norm(m.ops[k].W*g[a]-g[nh3->ImageOf(k,a)]), 0.0, 1e-13) << "op " << k << " atom " << a;

    rmat3_t V(1,2,3, 4,5,6, 7,8,10);
    nh3->Average(V);
    EXPECT_NEAR(V(0,0), 3.0, 1e-14); EXPECT_NEAR(V(1,1), 3.0, 1e-14); EXPECT_NEAR(V(2,2), 10.0, 1e-14);
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) if (i!=j) EXPECT_NEAR(V(i,j), 0.0, 1e-14) << "C3v allows no other element";
    rvec3vec_t wrong(3);
    EXPECT_THROW(nh3->Average(wrong), std::invalid_argument);
}

//! LargestMiss measures moved atoms against the images of the unmoved ones: in bohr, and across the cell's faces.
TEST(SymmetryRelatedAtoms, LargestMissOfMovedAtoms)
{
    const Crystal x=Diamond();
    const auto si=Find(x);
    EXPECT_NEAR(si->LargestMiss(x.f), 0.0, 1e-12);
    auto moved=x.f;
    moved[0]=rvec3_t(1.0,-2.0,3.0);   // whole cells away is the same crystal
    EXPECT_NEAR(si->LargestMiss(moved), 0.0, 1e-12);
    moved=x.f; moved[1].x+=0.001;     // 0.001 of a lattice vector of 7.25 bohr, against images turned the other way: up to twice that
    const double a=0.001*norm(x.A.GetCol(0));
    EXPECT_GT(si->LargestMiss(moved), a);
    EXPECT_LT(si->LargestMiss(moved), 2.0*a+1e-12);
    const FPTrapSuspended nanIsTheSubject("a NaN position is this check's subject");
    moved[1].x=std::numeric_limits<double>::quiet_NaN();
    EXPECT_TRUE(std::isnan(si->LargestMiss(moved)));
    EXPECT_THROW((void)si->LargestMiss({x.f[0]}), std::invalid_argument);
}

//! Of two atoms within the tolerance the nearer one is the image, whichever comes first in the list.
TEST(SymmetryRelatedAtoms, TheImageIsTheNearestAtom)
{
    const std::vector<SymOp> E{{rmat3_t(), rvec3_t(0,0,0)}};
    const auto f=StructureSymmetry::Detect({1,1}, {rvec3_t(0,0,0), rvec3_t(0,0,0.1)}, E, 0.5);
    ASSERT_TRUE(f) << f.Error();
    EXPECT_EQ((*f)->ImageOf(0,0), 0u);
    EXPECT_EQ((*f)->ImageOf(0,1), 1u);
}

TEST(SymmetryRelatedAtoms, ItSaysWhyTheOperationsDoNotFit)
{
    const Mol m=Ammonia();
    auto why=[&](std::vector<int> Z, std::vector<rvec3_t> r, std::vector<SymOp> ops, double tol=1e-6)
    {
        const auto f=StructureSymmetry::Detect(Z, r, ops, tol);
        return f ? std::string() : f.Error();
    };
    EXPECT_EQ(why(m.Z, m.r, m.ops), "");
    auto off=m.r; off[2].z+=1e-3;
    EXPECT_NE(why(m.Z, off, m.ops).find("bohr from the nearest atom"), std::string::npos) << why(m.Z, off, m.ops);
    EXPECT_EQ(why(m.Z, off, m.ops, 1.1e-3), "") << "the tolerance is a length in bohr";
    EXPECT_NE(why(m.Z, off, m.ops, 0.9e-3), "");
    const std::vector<SymOp> mirror{{rmat3_t(), rvec3_t(0,0,0)}, {rmat3_t(-1,0,0, 0,1,0, 0,0,1), rvec3_t(0,0,0)}};
    EXPECT_NE(why({1}, {rvec3_t(0.5,0,0)}, mirror).find("1 bohr from"), std::string::npos) << "a molecule does not repeat every bohr";
    EXPECT_NE(why({7,1,1,9}, m.r, m.ops).find("nearest atom of its species"), std::string::npos) << "a place taken by another species does not count";
    auto two=m.r; two[2]=two[1];
    EXPECT_NE(why(m.Z, two, {m.ops[0]}).find("both to atom"), std::string::npos) << why(m.Z, two, {m.ops[0]});
    EXPECT_NE(why(m.Z, m.r, {m.ops[0], m.ops[2]}).find("not a group"), std::string::npos) << "a turn without its square";
    EXPECT_NE(why(m.Z, m.r, {m.ops[2]}).find("not a group"), std::string::npos) << "no identity";
    EXPECT_NE(why(m.Z, m.r, {m.ops[0], m.ops[1], m.ops[2], m.ops[4]}).find("not a group"), std::string::npos) << "the turns and one mirror: they reach one H atom twice";
    {
        const FPTrapSuspended nanIsTheSubject("a NaN position is this check's subject");
        auto nan=m.r; nan[1].x=std::numeric_limits<double>::quiet_NaN();
        EXPECT_NE(why(m.Z, nan, m.ops), "");
    }

    EXPECT_THROW((void)StructureSymmetry::Detect({7,1}, m.r, m.ops, 1e-6), std::invalid_argument) << "one species per atom";
    EXPECT_THROW((void)StructureSymmetry::Detect(m.Z, m.r, {}, 1e-6), std::invalid_argument);
    EXPECT_THROW((void)StructureSymmetry::Detect(m.Z, m.r, m.ops, 0.0), std::invalid_argument);
}
