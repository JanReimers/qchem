// File: Symmetry/tests/SymmetricMovesUT.C  The displacements and strains that keep the symmetry, against the averages of SymmetryRelatedAtoms, which are a second way there.
//
// Wurtzite has a screw axis, axes that are not orthogonal, and a free place along c for each species; rutile a free place along a diagonal; ammonia mirrors that do not commute.
#include <gtest/gtest.h>
#include <cmath>
#include <string>
#include <vector>
import qchem.Symmetry.SymmetricMoves;
import qchem.Symmetry.Lattice_3D.SpaceGroup;
import qchem.Blaze;
import qchem.Vector3D;

using namespace qchem;
using Symmetry::SymOp;
using Symmetry::SymmetryRelatedAtoms;
namespace SL=qchem::Symmetry::Lattice_3D;

namespace
{
struct Case { std::string name; SymmetryRelatedAtoms atoms; size_t displacements, strains; };
SymmetryRelatedAtoms Crystal(const rmat3_t& A, const std::vector<int>& Z, const std::vector<rvec3_t>& f, bool keepSymmetry=true)
{
    std::vector<SL::AtomSite> s;
    for (size_t a=0;a<Z.size();a++) s.push_back({Z[a], f[a]});
    const std::vector<SymOp> ops=keepSymmetry ? SL::SpaceGroup::DetectWithin(A, s, 1e-6).Ops() : std::vector<SymOp>{{rmat3_t(), rvec3_t(0,0,0)}};
    auto found=SymmetryRelatedAtoms::Find(A, Z, f, ops, 1e-6);
    if (!found) throw std::runtime_error(found.Error());
    return found.TakeValue();
}
SymmetryRelatedAtoms Ammonia()
{
    const double t=2.0*std::acos(-1.0)/3.0;
    std::vector<rvec3_t> r{rvec3_t(0,0,0.2)};
    std::vector<SymOp> ops;
    for (int i=0;i<3;i++)
    {
        const double c=std::cos(i*t), s=std::sin(i*t);
        r.push_back(rvec3_t(1.8*c, 1.8*s, -0.5));
        ops.push_back({rmat3_t(c,-s,0, s,c,0, 0,0,1), rvec3_t(0,0,0)});
        ops.push_back({rmat3_t(c,s,0, s,-c,0, 0,0,1), rvec3_t(0,0,0)});
    }
    auto found=SymmetryRelatedAtoms::Find({7,1,1,1}, r, ops, 1e-6);
    if (!found) throw std::runtime_error(found.Error());
    return found.TakeValue();
}
std::vector<Case> Cases()
{
    const rmat3_t hex(6.14,-3.07,0, 0,3.07*std::sqrt(3.0),0, 0,0,9.83), tet(8.7,0,0, 0,8.7,0, 0,0,5.6), fcc(0,5.3,5.3, 5.3,0,5.3, 5.3,5.3,0);
    const double t=1.0/3, u=0.3;
    const std::vector<rvec3_t> wurtzite{{t,2*t,0}, {2*t,t,0.5}, {t,2*t,0.37}, {2*t,t,0.87}};
    const std::vector<rvec3_t> rutile{{0,0,0}, {0.5,0.5,0.5}, {u,u,0}, {1-u,1-u,0}, {0.5+u,0.5-u,0.5}, {0.5-u,0.5+u,0.5}};
    return {{"wurtzite", Crystal(hex, {30,30,8,8}, wurtzite), 2, 2}, {"rutile", Crystal(tet, {22,22,8,8,8,8}, rutile), 1, 2},
            {"rock salt", Crystal(fcc, {11,17}, {{0,0,0},{0.5,0.5,0.5}}), 0, 1}, {"no symmetry", Crystal(hex, {30,30,8,8}, wurtzite, false), 12, 6},
            {"ammonia", Ammonia(), 3, 2}};
}
}

//! The columns are orthonormal, as many as crystallography says, and projecting onto them is the average over the group.
TEST(SymmetricMoves, TheDisplacementsAreWhatTheAverageKeeps)
{
    for (const Case& c : Cases())
    {
        const size_t N=c.atoms.NumAtoms();
        const rmat_t J=Symmetry::SymmetricDisplacements(c.atoms);
        ASSERT_EQ(J.rows(), 3*N) << c.name;
        ASSERT_EQ(J.columns(), c.displacements) << c.name;
        for (size_t i=0;i<J.columns();i++) for (size_t j=0;j<J.columns();j++)
        {
            double s=0; for (size_t r=0;r<3*N;r++) s+=J(r,i)*J(r,j);
            EXPECT_NEAR(s, i==j ? 1.0 : 0.0, 1e-13) << c.name;
        }
        rvec3vec_t g(N); rvec_t flat(3*N);
        for (size_t a=0;a<N;a++) {g[a]=rvec3_t(0.3+a, -0.7*a*a+0.2, 0.1-1.3*a); flat[3*a]=g[a].x; flat[3*a+1]=g[a].y; flat[3*a+2]=g[a].z;}
        c.atoms.Average(g);
        const rvec_t q=blazem::trans(J)*flat, kept=J*q;
        for (size_t a=0;a<N;a++) EXPECT_NEAR(norm(rvec3_t(kept[3*a],kept[3*a+1],kept[3*a+2])-g[a]), 0.0, 1e-12) << c.name << " atom " << a;
    }
}

TEST(SymmetricMoves, TheStrainsAreWhatTheAverageKeeps)
{
    const rmat3_t V(1,2,3, 2,5,6, 3,6,10);   // any symmetric matrix
    for (const Case& c : Cases())
    {
        const auto E=Symmetry::SymmetricStrains(c.atoms.Rotations());
        ASSERT_EQ(E.size(), c.strains) << c.name;
        auto dot=[](const rmat3_t& a, const rmat3_t& b) {double s=0; for (int i=0;i<3;i++) for (int j=0;j<3;j++) s+=a(i,j)*b(i,j); return s;};
        rmat3_t kept(0,0,0, 0,0,0, 0,0,0), average=V;
        for (size_t k=0;k<E.size();k++)
        {
            for (size_t l=0;l<E.size();l++) EXPECT_NEAR(dot(E[k],E[l]), k==l ? 1.0 : 0.0, 1e-13) << c.name;
            for (int i=0;i<3;i++) for (int j=0;j<3;j++) EXPECT_NEAR(E[k](i,j), E[k](j,i), 1e-14) << c.name << ": a strain is symmetric";
            kept+=dot(E[k],V)*E[k];
        }
        c.atoms.Average(average);
        for (int i=0;i<3;i++) for (int j=0;j<3;j++) EXPECT_NEAR(kept(i,j), average(i,j), 1e-12) << c.name;
    }
}

TEST(SymmetricMoves, OperationsThatAreNoGroupOfRotationsAreRefused)
{
    EXPECT_THROW((void)Symmetry::SymmetricStrains({}), std::invalid_argument);
    const double c=-0.5, s=std::sqrt(0.75);
    EXPECT_THROW((void)Symmetry::SymmetricStrains({rmat3_t(), rmat3_t(c,-s,0, s,c,0, 0,0,1)}), std::logic_error) << "a turn by 120 degrees without the turn back";

    // The exchange of x and y in a cell with a != b: it fits the atoms and is a group, and is no rotation.
    const rmat3_t A(5,0,0, 0,7,0, 0,0,6);
    const std::vector<SymOp> swap{{rmat3_t(), rvec3_t(0,0,0)}, {rmat3_t(0,1,0, 1,0,0, 0,0,1), rvec3_t(0,0,0)}};
    const auto one=SymmetryRelatedAtoms::Find(A, {1}, {{0,0,0}}, swap, 1e-6), two=SymmetryRelatedAtoms::Find(A, {1,1}, {{0.3,0,0},{0,0.3,0}}, swap, 1e-6);
    ASSERT_TRUE(one && two);
    EXPECT_THROW((void)Symmetry::SymmetricDisplacements(*one), std::logic_error) << "seen at the atom that stays in place";
    EXPECT_THROW((void)Symmetry::SymmetricDisplacements(*two), std::logic_error) << "seen between the related atoms";
    EXPECT_THROW((void)Symmetry::SymmetricStrains(one->Rotations()), std::logic_error);
}
