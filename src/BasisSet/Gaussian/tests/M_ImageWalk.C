// File: BasisSet/Gaussian/tests/M_ImageWalk.C  The one enumeration of lattice images against a count that assumes nothing about the cell.
//
// The cells are oblique on purpose, and one atom sits at the origin: a walk that leaves out whole layers of images for such a pair
// has happened before (the rhombohedral cell of antiferromagnetic MnO).
#include "gtest/gtest.h"

import std.compat;
import qchem.BasisSet.Gaussian.Lattice.ImageWalk;
import qchem.UnitCell;
import qchem.Types;

using namespace qchem;
using qchem::BasisSet::Gaussian::ForEachImage;

namespace
{
using Key=std::array<int,3>;
struct Case { const char* what; Matrix3D<double> A; rvec3_t a, b; };   // the two centres, fractional

std::vector<Case> Cases()
{
    const Matrix3D<double> rhombohedral(8.4,4.2,4.2, 4.2,8.4,4.2, 4.2,4.2,8.4), triclinic(6.0,1.5,-2.0, 0.0,5.0,1.7, 0.0,0.0,7.0);
    return {{"rhombohedral, one atom at the origin", rhombohedral, {0.0,0.0,0.0},    {0.75,0.75,0.75}},
            {"rhombohedral, the other way round",    rhombohedral, {0.75,0.75,0.75}, {0.0,0.0,0.0}},
            {"triclinic, one atom at the origin",    triclinic,    {0.0,0.0,0.0},    {0.9,0.1,0.85}},
            {"triclinic, a centre outside the cell", triclinic,    {0.2,0.3,0.4},    {-1.3,2.1,0.6}},
            {"triclinic, one centre with itself",    triclinic,    {0.2,0.3,0.4},    {0.2,0.3,0.4}}};
}
std::vector<Key> Walk(const UnitCell& c, const rvec3_t& d, double reach)
{
    std::vector<Key> out;
    ForEachImage(c, d, reach, [&](const ivec3_t& n, const rvec3_t& R)
    {
        EXPECT_EQ(norm(R-c.ToCartesian(rvec3_t(n.x,n.y,n.z))), 0.0) << "the translation handed over is not that of n";
        out.push_back({n.x,n.y,n.z});
    });
    return out;
}
const double kReaches[]={0.53, 3.1, 9.3, 21.3};   // no image lies at such a distance (checked below): roundoff would decide it
}

//! Every n of a cube is tried, and the kept ones must be the walk's own, in the walk's order.  The test checks that no kept image lies on
//! the cube's faces, so the cube left none out.
TEST(M_ImageWalk, KeepsExactlyTheImagesWithinReach)
{
    const int N=14;
    size_t most=0;
    for (const Case& x : Cases())
    {
        const UnitCell c(x.A);
        const rvec3_t d=c.ToCartesian(x.a)-c.ToCartesian(x.b);
        for (double reach : kReaches)
        {
            std::vector<Key> brute;
            bool onTheFace=false, onTheEdge=false;
            for (int i=-N;i<=N;i++) for (int j=-N;j<=N;j++) for (int k=-N;k<=N;k++)
            {
                const double r=norm(d-c.ToCartesian(rvec3_t(i,j,k)));
                onTheEdge = onTheEdge || std::abs(r-reach)<1e-9;
                if (r<=reach)
                {
                    brute.push_back({i,j,k});
                    onTheFace = onTheFace || std::max({std::abs(i),std::abs(j),std::abs(k)})==N;
                }
            }
            ASSERT_FALSE(onTheEdge) << x.what << ", reach " << reach << ": an image lies on the edge, choose another reach";
            ASSERT_FALSE(onTheFace) << x.what << ", reach " << reach << ": the cube of the count is too small";
            EXPECT_EQ(Walk(c,d,reach), brute) << x.what << ", reach " << reach;
            most=std::max(most, brute.size());
        }
    }
    EXPECT_GT(most, 1u) << "no case keeps more than one image, so the test shows nothing";
}

//! The pair (b, a) keeps the images -n of the pair (a, b): what makes a lattice sum Hermitian.
TEST(M_ImageWalk, TheReversedPairKeepsTheOppositeImages)
{
    for (const Case& x : Cases())
    {
        const UnitCell c(x.A);
        const rvec3_t d=c.ToCartesian(x.a)-c.ToCartesian(x.b);
        for (double reach : kReaches)
        {
            std::vector<Key> ab=Walk(c,d,reach), ba=Walk(c,rvec3_t(0,0,0)-d,reach);
            for (Key& n : ba) for (int& v : n) v=-v;
            std::ranges::sort(ab); std::ranges::sort(ba);
            EXPECT_EQ(ab, ba) << x.what << ", reach " << reach;
        }
    }
}
