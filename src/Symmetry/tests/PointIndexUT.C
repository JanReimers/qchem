// File: Symmetry/tests/PointIndexUT.C  The nearest point of a set, against a look at every point.
#include <gtest/gtest.h>
#include <cmath>
#include <stdexcept>
#include <vector>
import qchem.Symmetry.PointIndex;
import qchem.Vector3D;

using namespace qchem;
using Symmetry::PointIndex;

namespace
{
long Brute(const std::vector<rvec3_t>& pts, const rvec3_t& r, double tol, bool periodic)
{
    long best=-1; double bd=tol*tol;
    for (size_t i=0;i<pts.size();i++)
    {
        rvec3_t d=pts[i]-r;
        if (periodic) d=rvec3_t(d.x-std::round(d.x), d.y-std::round(d.y), d.z-std::round(d.z));
        const double d2=d*d;
        if (d2<bd || (d2==bd && best<0)) {best=long(i); bd=d2;}
    }
    return best;
}
//! Points that crowd towards places as an atom's mesh does, from 0.1 down to far inside the tolerance.  In a cell that repeats the first place is its corner.
std::vector<rvec3_t> Crowded(double tol)
{
    std::vector<rvec3_t> pts;
    for (const rvec3_t& c : {rvec3_t(0,0,0), rvec3_t(0.5,0.25,0.999)})
        for (double r=0.1; r>0.05*tol; r*=0.4)
            for (int k=0; k<14; k++)
            {
                const double z=1-2*(k+0.5)/14, phi=2.4*k, s=std::sqrt(1-z*z);
                pts.push_back(c+r*rvec3_t(s*std::cos(phi), s*std::sin(phi), z));
            }
    return pts;
}
}

// A slab of points sharing one x is the case that a search in a list sorted by x scans whole.
TEST(PointIndex, FindsTheNearestPointWithinTheTolerance)
{
    std::vector<rvec3_t> pts;
    for (int i=0;i<40;i++) for (int j=0;j<40;j++) pts.push_back(rvec3_t(0.0, 0.1*i-2.0, 0.1*j-2.0));   // one plane, x = 0
    pts.push_back(pts[820]);                              // coincident with point 820 (near the origin): ties keep the lowest number
    pts.push_back(pts[820]+rvec3_t(1e-9, 1e-9, -1e-9));   // a near neighbour of it
    const double tol=1e-8;
    const PointIndex index(pts, tol);
    for (size_t i=0;i<pts.size();i++) EXPECT_EQ(index.Find(pts[i]), Brute(pts, pts[i], tol, false)) << "point " << i;
    EXPECT_EQ(index.Find(pts[820]), 820) << "the first of two coincident points (40*20+20), not its twin";
    EXPECT_EQ(index.Find(pts[820]+rvec3_t(0.9e-9, 1e-9, -1e-9)), long(pts.size()-1)) << "the nearer of two candidates within tol";
    EXPECT_EQ(index.Find(rvec3_t(0.05, 0.0, 0.0)), -1) << "nothing within tol";
    EXPECT_EQ(index.Find(rvec3_t(0.0, 0.1-2.0+0.5e-8, -2.0)), 40) << "within tol, across a bucket face";
}

//! The nearest point can lie in the next bucket while another within the tolerance lies in the place's own, wherever the faces of the buckets are.
TEST(PointIndex, LooksPastItsOwnBucket)
{
    const std::vector<rvec3_t> pts={{0.11,0.05,0.05}, {0.20,0.05,0.05}};
    for (int shift=0; shift<40; shift++)
    {
        const rvec3_t s(0.01*shift, 0, 0);
        const PointIndex index({pts[0]+s, pts[1]+s}, 0.1);
        for (double x=0.112; x<0.2; x+=0.002) ASSERT_EQ(index.Find(rvec3_t(x,0.05,0.05)+s), x<0.155 ? 0 : 1) << x << " + " << s.x;
    }
}

//! Several points within the tolerance, places a little beside them, and the faces of the cell: open and repeating, for fine and coarse buckets.
TEST(PointIndex, AgreesWithALookAtEveryPoint)
{
    for (double tol : {1e-8, 1e-5, 0.01, 0.2, 0.6})
        for (bool periodic : {false, true})
        {
            const std::vector<rvec3_t> pts=Crowded(tol);
            const PointIndex index(pts, tol, periodic);
            size_t found=0;
            for (size_t i=0;i<pts.size();i++)
                for (double off : {0.0, 0.3, 0.9, 1.5})
                {
                    rvec3_t r=pts[i]+off*tol*rvec3_t(0.48, -0.6, 0.64);
                    if (periodic) r+=rvec3_t(double(i%3)-1, 2.0, -double(i%2));   // any cell
                    const long have=index.Find(r), want=Brute(pts, r, tol, periodic);
                    auto away=[&](long j) {rvec3_t d=pts[size_t(j)]-r; if (periodic) d=rvec3_t(d.x-std::round(d.x), d.y-std::round(d.y), d.z-std::round(d.z)); return norm(d);};
                    // Two points can be equally near to rounding; then either will do.
                    ASSERT_TRUE(have==want || (have>=0 && want>=0 && std::fabs(away(have)-away(want))<1e-15)) << have << " for " << want << ", tol " << tol << (periodic ? ", periodic" : "");
                    found+= have>=0;
                }
            EXPECT_GE(found, 3*pts.size()) << "each point, and the places within the tolerance of it";
        }
}

TEST(PointIndex, PointsMayBeAddedAtAnyTime)
{
    const double tol=1e-6;
    const std::vector<rvec3_t> pts=Crowded(tol);
    for (bool periodic : {false, true})
    {
        PointIndex index(tol, periodic);
        EXPECT_EQ(index.Find(pts[0]), -1) << "no points yet";
        for (size_t i=0;i<pts.size();i++)
        {
            EXPECT_EQ(index.Add(pts[i]), i);
            const std::vector<rvec3_t> sofar(pts.begin(), pts.begin()+long(i)+1);
            for (size_t j : {size_t(0), i/2, i}) ASSERT_EQ(index.Find(pts[j]), Brute(sofar, pts[j], tol, periodic)) << j << " of " << i+1;
        }
        EXPECT_EQ(index.size(), pts.size());
    }
}

TEST(PointIndex, OnlyACellThatRepeatsJoinsItsFaces)
{
    const std::vector<rvec3_t> pts={{0,0,0}, {0.5,0.5,0.5}};
    EXPECT_EQ(PointIndex(pts, 1e-6, true ).Find(rvec3_t(1-1e-7, 1e-7, -3)), 0);
    EXPECT_EQ(PointIndex(pts, 1e-6, false).Find(rvec3_t(1-1e-7, 1e-7, -3)), -1);
    EXPECT_EQ(PointIndex(pts, 1e-6, true ).Find(rvec3_t(-0.5, 1.5, 7.5)), 1);
}

TEST(PointIndex, ATolerancePositiveOnly)
{
    EXPECT_THROW(PointIndex(0.0), std::invalid_argument);
    EXPECT_THROW(PointIndex(std::vector<rvec3_t>{}, -1.0, true), std::invalid_argument);
}
