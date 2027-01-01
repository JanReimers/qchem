// File: Structure/tests/CacheKeysUT.C  A cache key is EXACT, never a printed double (lane H, 2026-11-12; OpenWork §3, found by lane A).
//
// The integral cache keyed every basis and structure on a STREAMED double, 6 significant digits, so two H₂O₂ geometries 3e-6 bohr apart
// shared every integral: 2.8e-5 Ha wrong, and a BFGS relaxation revisiting within 1e-6 bohr took a spurious minimum.  KeyString is the
// exact form (%.17g round-trips); here it is gated on ulp neighbours, and the Nuclear / PP key (Structure::ID) with it.
#include "gtest/gtest.h"
#include <cmath>
#include <string>
import qchem.Structure;   // Molecule, Site, Structure::ID
import qchem.Types;       // KeyString, rvec3_t
import qchem.Lattice_3D;  // Lattice_3D::DetectSymmetry (cached per tolerance and moments)
using namespace qchem;

TEST(CacheKeys, KeyStringSeparatesUlpNeighboursAndRoundTrips)
{
    for (double x : {1.322808, -0.949557, 5e-7, 4e-7, 1e-300, 1e300, 123456.789})
    {
        const double y=std::nextafter(x, 2.0*x);
        EXPECT_NE(KeyString(x), KeyString(y)) << "ulp neighbours of " << KeyString(x) << " share a key";
        EXPECT_EQ(std::stod(KeyString(x)), x) << "the key round-trips";
    }
    EXPECT_NE(KeyString(5e-7), KeyString(4e-7)) << "std::to_string wrote both as 0.000000 (and 0.000001)";
    EXPECT_EQ(KeyString(0.5), "0.5") << "and stays readable";
    const rvec3_t R(1.322808, 0.0, -0.878005);
    EXPECT_NE(KeyString(R), KeyString(rvec3_t(R.x, R.y, std::nextafter(R.z, 0.0))));
}

TEST(CacheKeys, StructureIDSeparatesGeometriesAnUlpApart)
{
    auto h2o2ID=[](double xO1)   //!< H₂O₂ with the first O at x = xO1: the Nuclear / PP cache key
    {
        Molecule m;
        m.Insert(Site{8, rvec3_t(xO1, 0.0, 0.0)});
        m.Insert(Site{8, rvec3_t( 1.322808, 0.0, 0.0)});
        m.Insert(Site{1, rvec3_t(-0.949557, 1.520749, 0.878005)});
        m.Insert(Site{1, rvec3_t( 0.949557,-1.520749, 0.878005)});
        return m.ID();
    };
    const double x=-1.322808;
    EXPECT_EQ(h2o2ID(x), h2o2ID(x)) << "equal geometries share their key";
    EXPECT_NE(h2o2ID(x), h2o2ID(x+3e-6)) << "3e-6 bohr apart: lane A's collision";
    EXPECT_NE(h2o2ID(x), h2o2ID(std::nextafter(x, 0.0))) << "an ulp apart";
}

//! V-SPACEGROUP-TOL-KEY (lane H, 2026-11-21): the space group a lattice detects depends on the tolerance, so the cache is keyed by it.
//! A single slot returned the FIRST tolerance's group for every later one.  Si diamond with one atom moved 1e-3 off its site is
//! diamond at a loose tolerance and a lower group at a tight one; each answer must be what a fresh lattice detects at that tolerance,
//! in either order of asking.
TEST(CacheKeys, ASpaceGroupIsCachedPerTolerance)
{
    auto lattice=[]()
    {
        FCCUnitCell cell(10.26);
        cell.AddAtom(14, {0,0,0});
        cell.AddAtom(14, {0.251,0.25,0.25});
        return Lattice_3D(cell, ivec3_t(1,1,1));
    };
    // Cartesian bohr (DetectSymmetry's unit): the move is 1e-3 of a 7.25-bohr edge, ~7e-3 bohr, so the loose tolerance
    // must also close the group (a product of two near-ops moves the site by twice that).
    const double loose=5e-2, tight=1e-5;
    const size_t nLoose=lattice().DetectSymmetry({}, loose)->NumOps(), nTight=lattice().DetectSymmetry({}, tight)->NumOps();
    ASSERT_GT(nLoose, nTight) << "the displaced atom must separate the two tolerances, or this test proves nothing";

    const Lattice_3D a=lattice();
    EXPECT_EQ(a.DetectSymmetry({}, loose)->NumOps(), nLoose);
    EXPECT_EQ(a.DetectSymmetry({}, tight)->NumOps(), nTight) << "the loose tolerance's group came back for the tight one";
    const Lattice_3D b=lattice();
    EXPECT_EQ(b.DetectSymmetry({}, tight)->NumOps(), nTight);
    EXPECT_EQ(b.DetectSymmetry({}, loose)->NumOps(), nLoose) << "the tight tolerance's group came back for the loose one";
    EXPECT_EQ(a.DetectSymmetry({}, loose), a.DetectSymmetry({}, loose)) << "and a repeated tolerance is a cache hit";
}

//! The moments are part of the key too, and moments that are all zero are none.
TEST(CacheKeys, ASymmetryGroupIsCachedPerMoments)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    const Lattice_3D lat(cell, ivec3_t(1,1,1));
    const auto plain=lat.DetectSymmetry(), magnetic=lat.DetectSymmetry({1,-1}), one=lat.DetectSymmetry({1,0});
    EXPECT_EQ(plain->NumOps(), 48u);
    EXPECT_EQ(magnetic->NumOps(), 48u);
    EXPECT_EQ(magnetic->SpinPreserving()->NumOps(), 24u);
    EXPECT_EQ(one->NumOps(), 24u) << "a moment on one of the two atoms: they no longer change places";
    EXPECT_EQ(lat.DetectSymmetry({0,0}), plain);
    EXPECT_EQ(lat.DetectSymmetry({1,-1}), magnetic);
    EXPECT_EQ(lat.DetectSymmetry(), plain);
    EXPECT_EQ(lat.WithoutSymmetry()->NumOps(), 1u);
    EXPECT_EQ(Lattice_3D(Supercell(cell, ivec3_t(1,1,2)), ivec3_t(1,1,1)).WithoutSymmetry()->NumOps(), 1u) << "the identity with the translation inside the cell goes too";
}
