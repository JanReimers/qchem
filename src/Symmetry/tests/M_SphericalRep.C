// File: Symmetry/tests/M_SphericalRep.C  Real-spherical-harmonic operation reps (S1 of the spherical-SALC plan).
//
// The rep of a spherical LMultiplet projects the Cartesian rep through the harmonics' c2s expansion.  These tests pin the
// math independently of any basis: a p LMultiplet in (x,y,z) order must reproduce R exactly, and the d LMultiplet
// must be a faithful representation D(R1)D(R2)=D(R1R2) with the right C2(z) parities.
#include <gtest/gtest.h>
#include <vector>
#include <array>
#include <utility>
import qchem.Symmetry.Molecule.LMultipletRep;   // CartesianRepFactory, SphericalRepFactory
import qchem.Symmetry.Molecule.Internal.PointGroup;   // SymOp -> operation matrices
import qchem.Blaze;                  // rmat_t operator* in this (non-module) TU
using namespace qchem;
using namespace qchem::Symmetry;
using namespace qchem::Symmetry::Molecule;

// p harmonics ordered (x,y,z): each IS a Cartesian monomial, so the rep must equal R.
static qchem::Math::HarmonicC2S Pxyz()
{
    return { {{{1,0,0},1.0}}, {{{0,1,0},1.0}}, {{{0,0,1},1.0}} };
}
// The five real d harmonics, m = -2..+2: xy, yz, (2z^2-x^2-y^2), xz, (x^2-y^2).
static qchem::Math::HarmonicC2S DMultiplet()
{
    return {
        {{{1,1,0}, 1.0}},                                   // xy
        {{{0,1,1}, 1.0}},                                   // yz
        {{{0,0,2}, 2.0}, {{2,0,0},-1.0}, {{0,2,0},-1.0}},   // 2z^2-x^2-y^2
        {{{1,0,1}, 1.0}},                                   // xz
        {{{2,0,0}, 1.0}, {{0,2,0},-1.0}},                   // x^2-y^2
    };
}

// p LMultiplet in (x,y,z) order: D_sph(R) == R for every operation.
TEST(SphericalRep, p_multiplet_equals_R)
{
    rvec3_t z(0,0,1), y(0,1,0), d(1,1,0);
    for (const SymOp& op : std::initializer_list<SymOp>{ Op::Cn(z,2), Op::Cn(z,4), Op::Cn(d,2), Op::Sigma(y), Op::Inversion() })
    {
        rmat_t D = SphericalRepFactory(Pxyz())->Rep(op.W);
        for (int i=0;i<3;i++) for (int j=0;j<3;j++)
            EXPECT_NEAR(D(i,j), op.W(i,j), 1e-12);
    }
}

TEST(SphericalRep, d_multiplet_identity_is_I)
{
    rmat_t D = SphericalRepFactory(DMultiplet())->Rep(Op::E().W);
    for (size_t i=0;i<5;i++) for (size_t j=0;j<5;j++)
        EXPECT_NEAR(D(i,j), (i==j)?1.0:0.0, 1e-12);
}

// Faithful representation on the d LMultiplet: D(R1) D(R2) = D(R1 R2).
TEST(SphericalRep, homomorphism_d_multiplet)
{
    rvec3_t z(0,0,1), x(1,0,0);
    Matrix3D<double> R1 = Op::Cn(z,4).W;      // 90 deg about z
    Matrix3D<double> R2 = Op::Cn(x,2).W;      // C2 about x
    rmat_t D1  = SphericalRepFactory(DMultiplet())->Rep(R1);
    rmat_t D2  = SphericalRepFactory(DMultiplet())->Rep(R2);
    rmat_t D12 = SphericalRepFactory(DMultiplet())->Rep(R1*R2);
    rmat_t prod = D1*D2;
    for (size_t i=0;i<5;i++) for (size_t j=0;j<5;j++)
        EXPECT_NEAR(prod(i,j), D12(i,j), 1e-10);
}

// Under C2(z) (x->-x, y->-y, z->z): xy(+) yz(-) z2(+) xz(-) x2-y2(+) -- a diagonal of those parities.
TEST(SphericalRep, d_multiplet_C2z_parities)
{
    rvec3_t z(0,0,1);
    rmat_t D = SphericalRepFactory(DMultiplet())->Rep(Op::Cn(z,2).W);
    std::vector<double> diag = {1,-1,1,-1,1};            // m = -2..+2 order of DMultiplet()
    for (size_t i=0;i<5;i++) for (size_t j=0;j<5;j++)
        EXPECT_NEAR(D(i,j), (i==j)?diag[i]:0.0, 1e-12);
}
