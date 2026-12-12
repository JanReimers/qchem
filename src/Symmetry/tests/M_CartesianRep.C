// File: UnitTests/M_CartesianRep.C  Cartesian-LMultiplet representation matrices (stage 2a).
#include <gtest/gtest.h>
#include <vector>
#include <array>
#include <memory>
import qchem.Symmetry.Molecule.SphericalRep;   // CartesianLMultipletRep + SphericalLMultipletRep + IVec3 + HarmonicC2S
import qchem.Symmetry.Molecule.OperationRep;   // AoLMultiplet + BuildOperationRep
import qchem.Symmetry.Molecule.PointGroup;   // SymOp, to obtain operation matrices
import qchem.Blaze; // matrix operator* in this (non-module) TU
using namespace qchem;
using namespace qchem::Symmetry;
using namespace qchem::Symmetry::Molecule;

static std::vector<IVec3> PMultiplet() { return {{1,0,0},{0,1,0},{0,0,1}}; }
static std::vector<IVec3> DMultiplet() { return {{2,0,0},{0,2,0},{0,0,2},{1,1,0},{1,0,1},{0,1,1}}; }

// For a p LMultiplet the representation matrix is the operation matrix R itself (p ~ x,y,z).
TEST(CartesianRep, p_multiplet_equals_R)
{
    rvec3_t z(0,0,1), y(0,1,0);
    for (const SymOp& op : std::initializer_list<SymOp>{ Op::Cn(z,2), Op::Cn(z,4), Op::Sigma(y), Op::Inversion() })
    {
        rmat_t D = CartesianLMultipletRep(PMultiplet()).Rep(op.W);
        for (int i=1;i<=3;i++) for (int j=1;j<=3;j++)
            EXPECT_NEAR(D(i-1,j-1), op.W(i,j), 1e-12);
    }
}

TEST(CartesianRep, identity_is_I)
{
    rmat_t D = CartesianLMultipletRep(DMultiplet()).Rep(Op::E().W);
    for (size_t i=0;i<6;i++) for (size_t j=0;j<6;j++)
        EXPECT_NEAR(D(i,j), (i==j)?1.0:0.0, 1e-12);
}

// Faithful representation: D(R1) D(R2) = D(R1 R2), checked on the d LMultiplet.
TEST(CartesianRep, homomorphism_d_multiplet)
{
    rvec3_t z(0,0,1), x(1,0,0);
    Matrix3D<double> R1 = Op::Cn(z,4).W;      // 90 deg about z
    Matrix3D<double> R2 = Op::Cn(x,2).W;      // C2 about x
    rmat_t D1  = CartesianLMultipletRep(DMultiplet()).Rep(R1);
    rmat_t D2  = CartesianLMultipletRep(DMultiplet()).Rep(R2);
    rmat_t D12 = CartesianLMultipletRep(DMultiplet()).Rep(R1*R2);
    rmat_t prod = D1*D2;
    for (size_t i=0;i<6;i++) for (size_t j=0;j<6;j++)
        EXPECT_NEAR(prod(i,j), D12(i,j), 1e-10);
}

// d_{z2}-like component: under C2(z), every d monomial has even parity in (x,y) and is even
// in z, so the whole d LMultiplet is invariant (D = I) for C2(z).
TEST(CartesianRep, d_multiplet_C2z_is_identity)
{
    rvec3_t z(0,0,1);
    rmat_t D = CartesianLMultipletRep(DMultiplet()).Rep(Op::Cn(z,2).W);
    // C2(z): x->-x, y->-y, z->z.  xx,yy,zz,xy unchanged; xz->-xz, yz->-yz.
    std::vector<double> diag = {1,1,1,1,-1,-1};   // matches DMultiplet() order
    for (size_t i=0;i<6;i++) for (size_t j=0;j<6;j++)
        EXPECT_NEAR(D(i,j), (i==j)?diag[i]:0.0, 1e-12);
}

// --- Full-basis representation on H2O (stage 2b) --------------------------------------
//
// AO layout (6 functions): O s [0], O p [1,2,3], H1 s [4], H2 s [5].  C2v with C2 along z.
static AoLMultiplet Cart(int type, rvec3_t c, std::vector<IVec3> mon, rvec_t norm, size_t off)
{   // a Cartesian AoLMultiplet: geometry + norm + a CartesianLMultipletRep built from the monomials
    return AoLMultiplet{type, c, std::move(norm), off, std::make_shared<CartesianLMultipletRep>(std::move(mon))};
}
static std::vector<AoLMultiplet> WaterLMultiplets()
{
    rvec3_t O(0,0,0.117), H1(0,0.757,-0.467), H2(0,-0.757,-0.467);
    return {
        Cart(0, O,  {{0,0,0}},                  {1.0},         0),
        Cart(1, O,  {{1,0,0},{0,1,0},{0,0,1}},  {1.0,1.0,1.0}, 1),
        Cart(2, H1, {{0,0,0}},                  {1.0},         4),
        Cart(2, H2, {{0,0,0}},                  {1.0},         5),
    };
}
static rvec3_t WaterOrigin()
{
    rvec3_t O(0,0,0.117), H1(0,0.757,-0.467), H2(0,-0.757,-0.467);
    return (O+H1+H2)/3.0;
}

TEST(CartesianRep, water_identity)
{
    rmat_t M = BuildOperationRep(WaterLMultiplets(), Op::E().W, WaterOrigin(), 1e-6);
    for (size_t i=0;i<6;i++) for (size_t j=0;j<6;j++)
        EXPECT_NEAR(M(i,j), (i==j)?1.0:0.0, 1e-12);
}

TEST(CartesianRep, water_C2_permutes_and_signs)
{
    rvec3_t z(0,0,1);
    rmat_t M = BuildOperationRep(WaterLMultiplets(), Op::Cn(z,2).W, WaterOrigin(), 1e-6);
    EXPECT_NEAR(M(0,0),  1.0, 1e-12);   // O s fixed
    EXPECT_NEAR(M(1,1), -1.0, 1e-12);   // O px -> -px
    EXPECT_NEAR(M(2,2), -1.0, 1e-12);   // O py -> -py
    EXPECT_NEAR(M(3,3),  1.0, 1e-12);   // O pz ->  pz
    EXPECT_NEAR(M(5,4),  1.0, 1e-12);   // H1 s -> H2 s
    EXPECT_NEAR(M(4,5),  1.0, 1e-12);   // H2 s -> H1 s
    EXPECT_NEAR(M(4,4),  0.0, 1e-12);   // (H s functions are swapped, not fixed)
}

// Representation law on the full H2O basis: M(g1) M(g2) = M(g1 g2).
TEST(CartesianRep, water_homomorphism)
{
    rvec3_t z(0,0,1), x(1,0,0);
    auto sh = WaterLMultiplets(); rvec3_t o = WaterOrigin();
    Matrix3D<double> R1 = Op::Cn(z,2).W;    // C2(z)
    Matrix3D<double> R2 = Op::Sigma(x).W;   // sigma(yz)
    rmat_t M1  = BuildOperationRep(sh, R1,    o, 1e-6);
    rmat_t M2  = BuildOperationRep(sh, R2,    o, 1e-6);
    rmat_t M12 = BuildOperationRep(sh, R1*R2, o, 1e-6);
    rmat_t prod = M1*M2;
    for (size_t i=0;i<6;i++) for (size_t j=0;j<6;j++)
        EXPECT_NEAR(prod(i,j), M12(i,j), 1e-10);
}

// The five real d harmonics (m=-2..+2), matching M_SphericalRep's convention.
static HarmonicC2S Dsph()
{
    return {
        {{{1,1,0}, 1.0}},                                   // xy
        {{{0,1,1}, 1.0}},                                   // yz
        {{{0,0,2}, 2.0}, {{2,0,0},-1.0}, {{0,2,0},-1.0}},   // 2z^2-x^2-y^2
        {{{1,0,1}, 1.0}},                                   // xz
        {{{2,0,0}, 1.0}, {{0,2,0},-1.0}},                   // x^2-y^2
    };
}

// S2/DIP: BuildOperationRep uses each LMultiplet's LMultipletRep with no angular branch.  A single spherical d LMultiplet
// (its rep a SphericalLMultipletRep) at the origin maps to itself, so the whole-basis rep is exactly that
// per-LMultiplet rep -- confirming the spherical rep is carried and placed correctly (5 components, norm 1).
TEST(OperationRep, spherical_d_multiplet_dispatch)
{
    rvec3_t z(0,0,1);
    Matrix3D<double> R = Op::Cn(z,4).W;           // 90 deg about z
    std::vector<AoLMultiplet> lMultiplets = { {0, rvec3_t(0,0,0), rvec_t{1.,1.,1.,1.,1.}, 0, std::make_shared<SphericalLMultipletRep>(Dsph())} };
    rmat_t M = BuildOperationRep(lMultiplets, R, rvec3_t(0,0,0), 1e-9);
    rmat_t D = SphericalLMultipletRep(Dsph()).Rep(R);
    ASSERT_EQ(M.rows(), 5u);
    for (size_t i=0;i<5;i++) for (size_t j=0;j<5;j++)
        EXPECT_NEAR(M(i,j), D(i,j), 1e-12);
}
