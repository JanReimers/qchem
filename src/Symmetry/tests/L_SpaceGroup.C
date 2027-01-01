// File: Symmetry/tests/L_SpaceGroup.C  Crystal space-group detection + IBZ reduction (Tier A).
#include <gtest/gtest.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>
import qchem.Symmetry.OperationsOf;
import qchem.Symmetry.Lattice_3D.Internal.Fold;
import qchem.Symmetry.Lattice_3D.Internal.BZReduction;
import qchem.Constants;   // π
import qchem.Symmetry.Group;               // IsClosedGroup
import qchem.Symmetry.StructureSymmetry;   // a set of points under the magnetic group
import qchem.Symmetry.Lattice_3D.CrystalIdentifier;   // spglib: the independent count of the operations
using namespace qchem;
using namespace qchem::Symmetry::Lattice_3D;
using qchem::Symmetry::IsClosedGroup;
using qchem::Symmetry::OperationsOf;
using qchem::Symmetry::SpinAction;
using qchem::Symmetry::StructureSymmetry;
using qchem::Symmetry::SymOp;

// FCC primitive cell (columns = half-face diagonals); scale is irrelevant to symmetry.
static Matrix3D<double> FCC(double a=1.0)
{
    return Matrix3D<double>(0.0,   a/2, a/2,
                            a/2,   0.0, a/2,
                            a/2,   a/2, 0.0);
}

//---------------------------------------------------------------------------------------
//  Detection.
//
//! The crystal's operations, as \c StructureSymmetry::Detect finds them.
static std::vector<SymOp> Detected(const Matrix3D<double>& A, const std::vector<AtomSite>& basis, double tol=1e-6, const std::vector<int>& moments={})
{
    std::vector<int> species; std::vector<rvec3_t> places;
    for (const AtomSite& a : basis) {species.push_back(a.species); places.push_back(a.f);}
    return OperationsOf(*StructureSymmetry::Detect(A, species, places, tol, moments));
}
static bool Symmorphic(const std::vector<SymOp>& ops)
{
    return std::ranges::all_of(ops, [](const SymOp& op) {return std::fabs(op.tau.x)<1e-9 && std::fabs(op.tau.y)<1e-9 && std::fabs(op.tau.z)<1e-9;});
}
//! What each operation does to k, \f$W^{-\mathsf T}\f$, without repeats; with -k as an equal of k when \a timeReversal.
static std::vector<Matrix3D<double>> OnK(const std::vector<SymOp>& ops, bool timeReversal=true)
{
    std::vector<Matrix3D<double>> all;
    auto add=[&](const Matrix3D<double>& u)
    {
        for (const auto& have : all) if (qchem::Symmetry::SameLinearPart(have, u, 1e-9)) return;
        all.push_back(u);
    };
    for (const SymOp& op : ops)
    {
        const Matrix3D<double> u=Transpose(Invert(op.W));
        add(u);
        if (timeReversal) add(-1.0*u);
    }
    return all;
}
//! The operations that take the place \a f to itself or to a lattice translation of it.
static std::vector<SymOp> Keeping(const rvec3_t& f, const std::vector<SymOp>& ops)
{
    std::vector<SymOp> keep;
    for (const SymOp& op : ops)
    {
        const rvec3_t d=op.W*f+op.tau-f;
        if (std::fabs(d.x-std::round(d.x))<1e-6 && std::fabs(d.y-std::round(d.y))<1e-6 && std::fabs(d.z-std::round(d.z))<1e-6) keep.push_back(op);
    }
    return keep;
}
TEST(CrystalOperations, FCC_Si_diamond_is_Oh_nonsymmorphic)
{
    // Diamond Si: FCC lattice, two-atom basis at (0,0,0) and (1/4,1/4,1/4) (primitive coords).
    std::vector<AtomSite> basis = {
        {14, rvec3_t(0.0,  0.0,  0.0 )},
        {14, rvec3_t(0.25, 0.25, 0.25)},
    };
    const std::vector<SymOp> sg=Detected(FCC(), basis);

    // Crystal point group m-3m = O_h has 48 operations.
    EXPECT_EQ(sg.size(), 48u);

    // Fd-3m is non-symmorphic: inversion etc. carry a (1/4,1/4,1/4) glide/screw translation.
    EXPECT_FALSE(Symmorphic(sg));

    // Centrosymmetric -> time reversal adds nothing to the reciprocal-space ops.
    EXPECT_EQ(OnK(sg, false).size(), 48u);
    EXPECT_EQ(OnK(sg, true ).size(), 48u);

    // All 48 as {W|τ}: 24 glide ops carrying τ=(¼,¼,¼) (the non-symmorphic half) and 24 symmorphic ops with τ=0.
    int nGlide=0, nSymm=0;
    for (const auto& op : sg)
    {
        bool glide = fabs(op.tau.x)>1e-9 || fabs(op.tau.y)>1e-9 || fabs(op.tau.z)>1e-9;
        if (glide) { ++nGlide;
            EXPECT_NEAR(op.tau.x, 0.25, 1e-9); EXPECT_NEAR(op.tau.y, 0.25, 1e-9); EXPECT_NEAR(op.tau.z, 0.25, 1e-9); }
        else ++nSymm;
    }
    EXPECT_EQ(nGlide, 24);
    EXPECT_EQ(nSymm,  24);
}

TEST(CrystalOperations, SimpleCubic_monatomic_is_Oh_symmorphic)
{
    std::vector<AtomSite> basis = {{14, rvec3_t(0,0,0)}};
    const std::vector<SymOp> sg=Detected(Matrix3D<double>(), basis);  // identity cell = simple cubic a=1
    EXPECT_EQ(sg.size(), 48u);
    EXPECT_TRUE(Symmorphic(sg));   // all tau = 0
}

TEST(CrystalOperations, LowSymmetry_generic_cell_has_only_inversion)
{
    // A generic (triclinic) cell with a single atom: holohedry is only { E, i }.
    Matrix3D<double> A(1.0, 0.13, 0.09,
                       0.0, 1.31, 0.21,
                       0.0, 0.0,  1.07);
    std::vector<AtomSite> basis = {{14, rvec3_t(0,0,0)}};
    const std::vector<SymOp> sg=Detected(A, basis);
    EXPECT_EQ(sg.size(), 2u);   // E and inversion
}

//---------------------------------------------------------------------------------------
//  THE CELL AS STATED.  A crystal's group does not depend on which lattice vectors state it, so a sheared cell and a long supercell get the
//  operations spglib counts, and they close.  (The images of the lattice vectors were searched in [-2,2] only: a sheared fcc cell lost a third
//  of its operations and the rest did not close, so no solid run could start on it; a 1x1x3 supercell lost two thirds without a word.)
//
namespace
{
struct Crystal {const char* name; Matrix3D<double> A; std::vector<AtomSite> atoms;};
//! The same crystal on the cell A N (N integer, det >= 1): every atom of the old cell in each of the det N old cells the new one holds.
Crystal Restated(const Crystal& c, const Matrix3D<double>& N)
{
    const Matrix3D<double> Ni=Invert(N);
    Crystal out{c.name, c.A*N, {}};
    const int m=8;
    for (const AtomSite& a : c.atoms)
        for (int i=-m;i<=m;i++) for (int j=-m;j<=m;j++) for (int k=-m;k<=m;k++)
        {
            const rvec3_t f=Ni*(a.f+rvec3_t(i,j,k));
            if (f.x>=-1e-9 && f.x<1-1e-9 && f.y>=-1e-9 && f.y<1-1e-9 && f.z>=-1e-9 && f.z<1-1e-9) out.atoms.push_back({a.species, f});
        }
    return out;
}
void ExpectSpglibsGroup(const Crystal& c, const std::string& how)
{
    const auto spglib=MakeSpglibIdentifier()->Identify(c.A, c.atoms, 1e-5);
    ASSERT_TRUE(spglib) << c.name << ", " << how;
    const std::vector<SymOp> ours=Detected(c.A, c.atoms, 1e-5);
    EXPECT_EQ(ours.size(), spglib.Value().operations.size()) << c.name << ", " << how;
    EXPECT_TRUE(IsClosedGroup(ours)) << c.name << ", " << how;
}
std::vector<Crystal> Crystals()
{
    const double a=10.26;
    return {{"Si",      FCC(a), {{14, {0,0,0}}, {14, {0.25,0.25,0.25}}}},
            {"bcc Fe",  Matrix3D<double>(-a/2,a/2,a/2, a/2,-a/2,a/2, a/2,a/2,-a/2), {{26, {0,0,0}}}},
            {"cubic",   a*Matrix3D<double>(1,0,0, 0,1,0, 0,0,1), {{84, {0,0,0}}}},
            {"hexagonal", Matrix3D<double>(a,-a/2,0, 0,a*std::sqrt(3.0)/2,0, 0,0,1.3*a), {{12, {0,0,0}}}}};
}
}

TEST(CrystalOperations, AShearedCellHasTheWholeGroup)
{
    // Each shear adds lattice vectors to a lattice vector: the same crystal in cells nobody has reduced.
    const std::vector<Matrix3D<double>> shears={{1,0,1, 0,1,0, 0,0,1}, {1,-1,0, 0,1,0, 0,0,1}, {1,0,2, 0,1,0, 0,0,1}, {1,0,3, 0,1,-2, 0,0,1}, {1,1,0, 0,1,0, 2,2,1}};
    for (const Crystal& c : Crystals())
        for (size_t s=0;s<shears.size();s++) ExpectSpglibsGroup(Restated(c, shears[s]), "shear "+std::to_string(s));
}

TEST(CrystalOperations, ALongSupercellHasTheWholeGroup)
{
    const std::vector<Matrix3D<double>> cells={{1,0,0, 0,1,0, 0,0,3}, {1,0,0, 0,2,0, 0,0,3}, {1,0,0, 0,1,0, 0,0,6}};
    for (const Crystal& c : Crystals())
        for (size_t s=0;s<cells.size();s++) ExpectSpglibsGroup(Restated(c, cells[s]), "supercell "+std::to_string(s));
}

//! A translation that is a lattice vector up to roundoff is EXACTLY zero, wherever the first atom sits: rock salt with its first atom at the
//! body centre, whose image differences come out at 1 - 1e-7.
TEST(CrystalOperations, ATranslationWithinToleranceOfALatticeVectorIsZero)
{
    const double d=1e-7;
    const std::vector<SymOp> g=Detected(FCC(), {{17, {0.5+d,0.5,0.5-d}}, {11, {0,0,0}}});
    ASSERT_EQ(g.size(), 48u);
    for (const auto& op : g) EXPECT_TRUE(op.tau.x==0.0 && op.tau.y==0.0 && op.tau.z==0.0) << op.tau.x << " " << op.tau.y << " " << op.tau.z;
    EXPECT_TRUE(Symmorphic(g));
}

//---------------------------------------------------------------------------------------
//  Site stabilizers (the T2 site-group <-> angular-grid connection, SymmetryUpgradePlan §6).
//
//! Zinc blende (two species, no inversion): T_d, half of diamond's operations.  Its k points have no inversion either, until time reversal gives one.
TEST(CrystalOperations, TwoSpeciesAreToldApartAndTimeReversalAddsTheInversion)
{
    const std::vector<SymOp> sg=Detected(FCC(10.0), {{31,rvec3_t(0,0,0)}, {33,rvec3_t(0.25,0.25,0.25)}});
    EXPECT_EQ(sg.size(), 24u);
    EXPECT_EQ(Detected(FCC(10.0), {{33,rvec3_t(0,0,0)}, {33,rvec3_t(0.25,0.25,0.25)}}).size(), 48u);
    // Fluorite has the inversion, which exchanges its two F; half-Heusler puts two species there.
    auto fluorite=[](int one, int other){ return Detected(FCC(10.0), {{20,rvec3_t(0,0,0)}, {one,rvec3_t(0.25,0.25,0.25)}, {other,rvec3_t(0.75,0.75,0.75)}}).size(); };
    EXPECT_EQ(fluorite(9,9), 48u);
    EXPECT_EQ(fluorite(9,8), 24u);
    EXPECT_EQ(OnK(sg, false).size(), 24u);
    EXPECT_EQ(OnK(sg, true ).size(), 48u);
    EXPECT_EQ(OnK(Detected(FCC(10.0), {{14,rvec3_t(0,0,0)}})).size(), 48u) << "an inversion already there adds nothing";
}

//! The operations that keep a k point of zinc blende, asked of each in Cartesian coordinates: the textbook's counts.
TEST(CrystalOperations, TheOperationsThatKeepAKPointAreTheTextbooks)
{
    const auto A=FCC(10.0), At=Transpose(A), Bk=Invert(At);
    const std::vector<SymOp> sg=Detected(A, {{31,rvec3_t(0,0,0)}, {33,rvec3_t(0.25,0.25,0.25)}});
    struct Case {const char* name; rvec3_t k; size_t order;};
    for (const Case& c : {Case{"Gamma",{0,0,0},24}, Case{"X",{0.5,0.5,0},8}, Case{"L",{0.5,0.5,0.5},6}, Case{"W",{0.5,0.25,0.75},4}, Case{"general",{0.11,0.23,0.37},1}})
    {
        const rvec3_t k=Bk*c.k;
        std::vector<SymOp> lg;
        for (const SymOp& g : sg)
        {
            const rvec3_t moved=At*(A*g.W*Invert(A)*k-k);   // in units of the reciprocal lattice vectors
            if (std::ranges::all_of(std::array{moved.x, moved.y, moved.z}, [](double x) {return std::fabs(x-std::round(x))<1e-9;})) lg.push_back(g);
        }
        EXPECT_EQ(lg.size(), c.order) << c.name;
    }
}

//! A tolerance in bohr is one: a cell 0.05 bohr from a cube is a cube at 0.06 and none at 0.01.
TEST(CrystalOperations, TheToleranceIsInBohr)
{
    const Matrix3D<double> A(10,0,0, 0,10,0, 0,0,10.05);
    EXPECT_EQ(Detected(A, {{1,rvec3_t(0,0,0)}}, 0.01).size(), 16u);
    EXPECT_EQ(Detected(A, {{1,rvec3_t(0,0,0)}}, 0.06).size(), 48u);
}

TEST(CrystalOperations, SiteStabilizersPartitionTheGroup)
{
    // Diamond: both atom sites have the T_d site group (24 ops; orbit 2 = 48/24); a generic
    // position has only E; |orbit| * |stabilizer| == |group| throughout.
    std::vector<AtomSite> basis = {
        {14, rvec3_t(0.0,  0.0,  0.0 )},
        {14, rvec3_t(0.25, 0.25, 0.25)},
    };
    const std::vector<SymOp> sg=Detected(FCC(), basis);
    EXPECT_EQ(Keeping(rvec3_t(0.0 ,0.0 ,0.0 ), sg).size(), 24u);
    EXPECT_EQ(Keeping(rvec3_t(0.25,0.25,0.25), sg).size(), 24u);
    EXPECT_EQ(Keeping(rvec3_t(0.13,0.29,0.41), sg).size(), 1u);   // generic: E only

    // Monatomic simple cubic: the atom site carries the FULL O_h (orbit 1 = 48/48).
    std::vector<AtomSite> sc = {{14, rvec3_t(0,0,0)}};
    const std::vector<SymOp> cubic=Detected(Matrix3D<double>(), sc);
    EXPECT_EQ(Keeping(rvec3_t(0,0,0), cubic).size(), 48u);
}

//---------------------------------------------------------------------------------------
//  IBZ reduction.
//
TEST(BZReduction, SimpleCubic_2x2x2_gamma_folds_to_four)
{
    std::vector<AtomSite> basis = {{14, rvec3_t(0,0,0)}};
    const std::vector<SymOp> sg=Detected(Matrix3D<double>(), basis);   // O_h

    IBZMesh ibz = ReduceToIBZ(ivec3_t(2,2,2), rvec3_t(0,0,0), OnK(sg));

    // Orbits of {0,1/2}^3 under O_h: {000}, {00½}x3, {0½½}x3, {½½½} -> 4 reps.
    ASSERT_EQ(ibz.points.size(), 4u);

    std::vector<int> stars;
    for (const auto& p : ibz.points) stars.push_back(p.starSize);
    // scan order gives representatives (000),(00½),(0½½),(½½½) with sizes 1,3,3,1.
    EXPECT_EQ(stars[0], 1);
    EXPECT_EQ(stars[1], 3);
    EXPECT_EQ(stars[2], 3);
    EXPECT_EQ(stars[3], 1);

    EXPECT_NEAR(ibz.WeightSum(), 1.0, 1e-12);
    EXPECT_NEAR(ibz.points[0].weight, 1.0/8, 1e-12);
    EXPECT_NEAR(ibz.points[1].weight, 3.0/8, 1e-12);
}

TEST(BZReduction, FCC_4x4x4_gamma_partition_and_count)
{
    std::vector<AtomSite> basis = {
        {14, rvec3_t(0.0,  0.0,  0.0 )},
        {14, rvec3_t(0.25, 0.25, 0.25)},
    };
    const std::vector<SymOp> sg=Detected(FCC(), basis);

    IBZMesh ibz = ReduceToIBZ(ivec3_t(4,4,4), rvec3_t(0,0,0), OnK(sg));

    // Partition invariants: every grid point owned, star sizes sum to the full grid.
    ASSERT_EQ(ibz.FullSize(), 64u);
    for (int owner : ibz.ownerOfGrid)
    {
        EXPECT_GE(owner, 0);
        EXPECT_LT(owner, int(ibz.points.size()));
    }
    int total = 0;
    for (const auto& p : ibz.points) total += p.starSize;
    EXPECT_EQ(total, 64);
    EXPECT_NEAR(ibz.WeightSum(), 1.0, 1e-12);

    // FCC 4x4x4 Gamma-centred reduces to the textbook 8 irreducible k-points.
    EXPECT_EQ(ibz.points.size(), 8u);
}

//! What the irreducible points are for: the weighted mean of a function with the crystal's symmetry is its mean over the whole mesh, shifted or not, and with
//! unequal divisions.
TEST(BZReduction, TheWeightedMeanIsTheMeanOverTheWholeMesh)
{
    const std::vector<SymOp> sg=Detected(Matrix3D<double>(5,0,0, 0,5,0, 0,0,5), {{1,rvec3_t(0,0,0)}});
    auto f=[](const rvec3_t& k)
    {
        const double x=std::cos(2*π*k.x), y=std::cos(2*π*k.y), z=std::cos(2*π*k.z);
        return std::exp(0.7*(x+y+z)+0.4*x*y*z);
    };
    struct Case {ivec3_t N; rvec3_t shift; size_t points;};
    for (const Case& c : {Case{{4,4,4},{0,0,0},10}, Case{{4,4,4},{0.5,0.5,0.5},4}, Case{{4,4,4},{0,0.5,0},0}, Case{{2,3,2},{0,0.5,0.5},0}, Case{{3,3,2},{0,0,0.5},0}})
    {
        const IBZMesh m=ReduceToIBZ(c.N, c.shift, OnK(sg));
        if (c.points) EXPECT_EQ(m.points.size(), c.points);
        double folded=0, whole=0;
        for (const auto& p : m.points) folded+=p.weight*f(p.k);
        for (int x=0;x<c.N.x;x++) for (int y=0;y<c.N.y;y++) for (int z=0;z<c.N.z;z++)
            whole+=f(rvec3_t((x+c.shift.x)/c.N.x, (y+c.shift.y)/c.N.y, (z+c.shift.z)/c.N.z))/double(c.N.x*c.N.y*c.N.z);
        EXPECT_NEAR(folded, whole, 1e-13) << c.N.x << c.N.y << c.N.z << " shift " << c.shift.x << " " << c.shift.y << " " << c.shift.z;
    }
}

TEST(BZReduction, IdentityOps_do_not_fold)
{
    // With only E, no folding: every grid point is its own star.
    std::vector<Matrix3D<double>> onlyE = { Matrix3D<double>() };
    IBZMesh ibz = ReduceToIBZ(ivec3_t(2,2,2), rvec3_t(0,0,0), onlyE);
    EXPECT_EQ(ibz.points.size(), 8u);
    EXPECT_NEAR(ibz.WeightSum(), 1.0, 1e-12);
    for (const auto& p : ibz.points) EXPECT_EQ(p.starSize, 1);
}

//---------------------------------------------------------------------------------------
//  §7-step-7 S1: the collinear magnetic (Shubnikov) group (doc/SymmetryUpgradePlan.md).
//
//  Fixture: the MnO AFM-II rhombohedral cell -- the chemical rocksalt cell DOUBLED along [111];
//  Mn sublattices at (0,0,0) [+m] and (1/2,1/2,1/2) [-m], O (non-magnetic, spin=0) at 1/4 and 3/4.
//  The doubling is the point: the translation {E|1/2,1/2,1/2} exchanges the sublattices, and with a flip it IS the mirror m1=-m2.
namespace
{
Matrix3D<double> MnOCell(double a=8.40)
{
    return Matrix3D<double>(a,   a/2, a/2,
                            a/2, a,   a/2,
                            a/2, a/2, a);
}
const std::vector<AtomSite> kMnO={{25, rvec3_t(0.0 ,0.0 ,0.0 )}, {25, rvec3_t(0.5 ,0.5 ,0.5 )}, {8, rvec3_t(0.25,0.25,0.25)}, {8, rvec3_t(0.75,0.75,0.75)}};
//! The operations with the moments \a s1 and \a s2 on the two Mn; an O has none.
std::vector<SymOp> MnOOps(int s1, int s2) {return Detected(MnOCell(), kMnO, 1e-6, {s1,s2,0,0});}
bool IsOp(const SymOp& op, const Matrix3D<double>& W, const rvec3_t& tau, SpinAction s)
{
    if (op.sigma!=s) return false;
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) if (fabs(op.W(i,j)-W(i,j))>1e-9) return false;
    for (int c=0;c<3;c++)
    {
        double d=(&op.tau.x)[c]-(&tau.x)[c]; d-=floor(d+0.5);
        if (fabs(d)>1e-6) return false;
    }
    return true;
}
} //anon

TEST(Shubnikov, MnO_AFM2_SplitsIntoSixNoneSixFlipPerCoset)
{
    // The cell is the chemical one doubled, so without moments it has 12 rotations times 2 translations, and the moments give each its action on the spin.
    const size_t nGrey=Detected(MnOCell(), kMnO).size();
    EXPECT_EQ(nGrey, 24u);
    const auto M=MnOOps(+1,-1);
    ASSERT_EQ(M.size(), nGrey);
    size_t nNone=0, nFlip=0;
    for (const auto& op : M) (op.sigma==SpinAction::None ? nNone : nFlip)++;
    EXPECT_EQ(nNone, nGrey/2);                             // the AFM decoration splits it exactly in half
    EXPECT_EQ(nFlip, nGrey/2);

    // The two named ops the machinery exists for: the identity, and the ANTI-TRANSLATION
    // {E|1/2,1/2,1/2}*Flip = the sublattice mirror m1=-m2.
    Matrix3D<double> E; // identity
    bool haveId=false, haveAnti=false;
    for (const auto& op : M)
    {
        haveId   = haveId   || IsOp(op, E, rvec3_t(0,0,0),       SpinAction::None);
        haveAnti = haveAnti || IsOp(op, E, rvec3_t(0.5,0.5,0.5), SpinAction::Flip);
    }
    EXPECT_TRUE(haveId);
    EXPECT_TRUE(haveAnti) << "the anti-translation (the m1=-m2 mirror) must be in the Shubnikov group";
}

TEST(Shubnikov, GroupClosure_AFM2)
{
    // {W1|t1,s1}.{W2|t2,s2} = {W1 W2 | W1 t2 + t1, s1 xor s2} must land in the set (M is a group).
    const auto M=MnOOps(+1,-1);
    for (const auto& p : M)
        for (const auto& q : M)
        {
            Matrix3D<double> W = p.W*q.W;
            rvec3_t          t = p.W*q.tau + p.tau;
            SpinAction       s = (p.sigma==q.sigma) ? SpinAction::None : SpinAction::Flip;
            bool member=false;
            for (const auto& r : M) if (IsOp(r, W, t, s)) { member=true; break; }
            ASSERT_TRUE(member) << "Shubnikov set is not closed under composition";
        }
}

TEST(Shubnikov, UndecoratedAndFMBasesGiveAllNone)
{
    // No decoration (all spin=0): the grey group, every coset sigma=None, nothing dropped.
    const auto G=MnOOps(0,0);
    ASSERT_EQ(G.size(), 24u);
    for (const auto& op : G) EXPECT_EQ(op.sigma, SpinAction::None);

    // FM decoration (+,+): every op still maps + onto +, so again all None -- including the plain
    // translation {E|1/2,1/2,1/2} (None here, Flip under AFM: the SAME spatial op classifies
    // differently per ordering).
    const auto F=MnOOps(+1,+1);
    ASSERT_EQ(F.size(), G.size());
    for (const auto& op : F) EXPECT_EQ(op.sigma, SpinAction::None);
}

TEST(Shubnikov, AnIncompatibleDecorationDropsOps)
{
    // A FERRI-style decoration on a cell whose geometry demands equivalence: tag the two Mn with
    // UNEQUAL magnitudes' signs is not expressible here (spin is a sign), so instead break the
    // pattern with a THIRD magnetic site: simple-cubic 3-atom chain cell, spins (+,+,-) -- the
    // translation by 1/3 maps + onto + and + onto -, satisfying NEITHER rule: it must be dropped,
    // while the identity survives.  (Geometry: a=1 cubic cell, one species at z=0,1/3,2/3.)
    Matrix3D<double> A(1.0, 0.0, 0.0,  0.0, 1.0, 0.0,  0.0, 0.0, 3.0);
    const auto M=Detected(A, {{25, rvec3_t(0,0,0)}, {25, rvec3_t(0,0,1.0/3.0)}, {25, rvec3_t(0,0,2.0/3.0)}}, 1e-6, {+1,+1,-1});
    // The 1/3 and 2/3 translations must be gone; the identity must remain.
    Matrix3D<double> E;
    bool haveId=false;
    for (const auto& op : M)
    {
        haveId = haveId || IsOp(op, E, rvec3_t(0,0,0), SpinAction::None);
        EXPECT_FALSE(IsOp(op, E, rvec3_t(0,0,1.0/3.0), SpinAction::None));
        EXPECT_FALSE(IsOp(op, E, rvec3_t(0,0,1.0/3.0), SpinAction::Flip));
        EXPECT_FALSE(IsOp(op, E, rvec3_t(0,0,2.0/3.0), SpinAction::None));
        EXPECT_FALSE(IsOp(op, E, rvec3_t(0,0,2.0/3.0), SpinAction::Flip));
    }
    EXPECT_TRUE(haveId);
}

//---------------------------------------------------------------------------------------
//  A density and a magnetization at the four atoms, averaged over the magnetic group and over the group that forgets the moments.
//
TEST(Shubnikov, TheMeanKeepsTheStaggeredPatternAndTheGreyGroupErasesIt)
{
    const std::vector<SymOp> M=MnOOps(+1,-1);
    std::vector<int> species; std::vector<rvec3_t> pts;
    for (const AtomSite& a : kMnO) {species.push_back(a.species); pts.push_back(a.f);}
    const auto related=[&](const std::vector<SymOp>& ops)
        {return StructureSymmetry::Detect(MnOCell(), species, pts, ops, 1e-6).TakeValue()->RelatedPoints(pts, 1e-9).TakeValue();};

    const auto f = related(M);
    ASSERT_EQ(f->NumSets(), 2u);                 // {Mn1,Mn2} and {O1,O2}: the flips JOIN the sublattices
    // The oxygen sites are left in place by the inversion that swaps the sublattices, a flip, so m(O) is zero exactly; no flip can leave a magnetic site in place.
    EXPECT_FALSE(f->IsFixedByAFlip(0)); EXPECT_FALSE(f->IsFixedByAFlip(1));
    EXPECT_TRUE (f->IsFixedByAFlip(2)); EXPECT_TRUE (f->IsFixedByAFlip(3));

    rvec_t rho{1,1,1,1}, exact{+0.7, -0.7, 0.0, 0.0}, off{+0.70, -0.65, +0.01, -0.02}, grey{+0.70, -0.65, 0.0, 0.0};
    f->AverageSpin(rho, exact);                  // the staggered pattern stays as it is
    EXPECT_NEAR(exact[0], +0.7, 1e-12); EXPECT_NEAR(exact[1], -0.7, 1e-12); EXPECT_EQ(exact[2], 0.0); EXPECT_EQ(exact[3], 0.0);
    f->AverageSpin(rho, off);                    // a disturbed one goes back to it
    EXPECT_NEAR(off[0], +0.675, 1e-12); EXPECT_NEAR(off[1], -0.675, 1e-12); EXPECT_EQ(off[2], 0.0); EXPECT_EQ(off[3], 0.0);

    // The same operations without their action on the spin erase it.
    std::vector<SymOp> forgetful=M;
    for (SymOp& op : forgetful) op.sigma=SpinAction::None;
    related(forgetful)->AverageSpin(rho, grey);
    EXPECT_NEAR(grey[0], 0.025, 1e-12); EXPECT_NEAR(grey[1], 0.025, 1e-12);
}

//---------------------------------------------------------------------------------------
//  NEAREST, NOT FIRST (2026-11-01): the match tolerance is absolute, and an atom-centred mesh's innermost RadialSphere
//  holds DISTINCT points closer than it (O2 box: a mirror pair across y=z 7.5e-9 apart in fractional units, tol
//  1e-8).  First-hit matching sent E of one point onto its twin -- 9-member orbits under 16 ops and a rep with
//  no mapping op, which the Shubnikov star-average then asserted on.  Here: E and the y<->z mirror on such a pair.
//
TEST(Fold, ANearTwinInsideTheToleranceIsNotMistakenForThePointItself)
{
    const SymOp E   {Matrix3D<double>(1,0,0, 0,1,0, 0,0,1), rvec3_t(0,0,0)};
    const SymOp swap{Matrix3D<double>(1,0,0, 0,0,1, 0,1,0), rvec3_t(0,0,0)};
    const std::vector<SymOp> ops{E, swap};
    const double tol=1e-8, d=2.5e-9;                       // |a-b| = sqrt(2)*2d ~ 7e-9 < tol
    const std::vector<rvec3_t> pts{rvec3_t(0.3, 0.5+d, 0.5-d), rvec3_t(0.3, 0.5-d, 0.5+d)};
    for (const Fold& f : {FoldPoints(pts, ops, tol, true), FoldPoints(pts, ops, tol)})
    {
        ASSERT_EQ(f.Reps(), 1u) << "the mirror pair is ONE orbit";
        ASSERT_EQ(f.members[0].size(), 2u);
        for (auto [m, o] : f.members[0])
        {
            ASSERT_GE(o, 0) << "point " << m << ": every edge names its op";
            EXPECT_EQ(o, m) << "point 0 is reached by E (op 0), its twin by the mirror (op 1)";
        }
    }
}
