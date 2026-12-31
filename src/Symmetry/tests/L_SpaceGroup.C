// File: Symmetry/tests/L_SpaceGroup.C  Crystal space-group detection + IBZ reduction (Tier A).
#include <gtest/gtest.h>
#include <vector>
import qchem.Symmetry.Lattice_3D.SpaceGroup;
import qchem.Symmetry.Lattice_3D.Fold;
import qchem.Symmetry.Lattice_3D.Internal.BZReduction;
import qchem.Constants;   // π
import qchem.Symmetry.Lattice_3D.CrystalIdentifier;   // spglib: the independent count of the operations
using namespace qchem;
using namespace qchem::Symmetry::Lattice_3D;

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
TEST(SpaceGroup, FCC_Si_diamond_is_Oh_nonsymmorphic)
{
    // Diamond Si: FCC lattice, two-atom basis at (0,0,0) and (1/4,1/4,1/4) (primitive coords).
    std::vector<AtomSite> basis = {
        {14, rvec3_t(0.0,  0.0,  0.0 )},
        {14, rvec3_t(0.25, 0.25, 0.25)},
    };
    SpaceGroup sg = SpaceGroup::Detect(FCC(), basis);

    // Crystal point group m-3m = O_h has 48 operations.
    EXPECT_EQ(sg.Order(), 48u);

    // Fd-3m is non-symmorphic: inversion etc. carry a (1/4,1/4,1/4) glide/screw translation.
    EXPECT_FALSE(sg.isSymmorphic());

    // Centrosymmetric -> time reversal adds nothing to the reciprocal-space ops.
    EXPECT_EQ(sg.ReciprocalPointOps(false).size(), 48u);
    EXPECT_EQ(sg.ReciprocalPointOps(true ).size(), 48u);

    // All 48 as {W|τ}: 24 glide ops carrying τ=(¼,¼,¼) (the non-symmorphic half) and 24 symmorphic ops with τ=0.
    int nGlide=0, nSymm=0;
    for (const auto& op : sg.Ops())
    {
        bool glide = fabs(op.tau.x)>1e-9 || fabs(op.tau.y)>1e-9 || fabs(op.tau.z)>1e-9;
        if (glide) { ++nGlide;
            EXPECT_NEAR(op.tau.x, 0.25, 1e-9); EXPECT_NEAR(op.tau.y, 0.25, 1e-9); EXPECT_NEAR(op.tau.z, 0.25, 1e-9); }
        else ++nSymm;
    }
    EXPECT_EQ(nGlide, 24);
    EXPECT_EQ(nSymm,  24);
}

TEST(SpaceGroup, SimpleCubic_monatomic_is_Oh_symmorphic)
{
    std::vector<AtomSite> basis = {{14, rvec3_t(0,0,0)}};
    SpaceGroup sg = SpaceGroup::Detect(Matrix3D<double>(), basis);  // identity cell = simple cubic a=1
    EXPECT_EQ(sg.Order(), 48u);
    EXPECT_TRUE(sg.isSymmorphic());   // all tau = 0
}

TEST(SpaceGroup, LowSymmetry_generic_cell_has_only_inversion)
{
    // A generic (triclinic) cell with a single atom: holohedry is only { E, i }.
    Matrix3D<double> A(1.0, 0.13, 0.09,
                       0.0, 1.31, 0.21,
                       0.0, 0.0,  1.07);
    std::vector<AtomSite> basis = {{14, rvec3_t(0,0,0)}};
    SpaceGroup sg = SpaceGroup::Detect(A, basis);
    EXPECT_EQ(sg.Order(), 2u);   // E and inversion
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
    for (const SpaceGroup& g : {SpaceGroup::Detect(c.A, c.atoms, 1e-6), SpaceGroup::DetectWithin(c.A, c.atoms, 1e-5)})
    {
        EXPECT_EQ(g.Order(), spglib.Value().operations.size()) << c.name << ", " << how;
        EXPECT_TRUE(IsClosedGroup(g.Ops())) << c.name << ", " << how;
    }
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

TEST(SpaceGroup, AShearedCellHasTheWholeGroup)
{
    // Each shear adds lattice vectors to a lattice vector: the same crystal in cells nobody has reduced.
    const std::vector<Matrix3D<double>> shears={{1,0,1, 0,1,0, 0,0,1}, {1,-1,0, 0,1,0, 0,0,1}, {1,0,2, 0,1,0, 0,0,1}, {1,0,3, 0,1,-2, 0,0,1}, {1,1,0, 0,1,0, 2,2,1}};
    for (const Crystal& c : Crystals())
        for (size_t s=0;s<shears.size();s++) ExpectSpglibsGroup(Restated(c, shears[s]), "shear "+std::to_string(s));
}

TEST(SpaceGroup, ALongSupercellHasTheWholeGroup)
{
    const std::vector<Matrix3D<double>> cells={{1,0,0, 0,1,0, 0,0,3}, {1,0,0, 0,2,0, 0,0,3}, {1,0,0, 0,1,0, 0,0,6}};
    for (const Crystal& c : Crystals())
        for (size_t s=0;s<cells.size();s++) ExpectSpglibsGroup(Restated(c, cells[s]), "supercell "+std::to_string(s));
}

//! A translation that is a lattice vector up to roundoff is EXACTLY zero, wherever the first atom sits: rock salt with its first atom at the
//! body centre, whose image differences come out at 1 - 1e-7.
TEST(SpaceGroup, ATranslationWithinToleranceOfALatticeVectorIsZero)
{
    const double d=1e-7;
    const SpaceGroup g=SpaceGroup::Detect(FCC(), {{17, {0.5+d,0.5,0.5-d}}, {11, {0,0,0}}});
    ASSERT_EQ(g.Order(), 48u);
    for (const auto& op : g.Ops()) EXPECT_TRUE(op.tau.x==0.0 && op.tau.y==0.0 && op.tau.z==0.0) << op.tau.x << " " << op.tau.y << " " << op.tau.z;
    EXPECT_TRUE(g.isSymmorphic());
}

//---------------------------------------------------------------------------------------
//  Site stabilizers (the T2 site-group <-> angular-grid connection, SymmetryUpgradePlan §6).
//
//! Zinc blende (two species, no inversion): T_d, half of diamond's operations.  Its k points have no inversion either, until time reversal gives one.
TEST(SpaceGroup, TwoSpeciesAreToldApartAndTimeReversalAddsTheInversion)
{
    const SpaceGroup sg=SpaceGroup::Detect(FCC(10.0), {{31,rvec3_t(0,0,0)}, {33,rvec3_t(0.25,0.25,0.25)}});
    EXPECT_EQ(sg.Order(), 24u);
    EXPECT_EQ(SpaceGroup::Detect(FCC(10.0), {{33,rvec3_t(0,0,0)}, {33,rvec3_t(0.25,0.25,0.25)}}).Order(), 48u);
    // Fluorite has the inversion, which exchanges its two F; half-Heusler puts two species there.
    auto fluorite=[](int one, int other){ return SpaceGroup::Detect(FCC(10.0), {{20,rvec3_t(0,0,0)}, {one,rvec3_t(0.25,0.25,0.25)}, {other,rvec3_t(0.75,0.75,0.75)}}).Order(); };
    EXPECT_EQ(fluorite(9,9), 48u);
    EXPECT_EQ(fluorite(9,8), 24u);
    EXPECT_EQ(sg.ReciprocalPointOps(false).size(), 24u);
    EXPECT_EQ(sg.ReciprocalPointOps(true ).size(), 48u);
    EXPECT_EQ(SpaceGroup::Detect(FCC(10.0), {{14,rvec3_t(0,0,0)}}).ReciprocalPointOps(true).size(), 48u) << "an inversion already there adds nothing";
}

//! The operations that keep a k point of zinc blende: the textbook's counts, and each operation checked in Cartesian coordinates.
TEST(SpaceGroup, TheLittleGroupOfAKPointIsTheTextbooks)
{
    const auto A=FCC(10.0), At=Transpose(A), Bk=Invert(At);
    const SpaceGroup sg=SpaceGroup::Detect(A, {{31,rvec3_t(0,0,0)}, {33,rvec3_t(0.25,0.25,0.25)}});
    struct Case {const char* name; rvec3_t k; size_t order;};
    for (const Case& c : {Case{"Gamma",{0,0,0},24}, Case{"X",{0.5,0.5,0},8}, Case{"L",{0.5,0.5,0.5},6}, Case{"W",{0.5,0.25,0.75},4}, Case{"general",{0.11,0.23,0.37},1}})
    {
        const auto lg=sg.LittleGroup(c.k, 1e-9);
        EXPECT_EQ(lg.size(), c.order) << c.name;
        for (const auto& g : lg)
        {
            const rvec3_t k=Bk*c.k, moved=At*(A*g.W*Invert(A)*k-k);   // in units of the reciprocal lattice vectors
            for (double x : {moved.x, moved.y, moved.z}) EXPECT_NEAR(x, std::round(x), 1e-12) << c.name;
        }
    }
}

//! A tolerance in bohr is one: a cell 0.05 bohr from a cube is a cube at 0.06 and none at 0.01.
TEST(SpaceGroup, DetectWithinReadsItsToleranceInBohr)
{
    const Matrix3D<double> A(10,0,0, 0,10,0, 0,0,10.05);
    EXPECT_EQ(SpaceGroup::DetectWithin(A, {{1,rvec3_t(0,0,0)}}, 0.01).Order(), 16u);
    EXPECT_EQ(SpaceGroup::DetectWithin(A, {{1,rvec3_t(0,0,0)}}, 0.06).Order(), 48u);
}

TEST(SpaceGroup, SiteStabilizersPartitionTheGroup)
{
    // Diamond: both atom sites have the T_d site group (24 ops; orbit 2 = 48/24); a generic
    // position has only E; |orbit| * |stabilizer| == |group| throughout.
    std::vector<AtomSite> basis = {
        {14, rvec3_t(0.0,  0.0,  0.0 )},
        {14, rvec3_t(0.25, 0.25, 0.25)},
    };
    SpaceGroup sg = SpaceGroup::Detect(FCC(), basis);
    EXPECT_EQ(sg.SiteStabilizer(rvec3_t(0.0 ,0.0 ,0.0 )).size(), 24u);
    EXPECT_EQ(sg.SiteStabilizer(rvec3_t(0.25,0.25,0.25)).size(), 24u);
    EXPECT_EQ(sg.SiteStabilizer(rvec3_t(0.13,0.29,0.41)).size(), 1u);   // generic: E only

    // Monatomic simple cubic: the atom site carries the FULL O_h (orbit 1 = 48/48).
    std::vector<AtomSite> sc = {{14, rvec3_t(0,0,0)}};
    SpaceGroup cubic = SpaceGroup::Detect(Matrix3D<double>(), sc);
    EXPECT_EQ(cubic.SiteStabilizer(rvec3_t(0,0,0)).size(), 48u);
}

//---------------------------------------------------------------------------------------
//  IBZ reduction.
//
TEST(BZReduction, SimpleCubic_2x2x2_gamma_folds_to_four)
{
    std::vector<AtomSite> basis = {{14, rvec3_t(0,0,0)}};
    SpaceGroup sg = SpaceGroup::Detect(Matrix3D<double>(), basis);   // O_h

    IBZMesh ibz = ReduceToIBZ(ivec3_t(2,2,2), rvec3_t(0,0,0), sg.ReciprocalPointOps());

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
    SpaceGroup sg = SpaceGroup::Detect(FCC(), basis);

    IBZMesh ibz = ReduceToIBZ(ivec3_t(4,4,4), rvec3_t(0,0,0), sg.ReciprocalPointOps());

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
    const SpaceGroup sg=SpaceGroup::Detect(Matrix3D<double>(5,0,0, 0,5,0, 0,0,5), {{1,rvec3_t(0,0,0)}});
    auto f=[](const rvec3_t& k)
    {
        const double x=std::cos(2*π*k.x), y=std::cos(2*π*k.y), z=std::cos(2*π*k.z);
        return std::exp(0.7*(x+y+z)+0.4*x*y*z);
    };
    struct Case {ivec3_t N; rvec3_t shift; size_t points;};
    for (const Case& c : {Case{{4,4,4},{0,0,0},10}, Case{{4,4,4},{0.5,0.5,0.5},4}, Case{{4,4,4},{0,0.5,0},0}, Case{{2,3,2},{0,0.5,0.5},0}, Case{{3,3,2},{0,0,0.5},0}})
    {
        const IBZMesh m=ReduceToIBZ(c.N, c.shift, sg.ReciprocalPointOps(true));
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
//  The doubling is the point: Detect keeps ONE tau coset per W, so the pure ANTI-TRANSLATION
//  {E|1/2,1/2,1/2} -- which paired with Flip IS the sublattice mirror m1=-m2 -- exists only through
//  ShubnikovOps' own coset re-enumeration.
namespace
{
Matrix3D<double> MnOCell(double a=8.40)
{
    return Matrix3D<double>(a,   a/2, a/2,
                            a/2, a,   a/2,
                            a/2, a/2, a);
}
std::vector<AtomSite> MnOBasis(int s1, int s2)   // the two Mn sublattice spins; O stays spin=0
{
    return { {25, rvec3_t(0.0 ,0.0 ,0.0 ), s1},
             {25, rvec3_t(0.5 ,0.5 ,0.5 ), s2},
             { 8, rvec3_t(0.25,0.25,0.25), 0 },
             { 8, rvec3_t(0.75,0.75,0.75), 0 } };
}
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
    std::vector<AtomSite> afm = MnOBasis(+1,-1);
    SpaceGroup sg = SpaceGroup::Detect(MnOCell(), afm);   // detection ignores the spin decoration
    // ⚠ THESE COUNTS CHANGED 2026-09-07, AND THE NEW ONES ARE THE PHYSICAL ONES.  Detect used to keep one
    // tau coset per W ("the primitive-cell assumption") and reported 12 here; the MnO AFM-II cell is a
    // DOUBLED chemical cell, so the species-only basis it detects on is NON-primitive and the second coset
    // -- containing the anti-translation -- is a real symmetry it was discarding.  Detect now keeps every
    // coset (doc/SymmetryUpgradePlan.md "SUPERCELLS"), so the grey group it reports is the whole 24.
    const size_t nGrey = sg.Order();                       // 12 W x 2 chemical-lattice cosets
    EXPECT_EQ(nGrey, 24u);

    auto M = sg.ShubnikovOps(afm);
    // ⇒ AND THE INVARIANT IS NOW THE CLEANER ONE: the Shubnikov group has the SAME (W,tau) pairs as the
    // detected grey group -- the decoration only assigns each one a sigma.  It used to read 2*nGrey
    // because ShubnikovOps was recovering the coset Detect had thrown away.
    ASSERT_EQ(M.size(), nGrey);
    size_t nNone=0, nFlip=0;
    for (const auto& op : M) (op.sigma==SpinAction::None ? nNone : nFlip)++;
    EXPECT_EQ(nNone, nGrey/2);                             // the AFM decoration splits it exactly in half
    EXPECT_EQ(nFlip, nGrey/2);

    // The two named ops the machinery exists for: the identity, and the ANTI-TRANSLATION
    // {E|1/2,1/2,1/2}*Flip = the sublattice mirror m1=-m2 (invisible to Detect's one-coset rule).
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
    std::vector<AtomSite> afm = MnOBasis(+1,-1);
    SpaceGroup sg = SpaceGroup::Detect(MnOCell(), afm);
    auto M = sg.ShubnikovOps(afm);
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
    std::vector<AtomSite> grey = MnOBasis(0,0);
    SpaceGroup sg = SpaceGroup::Detect(MnOCell(), grey);
    auto G = sg.ShubnikovOps(grey);
    ASSERT_EQ(G.size(), sg.Order());     // same (W,tau) pairs, sigma assigned by the decoration (see above)
    for (const auto& op : G) EXPECT_EQ(op.sigma, SpinAction::None);

    // FM decoration (+,+): every op still maps + onto +, so again all None -- including the plain
    // translation {E|1/2,1/2,1/2} (None here, Flip under AFM: the SAME spatial op classifies
    // differently per ordering, which is exactly what CommonOps below must respect).
    std::vector<AtomSite> fm = MnOBasis(+1,+1);
    auto F = SpaceGroup::Detect(MnOCell(), fm).ShubnikovOps(fm);
    ASSERT_EQ(F.size(), G.size());
    for (const auto& op : F) EXPECT_EQ(op.sigma, SpinAction::None);
}

TEST(Shubnikov, CommonOpsOfAFMAndFMKeepOnlySublatticePreservingOps)
{
    // The §3 ordering-search subgroup: impose only what BOTH candidate orderings share, so the SCF
    // still chooses between them.  AFM-II and FM share the 12 sublattice-PRESERVING ops (None in
    // both); the 12 sublattice-swapping ops differ in sigma (Flip vs None) and must be excluded.
    std::vector<AtomSite> afm = MnOBasis(+1,-1), fm = MnOBasis(+1,+1);
    SpaceGroup sg = SpaceGroup::Detect(MnOCell(), afm);
    auto Mafm = sg.ShubnikovOps(afm);
    auto Mfm  = sg.ShubnikovOps(fm);
    auto C    = CommonOps({Mafm, Mfm});
    ASSERT_EQ(C.size(), 12u);
    for (const auto& op : C) EXPECT_EQ(op.sigma, SpinAction::None);
    // ...and the excluded half really is the swap half: no common op moves Mn1 off its sublattice.
    for (const auto& op : C)
    {
        rvec3_t g = op.W*rvec3_t(0,0,0) + op.tau;   // image of Mn1
        double d[3]={g.x-floor(g.x+0.5), g.y-floor(g.y+0.5), g.z-floor(g.z+0.5)};
        EXPECT_LT(fabs(d[0])+fabs(d[1])+fabs(d[2]), 1e-6) << "a common op must fix the Mn1 sublattice";
    }
}

TEST(Shubnikov, AnIncompatibleDecorationDropsOps)
{
    // A FERRI-style decoration on a cell whose geometry demands equivalence: tag the two Mn with
    // UNEQUAL magnitudes' signs is not expressible here (spin is a sign), so instead break the
    // pattern with a THIRD magnetic site: simple-cubic 3-atom chain cell, spins (+,+,-) -- the
    // translation by 1/3 maps + onto + and + onto -, satisfying NEITHER rule: it must be dropped,
    // while the identity survives.  (Geometry: a=1 cubic cell, one species at z=0,1/3,2/3.)
    Matrix3D<double> A(1.0, 0.0, 0.0,  0.0, 1.0, 0.0,  0.0, 0.0, 3.0);
    std::vector<AtomSite> ferri = { {25, rvec3_t(0,0,0.0      ), +1},
                                    {25, rvec3_t(0,0,1.0/3.0  ), +1},
                                    {25, rvec3_t(0,0,2.0/3.0  ), -1} };
    SpaceGroup sg = SpaceGroup::Detect(A, ferri);
    auto M = sg.ShubnikovOps(ferri);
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
//  S2: the channel-pair star-average primitives (doc/SymmetryUpgradePlan.md §7 step 7).
//  The pair diagonalizes sigma: rho_tot is EVEN under Flip (plain SymmetrizeValues), the
//  magnetization m = rho_up - rho_dn is ODD (SymmetrizeValuesSigned, chi = -1 on Flip edges).
//
TEST(Shubnikov, SignedFoldFixesTheStaggeredPatternAndGreyErasesIt)
{
    std::vector<AtomSite> afm = MnOBasis(+1,-1);
    SpaceGroup sg = SpaceGroup::Detect(MnOCell(), afm);
    auto M = sg.ShubnikovOps(afm);
    std::vector<SpinAction> sigmas; for (const auto& op : M) sigmas.push_back(op.sigma);

    // The four sites as the (invariant) point set; m sampled AT the sites.
    std::vector<rvec3_t> pts = { afm[0].f, afm[1].f, afm[2].f, afm[3].f };
    Fold f = FoldPointsPeriodic(pts, M, 1e-9);
    ASSERT_EQ(f.Reps(), 2u);                 // {Mn1,Mn2} and {O1,O2}: the flip ops JOIN the sublattices

    // The odd-field audit: the O sites are FIXED by the sublattice-swapping inversion (a Flip op),
    // so m(O) == 0 exactly; the Mn sites are never flip-fixed (a flip op fixing a magnetic site
    // would need s = -s).
    auto fixed = FlipFixedPointsPeriodic(pts, M, 1e-9);
    EXPECT_EQ(int(fixed[0]), 0); EXPECT_EQ(int(fixed[1]), 0);
    EXPECT_EQ(int(fixed[2]), 1); EXPECT_EQ(int(fixed[3]), 1);

    // The EXACT staggered pattern is a fixed point of the signed projector...
    std::vector<double> m = {+0.7, -0.7, 0.0, 0.0};
    SymmetrizeValuesSigned(f, sigmas, m);
    EXPECT_NEAR(m[0], +0.7, 1e-12); EXPECT_NEAR(m[1], -0.7, 1e-12);
    EXPECT_NEAR(m[2],  0.0, 1e-12); EXPECT_NEAR(m[3],  0.0, 1e-12);

    // ...a PERTURBED pattern projects back onto the mirror (audit-flagged points zeroed first)...
    std::vector<double> p = {+0.70, -0.65, +0.01, -0.02};
    for (size_t i=0;i<p.size();++i) if (fixed[i]) p[i]=0.0;
    SymmetrizeValuesSigned(f, sigmas, p);
    EXPECT_NEAR(p[0], +0.675, 1e-12); EXPECT_NEAR(p[1], -0.675, 1e-12);
    EXPECT_NEAR(p[2],  0.0,   1e-12); EXPECT_NEAR(p[3],  0.0,   1e-12);

    // ...and the PLAIN (grey) average over the same fold ERASES the staggering -- the unit-level
    // form of "the grey group would average the AFM away", the reason ShubnikovOps exists.
    std::vector<double> g = {+0.70, -0.65, 0.0, 0.0};
    SymmetrizeValues(f, g);
    EXPECT_NEAR(g[0], 0.025, 1e-12); EXPECT_NEAR(g[1], 0.025, 1e-12);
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
    for (const Fold& f : {FoldPointsPeriodic(pts, ops, tol), FoldPoints(pts, ops, tol)})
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
