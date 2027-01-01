// File: SymQN.C  Unite tests for symmetrys and QN classes

#include "gtest/gtest.h"
#include <set>
#include <map>
#include <vector>
#include <string>
#include <iostream>
import qchem.Symmetry.Orbital; 
import qchem.Symmetry.Factory;
import qchem.Symmetry.Atom.Spherical;
import qchem.Blaze;
import qchem.Symmetry.Internal.Unit;                 // UnitQN (a C1 block, for the Invariant selection rule)
import qchem.Symmetry.Lattice_3D.BlochQN;   // MeshShift / IsShiftOf / CommensurateShifts (LinearResponsePlan S1)
import qchem.Symmetry.Molecule.Irrep;       // point-group irreps, for the index-space key
import qchem.Symmetry.Irrep;
using namespace qchem;

using std::cout; 
using std::endl;
using namespace qchem::Symmetry;
class SymQNTests : public ::testing::Test
{
public:
    SymQNTests() 
    : LMax(4) 
    , κ_max(4)
    , n_max(20)
    , quiet(true)
    {};

    sym_t Y(int l) const {return YFactory(l);}
    sym_t Y(int l, const ivec_t& mls) const {return YFactory(l,mls);}
    sym_t Ω(int   κ) const {return ΩFactory(κ);}
    sym_t Ω(int   κ,const rvec_t& mjs) const {return ΩFactory(κ,mjs);}

    static Spin makespin(int ms)
    {
        if (ms==0)
            return Spin::Down;
        else if (ms==1)
            return Spin::None;
        return Spin::Up;
    }
    static ivec_t make_mls(int ml0, int ml1)
    {
        assert(ml1>=ml0);
        size_t N=ml1-ml0+1;
        return blazem::linspace(N,ml0,ml1);
    }
    static rvec_t make_mjs(double mj0, double mj1)
    {
        assert(mj1>=mj0);
        size_t N=mj1-mj0+1;
        return blazem::linspace(N,mj0,mj1);
    }
    size_t LMax;
    int κ_max;
    int n_max;
    bool quiet;
};

TEST_F(SymQNTests, Yl_SequenceIndex)
{
    for (size_t l1=0;l1<=LMax;l1++)
    {
        sym_t yl1=Y(l1);
        for (size_t l2=0;l2<l1;l2++)
        {
            // if (!quiet) cout << "{l1,l2}={" << l1 << "," << l2 << "}" << endl;
            sym_t yl2=Y(l2);
            EXPECT_NE(yl1->SequenceIndex(),yl2->SequenceIndex());
        }
    }
}
TEST_F(SymQNTests, Ylm_SequenceIndex)
{
    for (size_t l1=0;l1<=LMax;l1++)
    for (int m1=-(int)l1;m1<=(int)l1;m1++)
    {
        sym_t yl1=Y(l1,make_mls(-(int)l1,m1));
        if (!quiet) cout << "{l1,m1,sn}={" << l1 << "," << m1 << "," << yl1->SequenceIndex() << "}" << endl;
        for (size_t l2=0;l2<=l1;l2++)
        for (int m2=-(int)l2;m2<=(int)l2;m2++)
        {
            // if (!quiet) cout << "{l1,l2,m1,m2}={" << l1 << "," << l2 << "," << m1 << "," << m2 << "}" << endl;
            sym_t yl2=Y(l2,make_mls(-(int)l2,m2));
            if (l1!=l2 || m1!=m2)
            {
                EXPECT_NE(yl1->SequenceIndex(),yl2->SequenceIndex());
            }
        }
    }
}
TEST_F(SymQNTests, Yl_Ylm_CrossSequenceIndex)
{
    for (size_t l1=0;l1<=LMax;l1++)
    {
        sym_t yl1=Y(l1);
        // if (!quiet) cout << "{l1,m1,sn}={" << l1 << "," << m1 << "," << yl1->SequenceIndex() << "}" << endl;
        for (size_t l2=0;l2<=l1;l2++)
        for (int m2=-(int)l2;m2<=(int)l2;m2++)
        {
            // if (!quiet) cout << "{l1,l2,m1,m2}={" << l1 << "," << l2 << "," << m1 << "," << m2 << "}" << endl;
            sym_t yl2=Y(l2,make_mls(-(int)l2,m2));
            EXPECT_NE(yl1->SequenceIndex(),yl2->SequenceIndex());
        }
    }
}

TEST_F(SymQNTests, Ωκ_SequenceIndex)
{
    for (int κ1=-κ_max;κ1<κ_max;κ1++) //Leave out the uppermost κ, it corresponds to LMAX+1
    {
        sym_t Ol1=Ω(κ1);
        if (!quiet) cout << "{k1,sn}={" << κ1 << "," << Ol1->SequenceIndex() << "}" << endl;
        for (int κ2=-κ_max;κ2<κ1;κ2++)
        {
            sym_t Ol2=Ω(κ2);
            EXPECT_NE(Ol1->SequenceIndex(),Ol2->SequenceIndex());
        }
    }
}
TEST_F(SymQNTests, Ωκmj_SequenceIndex)
{
    for (int κ1=-κ_max;κ1<κ_max;κ1++)
    {
        double j1=::qchem::Symmetry::Atom::SphericalSpinor::j(κ1);
        for (double mj1=-j1;mj1<=j1;mj1++)
        {
            sym_t Ol1=Ω(κ1,make_mjs(-j1,mj1));
            if (!quiet) cout << "{k1,mj1,sn}={" << κ1 << "," << mj1 << "," << Ol1->SequenceIndex() << "}" << endl;
            for (int κ2=-κ_max;κ2<κ_max;κ2++)
            {
                double j2=::qchem::Symmetry::Atom::SphericalSpinor::j(κ2);
                for (double mj2=-j2;mj2<=j2;mj2++)   
                {
                    sym_t Ol2=Ω(κ2,make_mjs(-j2,mj2));
                    // if (!quiet) cout << "{k1,k2,mj1,mj2,sn}={" << κ1 << "," << κ2 << "," << mj1 << "," << mj2 << "," << Ol2->SequenceIndex() << "}" << endl;
                    if (κ1!=κ2 || mj1!=mj2)
                    {
                        EXPECT_NE(Ol1->SequenceIndex(),Ol2->SequenceIndex());
                    }
                }
            }
        }
    }
}
TEST_F(SymQNTests, Omega_k_kmj_CrossSequenceIndex)
{
    for (int κ1=-κ_max;κ1<κ_max;κ1++)
    {
        {
            sym_t Ol1=Ω(κ1);
            if (!quiet) cout << "{k1,sn}={" << κ1 << "," << Ol1->SequenceIndex() << "}" << endl;
            for (int κ2=-κ_max;κ2<κ_max;κ2++)
            {
                double j2=::qchem::Symmetry::Atom::SphericalSpinor::j(κ2);
                for (double mj2=-j2;mj2<=j2;mj2++)   
                {
                    sym_t Ol2=Ω(κ2,make_mjs(-j2,mj2));
                    // if (!quiet) cout << "{k1,k2,mj1,mj2,sn}={" << κ1 << "," << κ2 << "," << mj1 << "," << mj2 << "," << Ol2->SequenceIndex() << "}" << endl;
                    EXPECT_NE(Ol1->SequenceIndex(),Ol2->SequenceIndex());
                }
            }
        }
    }
}
TEST_F(SymQNTests, Orbital_QNs_Yl_SequenceIndex)
{
    for (int n1=1;n1<=n_max;n1++)
    for (int n2=1;n2<=n1;n2++)
    for (int ms1=0;ms1<=2;ms1++)
    for (int ms2=0;ms2<=2;ms2++)
    for (size_t l1=0;l1<=LMax;l1++)
    {
        Spin s1=makespin(ms1);
        Spin s2=makespin(ms2);
        auto yl1=Y(l1);
        Orbital_QNs oqn1(n1,s1,yl1);
        for (size_t l2=0;l2<l1;l2++)
        {
            // if (!quiet) cout << "{l1,l2}={" << l1 << "," << l2 << "}" << endl;
            auto yl2=Y(l2);
            Orbital_QNs oqn2(n2,s2,yl2);
            EXPECT_NE(oqn1.SequenceIndex(),oqn2.SequenceIndex());
        }
    }
}
TEST_F(SymQNTests, Orbital_QNs_set)
{
    std::set<Orbital_QNs> qns;

    for (int n1=1;n1<=n_max;n1++)
    for (int ms1=0;ms1<=2;ms1++)
    for (size_t l1=0;l1<=LMax;l1++)
    {
        Spin s1=makespin(ms1);
        auto yl1=Y(l1);
        EXPECT_TRUE(qns.insert(Orbital_QNs(n1,s1,yl1)).second) << "a new level is a new key";
    }
    // Sorted by block, then n: each block's levels are consecutive and ascending.
    for (const auto& [a,b] : std::views::adjacent<2>(qns)) EXPECT_TRUE(static_cast<const Irrep&>(a)<static_cast<const Irrep&>(b) || b.n==a.n+1) << a.Label() << " " << b.Label();
}


// doc/RealComplexPlan.md Step 1: the basis-type half of the realness rule.  Ordinary spatial symmetries
// default true; BlochQN answers the TRIM question by EXACT integer arithmetic (no float-k tolerance).
TEST_F(SymQNTests, IsReal)
{
    EXPECT_TRUE(Y(0)->IsReal());                     // atomic NLManifolds: real by default
    EXPECT_TRUE(Y(2,make_mls(-2,2))->IsReal());

    ivec3_t N(4,4,4);
    EXPECT_TRUE (BlochFactory(N,{0,0,0})->IsReal());     // Gamma
    EXPECT_TRUE (BlochFactory(N,{2,2,0})->IsReal());     // zone boundary k=(1/2,1/2,0)
    EXPECT_TRUE (BlochFactory(N,{-2,2,2})->IsReal());    // negative index, still TRIM
    EXPECT_FALSE(BlochFactory(N,{1,0,0})->IsReal());     // k=(1/4,0,0): not TRIM
    EXPECT_FALSE(BlochFactory(N,{2,2,3})->IsReal());     // one non-TRIM component poisons the block

    // Gamma-centred 2x2x2 is TRIM THROUGHOUT; the MP shift=1/2 mesh (k=+/-1/4) never is.
    ivec3_t N2(2,2,2);
    for (int x=0;x<2;x++) for (int y=0;y<2;y++) for (int z=0;z<2;z++)
    {
        EXPECT_TRUE (BlochFactory(N2,{x,y,z})->IsReal());
        EXPECT_FALSE(BlochFactory(N2,{x,y,z},1.0,{0.5,0.5,0.5})->IsReal());
    }
    EXPECT_TRUE(BlochFactory({1,1,1},{0,0,0},1.0,{0.5,0.5,0.5})->IsReal());   // N=1 shifted: k=(1/2,1/2,1/2) IS TRIM
}

TEST_F(SymQNTests, BlochQNs)
{
    ivec3_t N(5,6,7);
    ivec3_t k1;
    
    for (k1.x=-N.x;k1.x<=N.x;k1.x++)
    for (k1.y=-N.y;k1.y<=N.y;k1.y++)
    for (k1.z=-N.z;k1.z<=N.z;k1.z++)
    {
        auto bq1=BlochFactory(N,k1);
        // cout << k1 << " " << bq1 << " " << bq1.SequenceIndex() << endl;
        ivec3_t k2;
        for (k2.x=k1.x;k2.x<=N.x;k2.x++)
        for (k2.y=k1.y;k2.y<=N.y;k2.y++)
        for (k2.z=k1.z;k2.z<=N.z;k2.z++)
        {
            if (k1==k2) continue;
            auto bq2=BlochFactory(N,k2);
            EXPECT_NE(bq1->SequenceIndex(),bq2->SequenceIndex());
        }
    }
}
// ------------------------------------------------------------------ MeshShift (doc/LinearResponsePlan.md S1)
// The k -> k+q pairing a monochromatic linear response needs.  Pinned: every k on the mesh has EXACTLY ONE
// partner for every commensurate q (so the pairing is a permutation), q=0 pairs a point with itself, an
// incommensurate q-mesh is a FAILED Outcome (never a throw), and a shifted Monkhorst-Pack mesh pairs within
// itself -- q is a difference of mesh points, so k+q stays on the SHIFTED mesh.
namespace {
std::vector<sym_t> Mesh(ivec3_t N, rvec3_t shift={0,0,0})
{
    std::vector<sym_t> out;
    for (int x=0;x<N.x;x++) for (int y=0;y<N.y;y++) for (int z=0;z<N.z;z++)
        out.push_back(BlochFactory(N,ivec3_t(x,y,z),1.0/(N.x*N.y*N.z),shift));
    return out;
}
}

TEST_F(SymQNTests, MeshShift_PartnerIsAPermutation)
{
    using Lattice_3D::IsShiftOf;
    for (rvec3_t shift : {rvec3_t(0,0,0), rvec3_t(0.5,0.5,0.5)})
    {
        const ivec3_t N(4,2,6);
        auto mesh=Mesh(N,shift);
        auto qs=Lattice_3D::CommensurateShifts(*mesh[0], ivec3_t(2,2,3));
        ASSERT_TRUE(qs.IsOk());
        EXPECT_EQ(qs->size(), 12u);
        for (const auto& q : *qs)
        {
            std::set<size_t> hit;
            for (size_t b=0;b<mesh.size();b++)
            {
                size_t n=0, p=0;
                for (size_t c=0;c<mesh.size();c++) if (IsShiftOf(*mesh[c],*mesh[b],q)) {n++; p=c;}
                EXPECT_EQ(n,1u) << "q=" << q;
                hit.insert(p);
            }
            EXPECT_EQ(hit.size(), mesh.size()) << "q=" << q << ": the pairing is not a permutation";
        }
    }
}

TEST_F(SymQNTests, MeshShift_ZeroPairsWithItselfAndNegativeIndicesWork)
{
    const ivec3_t N(3,3,3);
    auto qs=Lattice_3D::CommensurateShifts(*BlochFactory(N,ivec3_t(0,0,0)), N);
    ASSERT_TRUE(qs.IsOk());
    EXPECT_TRUE((*qs)[0].IsZero());
    auto k=BlochFactory(N,ivec3_t(-1,2,0)), kk=BlochFactory(N,ivec3_t(2,-1,0));   // -1 == 2 (mod 3)
    EXPECT_TRUE (Lattice_3D::IsShiftOf(*k,*kk,(*qs)[0]));
    EXPECT_TRUE (Lattice_3D::IsShiftOf(*k,*k,(*qs)[0]));
    // q = (1,0,0) steps: (-1,2,0)+(1,0,0) = (0,2,0)
    auto q=(*qs)[9];                          // ix=1, iy=0, iz=0
    EXPECT_EQ(q.Steps(), ivec3_t(1,0,0));
    EXPECT_TRUE (Lattice_3D::IsShiftOf(*BlochFactory(N,ivec3_t(0,2,0)),*k,q));
    EXPECT_FALSE(Lattice_3D::IsShiftOf(*BlochFactory(N,ivec3_t(1,2,0)),*k,q));
}

TEST_F(SymQNTests, MeshShift_IncommensurateQMeshFails)
{
    auto qs=Lattice_3D::CommensurateShifts(*BlochFactory(ivec3_t(4,4,4),ivec3_t(0,0,0)), ivec3_t(3,2,2));
    EXPECT_FALSE(qs.IsOk());
    EXPECT_NE(qs.Error().find("not commensurate"), std::string::npos);
}

TEST_F(SymQNTests, MeshShift_DifferentMeshesNeverPair)
{
    auto a=BlochFactory(ivec3_t(4,4,4),ivec3_t(1,0,0));
    auto b=BlochFactory(ivec3_t(4,4,4),ivec3_t(1,0,0),1.0/64,rvec3_t(0.5,0.5,0.5));   // shifted MP twin
    auto qs=Lattice_3D::CommensurateShifts(*a, ivec3_t(1,1,1));
    ASSERT_TRUE(qs.IsOk());
    EXPECT_FALSE(Lattice_3D::IsShiftOf(*a,*b,(*qs)[0]));
}

//! S1 (doc/LinearResponsePlan.md §3c): a MeshShift seen through the SelectionRule face IS IsShiftOf, and the
//! Invariant rule (q = 0 / a totally symmetric perturbation) pairs every block with itself -- the same
//! pairing as the zero MeshShift, but for any symmetry (a molecule has no Bloch points).
TEST_F(SymQNTests, SelectionRule_MeshShiftAndInvariant)
{
    const ivec3_t N(2,3,2);
    auto mesh=Mesh(N,rvec3_t(0,0,0));
    auto qs=Lattice_3D::CommensurateShifts(*mesh[0], N);
    ASSERT_TRUE(qs.IsOk());
    const Invariant inv;
    for (const auto& q : *qs)
    {
        const SelectionRule& rule=q;
        for (size_t b=0;b<mesh.size();b++)
            for (size_t c=0;c<mesh.size();c++)
            {
                EXPECT_EQ(rule.Couples(*mesh[c],*mesh[b]), Lattice_3D::IsShiftOf(*mesh[c],*mesh[b],q));
                if (q.IsZero()) EXPECT_EQ(rule.Couples(*mesh[c],*mesh[b]), inv.Couples(*mesh[c],*mesh[b]));
            }
    }
    const UnitQN c1;                          // a C1 molecule's one block
    EXPECT_TRUE(inv.Couples(c1,c1));
}

// An Orbital_QNs key is (block, n) with n UNBOUNDED (lane H, 2026-11-12).  It was the radix pack Irrep*300+(n-1)
// behind an assert, so a plane-wave block with more than 300 bands made (block I, n 301) the same key as
// (block I+1, n 1): a silent collision in Release (EnergyLevels' map merged them), an abort under live asserts.
TEST_F(SymQNTests, OrbitalQNsOrderIsBlockThenNWithNoBoundOnN)
{
    const Irrep a(Spin::None, Y(0)), b(Spin::None, Y(1));
    ASSERT_TRUE(a<b);
    std::set<Orbital_QNs> keys;
    for (size_t n : {1ul, 299ul, 300ul, 301ul, 302ul, 5000ul}) {keys.insert(Orbital_QNs(n, a)); keys.insert(Orbital_QNs(n, b));}
    EXPECT_EQ(keys.size(), 12u) << "every (block, n) is its own key, whatever n is";
    // Block first, then n: every key of block a precedes every key of block b, and n ascends within a block.
    const Orbital_QNs* prev=nullptr;
    for (const Orbital_QNs& q : keys)
    {
        if (prev && prev->Irrep::SequenceIndex()==q.Irrep::SequenceIndex()) EXPECT_LT(prev->n, q.n);
        if (prev) EXPECT_LE(prev->Irrep::SequenceIndex(), q.Irrep::SequenceIndex());
        prev=&q;
    }
    EXPECT_FALSE(Orbital_QNs(301, a)<Orbital_QNs(301, a));
    EXPECT_TRUE (Orbital_QNs(5000, a)<Orbital_QNs(1, b));
}

//! How many orbitals of one spin state share a level, and how many electrons it takes.
TEST(SymmetryLabels, EachFamilysDegeneracy)
{
    EXPECT_EQ(YFactory(2)->GetDegeneracy(), 5u);
    EXPECT_EQ(YFactory(2,ivec_t{-1,1})->GetDegeneracy(), 2u);
    EXPECT_EQ(ΩFactory(-1)->GetDegeneracy(), 1u) << "s1/2: 2j+1 = 2 states, one for each of the two spin states a level is counted with";
    EXPECT_EQ(ΩFactory( 2)->GetDegeneracy(), 2u) << "d3/2";
    EXPECT_EQ(ΩFactory(-3)->GetDegeneracy(), 3u) << "d5/2";
    EXPECT_EQ(Irrep(Spin::None, YFactory(1)).GetDegeneracy(), 6u);
    EXPECT_EQ(Irrep(Spin::Up,   YFactory(1)).GetDegeneracy(), 3u);
}

TEST(IrrepKey, ANullSymmetryIsRefused)
{
    EXPECT_THROW(Irrep(Spin(Spin::Up), sym_t()), std::logic_error);
    EXPECT_THROW(SpatialIrrep{sym_t()}, std::logic_error);
    EXPECT_THROW(Orbital_QNs(1, Spin(Spin::Up), sym_t()), std::logic_error);
}

// THE IRREP KEY (CleanCode D-IRREP-INDEX-COLLIDE, user ruling 2026-12-16: "Yes.  A lot rests on those keys."): (index space, index, spin)
// under a defaulted <=>.  Equal indices from two families, two point groups, two meshes or two shifts are two keys; equal irreps are
// one key; within one space the order is the old SequenceIndex order; an unkeyable shift throws at construction, naming the value.
TEST(IrrepKey, EqualIndicesInTwoSpacesAreTwoKeys)
{
    auto distinct=[](const Irrep& a, const Irrep& b){ return (a<b) != (b<a); };
    auto same    =[](const Irrep& a, const Irrep& b){ return !(a<b) && !(b<a); };
    const sym_t c2v1=std::make_shared<const Molecule::Irrep>("B1", 1, "C2v");
    const sym_t d2h1=std::make_shared<const Molecule::Irrep>("B1g",1, "D2h");
    const sym_t unit=std::make_shared<const UnitQN>();
    const sym_t l1  =YFactory(1);
    for (const auto& [a,b] : {std::pair(c2v1,d2h1), std::pair(c2v1,unit), std::pair(unit,l1), std::pair(c2v1,l1)})
    {
        ASSERT_EQ(a->SequenceIndex(), b->SequenceIndex()) << a->IndexSpace() << " vs " << b->IndexSpace();   // the collision
        EXPECT_TRUE(distinct(Irrep(Spin::Up,a), Irrep(Spin::Up,b))) << a->IndexSpace() << " vs " << b->IndexSpace();
        EXPECT_TRUE(SymmetryOrder{}(a,b) != SymmetryOrder{}(b,a));
    }
    EXPECT_TRUE(same(Irrep(Spin::Up,c2v1), Irrep(Spin::Up,std::make_shared<const Molecule::Irrep>("B1",1,"C2v"))));
    EXPECT_EQ(c2v1->IndexSpace(), "PointGroup C2v");
    for (const char* no : {"", "C", "C0v", "C1v", "D", "Dhh", "C3vh", "D∞", "P1", "Ohh"}) EXPECT_THROW(Molecule::Irrep("A",0,no), std::invalid_argument) << no;
    // Every point group has a key of its own.
    std::set<sym_t, SymmetryOrder> keys; size_t groups=0;
    auto add=[&](const std::string& g) {keys.insert(std::make_shared<const Molecule::Irrep>("A",0,g)); groups++;};
    for (const char* g : {"C1","Cs","Ci","T","Th","Td","O","Oh","I","Ih","C∞v","D∞h"}) add(g);
    for (int n=2;n<=24;n++) for (const char* g : {"C","Cv","Ch","D","Dh","Dd","S"}) add(std::string(1,g[0])+std::to_string(n)+(g+1));
    EXPECT_EQ(keys.size(), groups);
    EXPECT_EQ(Molecule::Irrep("E",2,"C3v",2).GetDegeneracy(), 2);
    EXPECT_EQ(Molecule::Irrep("B1",2,"C2v").GetDegeneracy(), 1);

    using Lattice_3D::BlochQN;
    const auto k=[](ivec3_t N, ivec3_t ik, rvec3_t s={0,0,0}){ return Irrep(Spin::None, std::make_shared<const BlochQN>(N,ik,1.0,s)); };
    EXPECT_TRUE(distinct(k({2,2,2},{1,0,0}), k({4,4,4},{1,0,0})));             // two meshes
    EXPECT_TRUE(distinct(k({2,2,2},{1,0,0}), k({2,2,2},{1,0,0},{0.5,0.5,0.5}))); // two shifts of one mesh
    EXPECT_TRUE(distinct(k({1,1,1},{0,0,0},{0.249,0.249,0.249}), k({1,1,1},{0,0,0},{0.25,0.25,0.25})));   // a general-k shift keys exactly
    EXPECT_TRUE(same(k({2,2,2},{1,0,0},{-0.0,0,0}), k({2,2,2},{1,0,0})));       // -0 is +0: one mesh, one key
    EXPECT_THROW(k({2,2,2},{0,0,0},{std::nan(""),0,0}), std::invalid_argument);
    try {k({2,2,2},{0,0,0},{INFINITY,0,0}); FAIL() << "an infinite shift keyed";}
    catch (const std::invalid_argument& e) {EXPECT_NE(std::string(e.what()).find("inf"), std::string::npos) << e.what();}

    // within one space: the old order, spatial index then spin
    const std::vector<Irrep> one{Irrep(Spin::Down,YFactory(0)), Irrep(Spin::Up,YFactory(1)), Irrep(Spin::Up,YFactory(0)),
                                 Irrep(Spin::None,YFactory(2)), Irrep(Spin::Down,YFactory(1,{0}))};
    for (const Irrep& x : one) for (const Irrep& y : one)
        EXPECT_EQ(x<y, x.SequenceIndex()<y.SequenceIndex()) << x.Label() << " vs " << y.Label();
}

// A LABEL IS ALSO A KEY: a state file finds its block by it (SavedBlock::irrep), the orbital-table store and the up/down pairing of the level
// table build theirs from it, and the run report joins its tables on it.  So each family's text is pinned here, character by character
// (pinned on the old Write-based labels first, 2026-12-25).
TEST(SymmetryLabels, EachFamilysTextIsPinned)
{
    using Lattice_3D::BlochQN;
    EXPECT_EQ(UnitQN().GetLabel(), "No Symmetry");
    EXPECT_EQ(Molecule::Irrep("B1g",1,"D2h").GetLabel(), "B1g");

    const char* l[]={"s","p","d","f","g"};
    for (int i=0;i<5;i++) EXPECT_EQ(YFactory(i)->GetLabel(), l[i]);
    EXPECT_EQ(YFactory(1,{-1,0,1})->GetLabel(), "p ")         << "every m: the l letter and a blank";
    EXPECT_EQ(YFactory(1,{-1,0}  )->GetLabel(), "p {-1 0 }");
    EXPECT_EQ(YFactory(2,{2}     )->GetLabel(), "d {2 }");

    EXPECT_EQ(ΩFactory(-1)->GetLabel(), "s1/2 κ=-1");
    EXPECT_EQ(ΩFactory( 1)->GetLabel(), "p1/2 κ= 1");
    EXPECT_EQ(ΩFactory(-2)->GetLabel(), "p3/2 κ=-2");
    EXPECT_EQ(ΩFactory(-2,{-1.5,0.5})->GetLabel(), "p3/2 κ=-2 mj={-1.5  0.5 }");

    EXPECT_EQ(BlochQN({1,1,1},{0,0,0}).GetLabel(), "(0,0,0)");
    EXPECT_EQ(BlochQN({3,3,4},{1,2,1}).GetLabel(), "(0.333333,0.666667,0.25)");
    EXPECT_EQ(BlochQN({2,2,2},{0,1,0},1.0,{0.5,0.5,0.5}).GetLabel(), "(0.25,0.75,0.25)");
}

TEST(SymmetryLabels, AnIrrepAddsItsArrowOnlyWhenItHasASpin)
{
    EXPECT_EQ(Irrep(Spin::Up,  YFactory(1)).Label(), "p↑");
    EXPECT_EQ(Irrep(Spin::Down,YFactory(1)).Label(), "p↓");
    EXPECT_EQ(Irrep(Spin::None,YFactory(1)).Label(), "p");
    EXPECT_EQ(SpatialIrrep(YFactory(1)).Label(),     "p");
    EXPECT_EQ(Orbital_QNs(2,Spin::Up,  YFactory(1)).Label(), "2p↑");
    EXPECT_EQ(Orbital_QNs(2,Spin::None,YFactory(1)).Label(), "2p") << "no trailing blank";
    const Orbital_QNs q(3,Spin::Down,YFactory(2));
    EXPECT_EQ(static_cast<const Irrep&>(q).Label(), "3d↓") << "an orbital's label keeps its n through an Irrep reference";
}

//! A subset of an atom's m values has ONE key: over every l up to 4 and every kappa up to 5 in size, and every non-empty subset, no two indices agree,
//! nor does one agree with a whole manifold's.
TEST(SphericalKeys, EverySubsetOfEveryManifoldHasItsOwnIndex)
{
    auto distinct=[](const std::vector<sym_t>& all)
    {
        std::map<size_t,std::string> seen;
        for (const sym_t& s : all)
        {
            const auto [at,isNew]=seen.emplace(s->SequenceIndex(), s->GetLabel());
            EXPECT_TRUE(isNew) << at->second << " and " << s->GetLabel() << " share the index " << at->first;
        }
    };
    std::vector<sym_t> y, w;
    for (int l=0;l<=4;l++)
    {
        y.push_back(YFactory(l));
        for (int set=1;set<(1<<(2*l+1));set++)
        {
            std::vector<int> m; for (int i=0;i<2*l+1;i++) if (set>>i&1) m.push_back(i-l);
            y.push_back(YFactory(l, ivec_t(m.size(), m.data())));
        }
    }
    for (int κ=-5;κ<=5;κ++)
    {
        if (κ==0) continue;
        w.push_back(ΩFactory(κ));
        const double j=Atom::SphericalSpinor::j(κ);
        const int    g=int(2*j+1);
        for (int set=1;set<(1<<g);set++)
        {
            std::vector<double> m; for (int i=0;i<g;i++) if (set>>i&1) m.push_back(i-j);
            w.push_back(ΩFactory(κ, rvec_t(m.size(), m.data())));
        }
    }
    distinct(y); distinct(w);
    EXPECT_LT(YFactory(2,ivec_t{2})->SequenceIndex(), YFactory(2,ivec_t{-2,-1})->SequenceIndex()) << "a smaller subset comes first, whichever its members";
    // The order the members are listed in is no part of the key.
    EXPECT_EQ(YFactory(2,ivec_t{1,-2})->SequenceIndex(), YFactory(2,ivec_t{-2,1})->SequenceIndex());
}

TEST(SphericalKeys, AnEmptySubsetIsRefused)
{
    EXPECT_THROW(YFactory(1, ivec_t{}), std::invalid_argument);
    EXPECT_THROW(ΩFactory(-2, rvec_t{}), std::invalid_argument);
}

//! Two k meshes' levels (here one mesh and its shifted copy) at one grid index and one n are two keys, and so are two groups' irreps: in the level order, in the selection rule.
TEST(IrrepKey, TheIndexSpaceSeparatesLevelsAndSelectionToo)
{
    using Lattice_3D::BlochQN;
    const sym_t a=std::make_shared<const BlochQN>(ivec3_t(2,2,2),ivec3_t(1,0,0),1.0), b=std::make_shared<const BlochQN>(ivec3_t(2,2,2),ivec3_t(1,0,0),1.0,rvec3_t(0.5,0.5,0.5));
    const sym_t c2v=std::make_shared<const Molecule::Irrep>("B1",1,"C2v"), c2h=std::make_shared<const Molecule::Irrep>("Bg",1,"C2h");
    for (const auto& [x,y] : {std::pair(a,b), std::pair(c2v,c2h)})
    {
        ASSERT_EQ(x->SequenceIndex(), y->SequenceIndex());
        EXPECT_EQ((std::set<Orbital_QNs>{{1,Spin::Up,x}, {1,Spin::Up,y}}.size()), 2u);
        EXPECT_FALSE(Invariant().Couples(*x,*y));
        EXPECT_TRUE (Invariant().Couples(*x,*x));
    }
}
