// File: Symmetry/tests/IrrepBlocksUT.C  Functions sorted by irrep: a matrix with the symmetry falls into blocks, and an irrep's partners have equal ones.
//
// The matrix is a random one, averaged over the group.  Nothing but the group's own matrices enters it, so it stands for any Fock or overlap matrix.
#include <gtest/gtest.h>
#include <cmath>
#include <complex>
#include <map>
#include <random>
#include <string>
#include <vector>
import qchem.Symmetry.IrrepBlocks;
import qchem.Symmetry.OperationsOf;
import qchem.Symmetry.Lattice_3D.BlochOperationRep;
import qchem.Symmetry.Molecule.LMultipletRep;
import qchem.Symmetry.Molecule.OperationRep;
import qchem.Symmetry.Molecule.Internal.PointGroup;   // Op
import qchem.Constants;   // π
import qchem.NanMax;
import qchem.Blaze;

using namespace qchem;
using namespace qchem::Symmetry;
using namespace qchem::Symmetry::Molecule;

namespace
{
template <class T> T Draw(std::mt19937& g) {std::normal_distribution<double> n; if constexpr (std::is_same_v<T,dcmplx>) {const double a=n(g); return dcmplx(a,n(g));} else return n(g);}

//! (1/h) sum_g M(g)^H F M(g) for a random Hermitian F.
template <class T> mat_t<T> WithTheSymmetry(const std::vector<mat_t<T>>& M)
{
    std::mt19937 gen(11);
    const size_t n=M[0].rows();
    mat_t<T> F(n,n), mean(n,n,T(0));
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) F(i,j)=Draw<T>(gen);
    F=mat_t<T>(F+blazem::ctrans(F));
    for (const auto& m : M) mean+=blazem::ctrans(m)*F*m;
    return mean/double(M.size());
}
template <class T> double Largest(const mat_t<T>& m) {double x=0; for (size_t i=0;i<m.rows();i++) for (size_t j=0;j<m.columns();j++) x=NanMax(x, std::abs(m(i,j))); return x;}

//! How far the partners' blocks differ, and the largest element between two blocks or two partners; both over the matrix's largest element.
struct Misses {double partners=0, between=0; size_t columns=0;};
template <class T> Misses Check(const std::vector<mat_t<T>>& M, const IrrepBlocks<T>& sorted)
{
    const mat_t<T> F=WithTheSymmetry(M);
    const double scale=Largest(F);
    Misses miss;
    std::vector<const mat_t<T>*> all;
    for (size_t b=0;b<sorted.NumBlocks();b++)
    {
        const IrrepColumns<T>& O=sorted.Columns(b);
        const mat_t<T> first=blazem::ctrans(O.Partner(0))*F*O.Partner(0);
        for (size_t m=0;m<O.NumPartners();m++)
        {
            const mat_t<T>& o=O.Partner(m);
            miss.columns+=o.columns();
            miss.partners=NanMax(miss.partners, Largest<T>(mat_t<T>(blazem::ctrans(o)*F*o)-first)/scale);
            all.push_back(&o);
        }
    }
    for (const auto* a : all) for (const auto* b : all) if (a!=b) miss.between=NanMax(miss.between, Largest<T>(blazem::ctrans(*a)*F*(*b))/scale);
    return miss;
}

//! s, p and the six Cartesian d functions on each atom, where x^2 and y^2 are not orthogonal and no operation's matrix is.
std::vector<AoLMultiplet> SPD(const std::vector<int>& Z, const std::vector<rvec3_t>& R)
{
    std::vector<AoLMultiplet> b; size_t at=0;
    for (size_t a=0;a<Z.size();a++)
    {
        auto add=[&](int l, std::vector<qchem::Math::Monomial> m, rvec_t norm) {const size_t n=m.size(); b.push_back({3*Z[a]+l, R[a], std::move(norm), at, CartesianRepFactory(std::move(m))}); at+=n;};
        add(0, {{0,0,0}}, {1.0});
        add(1, {{1,0,0},{0,1,0},{0,0,1}}, {1.0,1.0,1.0});
        add(2, {{2,0,0},{0,2,0},{0,0,2},{1,1,0},{1,0,1},{0,1,1}}, {1,1,1,std::sqrt(3.0),std::sqrt(3.0),std::sqrt(3.0)});
    }
    return b;
}
struct Shape {std::string group; std::vector<int> Z; std::vector<rvec3_t> R;};
Shape Ring(const std::string& group, int n, std::vector<std::array<double,3>> rPhaseZ)   // one kind of atom for each ring
{
    Shape s{group,{},{}};
    for (size_t k=0;k<rPhaseZ.size();k++)
        for (int i=0;i<(rPhaseZ[k][0]==0 ? 1 : n);i++)
        {
            const auto [r,phase,z]=rPhaseZ[k];
            s.Z.push_back(int(k)+1); s.R.push_back({r*std::cos(phase+2*π*i/n), r*std::sin(phase+2*π*i/n), z});
        }
    return s;
}
std::vector<rmat_t> MatricesOn(const Shape& s, const std::vector<SymOp>& ops)
{
    std::vector<rmat_t> M;
    for (const SymOp& g : ops) M.push_back(BuildOperationRep(SPD(s.Z,s.R), g, 1e-6));
    return M;
}
}

TEST(IrrepBlocks, AMoleculesPartnersHaveEqualBlocksAndDifferentIrrepsDoNotMix)
{
    const double c=1.2;
    const std::vector<Shape> shapes
    {
        {"Td", {6,1,1,1,1}, {{0,0,0},{c,c,c},{c,-c,-c},{-c,c,-c},{-c,-c,c}}},
        {"Oh", {16,9,9,9,9,9,9}, {{0,0,0},{2.9,0,0},{-2.9,0,0},{0,2.9,0},{0,-2.9,0},{0,0,2.9},{0,0,-2.9}}},
        Ring("C3v", 3, {{0,0,0},{1.8,0,0.7}}),
        Ring("D6h", 6, {{2.6,0,0},{4.7,0,0}}),
        Ring("C5v", 5, {{0,0,0},{1.5,0,1}}),
        Ring("C3h", 3, {{0,0,0},{2.5,0,0},{3.1,0.5,0}}),        // a pair of conjugate irreps, twice
        Ring("C4",  4, {{0,0,0},{2.5,0,0.3},{3.1,0.5,0.9}}),
    };
    for (const Shape& s : shapes)
    {
        const auto symmetry=StructureSymmetry::Detect(s.Z, s.R, 1e-6);
        ASSERT_EQ(symmetry->PointGroupName(), s.group);
        const std::vector<rmat_t> M=MatricesOn(s, OperationsOf(*symmetry));
        const IrrepBlocks<double> sorted(M);
        const Misses miss=Check(M, sorted);
        EXPECT_EQ(miss.columns, M[0].rows()) << s.group;
        EXPECT_LT(miss.partners, 1e-12) << s.group;
        EXPECT_LT(miss.between,  1e-12) << s.group;
        size_t most=0, pairs=0;
        for (size_t b=0;b<sorted.NumBlocks();b++)
        {
            most=std::max(most, sorted.Columns(b).NumPartners());
            const rvec_t& chi=sorted.Characters(b);
            pairs+= blazem::dot(chi,chi)>1.5*double(M.size());
            const rmat_t& O=sorted.Columns(b).Partner(0);
            EXPECT_LT(Largest<double>(blazem::trans(O)*O-blazem::IdentityMatrix<double>(O.columns())), 1e-12) << s.group;
        }
        EXPECT_EQ(most,  s.group=="Td" || s.group=="Oh" ? 3u : s.group=="C3h" || s.group=="C4" ? 1u : 2u) << s.group;
        EXPECT_EQ(pairs, s.group=="C3h" ? 2u : s.group=="C4" ? 1u : 0u) << s.group << ": a pair is one block";
    }
}

//! The levels of water's seven functions come from a 4x4, a 2x2 and a 1x1 block, and the irreps given decide the blocks' order: one without functions has an empty block.
TEST(IrrepBlocks, TheIrrepsGivenDecideTheBlocks)
{
    const std::vector<rvec3_t> R{{0,0,0.2217},{0,1.4309,-0.8867},{0,-1.4309,-0.8867}};
    const rvec3_t x(1,0,0), y(0,1,0), z(0,0,1), o=(R[0]+R[1]+R[2])/3.0;
    const lrep_t s=CartesianRepFactory({{0,0,0}}), p=CartesianRepFactory({{1,0,0},{0,1,0},{0,0,1}});
    const std::vector<AoLMultiplet> basis{{0,R[0],{1.0},0,s},{1,R[0],{1.0},1,s},{2,R[0],{1.0,1.0,1.0},2,p},{3,R[1],{1.0},5,s},{3,R[2],{1.0},6,s}};
    std::vector<rmat_t> M;
    for (const SymOp& g : {Op::E(), Op::Cn(z,2), Op::Sigma(y), Op::Sigma(x)}) M.push_back(BuildOperationRep(basis, g.W, o, 1e-6));

    auto irrep=[](double a, double b, double c) {IrrepMatrices<double> i; i.characters=rvec_t{1,a,b,c}; for (double v : i.characters) i.D.push_back(rmat_t(1,1,v)); return i;};
    const std::vector<IrrepMatrices<double>> table{irrep(1,1,1), irrep(1,-1,-1), irrep(-1,1,-1), irrep(-1,-1,1)};
    const IrrepBlocks<double> sorted(M, table);
    ASSERT_EQ(sorted.NumBlocks(), 4u);
    const size_t width[]={4,0,1,2};
    for (size_t b=0;b<4;b++)
    {
        EXPECT_EQ(sorted.Columns(b).NumFunctions(), width[b]);
        EXPECT_EQ(sorted.Columns(b).NumUnsorted(), 7u);
        EXPECT_EQ(sorted.Characters(b), table[b].characters);
    }
    EXPECT_EQ(IrrepBlocks<double>(M).NumBlocks(), 3u) << "the irreps found are those that have functions";
    EXPECT_THROW(IrrepBlocks<double>(M, {table[0], table[1], table[2]}), std::logic_error) << "two functions belong to none of them";
}

//! Diamond: the s and p functions of two atoms and an s function at each bond centre.  Half of its operations come with a shift of a quarter of the cell's diagonal, which
//! at k brings a phase, and on the zone's boundary the matrices multiply as the operations do only up to a phase.
TEST(IrrepBlocks, ACrystalsBlochFunctionsAtSeveralK)
{
    const double a=6.74;
    const rmat3_t A(0,a/2,a/2, a/2,0,a/2, a/2,a/2,0);
    const std::vector<rvec3_t> atoms{{0,0,0},{0.25,0.25,0.25}}, bonds{{0.125,0.125,0.125},{0.625,0.125,0.125},{0.125,0.625,0.125},{0.125,0.125,0.625}};
    const auto ops=OperationsOf(*StructureSymmetry::Detect(A, {6,6}, atoms, 1e-6));
    ASSERT_EQ(ops.size(), 48u);
    const lrep_t s=CartesianRepFactory({{0,0,0}}), p=CartesianRepFactory({{1,0,0},{0,1,0},{0,0,1}});
    std::vector<AoLMultiplet> basis; size_t at=0;
    for (const auto& f : atoms) {basis.push_back({0,A*f,{1.0},at,s}); basis.push_back({1,A*f,{1.0,1.0,1.0},at+1,p}); at+=4;}
    for (const auto& f : bonds) basis.push_back({2,A*f,{1.0},at++,s});

    struct Case {const char* name; rvec3_t k; size_t ops; std::vector<std::pair<size_t,size_t>> blocks;};   // partners x columns
    for (const Case& c : {Case{"Gamma",{0,0,0},48,{{1,2},{1,1},{3,1},{3,2}}}, Case{"X",{0,0.5,0.5},16,{{2,3},{2,1},{2,2}}},
                          Case{"W",{0.25,0.5,0.75},8,{{2,3},{2,3}}}, Case{"L",{0.5,0.5,0.5},12,{}}, Case{"Delta",{0,0.25,0.25},8,{}}, Case{"general",{0.11,0.23,0.37},1,{{1,12}}}})
    {
        std::vector<mat_t<dcmplx>> M;
        for (const SymOp& g : ops)
        {
            const rvec3_t d=Lattice_3D::ImageOfK(g, c.k)-c.k;
            if (std::fabs(d.x-std::round(d.x))+std::fabs(d.y-std::round(d.y))+std::fabs(d.z-std::round(d.z))<1e-9) M.push_back(Lattice_3D::BuildBlochOperationRep(basis, A, g, c.k));
        }
        EXPECT_EQ(M.size(), c.ops) << c.name;
        const IrrepBlocks<dcmplx> sorted(M);
        const Misses miss=Check(M, sorted);
        EXPECT_EQ(miss.columns, 12u) << c.name;
        EXPECT_LT(miss.partners, 1e-12) << c.name;
        EXPECT_LT(miss.between,  1e-12) << c.name;
        if (c.blocks.empty()) continue;
        std::multiset<std::pair<size_t,size_t>> found;
        for (size_t b=0;b<sorted.NumBlocks();b++) found.insert({sorted.Columns(b).NumPartners(), sorted.Columns(b).NumFunctions()});
        EXPECT_EQ(found, (std::multiset<std::pair<size_t,size_t>>(c.blocks.begin(), c.blocks.end()))) << c.name;
    }
}

TEST(IrrepBlocks, MatricesThatAreNoGroupAreRefused)
{
    EXPECT_THROW((void)FindIrreps(std::vector<rmat_t>{}), std::invalid_argument);
    EXPECT_THROW((void)FindIrreps(std::vector<rmat_t>{rmat_t(2,2,1.0), rmat_t(3,3,1.0)}), std::invalid_argument);
    const rmat_t one{{1,0},{0,1}}, quarter{{0,-1},{1,0}}, half{{-1,0},{0,-1}}, singular{{1,1},{1,1}};
    EXPECT_NO_THROW((void)FindIrreps(std::vector<rmat_t>{one, half}));
    const double s3=std::sqrt(3.0)/2;
    EXPECT_THROW((void)FindIrreps(std::vector<rmat_t>{one, rmat_t{{-0.5,-s3},{s3,-0.5}}}), std::logic_error) << "a third of a turn without the other";
    EXPECT_THROW((void)FindIrreps(std::vector<rmat_t>{singular, singular}), std::logic_error);
    // With irreps from elsewhere the trace is a whole number, but (1+C4)/2 is no projector.
    IrrepMatrices<double> A, B;
    A.D={rmat_t(1,1,1.0), rmat_t(1,1, 1.0)}; A.characters=rvec_t{1, 1};
    B.D={rmat_t(1,1,1.0), rmat_t(1,1,-1.0)}; B.characters=rvec_t{1,-1};
    EXPECT_NO_THROW(IrrepBlocks<double>({one,half},    {A,B}));
    EXPECT_THROW   (IrrepBlocks<double>({one,quarter}, {A,B}), std::logic_error);
    EXPECT_THROW   (IrrepBlocks<double>({one},         {A,B}), std::invalid_argument);
    // Nor is (1+M)/2 here, by little: its trace and the number of its long columns are right.
    EXPECT_THROW   (IrrepBlocks<double>({one, rmat_t{{1-2e-4,0},{0,-1+2e-4}}}, {A,B}), std::logic_error);
}
