// File: Symmetry/tests/SymmetryRelatedPairsUT.C  The pairs of a crystal's functions in stars, against the sums over the whole group and against the geometry.
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <set>
#include <string>
#include <tuple>
#include <vector>
import qchem.Symmetry.StructureSymmetry;
import qchem.Symmetry.OperationsOf;
import qchem.Symmetry.Lattice_3D.BlochOperationRep;
import qchem.Math.SolidHarmonics;
import qchem.Matrix3D;
import qchem.Vector3D;
import qchem.Blaze;
import qchem.Constants;   // π
import qchem.NanMax;

using namespace qchem;
using namespace qchem::Symmetry;

namespace
{
struct Crystal
{
    std::string             name;
    rmat3_t                 A;
    std::vector<int>        species;
    std::vector<rvec3_t>    fractional;
    bool                    d=false;     //!< d functions too, as x^a y^b z^c
    StructureSymmetryPtr    Group() const {return StructureSymmetry::Detect(A, species, fractional, 1e-4);}
    //! An s and the three p functions on each atom; the p in another order on odd species.
    std::vector<StoredSeed> Functions() const
    {
        std::vector<StoredSeed> f;
        for (size_t a=0;a<species.size();a++)
        {
            const rvec3_t c=A*fractional[a];
            f.emplace_back(c, SeedKind{3*species[a]}, Molecule::SphericalRepFactory(0), rvec_t{0.7});
            f.emplace_back(c, SeedKind{3*species[a]+1}, species[a]%2 ? Molecule::CartesianRepFactory({{0,0,1},{1,0,0},{0,1,0}}) : Molecule::SphericalRepFactory(1), rvec_t{1.3,1.3,1.3});
            if (d) f.emplace_back(c, SeedKind{3*species[a]+2}, Molecule::CartesianRepFactory({{2,0,0},{1,1,0},{1,0,1},{0,2,0},{0,1,1},{0,0,2}}), rvec_t{1.0,1.7,1.7,1.0,1.7,1.0});
        }
        return f;
    }
};
const double kA=7.0;
const rmat3_t kCube(kA,0,0, 0,kA,0, 0,0,kA), kFcc(0,kA/2,kA/2, kA/2,0,kA/2, kA/2,kA/2,0);
std::vector<Crystal> Crystals()
{
    return {{"NaCl",     kFcc,  {11,17}, {{0,0,0},{0.5,0.5,0.5}}},
            {"diamond",  kFcc,  {14,14}, {{0,0,0},{0.25,0.25,0.25}}, true},          // glides, and two atoms exchanged
            {"dimer",    kCube, {8,8},   {{0.35,0.5,0.5},{0.65,0.5,0.5}}},
            {"one atom", rmat3_t(kA,0,0, 0,kA,0, 0,0,0.65*kA), {12}, {{0,0,0}}},        // s with p_z is a star of one pair
            {"rutile",   rmat3_t(kA,0,0, 0,kA,0, 0,0,0.65*kA), {22,22,8,8,8,8}, {{0,0,0},{0.5,0.5,0.5},{0.3,0.3,0},{0.7,0.7,0},{0.2,0.8,0.5},{0.8,0.2,0.5}}}};
}

chmat_t Any(size_t n, bool real, unsigned seed)
{
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> u(-1,1);
    chmat_t D(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) {const double x=u(gen), y=u(gen); D(i,j)= i==j || real ? dcmplx(x) : dcmplx(x,y);}
    return D;
}
//! The mean of M(g) D M(g)^+ over the operations that keep k.
mat_t<dcmplx> GroupMean(const mat_t<dcmplx>& D, const Crystal& c, const rvec3_t& k)
{
    const auto f=c.Functions();
    mat_t<dcmplx> sum(D.rows(), D.columns(), dcmplx(0.0));
    size_t used=0;
    for (const SymOp& g : OperationsOf(*c.Group()))
    {
        const rvec3_t dk=Lattice_3D::ImageOfK(g, k)-k;
        if (std::fabs(dk.x-std::round(dk.x))+std::fabs(dk.y-std::round(dk.y))+std::fabs(dk.z-std::round(dk.z))>1e-9) continue;
        const mat_t<dcmplx> M=Lattice_3D::BuildBlochOperationRep(f, c.A, g, k);
        sum+=M*D*blazem::ctrans(M);
        used++;
    }
    return sum/double(used);
}
double Apart(const mat_t<dcmplx>& a, const mat_t<dcmplx>& b)
{
    double d=0;
    for (size_t i=0;i<a.rows();i++) for (size_t j=0;j<a.columns();j++) d=NanMax(d, std::abs(a(i,j)-b(i,j)));
    return d;
}
//! \brief A product of two functions stands for its element of an operator that turns with the crystal, as the overlap of two Gaussians does: a function of the vector from one to the other.
double Element(const Crystal& c, size_t i, size_t j, const ivec3_t& n)
{
    auto axis=[&](size_t f) -> int   // -1 for s, else which p
    {
        const size_t of=f%4, atom=f/4;
        if (of==0) return -1;
        return c.species[atom]%2 ? std::array{2,0,1}[of-1] : std::array{1,2,0}[of-1];   // harmonics: m_l=-1,0,1 is y, z, x
    };
    const rvec3_t r=c.A*(c.fractional[j/4]+rvec3_t(n.x,n.y,n.z)-c.fractional[i/4]);
    const std::array<double,3> v{r.x,r.y,r.z};
    const double g=std::exp(-0.05*(r*r))*(1.0+0.3*c.species[i/4]*c.species[j/4]);
    const int a=axis(i), b=axis(j);
    if (a<0 && b<0) return g;
    if (a<0) return  v[b]*g;
    if (b<0) return -v[a]*g;
    return (v[a]*v[b]-(a==b ? 3.0 : 0.0))*g;
}
}

//! At k=0 the mean over the stars is the mean over the group, for any real D.
TEST(SymmetryRelatedPairs, TheMeanIsTheGroupsMean)
{
    for (const Crystal& c : Crystals())
    {
        if (c.name=="rutile") continue;   // the next test but one
        const auto f=c.Functions();
        const auto group=c.Group();
        const auto pairs=group->RelatedPairs(f);
        ASSERT_EQ(pairs->NumOps(), group->NumOps()) << c.name;
        const chmat_t D=Any(pairs->NumFunctions(), true, 5);
        EXPECT_LT(Apart(pairs->Average(D), GroupMean(D, c, {0,0,0})), 1e-13) << c.name;
        EXPECT_GT(Apart(D, pairs->Average(D)), 0.1) << c.name << ": D did not have the symmetry";
    }
}

//! \brief Away from k=0 the phase that an exchange fixes is not used.  The mean is then only a part of the group's: taking the group's mean after it changes nothing, and what the group leaves as it
//! is, it leaves too.
TEST(SymmetryRelatedPairs, AtAnotherKTheMeanIsAPartOfTheGroupsMean)
{
    for (const Crystal& c : Crystals())
        for (const rvec3_t& k : {rvec3_t(0.5,0.5,0.5), rvec3_t(0.5,0.5,0), rvec3_t(0.2,0.2,0.2), rvec3_t(0,0,0.3)})
        {
            const auto f=c.Functions();
            const auto pairs=c.Group()->RelatedPairs(f, k);
            const chmat_t D=Any(pairs->NumFunctions(), false, 7);
            const chmat_t mean=pairs->Average(D);
            EXPECT_LT(Apart(GroupMean(mean, c, k), GroupMean(D, c, k)), 1e-13) << c.name << " " << k;
            const mat_t<dcmplx> G=GroupMean(D, c, k);
            chmat_t symmetric(G.rows());
            for (size_t i=0;i<G.rows();i++) for (size_t j=i;j<G.rows();j++) symmetric(i,j)= i==j ? dcmplx(std::real(G(i,j))) : G(i,j);
            EXPECT_LT(Apart(pairs->Average(symmetric), symmetric), 1e-13) << c.name << " " << k;
        }
}

//! An operation that turns x into (x+y)/sqrt(2) is not used, and one that turns only s functions is, whatever its angle.
TEST(SymmetryRelatedPairs, AnOperationThatMixesFunctionsIsLeftOut)
{
    const double h=std::sqrt(3.0)/2;
    const rmat3_t hex(5,-2.5,0, 0,5*h,0, 0,0,8);
    const auto group=StructureSymmetry::Detect(hex, {12}, {{0,0,0}}, 1e-4);
    ASSERT_EQ(group->NumOps(), 24u);
    const std::vector<StoredSeed> s{{{0,0,0}, SeedKind{0}, Molecule::SphericalRepFactory(0), {1.0}}}, p{{{0,0,0}, SeedKind{1}, Molecule::SphericalRepFactory(1), {1.0,1.0,1.0}}};
    EXPECT_EQ(group->RelatedPairs(s)->NumOps(), 24u);
    EXPECT_EQ(group->RelatedPairs(p)->NumOps(), 8u) << "the turns by 60 and 120 degrees mix x and y";

    const Crystal rutile=Crystals().back();   // its two-fold axes along x+y are kept: they exchange x and y
    const auto f=rutile.Functions();
    const auto pairs=rutile.Group()->RelatedPairs(f);
    EXPECT_EQ(pairs->NumOps(), rutile.Group()->NumOps());
    const chmat_t D=Any(pairs->NumFunctions(), true, 9);
    EXPECT_LT(Apart(pairs->Average(D), GroupMean(D, rutile, {0,0,0})), 1e-13);
}

//! What else is left out: a flip of the spin, an operation that moves k, and one that finds no function like it.
TEST(SymmetryRelatedPairs, TheOperationsThatAreNotUsed)
{
    const rmat3_t E(1,0,0, 0,1,0, 0,0,1), turn(0,-1,0, 1,0,0, 0,0,1), half(-1,0,0, 0,-1,0, 0,0,1), back(0,1,0, -1,0,0, 0,0,1);
    const auto s=Molecule::SphericalRepFactory(0);
    const std::vector<StoredSeed> one{{{0,0,0}, SeedKind{0}, s, {1.0}}};
    const auto flips=StructureSymmetry::Detect(kCube, {1}, {{0,0,0}}, {{E,{}},{half,{}},{turn,{},SpinAction::Flip},{back,{},SpinAction::Flip}}, 1e-6).TakeValue();
    EXPECT_EQ(flips->RelatedPairs(one)->NumOps(), 2u);
    const auto turns=StructureSymmetry::Detect(kCube, {1}, {{0,0,0}}, {{E,{}},{half,{}},{turn,{}},{back,{}}}, 1e-6).TakeValue();
    EXPECT_EQ(turns->RelatedPairs(one)->NumOps(), 4u);
    EXPECT_EQ(turns->RelatedPairs(one, {0.5,0,0})->NumOps(), 2u) << "the half turn takes it to minus itself, a reciprocal vector away";
    EXPECT_EQ(turns->RelatedPairs(one, {0.3,0,0})->NumOps(), 1u);
    EXPECT_EQ(turns->RelatedPairs(one, {0.5,0.5,0.3})->NumOps(), 4u);
    const std::vector<StoredSeed> beside{{{0,0,0}, SeedKind{0}, s, {1.0}}, {{1,0,0}, SeedKind{0}, s, {1.0}}, {{-1,0,0}, SeedKind{0}, s, {1.0}}};
    EXPECT_EQ(turns->RelatedPairs(beside)->NumOps(), 2u) << "functions beside the atoms have less symmetry than the atoms";
    const std::vector<StoredSeed> other{{{0,0,0}, SeedKind{0}, s, {1.0}}, {{1,0,0}, SeedKind{1}, s, {1.0}}, {{-1,0,0}, SeedKind{2}, s, {1.0}}};
    EXPECT_EQ(turns->RelatedPairs(other)->NumOps(), 1u) << "unlike functions are not exchanged";
    const std::vector<StoredSeed> off{{{0,0,0}, SeedKind{0}, s, {1.0}}, {{1,0,0}, SeedKind{1}, s, {1.0}}, {{-1.001,0,0}, SeedKind{1}, s, {1.0}}};
    EXPECT_EQ(turns->RelatedPairs(off)->NumOps(), 1u);
    EXPECT_EQ(turns->RelatedPairs(off, {0,0,0}, 2e-3)->NumOps(), 2u) << "within a larger tolerance";
    const std::vector<StoredSeed> norms{{{0,0,0}, SeedKind{0}, s, {1.0}}, {{1,0,0}, SeedKind{1}, s, {1.0}}, {{-1,0,0}, SeedKind{1}, s, {1.1}}};
    EXPECT_EQ(turns->RelatedPairs(norms)->NumOps(), 1u) << "another multiple of the function is not plus or minus the function";
}

//! \brief The stars of cells, against the geometry: an operator that turns with the crystal has the same element for every cell of a star, and the star holds every cell that the group gives.
TEST(SymmetryRelatedPairs, TheCellsOfAStarHaveTheSameElement)
{
    for (const Crystal& c : Crystals())
    {
        if (c.d) continue;
        const auto f=c.Functions();
        const auto group=c.Group();
        const auto pairs=group->RelatedPairs(f);
        const size_t n=pairs->NumFunctions();
        size_t represented=0, longest=0;
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
        {
            if (!pairs->Represents(i,j)) continue;
            represented+=pairs->StarSize(i,j);
            for (const ivec3_t& cell : {ivec3_t(0,0,0), ivec3_t(1,0,0), ivec3_t(1,-2,0), ivec3_t(2,1,-1)})
            {
                const auto star=pairs->CellsLike(i,j,cell);
                EXPECT_EQ(star.front(), cell);
                std::set<std::tuple<int,int,int>> cells;
                for (const ivec3_t& m : star)
                {
                    cells.insert({m.x,m.y,m.z});
                    EXPECT_NEAR(Element(c,i,j,m), Element(c,i,j,cell), 1e-12) << c.name << " (" << i << "," << j << ") cells " << cell << " and " << m;
                }
                EXPECT_EQ(cells.size(), star.size()) << "each cell once";
                longest=std::max(longest, star.size());
                // For two s functions: where the operations take the two centres, when both come back to these two or to each other.
                if (i%4==0 && j%4==0)
                {
                    std::set<std::tuple<int,int,int>> expected;
                    const rvec3_t a=c.fractional[i/4], b=c.fractional[j/4]+rvec3_t(cell.x,cell.y,cell.z);
                    for (const SymOp& g : OperationsOf(*group))
                        for (const bool exchange : {false,true})
                        {
                            const rvec3_t x=g.W*(exchange ? b : a)+g.tau, y=g.W*(exchange ? a : b)+g.tau;
                            const rvec3_t home=x-c.fractional[i/4], away=y-c.fractional[j/4];
                            const ivec3_t h(int(std::lround(home.x)),int(std::lround(home.y)),int(std::lround(home.z))), w(int(std::lround(away.x)),int(std::lround(away.y)),int(std::lround(away.z)));
                            if (norm(home-rvec3_t(h.x,h.y,h.z))>1e-6 || norm(away-rvec3_t(w.x,w.y,w.z))>1e-6) continue;
                            expected.insert({w.x-h.x,w.y-h.y,w.z-h.z});
                        }
                    EXPECT_EQ(cells, expected) << c.name << " (" << i << "," << j << ") cell " << cell;
                }
            }
        }
        EXPECT_LT(represented, n*(n+1)/2) << c.name << ": some elements vanish";
        EXPECT_GE(longest, 8u) << c.name;
    }
}

//! \brief A matrix summed over the cells, from the geometry alone: completed from the elements that stand for a star it is the same, and the stars add up to it.
TEST(SymmetryRelatedPairs, AMatrixIsCompletedFromOneElementOfEachStar)
{
    for (const Crystal& c : Crystals())
        for (const rvec3_t& k : {rvec3_t(0,0,0), rvec3_t(0.5,0.5,0.5), rvec3_t(0.25,0.25,0.25)})
        {
            if (c.d) continue;
            const auto f=c.Functions();
            const auto pairs=c.Group()->RelatedPairs(f, k);
            const size_t n=pairs->NumFunctions();
            auto sum=[&](size_t i, size_t j)
            {
                dcmplx h=0;
                for (int x=-5;x<=5;x++) for (int y=-5;y<=5;y++) for (int z=-5;z<=5;z++)
                {
                    const ivec3_t m(x,y,z);
                    const rvec3_t r=c.A*(c.fractional[j/4]+rvec3_t(x,y,z)-c.fractional[i/4]);
                    if (norm(r)<2.03*kA) h+=Lattice_3D::BlochPhase(k, m, false)*Element(c,i,j,m);   // a ball is as symmetric as the crystal, and no atom lies on its edge
                }
                return h;
            };
            chmat_t full(n), part(n);
            size_t alone=0;
            for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
            {
                const dcmplx h=sum(i,j);
                full(i,j)= i==j ? dcmplx(std::real(h)) : h;
                if (pairs->Represents(i,j)) {part(i,j)=full(i,j); alone++;}
                else part(i,j)=dcmplx(99.0);
            }
            pairs->Complete(part);
            EXPECT_LT(Apart(part, full), 1e-11) << c.name << " " << k;
            EXPECT_LT(alone, k.x==0.25 ? n*(n+1)/2 : n*(n+1)/4) << c.name << " " << k;
        }
}

//! A bound must not cancel in a star, and a NaN must not get lost in one.
TEST(SymmetryRelatedPairs, TheLargestOfAStarIsGivenToAllOfIt)
{
    const Crystal c=Crystals()[2];   // the dimer: its two p functions along the line, and s with p, go over with a minus
    const auto f=c.Functions();
    const auto pairs=c.Group()->RelatedPairs(f);
    const size_t n=pairs->NumFunctions();
    chmat_t M=Any(n, true, 3);
    const rsmat_t L=pairs->Largest(M);
    const chmat_t mean=pairs->Average(M);
    chmat_t ones(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) ones(i,j)=dcmplx(1.0);
    size_t cancelled=0, zeros=0;
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
    {
        const bool vanishes=dcmplx(mean(i,j))==0.0;
        if (vanishes) {EXPECT_EQ(L(i,j), 0.0); zeros++; continue;}
        EXPECT_GE(L(i,j), std::abs(dcmplx(M(i,j))));
        if (std::abs(dcmplx(pairs->Average(ones)(i,j)))<1e-12) cancelled++;
    }
    EXPECT_GT(zeros, 0u);
    EXPECT_GT(cancelled, 0u) << "a star whose signs cancel in the mean";
    double largest=0, found=0;
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) if (L(i,j)>0) {largest=std::max(largest, L(i,j)); found=std::max(found, std::abs(dcmplx(M(i,j))));}
    EXPECT_EQ(largest, found) << "one of its own elements";
    M(0,0)=dcmplx(std::numeric_limits<double>::quiet_NaN());
    const rsmat_t withNan=pairs->Largest(M);
    EXPECT_TRUE(std::isnan(withNan(0,0)));
    EXPECT_TRUE(std::isnan(withNan(4,4))) << "the s function of the other atom";
    EXPECT_FALSE(std::isnan(withNan(1,1)));
}

TEST(SymmetryRelatedPairs, TheKeySaysWhatIsSorted)
{
    const Crystal c=Crystals()[2];
    const auto f=c.Functions();
    const auto group=c.Group();
    EXPECT_EQ(group->RelatedPairs(f)->Key(), c.Group()->RelatedPairs(f)->Key());
    EXPECT_NE(group->RelatedPairs(f)->Key(), group->RelatedPairs(f, {0,0,0.5})->Key());
    EXPECT_EQ(group->RelatedPairs(f, {0.5,0.5,0.5})->NumOps(), group->RelatedPairs(f)->NumOps());
    EXPECT_NE(group->RelatedPairs(f, {0.5,0.5,0.5})->Key(), group->RelatedPairs(f)->Key()) << "the same operations at another k";
    std::set<std::string> keys;
    size_t groupsOfTwo=0;
    for (size_t e=0;e<group->NumOps();e++) for (size_t g=e+1;g<group->NumOps();g++)
        if (const auto two=group->Subgroup({e,g}))   // one of them is the identity
        {
            const auto pairs=two.Value()->RelatedPairs(f);
            EXPECT_EQ(pairs->NumOps(), 2u);
            keys.insert(pairs->Key());
            groupsOfTwo++;
        }
    EXPECT_GT(groupsOfTwo, 2u);
    EXPECT_EQ(keys.size(), groupsOfTwo) << "as many operations each, and others";

    const rmat3_t E(1,0,0, 0,1,0, 0,0,1);
    const Crystal two{"two", kCube, {8,8,8,8}, {{0,0,0},{0.5,0,0},{0,0.5,0},{0.5,0.5,0}}};
    auto shifted=[&](const rvec3_t& t) {return StructureSymmetry::Detect(two.A, two.species, two.fractional, {{E,{}},{E,t}}, 1e-6).TakeValue()->RelatedPairs(two.Functions());};
    EXPECT_NE(shifted({0.5,0,0})->Key(), shifted({0,0.5,0})->Key()) << "two translations";
}

TEST(SymmetryRelatedPairs, WhatIsRefused)
{
    const Crystal c=Crystals()[2];
    const auto f=c.Functions();
    EXPECT_THROW((void)c.Group()->RelatedPairs(f, {0,0,0}, 0.0), std::invalid_argument);
    // Four functions around an atom, each 0.8e-5 further out than its neighbour: the quarter turns pass the tolerance of 1e-5, and the half turn does not.
    const rmat3_t E(1,0,0, 0,1,0, 0,0,1), turn(0,-1,0, 1,0,0, 0,0,1), half(-1,0,0, 0,-1,0, 0,0,1), back(0,1,0, -1,0,0, 0,0,1);
    const auto turns=StructureSymmetry::Detect(kCube, {1}, {{0,0,0}}, {{E,{}},{turn,{}},{half,{}},{back,{}}}, 1e-6).TakeValue();
    const double step=0.8e-5;
    std::vector<StoredSeed> ring;
    for (const rvec3_t& p : {rvec3_t(1,0,0), rvec3_t(0,1+step,0), rvec3_t(-1-2*step,0,0), rvec3_t(0,-1-step,0)}) ring.emplace_back(p, SeedKind{0}, Molecule::SphericalRepFactory(0), rvec_t{1.0});
    EXPECT_THROW((void)turns->RelatedPairs(ring, {0,0,0}, 1e-5), std::invalid_argument);
    EXPECT_EQ(turns->RelatedPairs(ring, {0,0,0}, 1e-4)->NumOps(), 4u);
    EXPECT_EQ(turns->RelatedPairs(ring, {0,0,0}, 1e-6)->NumOps(), 1u);
    const auto pairs=c.Group()->RelatedPairs(f);
    chmat_t small(3);
    EXPECT_THROW((void)pairs->Average(small), std::invalid_argument);
    EXPECT_THROW(pairs->Complete(small),      std::invalid_argument);
    EXPECT_THROW((void)pairs->Largest(small), std::invalid_argument);
    const auto molecule=StructureSymmetry::Detect({1,1}, {{0,0,0},{0,0,1.4}}, 1e-4);
    EXPECT_THROW((void)molecule->RelatedPairs(f), std::logic_error);
}
