// File: L_BandPathHPKOT.C  The HPKOT band path (Hinuma et al. 2017; a port of seekpath on spglib, user ruling 2026-12-11) on cells whose
// answer is known.
//
// THE GATES (controller 2026-12-11).  Si fcc lands on the Setyawan-Curtarolo points the GUI's fcc preset draws.  Rutile (tP) and hcp Mg
// (hP) land on their families' points, in an input cell whose axes are PERMUTED away from spglib's standard ones: a mapping that only
// worked in the standard orientation fails there.  A low-symmetry (triclinic) cell still gets a valid path.  A point "lands on" a known
// one when a crystal point-group operation (with time reversal) maps it there modulo a reciprocal-lattice vector: HPKOT's standard
// orientation can pick any member of the star.
#include <gtest/gtest.h>
#include <cmath>
#include <set>
#include <string>
#include <vector>
import qchem.Symmetry.Lattice_3D.BandPathHPKOT;
import qchem.Symmetry.Lattice_3D.CrystalIdentifier;

using namespace qchem;
using namespace qchem::Symmetry::Lattice_3D;

namespace
{
constexpr double kAngstrom = 1.8897261246257702;

Matrix3D<double> Columns(const rvec3_t& a1, const rvec3_t& a2, const rvec3_t& a3)
{
    return Matrix3D<double>(a1.x, a2.x, a3.x, a1.y, a2.y, a3.y, a1.z, a2.z, a3.z);
}

//! The HPKOT path through the FACE: spglib's identifier identifies the cell, the tables are keyed on its identity.
Outcome<HPKOTPath, std::string> MakeHPKOTPath(const Matrix3D<double>& A, const std::vector<AtomSite>& basis)
{
    const auto spg=MakeSpglibIdentifier();
    auto id=spg->Identify(A, basis, 1e-5);
    if (!id) return Outcome<HPKOTPath, std::string>::Fail(id.Error().details);
    return Symmetry::Lattice_3D::MakeHPKOTPath(*id, *spg, 1e-5);
}

//! Is \a k one of \a target's star partners modulo G: U k - target integer for some reciprocal point op U of the crystal?
bool Equivalent(const rvec3_t& k, const rvec3_t& target, const Matrix3D<double>& A, const std::vector<AtomSite>& basis)
{
    const auto ours=MakeOwnIdentifier()->Identify(A, basis, 1e-5);
    if (!ours) throw std::runtime_error(ours.Error().details);
    for (const auto& op : ours->operations)
        for (double timeReversal : {1.0, -1.0})
        {
            const rvec3_t d=timeReversal*(Transpose(Invert(op.W))*k)-target;
            if (std::abs(d.x-std::round(d.x))<1e-8 && std::abs(d.y-std::round(d.y))<1e-8 && std::abs(d.z-std::round(d.z))<1e-8) return true;
        }
    return false;
}

//! The base letter of a display label ("Y₂" -> "Y", "Σ₀" -> "Σ"): HPKOT names equivalent copies of one point with subscripts (aP3's
//! Y and Y₂ = -Y), so only points of DIFFERENT base letters must differ modulo G.
std::string Base(const std::string& l)
{
    const auto sub=l.find("\xE2\x82");   // the UTF-8 lead bytes of the subscript digits U+2080..U+2089
    return sub==std::string::npos ? l : l.substr(0, sub);
}

//! The path is self-consistent: every segment's ends are defined points, Γ is the origin, and no two points of different base letters
//! coincide modulo G.
void ExpectAValidPath(const HPKOTPath& p)
{
    ASSERT_EQ(p.labels.size(), p.points.size());
    ASSERT_FALSE(p.segments.empty());
    const std::set<std::string> defined(p.labels.begin(), p.labels.end());
    for (const auto& [a, b] : p.segments)
    {
        EXPECT_TRUE(defined.count(a)) << p.extendedBravais << ": segment end " << a << " is not a point";
        EXPECT_TRUE(defined.count(b)) << p.extendedBravais << ": segment end " << b << " is not a point";
    }
    const rvec3_t g=p.Point("Γ");
    EXPECT_EQ(g, rvec3_t(0,0,0));
    for (size_t i=0;i<p.points.size();i++) for (size_t j=i+1;j<p.points.size();j++)
    {
        const rvec3_t d=p.points[i]-p.points[j];
        const bool sameModG=std::abs(d.x-std::round(d.x))<1e-9 && std::abs(d.y-std::round(d.y))<1e-9 && std::abs(d.z-std::round(d.z))<1e-9;
        if (Base(p.labels[i])!=Base(p.labels[j]))
            EXPECT_FALSE(sameModG) << p.extendedBravais << ": " << p.labels[i] << " and " << p.labels[j] << " coincide modulo G";
    }
}
} // namespace

//! Si (diamond, Fd-3m 227): cF2, and every point lands on the Setyawan-Curtarolo fcc point the GUI preset draws on this primitive cell.
TEST(BandPathHPKOT, SiliconIsCF2AndLandsOnTheFccPreset)
{
    const double a=10.26;
    const Matrix3D<double> A=Columns({0, a/2, a/2}, {a/2, 0, a/2}, {a/2, a/2, 0});
    const std::vector<AtomSite> basis={{14, {0,0,0}}, {14, {0.25,0.25,0.25}}};
    auto p=MakeHPKOTPath(A, basis);
    ASSERT_TRUE(p) << p.Error();
    EXPECT_EQ(p->spaceGroup, 227);
    EXPECT_EQ(p->extendedBravais, "cF2");
    ExpectAValidPath(*p);
    const std::pair<const char*, rvec3_t> preset[] = {{"X", {0.5,0,0.5}}, {"L", {0.5,0.5,0.5}}, {"W", {0.5,0.25,0.75}},
                                                      {"K", {0.375,0.375,0.75}}, {"U", {0.625,0.25,0.625}}};
    for (const auto& [label, k] : preset)
        EXPECT_TRUE(Equivalent(p->Point(label), k, A, basis)) << label << " = " << p->Point(label) << " is not the preset's " << k;
    EXPECT_EQ(p->segments.front(), std::make_pair(std::string("Γ"), std::string("X")));
}

//! Rutile TiO2 (P4_2/mnm, 136): tP1.  The input cell is PERMUTED (c along the first vector), so the standard Z = c*/2 must come back as
//! (1/2, 0, 0) in THIS cell's basis, X as one of (0, 1/2, 0) or (0, 0, 1/2), M as (0, 1/2, 1/2).
TEST(BandPathHPKOT, RutileIsTP1InAPermutedCell)
{
    const double a=4.594*kAngstrom, c=2.959*kAngstrom, u=0.3049;
    const Matrix3D<double> A=Columns({c,0,0}, {0,a,0}, {0,0,a});   // a1 = c axis
    auto at=[](double x, double y, double z){ return rvec3_t(z, x, y); };   // the standard (x,y,z) in the permuted basis
    const std::vector<AtomSite> basis={{22, at(0,0,0)}, {22, at(0.5,0.5,0.5)}, {8, at(u,u,0)}, {8, at(1-u,1-u,0)},
                                       {8, at(0.5+u,0.5-u,0.5)}, {8, at(0.5-u,0.5+u,0.5)}};
    auto p=MakeHPKOTPath(A, basis);
    ASSERT_TRUE(p) << p.Error();
    EXPECT_EQ(p->spaceGroup, 136);
    EXPECT_EQ(p->extendedBravais, "tP1");
    ExpectAValidPath(*p);
    EXPECT_TRUE(Equivalent(p->Point("Z"), {0.5,0,0}, A, basis)) << "Z is c*/2: " << p->Point("Z");
    EXPECT_TRUE(Equivalent(p->Point("X"), {0,0.5,0}, A, basis)) << "X is a*/2: " << p->Point("X");
    EXPECT_TRUE(Equivalent(p->Point("M"), {0,0.5,0.5}, A, basis)) << p->Point("M");
    EXPECT_TRUE(Equivalent(p->Point("A"), {0.5,0.5,0.5}, A, basis)) << p->Point("A");
}

//! hcp Mg (P6_3/mmc, 194): hP2.  |K| = 4 pi / 3a (the zone corner), |M| = 2 pi / (sqrt 3 a), A = c*/2 -- in a cell whose c axis is the
//! SECOND vector.
TEST(BandPathHPKOT, HcpMagnesiumIsHP2)
{
    const double a=3.209*kAngstrom, c=5.211*kAngstrom;
    const Matrix3D<double> A=Columns({a,0,0}, {0,c,0}, {-a/2, 0, a*std::sqrt(3.0)/2});   // a1, c (along y), a2 (120 degrees from a1, in xz)
    auto at=[](double x, double y, double z){ return rvec3_t(x, z, y); };
    const std::vector<AtomSite> basis={{12, at(1.0/3, 2.0/3, 0.25)}, {12, at(2.0/3, 1.0/3, 0.75)}};
    auto p=MakeHPKOTPath(A, basis);
    ASSERT_TRUE(p) << p.Error();
    EXPECT_EQ(p->spaceGroup, 194);
    EXPECT_EQ(p->extendedBravais, "hP2");
    ExpectAValidPath(*p);
    const Matrix3D<double> B=Transpose(Invert(A));   // reciprocal vectors (columns), without 2 pi
    auto len=[&](const rvec3_t& k){ return 2*M_PI*norm(B*k); };
    EXPECT_NEAR(len(p->Point("K")), 4*M_PI/(3*a), 1e-10);
    EXPECT_NEAR(len(p->Point("M")), 2*M_PI/(std::sqrt(3.0)*a), 1e-10);
    EXPECT_TRUE(Equivalent(p->Point("A"), {0,0.5,0}, A, basis)) << "A is c*/2: " << p->Point("A");
}

//! A TRIClINIC cell (two different atoms at general positions in a skewed cell: P1 or P-1) still gets a valid HPKOT path, aP2 or aP3,
//! with every point half a reciprocal vector or Γ.
TEST(BandPathHPKOT, ATriclinicCellGetsAValidPath)
{
    const Matrix3D<double> A=Columns({7.1, 0.0, 0.0}, {1.3, 8.2, 0.0}, {-0.9, 1.7, 9.4});
    const std::vector<AtomSite> basis={{6, {0.11,0.23,0.37}}, {8, {0.61,0.42,0.79}}};
    auto p=MakeHPKOTPath(A, basis);
    ASSERT_TRUE(p) << p.Error();
    EXPECT_EQ(p->bravais, "aP");
    EXPECT_TRUE(p->extendedBravais=="aP2" || p->extendedBravais=="aP3") << p->extendedBravais;
    ExpectAValidPath(*p);
    for (size_t i=0;i<p->points.size();i++)
    {
        const rvec3_t k2=2.0*p->points[i];
        EXPECT_NEAR(k2.x, std::round(k2.x), 1e-9) << p->labels[i];
        EXPECT_NEAR(k2.y, std::round(k2.y), 1e-9) << p->labels[i];
        EXPECT_NEAR(k2.z, std::round(k2.z), 1e-9) << p->labels[i];
    }
}


//! OUR identifier through the same face: the operations, no standard setting -- and the tables refuse it BY NAME, never guess.
TEST(BandPathHPKOT, OurIdentifierHasNoStandardSettingAndTheTablesSayWhy)
{
    const double a=10.26;
    const Matrix3D<double> A=Columns({0, a/2, a/2}, {a/2, 0, a/2}, {a/2, a/2, 0});
    const std::vector<AtomSite> basis={{14, {0,0,0}}, {14, {0.25,0.25,0.25}}};
    const auto own=MakeOwnIdentifier();
    auto id=own->Identify(A, basis, 1e-5);
    ASSERT_TRUE(id);
    EXPECT_EQ(id->operations.size(), 48u) << "diamond's point group, Oh";
    EXPECT_FALSE(id->standard.has_value());
    auto p=Symmetry::Lattice_3D::MakeHPKOTPath(*id, *own, 1e-5);
    ASSERT_FALSE(p);
    EXPECT_NE(p.Error().find("cannot name the group"), std::string::npos) << p.Error();
    auto nig=own->NiggliReduce(A, 1e-5);
    ASSERT_FALSE(nig);
    EXPECT_EQ(nig.Error().why, IdentifyRefusal::Why::NotImplemented);
    CrystalIdentity broken=*id;
    broken.whyNoStandard.clear();
    std::string why;
    EXPECT_THROW((void)broken.RequireStandard(why), std::logic_error) << "the invariant: whyNoStandard exactly when standard is empty";
}
