// File: BeckeMeshUT.C  The periodic Becke mesh, checked STRUCTURALLY -- no SCF, no energies.
//
// Three questions, all of them settled here rather than in IntegrationTests (user rule: the dev loop is
// unit, integration is acceptance only):
//
//   (1) WHAT IS IN A SITE BLOCK?  MakePeriodicBeckeMesh builds atom `a`'s single-centre radial x angular
//       product grid about R_a, and then EMITS EACH POINT WRAPPED INTO THE HOME CELL
//       (`kpt = r - A*n0`, UnitCell.C).  So the stored coordinate is NOT R_a + offset, and
//       `|point - R_a|` is not the offset length -- which is the entire content of the 2026-09-07
//       "199 distinct radii, span [0.0247, 17.75] on the corner atom" measurement.  The offset must be
//       recovered modulo the lattice; done so, a site block decomposes exactly into radial nodes x
//       angular directions about ITS OWN atom.
//
//   (2) IS THE ATOM ASSIGNMENT RIGHT?  Each point carries a site (= atom) index, and consumers integrate
//       w_A f over the block and call it an atomic quantity.  The decomposition above is a sharp test of
//       that label: it must succeed about the block's own atom and FAIL about every other atom.
//
//   (3) DOES A 2x2x2 SUPERCELL CARRY THE 1x1x1 MESH, EIGHT TIMES?  The infinite crystal is identical in
//       both settings, the recipe does not depend on the cell, and every point is wrapped -- so folded
//       back into the PRIMITIVE cell the two meshes must coincide point-for-point and weight-for-weight.
//       (The eps-converged image series is gathered in cell layers whose geometry differs between the
//       settings, so weights agree to the series' own eps, not bitwise.)
//
// The corner atom (Si at frac (0,0,0)) is the atom this file exists to clear: past bugs came from cell
// imaging with negative coordinates, and the wrapped-coordinate artifact above is largest exactly there.
#include "gtest/gtest.h"
#include <memory>
#include <vector>
#include <cmath>
#include <algorithm>
#include <iostream>
#include <iomanip>

import qchem.Lattice_3D;      // UnitCell / FCCUnitCell / Supercell
import qchem.Mesh;
import qchem.Mesh.Radial;     // MakeRadial  -- the radial nodes a site block must decompose onto
import qchem.Mesh.Angular;    // MakeAngular -- the shared directions of the FREE build
import qchem.Mesh.XCPolicy;   // BeckeXCParams: ask for the RECIPE, never for cellKind alone
import qchem.Types;
import qchem.MeshFactory;   // MakeMesh: the geometry's mesh, by overload on its concrete type (V-MESH-FACTORY step 4)
import qchem.MeshFactory.Internal.PartitionWeightMemo;   // CellMeshMemo, PartitionRule
import qchem.Mesh.BeckePartition;     // PeriodicBeckeWeight / BeckeCellFunction: the relative screen against the full products
import qchem.StructureData;           // the real cells the screen is gated on (Si_diamond, NaF_rocksalt, MnO_AFM2)
import qchem.Matrix3D;                // Invert / Transpose: the cell's interplanar floor, as the build computes it
import qchem.MeshFactory.SymmetrizeMesh;           // StabilizerOrbitReps + MakeInvariantAngularMesh: the per-orbit partition gate
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
import qchem.Reporting;               // TimingWindow: the W2b bucket's build count (the angular-set memo gate)
import qchem.Timing;      // the timing ledger

using namespace qchem;
using qcMesh::Mesh;
namespace SL = qchem::Symmetry::Lattice_3D;

namespace {

// A deliberately SMALL recipe: this file measures structure, not accuracy, and the structure is
// recipe-independent.  nRadial=10 keeps the un-wrap search cheap and matches the numbers recorded in
// doc/OpenWork.md item BM so the two can be compared directly.
qcMesh::MeshParams Recipe() {return qcMesh::BeckeXCParams(10, 2.0, 11);}

UnitCell SiPrimitive()
{
    FCCUnitCell c(10.26);
    c.AddAtom(14, {0.00,0.00,0.00});    // THE CORNER ATOM
    c.AddAtom(14, {0.25,0.25,0.25});    // the interior control
    return c;
}

// The group imposed on a cell: what the site-adapted (W2b) MakeMesh(cell, mp, group) takes.
Symmetry::StructureSymmetryPtr GroupOf(const UnitCell& cell)
{
    const Lattice_3D lat(cell, ivec3_t(1,1,1));
    return lat.SymmetryUnder(lat.GetSpaceGroup().Ops());
}

//! \brief The offset of a WRAPPED mesh point from a centre, recovered modulo the lattice.
//!
//! The emitted point is \f$p = R_a + v - A n_0\f$ for the product-grid offset \f$v\f$ and some integer
//! \f$n_0\f$, so \f$v = p - R_a + A n\f$ for exactly one \a n in a bounded box.  Returns every
//! \f$\|v\|\f$ over the search box that lands on a radial node, so the caller can see BOTH that a match
//! exists and that it is unique.
struct Unwrapped {std::vector<double> r; std::vector<rvec3_t> u;};   // matched radii and unit directions

//! The lattice translations \f$A n\f$ searched, hoisted out of the point loop (it is the only matrix
//! work in an otherwise-scalar O(pts x |n|) scan).  \a N=8 covers offsets out to ~47 a.u. on the
//! primitive cell here -- comfortably past the outermost radial node any point survives the tail drop at
//! -- and an N that were too small could only ever UNDER-count matches, which every caller asserts
//! against (matched == pts), so this cannot hide a defect.
std::vector<rvec3_t> LatticeBox(const UnitCell& cell, int N=8)
{
    std::vector<rvec3_t> L;
    for (int i=-N; i<=N; ++i)
    for (int j=-N; j<=N; ++j)
    for (int k=-N; k<=N; ++k) L.push_back(cell.ToCartesian(rvec3_t(i,j,k)));
    return L;
}

Unwrapped UnwrapOntoNodes(const std::vector<rvec3_t>& L, const rvec3_t& p, const rvec3_t& R,
                          const rvec_t& nodes)
{
    Unwrapped out;
    // MakeRadial returns the nodes ascending, so the node hunt is a binary search, not a scan -- which
    // matters: the wrong-atom discriminator below runs this 16x16x868 times.
    std::vector<double> nd(nodes.size());
    for (size_t n=0; n<nodes.size(); ++n) nd[n]=nodes[n];
    const double rMax=nd.back();
    const rvec3_t d=p-R;
    for (size_t l=0; l<L.size(); ++l)
    {
        const rvec3_t v=d+L[l];
        const double  r=sqrt(v*v);
        if (r>rMax*1.000001) continue;
        auto it=std::lower_bound(nd.begin(), nd.end(), r);
        for (int t=0; t<2; ++t)   // the first node >= r, and the one below it
        {
            if (t==1) {if (it==nd.begin()) break; --it;}
            if (it==nd.end()) continue;
            if (fabs(r-*it)>1e-9*std::max(1.0,*it)) continue;
            out.r.push_back(*it);
            // max(r, DBL_MIN): the optimizer divides before the select, and a point ON the atom's 0/0 trips the NaN trap (FPTrap.md).
            const double rSafe=std::max(r, std::numeric_limits<double>::min());
            out.u.push_back(r>0 ? rvec3_t(v.x/rSafe,v.y/rSafe,v.z/rSafe) : rvec3_t(0,0,0));
        }
    }
    return out;
}

// Distinct values of a list, to a relative tolerance.
size_t NDistinct(std::vector<double> v)
{
    std::sort(v.begin(), v.end());
    size_t n=0;
    for (size_t i=0; i<v.size(); ++i)
        if (i==0 || fabs(v[i]-v[i-1])>1e-9*std::max(1.0,fabs(v[i]))) ++n;
    return n;
}

// Minimum-image separation of two points, measured in cell \a c.  Wrapping is done with floor(), so two
// coordinates either side of a cell face differ by a whole lattice vector and NOTHING else -- comparing
// wrapped points by raw distance would call those a mismatch.
double MinImageDistance(const UnitCell& c, const rvec3_t& a, const rvec3_t& b)
{
    rvec3_t f=c.ToFractional(a)-c.ToFractional(b);
    f.x-=floor(f.x+0.5); f.y-=floor(f.y+0.5); f.z-=floor(f.z+0.5);
    const rvec3_t d=c.ToCartesian(f);
    return sqrt(d*d);
}

// One site block's decomposition about one centre: how many of its points land on a radial node.
struct Decomp {size_t pts=0, matched=0, ambiguous=0, offDirection=0; size_t nRadii=0; double rMax=0;};

Decomp Decompose(const std::vector<rvec3_t>& L, const Mesh& m, size_t site, const rvec3_t& R,
                 const rvec_t& nodes, const rvec3vec_t* dirs)
{
    Decomp d;
    std::vector<double> radii;
    for (size_t i=m.SiteBegin(site); i<m.SiteEnd(site); ++i)
    {
        ++d.pts;
        const Unwrapped u=UnwrapOntoNodes(L, m.Points()[i], R, nodes);
        if (u.r.empty()) continue;
        ++d.matched;
        if (NDistinct(u.r)>1) ++d.ambiguous;
        radii.push_back(u.r[0]);
        d.rMax=std::max(d.rMax,u.r[0]);
        if (dirs)
        {
            bool hit=false;
            for (size_t q=0; q<u.u.size() && !hit; ++q)
                for (size_t e=0; e<dirs->size(); ++e)     // indexed: Blaze iterator op!= is not visible here
                {
                    const rvec3_t t=u.u[q]-(*dirs)[e];
                    if (sqrt(t*t)<1e-9) {hit=true; break;}
                }
            if (!hit && u.r[0]>0) ++d.offDirection;
        }
    }
    d.nRadii=NDistinct(radii);
    return d;
}

} // anon

//---------------------------------------------------------------------------------------------------
// (1) + (2): THE SITE BLOCK IS ITS OWN ATOM'S PRODUCT GRID, WRAPPED -- CORNER ATOM INCLUDED.
//
// This is the assertion doc/OpenWork.md BM(4) asked for before any cell-to-cell comparison could mean
// anything, and it RETIRES the "199 vs 49 distinct radii" lead: measured in the recovered offset both
// sites carry the SAME small set of radial nodes.  The 199 was the wrap, and the corner atom looked
// worse only because an atom at (0,0,0) has its whole grid straddling three cell faces.
TEST(BeckeMesh, FreeSiteBlockIsItsOwnAtomsProductGridWrappedIntoTheCell)
{
    const UnitCell cell=SiPrimitive();
    const qcMesh::MeshParams mp=Recipe();
    const Mesh m=MakeMesh(cell, mp);
    const rvec_t     nodes=qcMesh::MakeRadial(mp).R();
    const rvec3vec_t dirs =qcMesh::MakeAngular(mp).Dirs();
    const std::vector<rvec3_t> L=LatticeBox(cell);

    std::vector<rvec3_t> R; for (const Site& a : cell.Sites()) R.push_back(a.R);
    ASSERT_EQ(m.NSites(), R.size());

    for (size_t s=0; s<m.NSites(); ++s)
    {
        const Decomp d=Decompose(L, m, s, R[s], nodes, &dirs);
        const rvec3_t f=cell.ToFractional(R[s]);
        std::cout<<"[becke free] site "<<s<<" atom frac ("<<f.x<<","<<f.y<<","<<f.z<<"): "<<d.pts
                 <<" pts, "<<d.matched<<" on a radial node, "<<d.nRadii<<" distinct radii, rMax="
                 <<d.rMax<<", ambiguous="<<d.ambiguous<<", off-direction="<<d.offDirection<<std::endl;
        EXPECT_EQ(d.matched, d.pts) << "site "<<s<<": a point does not sit on any radial node about its "
            "own atom -- the site block is not that atom's product grid";
        EXPECT_LE(d.nRadii, size_t(mp.nRadial)) << "site "<<s<<": more distinct radii than radial nodes";
        EXPECT_EQ(d.offDirection, 0u) << "site "<<s<<": a point's recovered direction is not in the "
            "angular set -- the product structure is broken even though the radius matched";
    }

    // THE CORNER ATOM IS NOT SPECIAL.  Si's two sites are symmetry-equivalent, so their blocks must be
    // the same size and carry the same RadialSpheres; the recorded 199-vs-49 asymmetry was the wrapping.
    const size_t n0=m.SiteEnd(0)-m.SiteBegin(0), n1=m.SiteEnd(1)-m.SiteBegin(1);
    EXPECT_EQ(n0, n1) << "the corner atom's block is a different size from the interior atom's";
    EXPECT_EQ(Decompose(L,m,0,R[0],nodes,nullptr).nRadii,
              Decompose(L,m,1,R[1],nodes,nullptr).nRadii)
        << "the corner atom carries a different set of RadialSpheres from the interior atom";
}

//---------------------------------------------------------------------------------------------------
// (2), sharpened: the site LABEL is checked by trying the decomposition about the WRONG atom.
TEST(BeckeMesh, SiteBlockPointsDecomposeAboutTheirOwnAtomAndNoOther)
{
    const UnitCell cell=SiPrimitive();
    const qcMesh::MeshParams mp=Recipe();
    const Mesh m=MakeMesh(cell, mp);
    const rvec_t nodes=qcMesh::MakeRadial(mp).R();
    const std::vector<rvec3_t> L=LatticeBox(cell);
    std::vector<rvec3_t> R; for (const Site& a : cell.Sites()) R.push_back(a.R);

    for (size_t s=0; s<m.NSites(); ++s)
        for (size_t b=0; b<R.size(); ++b)
        {
            const Decomp d=Decompose(L, m, s, R[b], nodes, nullptr);
            std::cout<<"[becke label] site "<<s<<" about atom "<<b<<": "<<d.matched<<"/"<<d.pts
                     <<" on a radial node"<<std::endl;
            if (b==s) EXPECT_EQ(d.matched, d.pts)  << "site "<<s<<" does not belong to atom "<<s;
            else      EXPECT_LT(d.matched, d.pts)  << "site "<<s<<" decomposes about atom "<<b<<" too -- "
                                                      "the atom assignment carries no information";
        }
}

//---------------------------------------------------------------------------------------------------
// The site-adapted builder reads the recipe's DEGREE and no scheme: replacing the scheme is the policy layer's call (policy
// InvariantAngularRule, SolidSetup), which also resolves an unset degree.  So an unset degree reaching the builder is a caller that skipped
// the policy -- a broken invariant, thrown -- where the builder used to pick the Becke default itself (lane B 2026-12-12).
TEST(BeckeMesh, TheSiteAdaptedBuilderRefusesAnUnresolvedAngularDegree)
{
    const UnitCell cell=SiPrimitive();
    qcMesh::MeshParams mp=Recipe(); mp.angularDegree=0;
    EXPECT_THROW((void)MakeMesh(cell, mp, *GroupOf(cell), qcMesh::MeshInvariance::ImposedSymmetry), std::logic_error);
}

//---------------------------------------------------------------------------------------------------
// The same, on the IMPOSED (site-adapted, W2b) build.  Its angular sets are built per orbit inside
// MakeMesh(cell, mp, group) and are not reproducible from outside, so only the RADIAL axis is asserted --
// which is enough: the radii are what the wrapped coordinate destroyed.
// THE ANGULAR-SET MEMO (lane S 2026-12-21, the LiCoO2 census): a cell's mesh maker builds each degree's site angular sets ONCE for the degree
// probe (AngularRuleOn, the Becke climb's question) and the mesh build alike.  Gate: probe then build is ONE build in the W2b bucket (two
// without the memo), and the memo's mesh is the memo-free mesh point for point, weight for weight, bit for bit.
TEST(BeckeMesh, TheDegreeProbeAndTheBuildShareOneSetOfSiteAngularSets)
{
    const UnitCell cell=SiPrimitive();
    const qcMesh::MeshParams mp=Recipe();
    const Symmetry::StructureSymmetryPtr group=GroupOf(cell);
    const Mesh plain=MakeMesh(cell, mp, *group, qcMesh::MeshInvariance::ImposedSymmetry);   // no memo
    const auto memo=std::make_shared<CellMeshMemo>();
    size_t builds=0;
    {
        report::TimingWindow window("angular-set memo gate", /*driver*/false);
        ASSERT_TRUE(SiteAdaptedAngularRule(cell, mp.angularDegree, *group, &memo->angularSets));              // the probe builds them
        const Mesh shared=MakeMesh(cell, mp, *group, qcMesh::MeshInvariance::ImposedSymmetry, memo.get());     // the build reads them
        const report::json ledger=window.Breakdown();
        const std::string W2b="setup: site-adapted angular sets (W2b)";
        builds = ledger.contains(W2b) ? ledger.at(W2b).at("calls").get<size_t>() : size_t(0);
        ASSERT_EQ(shared.size(), plain.size());
        for (size_t i=0;i<plain.size();i++)
        {
            ASSERT_EQ(shared.Points()[i].x, plain.Points()[i].x) << "point " << i;
            ASSERT_EQ(shared.Points()[i].y, plain.Points()[i].y) << "point " << i;
            ASSERT_EQ(shared.Points()[i].z, plain.Points()[i].z) << "point " << i;
            ASSERT_EQ(shared.Weights()[i], plain.Weights()[i]) << "weight " << i;
        }
    }
    EXPECT_EQ(builds, 1u) << "the degree probe and the mesh build must share one build of the site angular sets";
}

// One memo asked for one degree under TWO groups holds two sets: the second mesh is the one its own group builds, never the first group's.
TEST(BeckeMesh, TheMemoOfSiteAngularSetsKeepsOneSetPerGroup)
{
    const UnitCell cell=SiPrimitive();
    const qcMesh::MeshParams mp=Recipe();
    const Symmetry::StructureSymmetryPtr whole=GroupOf(cell), one=Lattice_3D(cell, ivec3_t(1,1,1)).SymmetryUnder({{Matrix3D<double>(1,0,0,0,1,0,0,0,1), rvec3_t(0,0,0)}});
    ASSERT_GT(whole->NumOps(), one->NumOps());
    const Mesh plain=MakeMesh(cell, mp, *one, qcMesh::MeshInvariance::ImposedSymmetry);
    const auto memo=std::make_shared<CellMeshMemo>();
    const Mesh first =MakeMesh(cell, mp, *whole, qcMesh::MeshInvariance::ImposedSymmetry, memo.get());
    const Mesh second=MakeMesh(cell, mp, *one,   qcMesh::MeshInvariance::ImposedSymmetry, memo.get());
    ASSERT_EQ(second.size(), plain.size());
    size_t moved=0;
    for (size_t i=0;i<plain.size();i++)
    {
        ASSERT_EQ(norm(second.Points()[i]-plain.Points()[i]), 0.0) << "point " << i;
        ASSERT_EQ(second.Weights()[i], plain.Weights()[i]) << "weight " << i;
        if (first.size()==plain.size() && norm(first.Points()[i]-plain.Points()[i])>1e-6) ++moved;
    }
    EXPECT_TRUE(first.size()!=plain.size() || moved>0) << "the two groups build the same mesh -- the fixture tests nothing";
}

// A kept maker's memo is right only at its own geometry, so the maker is kept by an EXACT comparison: one double's last bit is another geometry.
TEST(BeckeMesh, AMeshMakerIsKeptOnlyWhileTheGeometryIsExactlyTheSame)
{
    const UnitCell cell=SiPrimitive();
    const auto held=MakeMeshMaker(cell);
    EXPECT_NE(KeepMeshMaker(nullptr, cell), nullptr);
    EXPECT_EQ(KeepMeshMaker(held, SiPrimitive()), held) << "an equal cell keeps the maker";
    const auto next=[](double x){return std::nextafter(x, std::numeric_limits<double>::infinity());};
    std::vector<rvec3_t> R0; for (const Site& a : cell.Sites()) R0.push_back(a.R);
    for (size_t a=0; a<R0.size(); a++) for (int x=0; x<3; x++)
    {
        std::vector<rvec3_t> R=R0;
        double& c = x==0 ? R[a].x : x==1 ? R[a].y : R[a].z;
        c=next(c);
        UnitCell moved=cell; moved.MoveSites(R);
        const auto maker=KeepMeshMaker(held, moved);
        EXPECT_NE(maker, held) << "atom "<<a<<" moved by the smallest double along axis "<<x;
        EXPECT_FALSE(maker->Geometry()==held->Geometry());
    }
    for (int i=0; i<3; i++) for (int j=0; j<3; j++)
    {
        Matrix3D<double> A=cell.GetCellMatrix();
        A(i,j)=next(A(i,j));
        UnitCell strained(A);   // the same Cartesian places in a cell one bit away
        for (const Site& a : cell.Sites()) strained.AddAtom(a.Z, rvec3_t(0,0,0));
        strained.MoveSites(R0);
        EXPECT_NE(KeepMeshMaker(held, strained), held) << "cell entry "<<i<<","<<j;
    }
    UnitCell sized=cell;   // the same atoms and lattice: a uniform mesh counts its divisions on the sizing box
    Matrix3D<double> B=cell.GetCellMatrix(); B(0,0)=next(B(0,0));
    sized.SetSizingCell(B);
    EXPECT_NE(KeepMeshMaker(held, sized), held) << "the sizing box";
    sized.SetSizingCell(cell.GetCellMatrix());
    EXPECT_EQ(KeepMeshMaker(held, sized), held) << "a stated sizing box equal to the cell is no difference";
}

namespace {
void ExpectTheSameBits(const Mesh& a, const Mesh& b, const std::string& which)
{
    ASSERT_EQ(a.size(), b.size()) << which;
    ASSERT_EQ(a.NSites(), b.NSites()) << which;
    for (size_t s=0; s<a.NSites(); s++) ASSERT_EQ(a.SiteBegin(s), b.SiteBegin(s)) << which;
    for (size_t i=0; i<a.size(); i++)
        ASSERT_TRUE(a.Points()[i].x==b.Points()[i].x && a.Points()[i].y==b.Points()[i].y && a.Points()[i].z==b.Points()[i].z
                    && a.Weights()[i]==b.Weights()[i]) << which << ", point " << i;
}
//! The weights a build computed and took from the memo, as it reports them.
std::pair<long,long> ComputedAndReused(const std::function<Mesh()>& build, Mesh& out)
{
    report::Begin("kept weights gate");
    {report::Section here("mesh"); out=build();}
    const report::json m=report::CurrentRunReport().at("mesh");
    report::End();
    return {m.at("weightsComputed").get<long>(), m.at("weightsReused").get<long>()};
}
} //anon

// THE KEPT PARTITION WEIGHTS (lane S 2026-12-31): a climb over one maker takes a repeated node's weight from the memo.  Every mesh is the one a
// maker that keeps nothing builds, bit for bit, whatever was built before it; and the reuse really happens (a repeated mesh computes nothing).
TEST(BeckeMesh, AClimbThatKeepsItsWeightsBuildsTheSameMeshes)
{
    const UnitCell cell=SiPrimitive();
    const Symmetry::StructureSymmetryPtr group=GroupOf(cell), one=Lattice_3D(cell, ivec3_t(1,1,1)).SymmetryUnder({{Matrix3D<double>(1,0,0,0,1,0,0,0,1), rvec3_t(0,0,0)}});
    std::vector<std::pair<std::string, qcMesh::MeshParams>> rungs;
    const auto rung=[&](std::string name, int nR, int L, const std::function<void(qcMesh::MeshParams&)>& edit={})
    {
        qcMesh::MeshParams mp=qcMesh::BeckeXCParams(nR, 2.0, L);
        if (edit) edit(mp);
        rungs.push_back({std::move(name), mp});
    };
    rung("4/7", 4, 7);   rung("4/9", 4, 9);   rung("8/7", 8, 7);   rung("6/7", 6, 7);   rung("8/7 again", 8, 7);
    // the same nodes and directions under another partition: a key missing one part would hand these the rung before's weights
    rung("order 4",    8, 7, [](qcMesh::MeshParams& m){m.beckeOrder=4;});
    rung("eps 1e-4",   8, 7, [](qcMesh::MeshParams& m){m.beckeEps=1e-4;});
    rung("SSF",        8, 7, [](qcMesh::MeshParams& m){m.partition.cell=qcMesh::PartitionCell::SSF;});
    rung("Laqua",      8, 7, [](qcMesh::MeshParams& m){m.partition.normalisation=qcMesh::PartitionNormalisation::Laqua;});
    rung("rotated",    8, 7, [](qcMesh::MeshParams& m){m.angRot+=0.3;});
    for (const Symmetry::StructureSymmetryPtr& g : {Symmetry::StructureSymmetryPtr{}, group, one})
    {
        const std::string kind = !g ? "plain " : g==group ? "imposed " : "identity ";
        const auto keeps=MakeMeshMaker(cell);
        if (g) (void)keeps->Make(rungs[2].second, qcMesh::MeshSymmetry{.mesh=group});   // another group's sets and weights are already there
        keeps->KeepPartitionWeights(true);
        if (g) (void)keeps->Make(rungs[2].second, qcMesh::MeshSymmetry{.mesh= g==group ? one : group});
        const qcMesh::MeshSymmetry sym{.mesh=g};
        for (size_t i=0; i<rungs.size(); i++)
        {
            Mesh kept, fresh;
            const auto [computed, reused]=ComputedAndReused([&]{return Mesh(*keeps->Make(rungs[i].second, sym).GetMesh());}, kept);
            const auto [all, none]=ComputedAndReused([&]{return Mesh(*MakeMeshMaker(cell)->Make(rungs[i].second, sym).GetMesh());}, fresh);
            ExpectTheSameBits(kept, fresh, kind+rungs[i].first);
            EXPECT_EQ(computed+reused, all) << kind << rungs[i].first;
            EXPECT_EQ(none, 0) << "a maker that was not asked keeps nothing";
            if (i==0 || i==1) {EXPECT_EQ(reused, 0) << kind << rungs[i].first;}
            if (i==2)         {EXPECT_EQ(2*reused, all) << kind << "8 radial points hold all 4 of the first rung";}
            if (i==4)         {EXPECT_EQ(computed, 0) << kind << "a whole mesh again";}
            if (i> 4 && (!g || rungs[i].first!="rotated")) {EXPECT_EQ(reused, 0) << kind << rungs[i].first << " is another partition";}
        }
        keeps->KeepPartitionWeights(false);   // the climbs are over: nothing is held, and nothing more is kept
        for (int again=0; again<2; again++)
        {
            Mesh m;
            EXPECT_EQ(ComputedAndReused([&]{return Mesh(*keeps->Make(rungs[2].second, sym).GetMesh());}, m).second, 0) << kind << "after the release";
        }
    }
}

// The memo's key, part by part: a rule that differs in ONE part finds nothing, the equal rule finds its row, and a radius is the exact double.
TEST(BeckeMesh, AKeptWeightIsFoundOnlyUnderEveryPartOfItsRule)
{
    const qcMesh::MeshParams mp=Recipe();
    const rvec3vec_t dirs=qcMesh::MakeAngular(mp).Dirs();
    std::vector<size_t> rep(dirs.size()); std::iota(rep.begin(), rep.end(), size_t(0));
    const PartitionRule rule(mp, 0, dirs, rep);
    PartitionWeightMemo memo;
    const rvec_t at{0.7}, next{std::nextafter(0.7, 1.0)};
    const auto found=[&](const PartitionRule& r, const rvec_t& radius){return !memo.Find(r, radius)[0].empty();};
    memo.Add(rule, 0.7, std::vector<double>(dirs.size(), 0.5));
    EXPECT_FALSE(found(rule, at)) << "nothing is kept before it is asked for";
    memo.Keep(true);
    memo.Add(rule, 0.7, std::vector<double>(dirs.size(), 0.5));
    EXPECT_TRUE (found(PartitionRule(mp, 0, dirs, rep), at));
    EXPECT_FALSE(found(rule, next)) << "a radius one bit away is another node";
    std::vector<std::pair<std::string, PartitionRule>> other;
    {auto m=mp; m.partition.cell=qcMesh::PartitionCell::SSF;                            other.push_back({"cell", PartitionRule(m,0,dirs,rep)});}
    {auto m=mp; m.partition.normalisation=qcMesh::PartitionNormalisation::Laqua;        other.push_back({"normalisation", PartitionRule(m,0,dirs,rep)});}
    {auto m=mp; m.partition.shift=qcMesh::PartitionShift::BraggSlater;                  other.push_back({"shift", PartitionRule(m,0,dirs,rep)});}
    {auto m=mp; m.partition.laquaRCut=std::nextafter(m.partition.laquaRCut, 1e9);       other.push_back({"cut", PartitionRule(m,0,dirs,rep)});}
    {auto m=mp; m.beckeOrder++;                                                         other.push_back({"order", PartitionRule(m,0,dirs,rep)});}
    {auto m=mp; m.beckeEps=std::nextafter(m.beckeEps, 1.0);                             other.push_back({"eps", PartitionRule(m,0,dirs,rep)});}
    {                                                                                   other.push_back({"site", PartitionRule(mp,1,dirs,rep)});}
    {auto d=dirs; d[3].y=std::nextafter(d[3].y, 2.0);                                   other.push_back({"directions", PartitionRule(mp,0,d,rep)});}
    {auto r=rep; r[5]=4;                                                                other.push_back({"representative", PartitionRule(mp,0,dirs,r)});}
    for (const auto& [part, r] : other) EXPECT_FALSE(found(r, at)) << part;
    EXPECT_GT(memo.Bytes(), 0.0);
    memo.Keep(false);
    EXPECT_FALSE(found(rule, at));
    EXPECT_EQ(memo.Bytes(), 0.0);
}

TEST(BeckeMesh, ImposedSiteBlockDecomposesOntoTheRadialNodesOfItsOwnAtom)
{
    const UnitCell cell=SiPrimitive();
    const qcMesh::MeshParams mp=Recipe();
    const Mesh m=MakeMesh(cell, mp, *GroupOf(cell), qcMesh::MeshInvariance::ImposedSymmetry);
    const rvec_t nodes=qcMesh::MakeRadial(mp).R();
    const std::vector<rvec3_t> L=LatticeBox(cell);
    std::vector<rvec3_t> R; for (const Site& a : cell.Sites()) R.push_back(a.R);
    ASSERT_EQ(m.NSites(), R.size());

    for (size_t s=0; s<m.NSites(); ++s)
    {
        const Decomp d=Decompose(L, m, s, R[s], nodes, nullptr);
        std::cout<<"[becke imposed] site "<<s<<": "<<d.pts<<" pts, "<<d.matched
                 <<" on a radial node, "<<d.nRadii<<" distinct radii, rMax="<<d.rMax<<std::endl;
        EXPECT_EQ(d.matched, d.pts);
        EXPECT_LE(d.nRadii, size_t(mp.nRadial));
    }
}

//---------------------------------------------------------------------------------------------------
// (3) THE SUPERCELL QUESTION, ANSWERED POINT BY POINT (user, 2026-09-07: "any of the 8 unit cells in the
// 2x2x2 run should have exactly the same Becke grid as the 1x1x1 run").
//
// The comparison is made in the PRIMITIVE cell: every point of either mesh is folded there (min-image),
// which absorbs both the per-atom lattice translation and the two builds' different wrap origins.  Each
// supercell site is first matched to a primitive site through its atom's folded position -- so a
// mislabelled block fails here as loudly as a misplaced point.
//
// ⚠ THE WEIGHT METRIC IS ABSOLUTE, NOT RELATIVE, AND THAT IS THE WHOLE POINT.  The Becke partition
// fraction \f$w_A\in[0,1]\f$ comes from an eps-CONVERGED image series (eps=1e-6), gathered in Chebyshev
// CELL layers -- and a supercell's layer is 8 cells of the primitive one, with twice its interplanar
// floor.  So the two settings truncate the same convergent series at different places and agree to
// ABSOLUTE eps, by construction.  A per-point RELATIVE comparison is therefore meaningless in the far
// tail, and measurably so: the worst relative deviation here is 9.6% -- on a point whose weight is
// 3.8e-82.  What must agree is (i) the positions, exactly, (ii) the weights to absolute eps, and
// (iii) the INTEGRATED observable -- each site's Sum(w), its share of the cell volume.
namespace {

struct CellCompare
{
    size_t unmatched=0, sizeMismatch=0;
    double maxDR=0;        //!< worst point-position disagreement (min-image, Cartesian a.u.)
    double maxAbsDW=0;     //!< worst ABSOLUTE mesh-weight disagreement -- the eps-contract metric
    double maxRelSiteSum=0;//!< worst RELATIVE disagreement of a site's Sum(w) (the integrated observable)
};

//! Fold every supercell site back onto its primitive partner and compare, point for point.
CellCompare CompareSupercell(const UnitCell& prim, const UnitCell& sup, const Mesh& mP, const Mesh& mS)
{
    CellCompare c;
    std::vector<rvec3_t> RP; for (const Site& a : prim.Sites()) RP.push_back(a.R);
    std::vector<rvec3_t> RS; for (const Site& a : sup.Sites()) RS.push_back(a.R);
    EXPECT_EQ(mP.NSites(), RP.size());
    EXPECT_EQ(mS.NSites(), RS.size());

    for (size_t s=0; s<mS.NSites(); ++s)
    {
        long p=-1;   // which primitive atom is this?  Fold the supercell atom into the primitive cell.
        for (size_t b=0; b<RP.size(); ++b) if (MinImageDistance(prim, RS[s], RP[b])<1e-8) {p=long(b); break;}
        EXPECT_GE(p, 0) << "supercell atom "<<s<<" is not a lattice translate of any primitive atom";
        if (p<0) continue;

        const size_t nS=mS.SiteEnd(s)-mS.SiteBegin(s), nP=mP.SiteEnd(p)-mP.SiteBegin(p);
        if (nS!=nP) {++c.sizeMismatch; continue;}

        // Point-for-point.  Both blocks come from the same product grid, so the match is a bijection;
        // O(n^2) over ~900 points is nothing once the fractional coordinates are hoisted out of the pair
        // loop (they are the only expensive part -- two 3x3 solves per pair otherwise).
        std::vector<rvec3_t> fS, fP;
        for (size_t i=mS.SiteBegin(s); i<mS.SiteEnd(s); ++i) fS.push_back(prim.ToFractional(mS.Points()[i]));
        for (size_t j=0; j<nP; ++j) fP.push_back(prim.ToFractional(mP.Points()[mP.SiteBegin(p)+j]));
        std::vector<char> used(nP, 0);
        double sumS=0, sumP=0;
        for (size_t i=mS.SiteBegin(s); i<mS.SiteEnd(s); ++i)
        {
            double best=1e300; size_t bj=0;
            for (size_t j=0; j<nP; ++j)
            {
                if (used[j]) continue;
                rvec3_t d=fS[i-mS.SiteBegin(s)]-fP[j];
                d.x-=floor(d.x+0.5); d.y-=floor(d.y+0.5); d.z-=floor(d.z+0.5);
                const double q=d*d;                                   // fractional first: a cheap reject
                if (q>=best) continue;
                best=q; bj=j;
            }
            {const rvec3_t d=prim.ToCartesian([&]{rvec3_t t=fS[i-mS.SiteBegin(s)]-fP[bj];
                t.x-=floor(t.x+0.5); t.y-=floor(t.y+0.5); t.z-=floor(t.z+0.5); return t;}());
             best=sqrt(d*d);}
            c.maxDR=std::max(c.maxDR,best);
            if (best>1e-8) {++c.unmatched; continue;}
            used[bj]=1;
            const double wS=mS.Weights()[i], wP=mP.Weights()[mP.SiteBegin(p)+bj];
            c.maxAbsDW=std::max(c.maxAbsDW, fabs(wS-wP));
            sumS+=wS; sumP+=wP;
        }
        c.maxRelSiteSum=std::max(c.maxRelSiteSum, fabs(sumS-sumP)/std::max(1e-300,fabs(sumP)));
    }
    return c;
}

void Report(const char* what, const Mesh& mP, const Mesh& mS, const CellCompare& c)
{
    std::cout<<"[becke supercell "<<what<<"] "<<mS.size()<<" pts vs 8 x "<<mP.size()
             <<";  size-mismatched sites="<<c.sizeMismatch<<"  unmatched pts="<<c.unmatched
             <<"  max |dr|="<<c.maxDR<<"  max abs |dw|="<<c.maxAbsDW
             <<"  max rel |d Sum(w)|="<<c.maxRelSiteSum<<std::endl;
}

} // anon

TEST(BeckeMesh, FreeSupercellMeshIsThePrimitiveMeshReplicated)
{
    const UnitCell prim=SiPrimitive();
    const UnitCell sup =Supercell(prim, ivec3_t(2,2,2));
    const qcMesh::MeshParams mp=Recipe();

    const Mesh mP=MakeMesh(prim, mp);
    const Mesh mS=MakeMesh(sup, mp);
    ASSERT_EQ(mS.size(), 8*mP.size()) << "the supercell grid is not the primitive grid replicated";

    const CellCompare c=CompareSupercell(prim, sup, mP, mS);
    Report("free", mP, mS, c);

    EXPECT_EQ(c.sizeMismatch, 0u) << "a supercell site holds a different number of points from its "
                                     "primitive partner";
    EXPECT_EQ(c.unmatched, 0u)    << "supercell points with no primitive partner -- the two settings do "
                                     "NOT build the same grid";
    EXPECT_LT(c.maxDR, 1e-10)     << "the replicated grids' point positions disagree";
    EXPECT_LT(c.maxAbsDW, 1e-6)   << "the replicated grids' weights disagree beyond the image series' eps";
    EXPECT_LT(c.maxRelSiteSum, 1e-7) << "a site's share of the cell volume is setting-dependent";
}

// The same on the IMPOSED (site-adapted, W2b) build -- the setting the SCF actually runs.  This one is a
// STRICTLY stronger claim than the free case, because the two cells' space groups differ by the 8
// pure translations: the site-adapted angular set is built per ORBIT REPRESENTATIVE and rotated onto the
// partners by an edge op, so if the orbit decomposition or the chosen edge ops made the ANGULAR set
// setting-dependent, the point positions would move here while the free arm stayed clean.
TEST(BeckeMesh, ImposedSupercellMeshIsThePrimitiveMeshReplicated)
{
    const UnitCell prim=SiPrimitive();
    const UnitCell sup =Supercell(prim, ivec3_t(2,2,2));
    const qcMesh::MeshParams mp=Recipe();

    const Mesh mP=MakeMesh(prim, mp, *GroupOf(prim), qcMesh::MeshInvariance::ImposedSymmetry);
    const Mesh mS=MakeMesh(sup, mp, *GroupOf(sup), qcMesh::MeshInvariance::ImposedSymmetry);
    EXPECT_EQ(mS.size(), 8*mP.size()) << "the supercell grid is not the primitive grid replicated";

    const CellCompare c=CompareSupercell(prim, sup, mP, mS);
    Report("imposed", mP, mS, c);

    EXPECT_EQ(c.sizeMismatch, 0u);
    EXPECT_EQ(c.unmatched, 0u);
    EXPECT_LT(c.maxDR, 1e-10);
    EXPECT_LT(c.maxAbsDW, 1e-6);
    EXPECT_LT(c.maxRelSiteSum, 1e-7);
}

//---------------------------------------------------------------------------------------------------
// (2) ON THE SUPERCELL: every one of the 16 site blocks carries the RIGHT atom's grid (user, 2026-09-08:
// "each grid point in the Becke mesh also carries an atom # assignment ... we need verify those atom IDs
// are correct for the normal unit cell and the 2x2x2 super cell").  The replication test above already
// depends on the labels being right -- it matches supercell site s to the primitive site of the atom
// RS[s] folds onto -- but that is an implication, and the label deserves its own statement.  Here every
// block is tried against every atom: its own must take ALL of its points, and no other atom may.
TEST(BeckeMesh, SupercellSiteBlocksCarryTheRightAtom)
{
    const UnitCell prim=SiPrimitive();
    const UnitCell sup =Supercell(prim, ivec3_t(2,2,2));
    const qcMesh::MeshParams mp=Recipe();
    const Mesh m=MakeMesh(sup, mp, *GroupOf(sup), qcMesh::MeshInvariance::ImposedSymmetry);
    const rvec_t nodes=qcMesh::MakeRadial(mp).R();
    // N=5 over the SUPERCELL lattice reaches ~59 a.u., past any surviving offset (10.9) plus the cell
    // diameter -- the own-atom assertion below is what proves the reach is enough.
    const std::vector<rvec3_t> L=LatticeBox(sup, 5);

    std::vector<rvec3_t> R; for (const Site& a : sup.Sites()) R.push_back(a.R);
    ASSERT_EQ(m.NSites(), R.size());
    ASSERT_EQ(m.NSites(), 16u);

    size_t worstOther=0;
    for (size_t s=0; s<m.NSites(); ++s)
    {
        const size_t n=m.SiteEnd(s)-m.SiteBegin(s);
        EXPECT_EQ(Decompose(L, m, s, R[s], nodes, nullptr).matched, n)
            << "supercell site "<<s<<" does not decompose about atom "<<s;
        for (size_t b=0; b<R.size(); ++b)
        {
            if (b==s) continue;
            const size_t k=Decompose(L, m, s, R[b], nodes, nullptr).matched;
            worstOther=std::max(worstOther,k);
            EXPECT_LT(k, n) << "supercell site "<<s<<" decomposes about atom "<<b<<" as well -- the atom "
                               "assignment carries no information";
        }
    }
    std::cout<<"[becke label 2x2x2] 16 sites, each "<<(m.SiteEnd(0)-m.SiteBegin(0))
             <<" pts, all on their own atom's radial nodes;  best WRONG-atom match: "
             <<worstOther<<" pts"<<std::endl;
}

// THE RELATIVE SCREEN (qcMesh::kBeckeRelativeScreen, lane B 2026-11-29): the weight build stops a P-set member's product once it falls
// below 1e-15 of the nearest member's.  A bound, so at a real mesh's own points -- each site block's template points R_a + u, every 23rd
// -- the screened weight is the unscreened one (the same gathered images, every member's product in full) to |P-set| x 1e-15 relative:
// roundoff.  Gated on three real cells, the corner atom included.
TEST(BeckeMesh, TheWeightsRelativeScreenIsTheFullProductToRoundoffAtTheMeshsOwnPoints)
{
    for (const char* name : {"Si_diamond", "NaF_rocksalt", "MnO_AFM2"})
    {
        const UnitCell c=StructureData::GetCell(name);
        const qcMesh::MeshParams mp=qcMesh::BeckeXCParams();
        const Mesh mesh=MakeMesh(c, mp);
        std::vector<rvec3_t> R; for (const Site& a : c.Sites()) R.push_back(a.R);
        const Matrix3D<double>& A=c.GetCellMatrix();
        const Matrix3D<double> Minv=Invert(Transpose(A)*A);
        const double dPlane=1.0/std::sqrt(std::max(Minv(0,0),std::max(Minv(1,1),Minv(2,2))));
        double worst=0.0; size_t n=0;
        for (size_t a=0; a<mesh.NSites(); a++)
            for (size_t q=mesh.SiteBegin(a); q<mesh.SiteEnd(a); q+=23)
            {
                std::vector<qcMesh::BeckeImage> im; long t=-1; qcMesh::BeckePointCost pc;
                const double w=qcMesh::PeriodicBeckeWeight(c, R, dPlane, a, R[a]+mesh.OwnerOffsets()[q], mp.beckeOrder, mp.beckeEps, im, t, pc, false);
                ASSERT_GT(w, 0.0) << name << ": a kept mesh point re-forms a positive weight";
                double sum=0.0, Pt=0.0;
                for (size_t i=0; i<im.size(); i++)
                {
                    if (!im[i].inPSet) continue;
                    const double P=qcMesh::BeckeCellFunction(im, i, mp.beckeOrder, pc, false);   // floor 0: the full product
                    sum+=P; if (long(i)==t) Pt=P;
                }
                worst=qchem::NanMax(worst, std::fabs(w-Pt/sum)/(Pt/sum));
                n++;
            }
        std::cout << "[relative screen] " << name << ": " << n << " mesh points, worst |w - w_full|/w " << worst << std::endl;
        EXPECT_GT(n, 500u) << name << ": enough live points to test the screen";
        EXPECT_LT(worst, 1e-12) << name << ": the screen is a bound, |P-set| x 1e-15 relative";
    }
}

// ONE PARTITION PER STABILIZER ORBIT (lane S 2026-12-11): the imposed-symmetry Becke build computes a representative site's partition weight
// once per (RadialSphere, orbit of directions under the site's stabilizer) and copies it to the orbit (qchem::StabilizerOrbitReps).  Here every point
// of a site-invariant template is computed on its own and compared with its orbit representative's weight, on NaF's O_h Na and F and
// beta-MnO2's D_2h Mn.  They are NOT equal to roundoff: the magnitude screen beckeEps, which DEFINES the partition (MeshParams::beckeEps),
// gathers a point's competitor images by cell layers, and a layer is not invariant under the site group, so two symmetric points keep
// slightly different image sets.  MEASURED (this gate, 2026-12-11): max|w - w_rep| = 7.6e-10 / 7.9e-9 / 2.8e-8 at eps 1e-7, 3.3e-11 /
// 6.0e-11 / 1.4e-11 at 1e-9, 2.6e-12 / 1.2e-12 / 9.5e-13 at 1e-11 -- it follows eps, so the partition itself is invariant and the per-point
// weights break the site symmetry by the screen's own tolerance.  The copy makes them exactly invariant and moves each weight by less than
// that tolerance (it takes one of the orbit's own per-point values).  So the gate: |w - w_rep| <= eps at the default eps and at 1e-9, and
// the larger one shrinks by 10x or more when eps drops 100x (a difference that did not follow eps would be a real symmetry defect).
TEST(BeckeMesh, ThePartitionIsComputedOncePerStabilizerOrbitBecauseThePerPointWeightsDifferOnlyByTheScreen)
{
    struct Case { const char* cell; size_t site; size_t nStab; };
    for (const Case& k : {Case{"NaF_rocksalt", 0, 48}, Case{"NaF_rocksalt", 1, 48}, Case{"MnO2_beta_A1AFM", 0, 8}})
    {
        const UnitCell c=StructureData::GetCell(k.cell);
        const qcMesh::MeshParams mp=qcMesh::BeckeXCParams();
        std::vector<rvec3_t> R; std::vector<int> Z;
        for (const Site& a : c.Sites()) { R.push_back(a.R); Z.push_back(a.Z); }
        const auto part=qcMesh::MakeCellPartition(mp.partition, mp.beckeOrder, Z);
        const Matrix3D<double>& A=c.GetCellMatrix();
        const Matrix3D<double> Minv=Invert(Transpose(A)*A);
        const double dPlane=1.0/std::sqrt(std::max(Minv(0,0),std::max(Minv(1,1),Minv(2,2))));

        const Lattice_3D lat(c, ivec3_t(1,1,1));
        std::vector<Matrix3D<double>> stab;
        for (const auto& W : lat.SiteRotations(k.site, {})) stab.push_back(W);
        ASSERT_EQ(stab.size(), k.nStab) << k.cell << " site " << k.site << ": the stabilizer the gate is about";
        const qcMesh::Mesh ang=MakeInvariantAngularMesh(stab, 17);
        rvec3vec_t dirs(ang.size());
        for (size_t j=0; j<ang.size(); j++) dirs[j]=ang.Points()[j]/norm(ang.Points()[j]);
        const std::vector<size_t> rep=StabilizerOrbitReps(dirs, stab, 1e-8);
        size_t nOrbits=0;
        for (size_t j=0; j<rep.size(); j++) { ASSERT_LE(rep[j], j); ASSERT_EQ(rep[rep[j]], rep[j]); if (rep[j]==j) ++nOrbits; }
        ASSERT_LT(4*nOrbits, dirs.size()) << k.cell << ": orbits this large are what the per-orbit build saves";

        auto worstAt=[&](double eps, size_t& live)
        {
            auto weight=[&](const rvec3_t& r)
            {
                std::vector<qcMesh::BeckeImage> im; long t=-1; qcMesh::BeckePointCost pc;
                return qcMesh::PeriodicPartitionWeight(c, R, dPlane, k.site, r, *part, eps, im, t, pc, false);
            };
            double worst=0.0; live=0;
            for (double rad : {0.02, 0.3, 1.1, 2.4, 3.7})   // bohr: inside the core, the bond region, and out where the neighbours own the space
                for (size_t j=0; j<dirs.size(); j++)
                {
                    if (rep[j]==j) continue;
                    const double w0=weight(R[k.site]+rad*dirs[rep[j]]), w1=weight(R[k.site]+rad*dirs[j]);
                    if (w0>1e-6 && w0<1.0-1e-6) ++live;
                    worst=qchem::NanMax(worst, std::abs(w1-w0));
                }
            return worst;
        };
        size_t live=0, liveT=0;
        const double eps=mp.beckeEps, epsT=1e-2*mp.beckeEps;
        const double d=worstAt(eps, live), dT=worstAt(epsT, liveT);
        EXPECT_GT(live, 0u) << k.cell << ": a weight strictly between 0 and 1, so the copies are tested where the partition is live";
        EXPECT_LE(d,  eps)  << k.cell << " site " << k.site << ": the copy moves a weight by more than the screen's own tolerance";
        EXPECT_LE(dT, epsT) << k.cell << " site " << k.site << " at the tighter eps";
        EXPECT_LE(dT, 0.1*d) << k.cell << " site " << k.site << ": the per-point asymmetry does not follow the screen (a real symmetry defect?)";
        std::cout<<"[per-orbit partition] "<<k.cell<<" site "<<k.site<<": "<<dirs.size()<<" directions in "<<nOrbits<<" orbits, "<<live
                 <<" live copies; max|w - w_rep| "<<d<<" at eps "<<eps<<", "<<dT<<" at eps "<<epsT<<std::endl;
    }
}
