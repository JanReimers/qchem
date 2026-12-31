// File: src/Structure/tests/ImpositionUT.C  ResolveImposition, the run's symmetry policy (V-BS-SYMMETRY S1): every face is checked
// against its DEFINITION in terms of the lattice's own detection (GetSpaceGroup / ShubnikovOps), over every op -- free, grey
// imposed (Γ and a shifted k mesh), and magnetic (MnO AFM-II).
#include "gtest/gtest.h"
#include <algorithm>
#include <vector>
#include <cmath>

import qchem.Lattice_3D.Imposition;
import qchem.Structure.MeshFactory;   // MakeMeshMaker / MakeMesh: the cell's maker builds under the imposition (V-MESH-FACTORY §4.1)
import qchem.Symmetry.Lattice_3D.Fold;   // MapsMeshOntoItself (the density face's mesh restriction)
import qchem.Symmetry.Lattice_3D.BZReduction;   // ReduceToIBZ: the k points a fold leaves
import qchem.Types;

using namespace qchem;
namespace SL = qchem::Symmetry::Lattice_3D;

namespace
{
bool Same(const Matrix3D<double>& A, const Matrix3D<double>& B)
{
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) if (std::fabs(A(i,j)-B(i,j))>1e-12) return false;
    return true;
}
bool Same(const rvec3_t& a, const rvec3_t& b) {return std::fabs(a.x-b.x)+std::fabs(a.y-b.y)+std::fabs(a.z-b.z)<1e-12;}
//! \a group has the operations \a ops, in their order, the action on the spin included.
bool Has(const Symmetry::StructureSymmetryPtr& group, const Lattice_3D& lat, const std::vector<Symmetry::SymOp>& ops)
{
    return group && group->SameOperations(*lat.SymmetryUnder(ops));
}
//! The fold leaves the k points that the matrices \a onK leave: the same points, in the same order, with the same weights.
void ExpectFoldsAs(const CrystalImposition& imp, const Lattice_3D& lat, const rvec3_t& shift, const std::vector<Matrix3D<double>>& onK)
{
    ASSERT_TRUE(imp.kFold);
    const SL::IBZMesh have=imp.kFold->IrreducibleKPoints(lat.GetLimits(), shift), want=SL::ReduceToIBZ(lat.GetLimits(), shift, onK);
    EXPECT_EQ(have.numOps, onK.size());
    ASSERT_EQ(have.points.size(), want.points.size());
    for (size_t i=0;i<want.points.size();i++)
    {
        EXPECT_TRUE(have.points[i].index==want.points[i].index) << "point " << i;
        EXPECT_EQ(have.points[i].weight, want.points[i].weight) << "point " << i;
    }
}

FCCUnitCell SiDiamond()
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    return cell;
}
//! MnO AFM-II: the FCC cell doubled along [111] (as SiteGroupsUT).
UnitCell MnO_AFM2(double a=8.40)
{
    UnitCell cell=BravaisCell(Bravais::CubicF, {.a=a}, Matrix3D<int>(0,1,1, 1,0,1, 1,1,0));
    cell.AddAtom(25, {0,0,0});
    cell.AddAtom(25, {0.5,0.5,0.5}, true);
    cell.AddAtom(8,  {0.25,0.25,0.25});
    cell.AddAtom(8,  {0.75,0.75,0.75});
    return cell;
}
}

//! A free run imposes nothing; its XC mesh (when asked) is invariant under the WHOLE detected group.
TEST(Imposition, AFreeRunImposesNothingAndKeepsTheDetectedMeshGroup)
{
    const Lattice_3D lat(SiDiamond(), ivec3_t(2,2,2));
    const ImpositionOptions o{.imposeSymmetry=false};
    const CrystalImposition imp=ResolveImposition(lat, o);
    EXPECT_FALSE(imp.Imposes());
    EXPECT_TRUE(imp.options==o);
    EXPECT_TRUE(!imp.kFold && !imp.densityGroup && imp.directDensity.empty() && imp.spinPairOps.empty());
    EXPECT_FALSE(imp.averagedGroup);
    EXPECT_TRUE(Has(imp.meshGroup, lat, lat.GetSpaceGroup().Ops()));
    const CrystalImposition plain=ResolveImposition(lat, {.imposeSymmetry=false, .freeMeshInvariant=false});
    EXPECT_TRUE(!plain.meshGroup && !plain.averagedGroup) << "the plain mesh: no invariance group";
}

//! Grey imposition: the fold is the symmorphic linear group with time reversal; the density faces are the detected {W|τ}
//! restricted to the ops that map the k mesh onto itself -- ALL of them on a Γ-centred mesh, a strict subset on a shifted one.
TEST(Imposition, GreyImpositionIsTheDetectedGroupRestrictedToTheMesh)
{
    for (const rvec3_t shift : {rvec3_t(0,0,0), rvec3_t(0.5,0.5,0.5)})
    {
        const Lattice_3D lat(SiDiamond(), ivec3_t(2,2,2));
        const CrystalImposition imp=ResolveImposition(lat, {.imposeSymmetry=true, .kShift=shift});
        const SL::SpaceGroup& sg=lat.GetSpaceGroup();
        EXPECT_TRUE(imp.Imposes());
        EXPECT_TRUE(imp.spinPairOps.empty());
        ExpectFoldsAs(imp, lat, shift, sg.ReciprocalPointOps(true, true));
        size_t symmorphic=0; for (const auto& op : sg.Ops()) if (Same(op.tau, rvec3_t(0,0,0))) symmorphic++;
        EXPECT_EQ(imp.kFold->NumOps(), symmorphic) << "the fold is not cut to the mesh";
        // The density faces: exactly the detected ops that map the mesh onto itself, in detection order; the density GROUP holds the same set.
        size_t kept=0;
        for (const auto& op : sg.Ops())
        {
            if (!SL::MapsMeshOntoItself(Transpose(op.W), lat.GetLimits(), shift)) continue;
            ASSERT_LT(kept, imp.directDensity.size());
            EXPECT_TRUE(Same(imp.directDensity[kept].W, op.W) && Same(imp.directDensity[kept].tau, op.tau));
            kept++;
        }
        EXPECT_EQ(imp.directDensity.size(), kept);
        EXPECT_TRUE(Has(imp.meshGroup,     lat, imp.directDensity));
        EXPECT_TRUE(Has(imp.averagedGroup, lat, imp.directDensity));
        ASSERT_TRUE(imp.densityGroup) << "the density is averaged under the group";
        EXPECT_EQ(imp.densityGroup->size(), kept);
        if (shift==rvec3_t(0,0,0)) EXPECT_EQ(kept, sg.Ops().size()) << "a Γ-centred mesh respects the whole group";
    }
}

//! THE FOLD ABOUT ANOTHER ORIGIN (lane H 2026-12-11): Si with the origin at the bond centre, where the symmorphic subgroup is D3d (12 ops,
//! inversion among them, so time reversal adds nothing).  A dedup that once read the matrix elements with indices off by one passed on the atom-centred cell
//! and gave 23 or 24 ops here.  The ferromagnetic decoration ({+1,+1}: every op keeps both sites' spin) folds identically.
TEST(Imposition, TheFoldIsTheSymmorphicGroupAboutABondCentredOrigin)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {-0.125,-0.125,-0.125});
    cell.AddAtom(14, { 0.125, 0.125, 0.125});
    const Lattice_3D lat(cell, ivec3_t(2,2,2));
    for (const std::vector<int>& spins : {std::vector<int>{}, std::vector<int>{1,1}})
    {
        SCOPED_TRACE("decoration of size "+std::to_string(spins.size()));
        const CrystalImposition imp=ResolveImposition(lat, {.imposeSymmetry=true, .siteSpins=spins});
        ExpectFoldsAs(imp, lat, rvec3_t(0,0,0), lat.GetSpaceGroup().ReciprocalPointOps(true, true));
        EXPECT_EQ(imp.kFold->NumOps(), 12u) << "D3d about the bond centre";
    }
}

//! A STATED SUBGROUP ON A SUPERCELL.  The subgroup lists linear parts W, and a cell holding two primitive cells carries each W with two
//! translations: both belong to the imposed group, so {E, inversion} is four operations there and two on the primitive cell.  A listed W the
//! cell does not have is refused.
TEST(Imposition, AStatedSubgroupKeepsEveryTranslationOfItsOperations)
{
    const Matrix3D<double> E(1,0,0, 0,1,0, 0,0,1);
    const std::vector<Matrix3D<double>> Ci={E, -1.0*E};
    for (const int n : {1, 2})
    {
        const Lattice_3D lat(Supercell(SiDiamond(), ivec3_t(1,1,n)), ivec3_t(1,1,1));
        ASSERT_EQ(WhyNotSubgroupOf(lat, Ci, {}), "");
        const CrystalImposition imp=ResolveImposition(lat, {.imposeSymmetry=true, .subgroupW=Ci, .subgroupName="Ci"});
        EXPECT_EQ(imp.directDensity.size(), size_t(2*n)) << "a cell of " << n << " primitive cells";
        for (const auto& op : imp.directDensity) EXPECT_TRUE(Same(op.W, Ci[0]) || Same(op.W, Ci[1]));
        EXPECT_EQ(imp.kFold->NumOps(), 1u) << "the inversion of silicon is about the bond, not about the atom at the origin";
    }
    // Four-fold about z is no operation of the cell stretched along one fcc vector.
    const Lattice_3D lat(Supercell(SiDiamond(), ivec3_t(1,1,2)), ivec3_t(1,1,1));
    const std::vector<Matrix3D<double>> notHere={E, Matrix3D<double>(0,1,0, 1,0,0, 1,0,1)};
    EXPECT_NE(WhyNotSubgroupOf(lat, notHere, {}).find("operation #2 is not"), std::string::npos) << WhyNotSubgroupOf(lat, notHere, {});
    EXPECT_THROW(ResolveImposition(lat, {.imposeSymmetry=true, .subgroupW=notHere, .subgroupName="X"}), std::invalid_argument);
}

//! Magnetic imposition: the Shubnikov group of the decoration, closed; the density faces are its σ=None subgroup (a sublattice
//! swap is not a symmetry of one channel); the k fold is that σ=None subgroup's τ=0 ops (each maps every spin channel onto itself),
//! linear + time reversal.  An all-zero decoration is the grey case.
TEST(Imposition, AStaggeringImposesTheShubnikovGroupAndItsSigmaNoneDensity)
{
    const Lattice_3D lat(MnO_AFM2(), ivec3_t(1,1,1));
    const std::vector<int> afm{+1,-1,0,0};
    const CrystalImposition imp=ResolveImposition(lat, {.imposeSymmetry=true, .siteSpins=afm});
    const auto shub=lat.ShubnikovOps(afm);
    EXPECT_TRUE(Has(imp.meshGroup,     lat, shub));
    EXPECT_TRUE(Has(imp.averagedGroup, lat, shub)) << "the pair of spins is averaged under the flips too";
    size_t nFlip=0, nNone=0;
    for (size_t i=0;i<shub.size();i++)
    {
        if (shub[i].sigma==SL::SpinAction::Flip) {nFlip++; continue;}
        ASSERT_LT(nNone, imp.directDensity.size());
        EXPECT_TRUE(Same(imp.directDensity[nNone].W, shub[i].W) && Same(imp.directDensity[nNone].tau, shub[i].tau));
        nNone++;
    }
    EXPECT_GT(nFlip, 0u) << "AFM-II has spin-flip ops: the case this branch exists for";
    EXPECT_EQ(imp.directDensity.size(), nNone);
    ASSERT_TRUE(imp.densityGroup);
    EXPECT_EQ(imp.densityGroup->size(), nNone);
    EXPECT_EQ(imp.spinPairOps.size(), shub.size()) << "one block at the zone centre: the pair is projected under the whole group";
    // The fold: every σ=None, τ=0 op W, as (W^-1)^T and its negative; nothing else.
    auto has=[](const std::vector<Matrix3D<double>>& v, const Matrix3D<double>& m){ for (const auto& e : v) if (Same(e,m)) return true; return false; };
    auto tau0=[](const rvec3_t& t){ return std::fabs(t.x)<1e-9 && std::fabs(t.y)<1e-9 && std::fabs(t.z)<1e-9; };
    std::vector<Matrix3D<double>> W;
    for (const auto& op : shub) if (op.sigma==SL::SpinAction::None && tau0(op.tau) && !has(W, op.W)) W.push_back(op.W);
    ASSERT_FALSE(W.empty()) << "the identity at least";
    ASSERT_TRUE(imp.kFold);
    EXPECT_EQ(imp.kFold->NumOps(), W.size());
    for (const auto& w : W) EXPECT_TRUE(imp.kFold->Contains({w, rvec3_t(0,0,0)}));
    const Lattice_3D folded(MnO_AFM2(), ivec3_t(2,2,2));
    std::vector<Matrix3D<double>> onK;
    for (const auto& w : W) for (const double s : {1.0,-1.0}) if (const auto u=s*Transpose(Invert(w)); !has(onK, u)) onK.push_back(u);
    ExpectFoldsAs(ResolveImposition(folded, {.imposeSymmetry=true, .siteSpins=afm}), folded, rvec3_t(0,0,0), onK);

    const CrystalImposition grey=ResolveImposition(lat, {.imposeSymmetry=true, .siteSpins={0,0,0,0}});
    EXPECT_TRUE(grey.spinPairOps.empty());
    EXPECT_EQ(grey.directDensity.size(), lat.GetSpaceGroup().Ops().size()) << "no staggering: the grey group";
}

//! An inversion that exchanges the two sublattices has no translation when the origin lies between them (in MnO about a manganese atom every flip has one).  It is imposed, and it is
//! not in the fold: +U would add one spin's occupations to the other's.
TEST(Imposition, AFlipWithoutATranslationIsNotInTheFold)
{
    UnitCell cell(7.0);
    cell.AddAtom(25, { 0.25,0,0});
    cell.AddAtom(25, {-0.25,0,0}, true);
    const CrystalImposition imp=ResolveImposition(Lattice_3D(cell, ivec3_t(2,2,2)), {.imposeSymmetry=true, .siteSpins={+1,-1}});
    const Matrix3D<double> E(1,0,0, 0,1,0, 0,0,1);
    EXPECT_TRUE(imp.meshGroup->Contains({-1.0*E, rvec3_t(0,0,0), SL::SpinAction::Flip}));
    EXPECT_TRUE(imp.kFold->Contains({E, rvec3_t(0,0,0)}));
    EXPECT_FALSE(imp.kFold->Contains({-1.0*E, rvec3_t(0,0,0), SL::SpinAction::Flip}));
    EXPECT_EQ(imp.kFold->SpinPreserving()->NumOps(), imp.kFold->NumOps());

    // The pair of spins is projected in one block at the zone centre only; the inversion keeps the zone corner too, but other operations have a phase there.
    const Lattice_3D one(cell, ivec3_t(1,1,1));
    EXPECT_FALSE(ResolveImposition(one, {.imposeSymmetry=true, .siteSpins={+1,-1}}).spinPairOps.empty());
    EXPECT_TRUE (ResolveImposition(one, {.imposeSymmetry=true, .siteSpins={+1,-1}, .kShift=rvec3_t(0.5,0.5,0.5)}).spinPairOps.empty());
    // One moment, pointing down: the inversion would take it to the site without one.
    const CrystalImposition down=ResolveImposition(one, {.imposeSymmetry=true, .siteSpins={-1,0}});
    EXPECT_FALSE(down.spinPairOps.empty());
    for (const auto s : {SL::SpinAction::None, SL::SpinAction::Flip}) EXPECT_FALSE(down.meshGroup->Contains({-1.0*E, rvec3_t(0,0,0), s}));
}

//! THE INTERSECTION RULE ON THE MAGNETIC BRANCH (R1.0r, user ruling 2026-10-29): the imposed Shubnikov group is intersected with the
//! ops that map the k mesh onto itself, exactly as the spatial branch is -- every face (the Shubnikov set itself, the σ=None density
//! faces) carries only ops the mesh respects, in detection order.  An anisotropic mesh (2x2x1) and a shifted one on the MnO AFM-II
//! cell both drop ops; the Γ-centred isotropic one drops none.
TEST(Imposition, AShubnikovImpositionIsRestrictedToTheMeshToo)
{
    const std::vector<int> afm{+1,-1,0,0};
    struct Mesh { ivec3_t N; rvec3_t shift; bool drops; };
    for (const Mesh& m : {Mesh{ivec3_t(2,2,2),rvec3_t(0,0,0),false}, Mesh{ivec3_t(2,2,1),rvec3_t(0,0,0),true},
                         Mesh{ivec3_t(2,2,2),rvec3_t(0.5,0,0),true}})
    {
        const Lattice_3D lat(MnO_AFM2(), m.N);
        const CrystalImposition imp=ResolveImposition(lat, {.imposeSymmetry=true, .siteSpins=afm, .kShift=m.shift});
        const auto shub=lat.ShubnikovOps(afm);
        std::vector<Symmetry::SymOp> kept;
        size_t nNone=0, nFlip=0;
        for (const auto& op : shub)
        {
            if (!SL::MapsMeshOntoItself(Transpose(op.W), m.N, m.shift)) continue;
            kept.push_back(op);
            if (op.sigma==SL::SpinAction::Flip) {nFlip++; continue;}
            ASSERT_LT(nNone, imp.directDensity.size());
            EXPECT_TRUE(Same(imp.directDensity[nNone].W, op.W) && Same(imp.directDensity[nNone].tau, op.tau));
            nNone++;
        }
        EXPECT_TRUE(Has(imp.meshGroup,     lat, kept));
        EXPECT_TRUE(Has(imp.averagedGroup, lat, kept));
        EXPECT_EQ(imp.directDensity.size(), nNone);
        EXPECT_TRUE(imp.spinPairOps.empty()) << "several k blocks: no pair projection";
        for (const auto& op : kept)
            if (op.sigma==SL::SpinAction::Flip) EXPECT_FALSE(imp.kFold->Contains({op.W, op.tau})) << "a flip takes one spin's bands to the other's";
        EXPECT_EQ(imp.kFold->KeepingKMesh(m.N, m.shift)->NumOps(), imp.kFold->NumOps()) << "with moments the fold is cut to the mesh too";
        ASSERT_TRUE(imp.densityGroup);
        EXPECT_EQ(imp.densityGroup->size(), nNone);
        for (const auto& op : imp.directDensity)
            EXPECT_TRUE(SL::MapsMeshOntoItself(Transpose(op.W), m.N, m.shift)) << "no density op the mesh does not respect";
        if (m.drops) EXPECT_LT(kept.size(), shub.size()) << "this mesh does not respect the whole Shubnikov group";
        else         EXPECT_EQ(kept.size(), shub.size()) << "a Γ-centred isotropic mesh respects the whole group";
        EXPECT_GT(nFlip, 0u) << "the kept set still carries spin-flip ops (the order is still imposed)";
    }
}

//! The imposition's groups are what a cell's mesh maker builds the run's mesh under (V-MESH-FACTORY §4.1): the cell's plain mesh when it imposes nothing and asks no invariance (point for point what the cell itself
//! builds); an invariant, orbit-folded mesh when it imposes; and, magnetically, one Shubnikov spin tag per op and a flip-fixed flag
//! per mesh point.
TEST(Imposition, ACellsMeshIsBuiltUnderItsGroups)
{
    const auto of=[](const CrystalImposition& imp) {return qcMesh::MeshSymmetry{.mesh=imp.meshGroup, .density=imp.averagedGroup};};
    const qcMesh::MeshParams mp{.nUniform=12, .cellKind=qcMesh::UnitCellKind::Uniform};
    const FCCUnitCell si=SiDiamond();
    const Lattice_3D lat(si, ivec3_t(1,1,1));

    const auto siMaker=MakeMeshMaker(static_cast<const UnitCell&>(si));
    const qcMesh::FoldedMesh plain=siMaker->Make(mp, of(ResolveImposition(lat, {.imposeSymmetry=false, .freeMeshInvariant=false})));
    const qcMesh::Mesh ref=MakeMesh(si, mp);
    EXPECT_FALSE(plain.HasFold());
    ASSERT_EQ(plain.size(), ref.size());
    for (size_t i=0;i<ref.size();i++)
    {
        EXPECT_TRUE(Same(plain.GetMesh()->Points()[i], ref.Points()[i])) << "point " << i;
        EXPECT_EQ(plain.GetMesh()->Weights()[i], ref.Weights()[i]) << "weight " << i;
    }

    const CrystalImposition grey=ResolveImposition(lat, {.imposeSymmetry=true});
    const qcMesh::FoldedMesh imposed=siMaker->Make(mp, of(grey));
    EXPECT_TRUE(imposed.HasFold()) << "an imposed run's density is star-averaged on its mesh";
    EXPECT_LT(imposed.NumOrbits(), imposed.size()) << "the 48 Fd-3m ops fold the mesh";
    EXPECT_FALSE(imposed.IsMagnetic());
    double W=0; const auto& w=imposed.GetMesh()->Weights(); for (size_t i=0;i<w.size();i++) W+=w[i];
    EXPECT_NEAR(W, si.GetCellVolume(), 1e-9*si.GetCellVolume()) << "the invariant mesh still integrates the cell";

    UnitCell hcp=BravaisCell(Bravais::HexagonalP, {.a=6.0, .c=9.0});   // its cell matrix is not symmetric, as the two others' are
    hcp.AddAtom(12, {1.0/3,2.0/3,0.25});
    hcp.AddAtom(12, {2.0/3,1.0/3,0.75});
    const qcMesh::FoldedMesh hex=MakeMeshMaker(hcp)->Make(mp, of(ResolveImposition(Lattice_3D(hcp, ivec3_t(1,1,1)), {.imposeSymmetry=true})));
    ASSERT_TRUE(hex.HasFold());
    EXPECT_LT(hex.NumOrbits()*8, hex.size()) << "the 24 ops of P6_3/mmc fold the mesh";

    const UnitCell mno=MnO_AFM2();
    const Lattice_3D mlat(mno, ivec3_t(1,1,1));
    const CrystalImposition mag=ResolveImposition(mlat, {.imposeSymmetry=true, .siteSpins={+1,-1,0,0}});
    const qcMesh::FoldedMesh shub=MakeMeshMaker(mno)->Make(mp, of(mag));
    EXPECT_TRUE(shub.HasFold() && shub.IsMagnetic());
    EXPECT_EQ(shub.NumSpinOps(), mag.averagedGroup->NumOps()) << "the fold is the Shubnikov group's";
    // A mesh with the whole group, and a density averaged over the operations that keep the spin: the same points, more sets.
    const qcMesh::FoldedMesh each=MakeMeshMaker(mno)->Make(mp, {.mesh=mag.meshGroup, .density=mag.averagedGroup->SpinPreserving()});
    EXPECT_TRUE(each.HasFold() && !each.IsMagnetic());
    ASSERT_EQ(each.size(), shub.size());
    for (size_t i=0;i<each.size();i++) EXPECT_TRUE(Same(each.GetMesh()->Points()[i], shub.GetMesh()->Points()[i]));
    EXPECT_GT(each.NumOrbits(), shub.NumOrbits());
}
