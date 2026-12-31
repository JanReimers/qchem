// File: Hamiltonian/tests/XCQuadratureHandIn.C  The solid factory's handed-in XC quadrature (hub option B stage 1, 2026-11-30): a
// quadrature built ONCE by MakeXCQuadrature is accepted by a factory call at the same geometry, recipe and ops, and REFUSED (a throw, never a
// silent rebuild) at any other: a moved atom (the egg-box's case), a strained cell, another mesh recipe.
// The MOLECULAR twin (lane S 2026-12-11, OpenWork §4 "A molecule's Coulomb-fit check rebuilds the run's XC mesh and its Φ tables"): a
// MolecularXCShare filled by the first molecular Hamiltonian hands its quadrature AND δ fit (its Φ tables) to the next, and the same three
// refusals hold, plus another orbital basis.
#include "gtest/gtest.h"
#include <memory>
#include <stdexcept>
#include <string>

import qchem.Structure;
import qchem.Lattice_3D;
import qchem.BasisSet;
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.BasisSet.Lattice.BasisSet;      // GPWFactory
import qchem.Hamiltonian.Factory;
import qchem.Pseudopotential.Set;
import qchem.Mesh;
import qchem.Structure.MeshFactory;          // MakeMeshMaker
import qchem.Types;

using namespace qchem;
using qcMesh::UnitCellKind;

namespace
{
//! The small Becke mesh of the solid door's δ route (the GPW default).
qcMesh::MeshParams Becke(int nRadial=20)
{
    qcMesh::MeshParams m{.nRadial=nRadial, .angularDegree=5};
    m.cellKind=qcMesh::CellKind::RecipeStated(UnitCellKind::Becke);
    return m;
}
//! One Si in a cubic 8-bohr cell at Γ, the atom at \a x (fractional, along the first axis).
UnitCell Si(double x=0.5, double a=8.0) {UnitCell cell(a); cell.AddAtom(14, {x,0.5,0.5}); return cell;}

//! Build the solid Hamiltonian on \a cell, handed \a given.  Throws what the factory throws.
void BuildOn(const UnitCell& cell, const qcMesh::MeshParams& mesh, const Hamiltonian::TermInputs& given)
{
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    std::shared_ptr<const BasisSet::Real_BS> mol(BasisSet::Gaussian::Factory(
        BasisSet::Gaussian::BasisSetData::SIPP_SR, &cell, BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    const auto maker=MakeMeshMaker(lat.GetUnitCell());
    std::unique_ptr<BasisSet::Complex_BS> bs(BasisSet::Lattice::GPWFactory(lat, mol, maker, {.densityEcut=8.0, .rasterGrids=std::make_shared<qcMesh::RasterGridRegistry>()}));
    Hamiltonian::CoulombFitSlot<dcmplx> coulombFit;
    const qcMesh::MeshSymmetry none;
    std::unique_ptr<Hamiltonian::cHamiltonian> ham(Hamiltonian::Factory(SpinGroup::UnPolarized, lat.GetStructure(), bs.get(), coulombFit, 4.0,
        Pseudopotential::PseudopotentialSet::Get("gth-lda-valence"), mesh, *maker, none, Hamiltonian::XCRoute(Hamiltonian::VxcFit::Delta), {}, {}, {}, given).hamiltonian);
}

std::shared_ptr<const Hamiltonian::XCQuadrature> Built(const UnitCell& cell, const qcMesh::MeshParams& mesh)
{
    return Hamiltonian::MakeXCQuadrature(mesh, Hamiltonian::XCRoute(Hamiltonian::VxcFit::Delta), {}, *MakeMeshMaker(cell), qcMesh::NoSymmetry(), "the test");
}
} // namespace

// The same geometry, recipe and ops: accepted, and the report line says so in place of the build.
TEST(XCQuadratureHandIn, TheSameGeometryRecipeAndOpsAreAccepted)
{
    const UnitCell cell=Si();
    const auto q=Built(cell, Becke());
    ASSERT_TRUE(q) << "the δ route builds a quadrature";
    EXPECT_GT(q->quadrature.size(), 0u);
    testing::internal::CaptureStdout();
    EXPECT_NO_THROW(BuildOn(cell, Becke(), {.xcQuadrature=q}));
    const std::string out=testing::internal::GetCapturedStdout();
    EXPECT_NE(out.find("[XC quadrature] handed in, built by the test"), std::string::npos) << out;
    // A different consumer accuracy is not a different set of points: the sampling slot is the consumer's own SamplingTarget, never the mesh's.
    qcMesh::MeshParams sampled=Becke();
    sampled.sampling.target=1e-6;
    EXPECT_NO_THROW(BuildOn(cell, sampled, {.xcQuadrature=q}));
}

// THE EGG-BOX'S CASE (controller amendment 2, 2026-11-30): an atom moved by any amount is another mesh, and the factory throws.
TEST(XCQuadratureHandIn, AMovedAtomOrAStrainedCellThrows)
{
    const auto q=Built(Si(), Becke());
    ASSERT_TRUE(q);
    try {BuildOn(Si(0.5+1e-12), Becke(), {.xcQuadrature=q}); ADD_FAILURE() << "a moved atom was accepted";}
    catch (const std::logic_error& e) {EXPECT_NE(std::string(e.what()).find("geometry"), std::string::npos) << e.what();}
    EXPECT_THROW(BuildOn(Si(0.5, 8.0+1e-12), Becke(), {.xcQuadrature=q}), std::logic_error) << "a strained cell";
}

// Another recipe (one more RadialSphere) is another mesh: the factory throws, naming the recipe.
TEST(XCQuadratureHandIn, AnotherMeshRecipeThrows)
{
    const UnitCell cell=Si();
    const auto q=Built(cell, Becke(20));
    ASSERT_TRUE(q);
    try {BuildOn(cell, Becke(21), {.xcQuadrature=q}); ADD_FAILURE() << "another recipe was accepted";}
    catch (const std::logic_error& e) {EXPECT_NE(std::string(e.what()).find("recipe"), std::string::npos) << e.what();}
}

// Another symmetry is another quadrature, and each of its two groups counts on its own: the points are those of the mesh's group, and the
// density is averaged over the other.  A run that keeps its quadrature asks the same question (\c XCQuadratureDiffers).
TEST(XCQuadratureHandIn, AnotherSymmetryDiffersInTheMeshOrInTheAverage)
{
    const UnitCell cell=Si();
    const Lattice_3D lat(cell, ivec3_t(1,1,1));
    const auto maker=MakeMeshMaker(cell);
    const Hamiltonian::XCRoute delta(Hamiltonian::VxcFit::Delta);
    const auto whole=lat.SymmetryUnder(lat.GetSpaceGroup().Ops()), again=lat.SymmetryUnder(lat.GetSpaceGroup().Ops()), one=lat.SymmetryUnder({{Matrix3D<double>(1,0,0,0,1,0,0,0,1), rvec3_t(0,0,0)}});
    ASSERT_GT(whole->NumOps(), one->NumOps());
    const auto q=Hamiltonian::MakeXCQuadrature(Becke(), delta, {}, *maker, {.mesh=whole, .density=whole}, "the test");
    ASSERT_TRUE(q);
    const auto differs=[&](const qcMesh::MeshSymmetry& s) {return Hamiltonian::XCQuadratureDiffers(*q, Becke(), delta, {}, *maker, s);};
    EXPECT_EQ(differs({.mesh=again, .density=again}), "") << "the same operations in another object are the same group";
    EXPECT_NE(differs({.mesh=one,   .density=whole}).find("the symmetry ops differ"),       std::string::npos);
    EXPECT_NE(differs({.mesh=whole, .density=one  }).find("the density averaging differs"), std::string::npos);
    EXPECT_NE(differs({.mesh=whole}).find("the density averaging differs"),                 std::string::npos) << "averaged against not averaged";
    EXPECT_NE(differs(qcMesh::NoSymmetry()).find("the symmetry ops differ"),                std::string::npos);
}

// The raster route builds no quadrature, so there is nothing to hand in.
TEST(XCQuadratureHandIn, ThePlaneWaveRasterBuildsNone)
{
    qcMesh::MeshParams uniform{.nRadial=20, .angularDegree=5};
    uniform.cellKind=qcMesh::CellKind::RecipeStated(UnitCellKind::Uniform);
    EXPECT_FALSE(Hamiltonian::MakeXCQuadrature(uniform, Hamiltonian::XCRoute(Hamiltonian::VxcFit::PlaneWave), {}, *MakeMeshMaker(Si()), qcMesh::NoSymmetry(), "t"));
}

namespace
{
std::shared_ptr<const Structure> N2(double x=1.04)
{
    auto n2=std::make_shared<Molecule>();
    n2->Insert(Site{7, rvec3_t(-1.03,0,0)});
    n2->Insert(Site{7, rvec3_t(x,0,0)});
    return n2;
}
std::shared_ptr<const BasisSet::Real_BS> DZVP(const Structure& st)
{
    return std::shared_ptr<const BasisSet::Real_BS>(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::DZVP, &st,
                                                    BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
}
//! An LDA molecule with a δ Vxc fit AND a δ-fit Hartree (the Coulomb-fit check's reference), handed \a share.  Throws what the factory throws.
void BuildMolecule(const std::shared_ptr<const Structure>& st, const BasisSet::Real_BS& bs, const qcMesh::MeshParams& mesh,
                   std::shared_ptr<Hamiltonian::MolecularXCShare> share)
{
    Hamiltonian::CoulombFitSlot<double> coulombFit;
    const auto maker=MakeMeshMaker(dynamic_cast<const Molecule&>(*st));
    std::unique_ptr<Hamiltonian::rHamiltonian> ham(Hamiltonian::Factory(Hamiltonian::Model::LDA, SpinGroup::UnPolarized, st, mesh, *maker,
        qcMesh::NoSymmetry(), &bs, coulombFit, 0.0, Hamiltonian::XCRoute(Hamiltonian::VxcFit::Delta),
        Hamiltonian::CoulombRoute{.route=Hamiltonian::HartreeRoute::Fit, .fit=Hamiltonian::CoulombFit::Delta}, std::move(share)));
}
std::shared_ptr<Hamiltonian::MolecularXCShare> Filled(const std::shared_ptr<const Structure>& st, const BasisSet::Real_BS& bs, const qcMesh::MeshParams& mesh)
{
    auto share=std::make_shared<Hamiltonian::MolecularXCShare>();
    share->owner="the test";
    BuildMolecule(st, bs, mesh, share);
    return share;
}
} // namespace

// The first Hamiltonian fills the share (quadrature + δ fit), the second reads both: the SAME δ fit object, so the same Φ tables.
TEST(XCQuadratureHandIn, AMolecularShareIsFilledOnceAndHandedIn)
{
    const auto st=N2();
    const auto bs=DZVP(*st);
    const auto share=Filled(st, *bs, Becke());
    ASSERT_TRUE(share->quadrature) << "the first Hamiltonian fills the quadrature";
    ASSERT_TRUE(share->delta)      << "and the δ fit its two terms share";
    EXPECT_EQ(share->basis, bs.get());
    EXPECT_EQ(share->quadrature->builtBy, "the test");
    const auto* delta=share->delta.get();
    const auto* mesh=share->quadrature->quadrature.GetMesh().get();
    testing::internal::CaptureStdout();
    EXPECT_NO_THROW(BuildMolecule(st, *bs, Becke(), share));
    const std::string out=testing::internal::GetCapturedStdout();
    EXPECT_NE(out.find("[XC quadrature] handed in, built by the test"), std::string::npos) << out;
    EXPECT_EQ(share->delta.get(), delta) << "the δ fit (and its Φ tables) is reused, not rebuilt";
    EXPECT_EQ(share->quadrature->quadrature.GetMesh().get(), mesh);
}

// A moved atom, another recipe or another orbital basis: the factory throws, never a silent reuse.
TEST(XCQuadratureHandIn, AMolecularShareRefusesAnotherGeometryRecipeOrBasis)
{
    const auto st=N2();
    const auto bs=DZVP(*st);
    const auto share=Filled(st, *bs, Becke(20));
    {
        const auto moved=N2(1.04+1e-12);
        const auto movedBs=DZVP(*moved);
        try {BuildMolecule(moved, *movedBs, Becke(20), share); ADD_FAILURE() << "a moved atom was accepted";}
        catch (const std::logic_error& e) {EXPECT_NE(std::string(e.what()).find("geometry"), std::string::npos) << e.what();}
    }
    try {BuildMolecule(st, *bs, Becke(21), share); ADD_FAILURE() << "another recipe was accepted";}
    catch (const std::logic_error& e) {EXPECT_NE(std::string(e.what()).find("recipe"), std::string::npos) << e.what();}
    const auto other=DZVP(*st);
    try {BuildMolecule(st, *other, Becke(20), share); ADD_FAILURE() << "another orbital basis was accepted";}
    catch (const std::logic_error& e) {EXPECT_NE(std::string(e.what()).find("basis"), std::string::npos) << e.what();}
}
