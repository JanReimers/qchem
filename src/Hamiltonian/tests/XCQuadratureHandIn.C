// File: Hamiltonian/tests/XCQuadratureHandIn.C  The solid factory's handed-in XC quadrature (hub option B stage 1, 2026-11-30): a
// quadrature built ONCE by MakeXCQuadrature is accepted by a factory call at the same geometry, recipe and ops, and REFUSED (a throw, never a
// silent rebuild) at any other: a moved atom (the egg-box's case), a strained cell, another mesh recipe.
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
    std::unique_ptr<BasisSet::Complex_BS> bs(BasisSet::Lattice::GPWFactory(lat, mol, maker, {.densityEcut=8.0}));
    Hamiltonian::CoulombFitSlot<dcmplx> coulombFit;
    const qcMesh::NoSymmetry none;
    std::unique_ptr<Hamiltonian::cHamiltonian> ham(Hamiltonian::Factory(SpinGroup::UnPolarized, lat.GetStructure(), bs.get(), coulombFit, 4.0,
        Pseudopotential::PseudopotentialSet::Get("gth-lda-valence"), mesh, *maker, none, Hamiltonian::XCRoute(Hamiltonian::VxcFit::Delta), {}, {}, {}, given));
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

// Another recipe (one more radial shell) is another mesh: the factory throws, naming the recipe.
TEST(XCQuadratureHandIn, AnotherMeshRecipeThrows)
{
    const UnitCell cell=Si();
    const auto q=Built(cell, Becke(20));
    ASSERT_TRUE(q);
    try {BuildOn(cell, Becke(21), {.xcQuadrature=q}); ADD_FAILURE() << "another recipe was accepted";}
    catch (const std::logic_error& e) {EXPECT_NE(std::string(e.what()).find("recipe"), std::string::npos) << e.what();}
}

// The raster route builds no quadrature, so there is nothing to hand in.
TEST(XCQuadratureHandIn, ThePlaneWaveRasterBuildsNone)
{
    qcMesh::MeshParams uniform{.nRadial=20, .angularDegree=5};
    uniform.cellKind=qcMesh::CellKind::RecipeStated(UnitCellKind::Uniform);
    EXPECT_FALSE(Hamiltonian::MakeXCQuadrature(uniform, Hamiltonian::XCRoute(Hamiltonian::VxcFit::PlaneWave), {}, *MakeMeshMaker(Si()), qcMesh::NoSymmetry(), "t"));
}
