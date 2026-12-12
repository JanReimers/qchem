// File: SpglibCrossCheck.C  Our own space-group detection against spglib's, on every shipped material (the user ruling 2026-12-11 that
// made spglib a dependency for the HPKOT band path, and the controller's gate: "our SpaceGroup::Detect agrees with spglib's number").
//
// Both identifiers sit behind the CrystalIdentifier face (the user's shape, 2026-12-11), and their OVERLAP is the operations {W|tau}: the
// same SET at one tolerance -- W exactly, tau modulo the lattice -- as an integral engine is compared with libcint.  (A supercell or a centred
// cell counts its internal translations in both: every tau coset per W is kept, 4d4c3d515.)  Species only (the grey crystal): the spin flips of a magnetic material are left out of both.
#include <gtest/gtest.h>
#include <string>
#include <vector>
import qchem.Materials;
import qchem.UnitCell;
import qchem.Symmetry.Lattice_3D.SpaceGroup;
import qchem.Symmetry.Lattice_3D.CrystalIdentifier;
import qchem.Types;

using namespace qchem;

TEST(SpglibCrossCheck, OurIdentifierAndSpglibsGiveTheSameOperationsOnEveryMaterial)
{
    namespace SL=Symmetry::Lattice_3D;
    const double tol=1e-4;   // bohr: the materials file states positions to ~6 digits
    const auto own=SL::MakeOwnIdentifier(), spg=SL::MakeSpglibIdentifier();
    size_t checked=0;
    for (const std::string& name : Materials::Names())
    {
        const Materials::Material m=Materials::Get(name);
        const Matrix3D<double> A=m.cell->GetCellMatrix();
        std::vector<SL::AtomSite> basis;
        m.cell->ForEachSite([&](int Z, const rvec3_t& r, bool){ basis.push_back({Z, m.cell->ToFractional(r)}); });
        auto a=own->Identify(A, basis, tol);
        auto b=spg->Identify(A, basis, tol);
        ASSERT_TRUE(a) << name << ": " << a.Error().details;
        ASSERT_TRUE(b) << name << ": " << b.Error().details;
        EXPECT_EQ(a->operations.size(), b->operations.size()) << name << " (space group " << b->standard->number << ")";
        const double tauTol=1e-6;   // fractional: both derive tau from the same stated positions, so they agree far inside the bohr tolerance
        EXPECT_TRUE(SL::SameOperations(*a, *b, tauTol)) << name << ": " << own->Name() << " and " << spg->Name()
                                                       << " give different operation SETS (space group " << b->standard->number << ")";
        checked++;
    }
    EXPECT_GT(checked, 10u) << "the materials file";
}
