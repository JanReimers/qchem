// File: src/BasisSet/Lattice/tests/SaveBlockUT.C  A Bloch block describes itself (BasisSet::SaveBlock; doc/StateSinkDesign.md step 4).
#include "gtest/gtest.h"
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
import qchem.BasisSet;
import qchem.BasisSet.Lattice.BasisSet;
import qchem.Lattice_3D;
import qchem.Structure;
import qchem.StateSink.Memory;
import qchem.Symmetry.Irrep;
import qchem.Symmetry.Lattice_3D.BlochQN;   // Getk
import qchem.Types;
using namespace qchem;

//! Every block of a 3x1x1 mesh: its label, spin, size and working scalar, the mesh weight 1/3 and its OWN k; no integral.  A k this
//! basis does not hold THROWS and writes nothing.
TEST(BasisSaveBlock, ABlochBlockWritesItsWeightAndItsK)
{
    namespace L3 = ::qchem::BasisSet::Lattice;
    UnitCell cell(10.0);
    cell.AddAtom(14, rvec3_t(0,0,0));
    auto basis=[&](int nk){return std::unique_ptr<BasisSet::Complex_BS>(L3::Factory(L3::Type::PW, Lattice_3D(cell, ivec3_t(nk,1,1)), 2.0,
                                                                                   std::make_shared<qcMesh::RasterGridRegistry>()));};
    const auto bs=basis(3);
    const auto irreps=bs->GetIrreps(Spin::Up);
    ASSERT_GT(irreps.size(), 1u);
    MemoryStateSink sink;
    for (size_t b=0;b<irreps.size();b++)
    {
        bs->SaveBlock(irreps[b], *sink.Open(std::to_string(b)));
        const auto g=MemoryStateSource(sink).Open(std::to_string(b));
        EXPECT_EQ(g->Children(),  (std::vector<std::string>{"k"})) << "a description, no integral";
        EXPECT_EQ(g->AttrNames(), (std::vector<std::string>{"irrep", "ms", "n", "real", "weight"}));
        EXPECT_EQ(g->AttrInt("ms"), int(Spin(Spin::Up)));
        EXPECT_EQ(g->AttrInt("n"),  std::int64_t((*bs)[b]->GetNumFunctions()));
        EXPECT_EQ(g->AttrInt("real"), 0);
        EXPECT_EQ(g->AttrString("irrep"), irreps[b].sym->GetLabel());
        EXPECT_NEAR(g->AttrReal("weight"), 1.0/3.0, 1e-15);
        const rvec3_t k=Symmetry::Lattice_3D::Getk(*irreps[b].sym);
        EXPECT_EQ(g->ReadRealVector("k"), (rvec_t{k.x, k.y, k.z}));
    }
    const auto other=basis(4);   // k = 1/4 is not on the 3-point mesh
    bool refused=false;
    const auto none=sink.Open("none");
    for (const Irrep& q : other->GetIrreps(Spin::Up))
        if (Symmetry::Lattice_3D::Getk(*q.sym).x!=0.0) { EXPECT_THROW(bs->SaveBlock(q, *none), std::logic_error); refused=true; }
    EXPECT_TRUE(refused);
    EXPECT_TRUE(MemoryStateSource(sink).Open("none")->Children().empty());
}
