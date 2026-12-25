// File: Structure/tests/StructureSaveUT.C  Structure::Save: each kind writes itself (user ruling 2026-12-25; doc/StateSinkDesign.md §4).
#include "gtest/gtest.h"
import std.compat;
import qchem.Structure;
import qchem.UnitCell;
import qchem.Lattice_3D;
import qchem.Matrix3D;
import qchem.StateSink.Memory;
import qchem.Types;
import qchem.Blaze;
using namespace qchem;

namespace
{
//! What \a st, seen only through the abstract face, writes of its sites must be its sites, in order and exactly.
void ExpectItsSites(const Structure& st, const StateSource& g)
{
    const rvec_t Z=g.ReadRealVector("Z");
    const rmat_t R=g.ReadRealMatrix("positions");
    ASSERT_EQ(Z.size(),    st.GetNumAtoms());
    ASSERT_EQ(R.rows(),    st.GetNumAtoms());
    ASSERT_EQ(R.columns(), 3u);
    for (const auto& [a,site] : std::views::enumerate(st.Sites()))
    {
        EXPECT_EQ(Z[a],   double(site.Z));
        EXPECT_EQ(R(a,0), site.R.x);
        EXPECT_EQ(R(a,1), site.R.y);
        EXPECT_EQ(R(a,2), site.R.z);
    }
}
} //anonymous namespace

TEST(StructureSave, AnAtomAndAMoleculeWriteTheirSitesAndNoCell)
{
    const Atom O(8, rvec3_t(0.1,-0.2,0.3));
    Molecule OH;
    OH.Insert(Site{8, {0,0,0}});
    OH.Insert(Site{1, {0,0.5,1.7}});
    for (const Structure* st : {static_cast<const Structure*>(&O), static_cast<const Structure*>(&OH)})
    {
        MemoryStateSink sink;
        st->Save(sink);
        const MemoryStateSource g(sink);
        ExpectItsSites(*st, g);
        EXPECT_FALSE(g.Has("cell")) << "a finite structure has no box";
    }
}

// The cell is deliberately not symmetric, so rows and columns cannot be swapped unseen: row i of the dataset is the lattice vector a_i,
// which is where the cell puts the fractional point e_i.
TEST(StructureSave, ACellWritesItsSitesAndItsLatticeVectors)
{
    UnitCell cell(Matrix3D<double>(5.0,0.3,0.7,  0.0,6.0,0.9,  0.0,0.0,7.0));
    cell.AddAtom(25, {0,0,0});
    cell.AddAtom(8,  {0.5,0.25,0.75}, true);
    const std::shared_ptr<const Structure> asTheRunHoldsIt=Lattice_3D(cell, ivec3_t(1,1,1)).GetStructure();   // a clone, by the abstract face
    MemoryStateSink sink;
    asTheRunHoldsIt->Save(sink);
    const MemoryStateSource g(sink);
    ExpectItsSites(*asTheRunHoldsIt, g);
    ASSERT_TRUE(g.Has("cell"));
    const rmat_t A=g.ReadRealMatrix("cell");
    ASSERT_EQ(A.rows(), 3u); ASSERT_EQ(A.columns(), 3u);
    const rvec3_t e[3]={{1,0,0},{0,1,0},{0,0,1}};
    for (size_t i=0;i<3;i++)
    {
        const rvec3_t a=cell.ToCartesian(e[i]);
        EXPECT_EQ(A(i,0), a.x); EXPECT_EQ(A(i,1), a.y); EXPECT_EQ(A(i,2), a.z);
    }
    EXPECT_NE(A(1,0), A(0,1)) << "the test cell must tell rows from columns";
}

// The lattice adds the k divisions to what its cell writes; three different ones, so their order is seen.
TEST(StructureSave, ALatticeWritesItsCellAndItsKDivisions)
{
    UnitCell cell(Matrix3D<double>(5.0,0.3,0.7,  0.0,6.0,0.9,  0.0,0.0,7.0));
    cell.AddAtom(14, {0,0,0});
    const Lattice_3D lat(cell, ivec3_t(2,3,4));
    MemoryStateSink all, alone;
    lat.Save(all);
    cell.Save(alone);
    const MemoryStateSource g(all), c(alone);
    ExpectItsSites(cell, g);
    const rmat_t A=g.ReadRealMatrix("cell"), B=c.ReadRealMatrix("cell");
    for (size_t i=0;i<3;i++) for (size_t x=0;x<3;x++) EXPECT_EQ(A(i,x), B(i,x));
    EXPECT_EQ(g.ReadInt("kMesh"), (std::vector<std::int64_t>{2,3,4}));
    EXPECT_FALSE(c.Has("kMesh")) << "the k mesh is the lattice's, not the cell's";
}
