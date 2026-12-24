// File: SCFAccelerator/tests/GDMHistoryState.C  The GDM curvature history saves itself through the StateSink faces and loads back
// unchanged (OpenWork [G7], state format 2.1; doc/StateSinkDesign.md: an object saves itself, the format is a driver).
//
// The claim: Save -> LoadGDMHistory through the in-memory driver returns every field as written, a real block and a complex block side
// by side, a passive block (empty frame, no tangents) kept passive; and a space naming a block the file does not hold is refused.
#include <gtest/gtest.h>
#include <string>
#include <vector>
import qchem.SCFAccelerator.GDMHistoryState;
import qchem.StateSink.Memory;
import qchem.Blaze;

using namespace qchem;
using namespace qchem::SCFAccelerators;

namespace
{
mat_t<double> RealM(size_t r, size_t c, double seed)
{
    mat_t<double> m(r,c);
    for (size_t a=0;a<r;a++) for (size_t b=0;b<c;b++) m(a,b)=seed+0.1*double(a)-0.03*double(b);
    return m;
}
mat_t<dcmplx> CplxM(size_t r, size_t c, double seed)
{
    mat_t<dcmplx> m(r,c);
    for (size_t a=0;a<r;a++) for (size_t b=0;b<c;b++) m(a,b)=dcmplx(seed+0.1*double(a), -0.07*double(b)+seed);
    return m;
}
void ExpectSame(const BlockTangent& a, const BlockTangent& b)
{
    ASSERT_EQ(a.isComplex, b.isComplex);
    if (a.isComplex) { ASSERT_EQ(a.cplx.rows(), b.cplx.rows()); ASSERT_EQ(a.cplx.columns(), b.cplx.columns()); EXPECT_TRUE(a.cplx==b.cplx); }
    else             { ASSERT_EQ(a.real.rows(), b.real.rows()); ASSERT_EQ(a.real.columns(), b.real.columns()); EXPECT_TRUE(a.real==b.real); }
}
//! Two active blocks (real 5x2, complex 4x1) and a passive real block; one joint space over the active two with two pairs, and a
//! one-block space over the complex block with one pair.
GDMHistory Sample()
{
    GDMHistory h;
    h.model="L-BFGS(8)";
    h.blocks.push_back({"A1", 5, 2, BlockTangent(RealM(5,2,0.5))});
    h.blocks.push_back({"k1", 4, 1, BlockTangent(CplxM(4,1,0.2))});
    h.blocks.push_back({"B2", 3, 0, BlockTangent(mat_t<double>())});
    GDMHistory::Space joint;
    joint.blocks={0,1};
    joint.rho={1.25, 0.75};
    for (size_t p=0;p<2;p++)
    {
        joint.s.push_back({BlockTangent(RealM(5,2,1.0+double(p))), BlockTangent(CplxM(4,1,2.0+double(p)))});
        joint.y.push_back({BlockTangent(RealM(5,2,3.0+double(p))), BlockTangent(CplxM(4,1,4.0+double(p)))});
    }
    GDMHistory::Space single;
    single.blocks={1};
    single.rho={2.5};
    single.s.push_back({BlockTangent(CplxM(4,1,5.0))});
    single.y.push_back({BlockTangent(CplxM(4,1,6.0))});
    h.spaces={joint, single};
    return h;
}
} //anonymous namespace

TEST(GDMHistoryState, ASavedHistoryLoadsBackFieldForField)
{
    const GDMHistory h=Sample();
    MemoryStateSink sink;
    Save(h, sink);
    const GDMHistory r=LoadGDMHistory(MemoryStateSource(sink));

    EXPECT_EQ(r.model, h.model);
    ASSERT_EQ(r.blocks.size(), h.blocks.size());
    for (size_t k=0;k<h.blocks.size();k++)
    {
        EXPECT_EQ(r.blocks[k].irrep, h.blocks[k].irrep);
        EXPECT_EQ(r.blocks[k].n,     h.blocks[k].n);
        EXPECT_EQ(r.blocks[k].nocc,  h.blocks[k].nocc);
        ExpectSame(r.blocks[k].frame, h.blocks[k].frame);
    }
    ASSERT_EQ(r.spaces.size(), h.spaces.size());
    EXPECT_EQ(r.Pairs(), h.Pairs());
    for (size_t j=0;j<h.spaces.size();j++)
    {
        const auto& a=r.spaces[j]; const auto& b=h.spaces[j];
        EXPECT_EQ(a.blocks, b.blocks);
        EXPECT_EQ(a.rho,    b.rho);
        ASSERT_EQ(a.s.size(), b.s.size());
        ASSERT_EQ(a.y.size(), b.y.size());
        for (size_t p=0;p<b.s.size();p++)
        {
            ASSERT_EQ(a.s[p].size(), b.s[p].size());
            for (size_t i=0;i<b.s[p].size();i++) { ExpectSame(a.s[p][i], b.s[p][i]); ExpectSame(a.y[p][i], b.y[p][i]); }
        }
    }
}

TEST(GDMHistoryState, ASpaceNamingABlockTheFileDoesNotHoldIsRefused)
{
    GDMHistory h=Sample();
    h.spaces[1].blocks={7};
    MemoryStateSink sink;
    Save(h, sink);
    EXPECT_THROW(LoadGDMHistory(MemoryStateSource(sink)), std::runtime_error);
}
