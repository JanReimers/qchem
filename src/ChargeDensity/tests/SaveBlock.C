// File: src/ChargeDensity/tests/SaveBlock.C  A density saves its own D (tDM_CD::SaveBlock; doc/StateSinkDesign.md step 3).
#include "gtest/gtest.h"
#include <cmath>
#include <complex>
#include <memory>

import qchem.ChargeDensity;
import qchem.ChargeDensity.Factory;             // IrrepCD_Factory<T>
import qchem.Blocked_CD;
import qchem.StateSink.Memory;
import qchem.BasisSet;
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.BasisSet.Lattice.BasisSet;
import qchem.Lattice_3D;
import qchem.Structure;
import qchem.Symmetry.Irrep;
import qchem.Types;
import qchem.Blaze;
using namespace qchem;
using namespace qchem::ChargeDensity;

namespace
{
//! A deterministic Hermitian matrix with no structure the save could lean on.
template <class T> hmat_t<T> SomeD(size_t n, double seed)
{
    hmat_t<T> D(n);
    for (size_t i=0; i<n; i++) for (size_t j=0; j<=i; j++)
    {
        const double v=std::sin(seed+1.3*i+0.7*j);
        if constexpr (std::is_same_v<T,dcmplx>) D(i,j)= i==j ? T(v) : T(v, std::cos(seed+0.9*i-0.4*j));
        else D(i,j)=v;
    }
    return D;
}
template <class T> std::unique_ptr<tDM_CD<T>> Leaf(const BasisSet::tBasisSet<T>& bs, size_t b, hmat_t<T> D, const Irrep& q)
{
    const auto* block=bs[b];
    return std::unique_ptr<tDM_CD<T>>(IrrepCD_Factory<T>(std::move(D), block, bs.GetOverlap().template Of<T>()[SpatialIrrep(block->GetSymt())], q, RhoRoute::Direct));
}
} //anon

//! A polarized set: each spin's block writes its own D, real, whole and in both triangles; a label the density does not hold THROWS, from
//! the composite and from a leaf, and nothing is written.
TEST(DensitySaveBlock, EachSpinsBlockWritesItsOwnRealD)
{
    Molecule n2;
    n2.Insert(Site{7, rvec3_t(-1.03,0,0)});
    n2.Insert(Site{7, rvec3_t( 1.04,0,0)});
    const std::unique_ptr<BasisSet::Real_BS> bs(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::DZVP, &n2,
                                                BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    const size_t n=(*bs)[0]->GetNumFunctions();
    const Irrep up=bs->GetIrreps(Spin::Up)[0], dn=bs->GetIrreps(Spin::Down)[0], none=bs->GetIrreps(Spin::None)[0];
    const hmat_t<double> Du=SomeD<double>(n,0.3), Dd=SomeD<double>(n,1.9);
    tBlocked_CD<double> cd;
    cd.Insert(Leaf<double>(*bs,0,Du,up), up);
    cd.Insert(Leaf<double>(*bs,0,Dd,dn), dn);

    MemoryStateSink sink;
    cd.SaveBlock(up, *sink.Open("up"));
    cd.SaveBlock(dn, *sink.Open("dn"));
    const MemoryStateSource src(sink);
    EXPECT_FALSE(src.Open("up")->IsComplex("D"));
    EXPECT_EQ(src.Open("up")->ReadRealMatrix("D"), rmat_t(Du)) << "weight 1: exactly the D held";
    EXPECT_EQ(src.Open("dn")->ReadRealMatrix("D"), rmat_t(Dd));

    const auto empty=sink.Open("none");
    EXPECT_THROW(cd.SaveBlock(none, *empty), std::logic_error);
    EXPECT_THROW(Leaf<double>(*bs,0,Du,up)->SaveBlock(dn, *empty), std::logic_error);
    EXPECT_TRUE(src.Open("none")->Children().empty());
}

//! A Bloch block holds w D (w = 1/N_mesh) and writes D: the file's D is the physical one, as every saved state on disk has it.
TEST(DensitySaveBlock, ABlochBlockWritesItsDWithoutItsMeshWeight)
{
    namespace L3 = ::qchem::BasisSet::Lattice;
    UnitCell cell(10.0);
    cell.AddAtom(14, rvec3_t(0,0,0));
    const Lattice_3D lat(cell, ivec3_t(3,1,1));   // w = 1/3: not a power of two, so a forgotten or doubled weight cannot hide
    const std::unique_ptr<BasisSet::Complex_BS> bs(L3::Factory(L3::Type::PW, lat, 2.0, std::make_shared<qcMesh::RasterGridRegistry>()));
    const auto irreps=bs->GetIrreps(Spin::None);
    ASSERT_GT(irreps.size(), 1u);
    tBlocked_CD<dcmplx> cd;
    std::vector<hmat_t<dcmplx>> D;
    for (size_t b=0;b<irreps.size();b++)
    {
        const double w=irreps[b].sym->GetWeight();
        ASSERT_NEAR(w, 1.0/3.0, 1e-15);
        D.push_back(SomeD<dcmplx>((*bs)[b]->GetNumFunctions(), 0.3+b));
        cd.Insert(Leaf<dcmplx>(*bs,b,hmat_t<dcmplx>(w*D.back()),irreps[b]), irreps[b]);
    }
    MemoryStateSink sink;
    for (size_t b=0;b<irreps.size();b++) cd.SaveBlock(irreps[b], *sink.Open(std::to_string(b)));
    const MemoryStateSource src(sink);
    for (size_t b=0;b<irreps.size();b++)
    {
        const auto blk=src.Open(std::to_string(b));
        ASSERT_TRUE(blk->IsComplex("D"));
        const mat_t<dcmplx> got=blk->ReadComplexMatrix("D");
        ASSERT_EQ(got.rows(), D[b].rows());
        double worst=0.0;
        for (size_t i=0;i<got.rows();i++) for (size_t j=0;j<got.columns();j++) worst=std::max(worst, std::abs(got(i,j)-dcmplx(D[b](i,j))));
        EXPECT_LT(worst, 1e-15) << "elements are at most sqrt(2): one multiply and one divide by w";
    }
}
