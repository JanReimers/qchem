// File: src/ChargeDensity/tests/Version.C  Regression test for the density-freshness serial (Version()).
//
// Guards the bug fixed in Phase 2(b): the dynamic-term matrix cache keys on ρ::Version(), so a
// serial that COLLIDES across density kinds makes a term reuse a stale cached matrix (the iter-0 seed Fock
// for the iter-1 working density -> a false 1-iteration "convergence").  Every density kind must therefore
// draw from the ONE shared NextDensityVersion clock.  Here we interleave the three kinds -- IrrepCD,
// NumericCD, SeedCD -- and assert their serials are strictly increasing in construction
// order (hence all distinct, monotonic, and never the reserved 0 sentinel).
#include "gtest/gtest.h"
#include <memory>
#include <vector>

import qchem.ChargeDensity;                     // Lineage / LineagePtr (the Layer-2 SCF-lineage head)
import qchem.Blocked_CD;                       // tBlocked_CD<double> (a top-level, lineage-tracked density)
import qchem.ChargeDensity.Imp.IrrepCD;        // FiniteIrrepCD (tests may import Internal)
import qchem.ChargeDensity.NumericCD;  // NumericCD (molecular SAD seed)
import qchem.ChargeDensity.SeedCD;      // SeedCD (plane-wave SAD seed)
import qchem.Lattice_3D;                        // UnitCell, Lattice_3D
import qchem.BasisSet.Lattice.BasisSet;      // L3::Factory(PW,...), Complex_BS
import qchem.BasisSet.Orbital_DFT_IBS;              // Orbital_DFT_IBS<dcmplx>
import qchem.Types;                             // rvec3_t, ivec3_t
import qchem.Mesh;                              // qcMesh::Mesh (a seed's own quadrature; unused here)
using namespace qchem;

using namespace qchem::ChargeDensity;

TEST(DensityVersion, DistinctAndMonotonicAcrossKinds)
{
    // A minimal plane-wave block + a one-atom (Si, in atomic_valence_densities.json) structure for the
    // SeedCD.  Tiny Ecut: we only construct, never run the SCF or GetFourierDensity.
    namespace L3 = ::qchem::BasisSet::Lattice;
    UnitCell   cell(10.0);
    cell.AddAtom(14, rvec3_t(0,0,0));            // Si (Z=14)
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    std::unique_ptr<BasisSet::Complex_BS> bs(L3::Factory(L3::Type::PW, lat, 2.0, std::make_shared<qcMesh::RasterGridRegistry>()));
    const auto* ftbs = dynamic_cast<const BasisSet::Orbital_DFT_IBS<dcmplx>*>((*bs)[0]);
    ASSERT_TRUE(ftbs);

    // Interleave the three density kinds; record each one's freshness serial in construction order.
    const auto OnePoint=std::make_shared<const qcMesh::Mesh>(rvec3vec_t{rvec3_t(0,0,0)}, rvec_t(1,1.0));   // a seed's quadrature, never integrated on here
    std::vector<size_t> v;
    FiniteIrrepCD     a;                                          v.push_back(a.Version());
    NumericCD c1(8.0, OnePoint);                                   v.push_back(c1.Version());
    FiniteIrrepCD     b;                                         v.push_back(b.Version());
    std::shared_ptr<const BasisSet::cFIT_CD_ABS> fb(qchem::BasisSet::RequireDFT(&*bs, "test").CreateCDFitBasisSet(lat.GetStructure().get(), {}));   // the whole set: its point's r-grid registry (S3b)
    SeedCD     f(fb, lat.GetUnitCell(), "LDA");    v.push_back(f.Version());
    NumericCD c2(4.0, OnePoint);                                   v.push_back(c2.Version());

    EXPECT_GT(v.front(), 0u) << "0 is the reserved 'no density yet' sentinel";
    for (size_t i=1;i<v.size();++i)
        EXPECT_LT(v[i-1], v[i]) << "serials must strictly increase across kinds (distinct + monotonic); i=" << i;
}

// Layer-2 lineage: two top-level densities in construction order (B's front-leaf Version() > A's) sharing
// ONE lineage -- whichever JOINED LAST is the live head; the earlier one is superseded and reports
// isActive()==false.  This is the invariant the Hamiltonian's GetMatrix guard relies on (a superseded
// density trips the assert instead of silently building a wrong Fock).
TEST(DensityLineage, SupersededHeadIsInactive)
{
    auto lineage = std::make_shared<Lineage>();
    tBlocked_CD<double> A; A.Insert(std::make_unique<FiniteIrrepCD>(), Irrep());   // A.Version() = its front leaf's serial
    tBlocked_CD<double> B; B.Insert(std::make_unique<FiniteIrrepCD>(), Irrep());   // B constructed later -> higher serial

    EXPECT_TRUE(A.isActive()) << "an un-tracked density (no lineage) is trivially active";
    EXPECT_TRUE(B.isActive());

    A.JoinLineage(lineage);
    EXPECT_TRUE(A.isActive()) << "A just became the head";

    B.JoinLineage(lineage);                              // B (newer) takes over the same lineage
    EXPECT_TRUE (B.isActive()) << "the live head is active";
    EXPECT_FALSE(A.isActive()) << "the superseded density is inactive -- the guard would fire on reuse";
}

// PIN 28's QUESTION FAILS CLOSED (user ruling 2026-11-15): only a density matrix's density answers HasNoFitComponent; a seed and a numeric
// density keep the base answer (false); a composite forwards to its irreps, and an empty one has no D.  (A mixer's field, which can REACH a
// D but is not one, keeps false too: FourierMixCD and PolarizedMixCD do not override it.)
TEST(DensityPin28, OnlyADensityMatrixHasNoFitComponent)
{
    namespace L3 = ::qchem::BasisSet::Lattice;
    UnitCell   cell(10.0);
    cell.AddAtom(14, rvec3_t(0,0,0));
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    std::unique_ptr<BasisSet::Complex_BS> bs(L3::Factory(L3::Type::PW, lat, 2.0, std::make_shared<qcMesh::RasterGridRegistry>()));
    const auto* ftbs = dynamic_cast<const BasisSet::Orbital_DFT_IBS<dcmplx>*>((*bs)[0]);
    ASSERT_TRUE(ftbs);
    const auto OnePoint=std::make_shared<const qcMesh::Mesh>(rvec3vec_t{rvec3_t(0,0,0)}, rvec_t(1,1.0));

    FiniteIrrepCD a;
    EXPECT_TRUE(a.HasNoFitComponent()) << "IrrepCD_Core: the one place D lives";
    tBlocked_CD<double> composite;
    EXPECT_FALSE(composite.HasNoFitComponent()) << "an empty composite has no D";
    composite.Insert(std::make_unique<FiniteIrrepCD>(), Irrep());
    composite.Insert(std::make_unique<FiniteIrrepCD>(), Irrep());
    EXPECT_TRUE(composite.HasNoFitComponent()) << "a composite of density matrices forwards their answer";
    NumericCD numeric(8.0, OnePoint);
    EXPECT_FALSE(numeric.HasNoFitComponent()) << "a numeric density keeps the fail-closed default";
    std::shared_ptr<const BasisSet::cFIT_CD_ABS> fb(qchem::BasisSet::RequireDFT(&*bs, "test").CreateCDFitBasisSet(lat.GetStructure().get(), {}));   // the whole set: its point's r-grid registry (S3b)
    SeedCD seed(fb, lat.GetUnitCell(), "LDA");
    EXPECT_FALSE(seed.HasNoFitComponent()) << "the seed is a fitted density";
}
