// File: BasisSet/Gaussian/tests/M_HartreeExpansion.C  The exact Hartree energy of a D from its Hermite Gaussians (BasisSet::HartreeExpansion, lane H
// 2026-12-29), against the four-centre J of the SAME basis: another formula order, other kernels, no fit in either.
// - ½(ρ|ρ) = ½ Tr(D J(D)) for a random D (every component pair carries weight), Cartesian and spherical.
// - The left-out part is a BOUND: at a loose tolerance the energy moves by no more than the bound the call reports, and that is within the tolerance.
// - The SALC blocks' expansions add up to the raw basis's of the folded-up density.
#include "gtest/gtest.h"
#include <cmath>
#include <memory>
#include <algorithm>
#include <random>
#include <vector>
import qchem.StructureData;
import qchem.BasisSet.Gaussian.MnD_Engine;
import qchem.BasisSet.HartreeExpansion;
import qchem.BasisSet.Orbital_HF_IBS;
import qchem.BasisSet.Gaussian.PG_Cart;
import qchem.BasisSet.Gaussian.Point.PG_Spherical;
import qchem.BasisSet.Gaussian.Point.BasisFiles;
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;
import qchem.BasisSet.Gaussian.PG_Cart.Symmetry;           // ExtractAoLMultiplets (the SALC gate)
import qchem.BasisSet.Gaussian.PG_Cart.SymmetryAdapt;   // DetectSortingGroup
import qchem.BasisSet.Internal.SymmetryAdapted_IBS;
import qchem.BasisSet.Gaussian.Point.SymmetryAdaptedBasisSet;
import qchem.Symmetry.Molecule.SortingGroup;               // the blocks of a symmetry-adapted basis
import qchem.Blaze;
import qchem.Structure;
import qchem.Types;
using qchem::BasisSet::Gaussian::MakeMnD_Engine;
using namespace qchem;

namespace
{
std::unique_ptr<Molecule> Water() {return std::make_unique<Molecule>(StructureData::GetMolecule("H2O"));}
template <class IBS> std::unique_ptr<IBS> Dzvp(const Structure* st, const char* file="dzvp.bsd")
{
    BasisSet::Gaussian::Gaussian94Reader reader(BasisSet::Gaussian::BasisFile(file));
    return std::make_unique<IBS>(std::make_shared<BasisSet::BasisCache>(), MakeMnD_Engine(), &reader, st);
}
rsmat_t Zero(size_t n) {rsmat_t D(n); for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=0.0; return D;}
rsmat_t RandomD(size_t n, unsigned seed)
{
    std::mt19937 rng(seed); std::uniform_real_distribution<double> U(-1,1);
    rsmat_t D(n); for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=U(rng);
    return D;
}
double TrAM(const rsmat_t& A, const rsmat_t& M)
{ double t=0.0; for (size_t i=0;i<A.rows();i++) for (size_t j=0;j<A.rows();j++) t+=A(i,j)*M(i,j); return t; }

template <class IBS> void AgainstFourCentreJ(const IBS& b)
{
    const size_t n=b.GetNumFunctions();
    const rsmat_t D=RandomD(n,7);
    rsmat_t J=Zero(n);
    b.AccumulateDirect(J, D, &b);
    const double exact=0.5*TrAM(D,J);
    const auto   X=b.MakeHartreeExpansion();
    const rvec_t h=X->Expand(D);
    const auto   tight=X->SelfRepulsion(h,1e-13);
    EXPECT_NEAR(tight.E, exact, 1e-10*std::fabs(exact)+1e-10);
    size_t moved=0;
    for (double tol : {1e-2,1e-4,1e-7})
    {
        const auto e=X->SelfRepulsion(h,tol);
        EXPECT_LE(e.dropped, tol);
        EXPECT_LE(std::fabs(e.E-tight.E), e.dropped+1e-10) << "at tolerance " << tol;
        moved+=(e.E!=tight.E);
    }
    EXPECT_GE(moved, 1u) << "no tolerance left anything out, so the bound was never tested";
}
}

TEST(HartreeExpansion, CartesianIsTheFourCentreHartreeEnergy) {const auto w=Water(); AgainstFourCentreJ(*Dzvp<BasisSet::Gaussian::PG_Cart     ::Orbital_IBS>(w.get()));}
TEST(HartreeExpansion, SphericalIsTheFourCentreHartreeEnergy) {const auto w=Water(); AgainstFourCentreJ(*Dzvp<BasisSet::Gaussian::PG_Spherical::Orbital_IBS>(w.get()));}

// One radial with s, p and d functions on it (a file's SP or SPD contraction): the block's degree is its highest, not its first function's.
TEST(HartreeExpansion, AContractionOfSeveralLIsTheFourCentreHartreeEnergy)
{
    const auto w=Water();
    const auto c=Dzvp<BasisSet::Gaussian::PG_Cart::Orbital_IBS>(w.get(), "A2_coul.bsd");
    ASSERT_TRUE(std::ranges::any_of(c->Functions().LMultiplets(), [](const auto& m) {return m.monomials.front().n+m.monomials.front().l+m.monomials.front().m<m.MaxDegree();}))
        << "no contraction of several l: the case shows nothing";
    AgainstFourCentreJ(*c);
    AgainstFourCentreJ(*Dzvp<BasisSet::Gaussian::PG_Spherical::Orbital_IBS>(w.get(), "A2_coul.bsd"));
}

// The tables stop at l = 4.  A block above that says so, so the probe is absent there instead of stopping a run that works without it.
TEST(HartreeExpansion, ABlockAboveTheTablesSaysItCannot)
{
    const auto w=Water();
    const rvec_t exponents(1,0.8);
    auto check=[&]<class IBS>(size_t l, bool can)
    {
        const IBS b(std::make_shared<BasisSet::BasisCache>(), MakeMnD_Engine(), exponents, l, w.get());
        EXPECT_EQ(b.CanExpandHartree(), can) << "l = " << l;
        if (can) {EXPECT_GT(b.MakeHartreeExpansion()->size(), 0u);} else {EXPECT_THROW((void)b.MakeHartreeExpansion(), std::out_of_range);}
    };
    check.operator()<BasisSet::Gaussian::PG_Cart     ::Orbital_IBS>(4,true);
    check.operator()<BasisSet::Gaussian::PG_Cart     ::Orbital_IBS>(5,false);
    check.operator()<BasisSet::Gaussian::PG_Spherical::Orbital_IBS>(4,true);
    check.operator()<BasisSet::Gaussian::PG_Spherical::Orbital_IBS>(5,false);
}

TEST(HartreeExpansion, SALCBlocksAddUpToTheRawDensity)
{
    using SALCBlock=BasisSet::SymmetryAdapted_IBS;
    const auto h2o=Water();
    const auto raw=Dzvp<BasisSet::Gaussian::PG_Cart::Orbital_IBS>(h2o.get());
    const auto group =BasisSet::Gaussian::PG_Cart::DetectSortingGroup(*h2o, 1e-4);
    const auto sorted=group.Sort(BasisSet::Gaussian::PG_Cart::ExtractAoLMultiplets(*raw));
    const BasisSet::Gaussian::SymmetryAdaptedBasisSet sab(raw.get(), ReadOnly<rsmat_t>(raw->MakeOverlap()), ReadOnly<rsmat_t>(raw->MakeKinetic()), group, sorted);
    const auto X=raw->MakeHartreeExpansion();
    rvec_t  h(X->size(),0.0);
    rsmat_t Dao=Zero(raw->GetNumFunctions());
    size_t nblocks=0;
    for (auto oi : sab.Iterate<BasisSet::Real_OIBS>())
    {
        const auto* b=dynamic_cast<const SALCBlock*>(oi);   // a test may cheat
        ASSERT_NE(b, nullptr);
        ASSERT_TRUE(b->CanExpandHartree());
        const rsmat_t D=RandomD(b->GetNumFunctions(), unsigned(11+nblocks++));
        h+=b->MakeHartreeExpansion()->Expand(D);
        b->AddAODensity(Dao, D);
    }
    ASSERT_GE(nblocks, 2u);
    const double E=X->SelfRepulsion(X->Expand(Dao),1e-12).E;
    EXPECT_NEAR(X->SelfRepulsion(h,1e-12).E, E, 1e-11*std::fabs(E));
}
