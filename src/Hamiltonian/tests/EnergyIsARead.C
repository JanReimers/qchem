// File: Hamiltonian/tests/EnergyIsARead.C  A TERM'S ENERGY IS A READ (V-ENERGY-LAZY-FIT, 2026-12-26; CLAUDE.md "Lazy caching only for what
// never changes", user 2026-11-07).
//
// Every term that holds density state (a fitted density, sampled rho, +U occupations) builds it in RefreshForDensity.  Its GetEnergy only reads
// it, so for a density the last refresh did not see it THROWS, as its blocks do: it never builds the state on demand, which hid a skipped
// refresh.  One test per term, on the term's own real state (no spy), and the energy it does give is a function of the density alone: the same
// bits when the term comes back to a density.
#include "gtest/gtest.h"
#include <cmath>
#include <memory>
#include <stdexcept>
#include <vector>
import qchem.Hamiltonian.Internal.Terms;            // Vee_FitDunlap, Vee_Fit (tests may cheat-import internals)
import qchem.Hamiltonian.Internal.PWTerms;          // tVxc_DFT
import qchem.Hamiltonian.Internal.Vxc_DFT_GGA;
import qchem.Hamiltonian.Internal.GGAFunctional;
import qchem.Hamiltonian.Internal.Libxc_GGA;
import qchem.Hamiltonian.Internal.SlaterExchange;
import qchem.Hamiltonian.Internal.Hubbard;
import qchem.Hamiltonian;                           // tDynamic_HT
import qchem.Hamiltonian.Types;
import qchem.Energy;
import qchem.Fitting.CoulombOperator;               // the density fitters
import qchem.Fitting.ExactHartree;                  // the Gaussian fit's error probe
import qchem.BasisSet.Orbital_HF_IBS;               // the four-centre J that judges it
import qchem.ChargeDensity;
import qchem.ChargeDensity.DensitySampler;
import qchem.ChargeDensity.Factory;                 // IrrepCD_Factory<double>
import qchem.ChargeDensity.Imp.IrrepCD;             // PeriodicIrrepCD
import qchem.Blocked_CD;
import qchem.BasisSet;
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.Tests.GPW_TestBlock;                   // a bare GPW block with its raster ladder
import qchem.Tests.PW_Fields;                       // OneBlockBS: a one-block whole basis for the refresh
import qchem.Mesh;
import qchem.Structure;
import qchem.MeshFactory;                 // MakeMeshMaker
import qchem.UnitCell;
import qchem.Symmetry.Irrep;
import qchem.Types;
import qchem.Blaze;

using namespace qchem;
using namespace qchem::Hamiltonian;

namespace
{
//! A deterministic PSD D of rank 5.
template <class T> hmat_t<T> SomeD(size_t n, double phase)
{
    hmat_t<T> D(n);
    for (size_t i=0; i<n; i++) for (size_t j=i; j<n; j++)
    {
        double s=0.0;
        for (size_t m=0; m<5; m++) s+=std::sin(phase+1.1*double(i)+0.7*double(m))*std::sin(phase+1.1*double(j)+0.7*double(m));
        D(i,j)=T(2.0*s/double(n));
    }
    return D;
}

//! H2O in DZVP: the molecular terms' fits, sampling mesh and densities.
struct MoleculeRig
{
    Molecule                                     mol;
    std::unique_ptr<BasisSet::Real_BS>           bs;
    const BasisSet::Orbital_1E_IBS<double>*      block=nullptr;
    BasisSet::FitQuadrature                      quad;
    std::shared_ptr<const BasisSet::rFIT_SF_ABS> delta;
    MoleculeRig()
    {
        mol.Insert(Site{8, rvec3_t( 0.000, 0.000, 0.000)});
        mol.Insert(Site{1, rvec3_t( 1.430, 1.107, 0.000)});
        mol.Insert(Site{1, rvec3_t(-1.430, 1.107, 0.000)});
        bs.reset(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::DZVP, &mol,
                                             BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
        block=dynamic_cast<const BasisSet::Orbital_1E_IBS<double>*>((*bs)[0]);
        const qcMesh::MeshParams mp{.radial=qcMesh::RadialKind::MHL, .nRadial=30, .mhl_m=3, .mhl_alpha=2.0,
                                    .angular=qcMesh::AngularKind::Lebedev, .angularDegree=11, .beckeOrder=2};
        quad=MakeMeshMaker(mol)->Make(mp, qcMesh::NoSymmetry());
        delta.reset(qchem::BasisSet::RequireDFT(&*bs, "test").CreateVxcFitBasisSet(&mol, BasisSet::VxcFit::Delta, {.quad=&quad}));
    }
    std::unique_ptr<ChargeDensity::tDM_CD<double>> Density(double phase) const
    {
        return std::unique_ptr<ChargeDensity::tDM_CD<double>>(ChargeDensity::IrrepCD_Factory<double>(SomeD<double>(block->GetNumFunctions(), phase), block,
            bs->GetOverlap().Of<double>()[SpatialIrrep(block->GetSymt())], bs->GetIrreps(Spin::None)[0], ChargeDensity::RhoRoute::Direct));
    }
};

//! One Si atom in an 8 bohr cube, one Bloch block at k = (1/3, 0, 0): the periodic terms' raster and densities.
struct CrystalRig
{
    UnitCell                                                   cell;
    std::shared_ptr<const BasisSet::Real_BS>                   mol;
    std::unique_ptr<qchem::tests::gpw::tGpwTestBlock<dcmplx>>  block;
    std::shared_ptr<const BasisSet::cFIT_SF_ABS>               raster;
    CrystalRig() : cell(8.0)
    {
        cell.AddAtom(14, {0.5,0.5,0.5});
        mol.reset(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::SIPP, &cell, BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
        block=std::make_unique<qchem::tests::gpw::tGpwTestBlock<dcmplx>>(std::make_shared<BasisSet::BasisCache>(), cell, MakeMeshMaker(cell),
            ivec3_t(3,1,1), ivec3_t(1,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 20.0);
        raster.reset(block->CreateVxcFitBasisSet(&cell, {}));
    }
    std::unique_ptr<ChargeDensity::cDM_CD> Density(double phase) const
    {
        using namespace qchem::ChargeDensity;
        const Irrep irr=block->GetIrrep(Spin::None);
        auto cd=std::make_unique<tBlocked_CD<dcmplx>>();
        cd->Insert(std::unique_ptr<tDM_CD<dcmplx>>(new PeriodicIrrepCD<dcmplx>(SomeD<dcmplx>(block->GetNumFunctions(), phase), block.get(),
                                                                               ReadOnly<hmat_t<dcmplx>>(block->MakeOverlap()), irr)), irr);
        return cd;
    }
};

std::shared_ptr<const GGAFunctional> PBE()
{
    return std::make_shared<const CompositeGGAFunctional>(std::vector<std::shared_ptr<const GGAFunctional>>{
        std::make_shared<const Libxc_GGA>(101), std::make_shared<const Libxc_GGA>(130)});   // GGA_X_PBE + GGA_C_PBE
}

template <class T> double EnergyOf(const tDynamic_HT<T>& t, const ChargeDensity::tDM_CD<T>& cd)
{
    EnergyBreakdown e;
    t.GetEnergy(e, &cd);
    return e.GetTotalEnergy();
}

//! The claim: no refresh, no energy; after one, that density's and no other's; and the number depends on the density alone.
template <class T, class Refresh> void ExpectTheEnergyIsARead(const tDynamic_HT<T>& t, const ChargeDensity::tDM_CD<T>& a, const ChargeDensity::tDM_CD<T>& b,
                                                              Refresh refresh)
{
    EXPECT_THROW(EnergyOf(t, a), std::logic_error) << "never refreshed";
    refresh(a);
    const double Ea=EnergyOf(t, a);
    EXPECT_GT(std::fabs(Ea), 1e-6) << "a vacuous energy would pass anything";
    EXPECT_THROW(EnergyOf(t, b), std::logic_error) << "refreshed for another density";
    EXPECT_EQ(EnergyOf(t, a), Ea) << "the refused read moved nothing";
    refresh(b);
    EXPECT_NE(EnergyOf(t, b), Ea) << "two densities the term tells apart";
    EXPECT_THROW(EnergyOf(t, a), std::logic_error) << "the refresh moved on";
    refresh(a);
    EXPECT_EQ(EnergyOf(t, a), Ea) << "a function of the density alone, whatever the term held before";
}
template <class T> void ExpectTheEnergyIsARead(const tDynamic_HT<T>& t, const ChargeDensity::tDM_CD<T>& a, const ChargeDensity::tDM_CD<T>& b)
{
    ExpectTheEnergyIsARead(t, a, b, [&](const ChargeDensity::tDM_CD<T>& cd){t.RefreshForDensity(&cd);});
}
} //anon

TEST(EnergyIsARead, Vee_FitDunlap)
{
    const MoleculeRig rig;
    std::shared_ptr<const BasisSet::rFIT_CD_ABS> fit(qchem::BasisSet::RequireDFT(&*rig.bs, "test").CreateCDFitBasisSet(&rig.mol, {.fitFile="A1_coul"}));
    const Vee_FitDunlap term(Fitting::MakeDunlapDensityFitter(qchem::BasisSet::RequireDFT(&*rig.bs, "test"), fit, Fitting::DensityFitConstraint::Charge), 10.0);
    ExpectTheEnergyIsARead<double>(term, *rig.Density(0.5), *rig.Density(1.9));
}

// THE FIT'S OWN ERROR (ErrorSource::CoulombFit, lane H 2026-12-29): the fitted energy plus it is the four-centre Hartree energy of the same D, by
// another route than the probe's; it is never negative; it is a read like the energy; and a term with no probe states none.
TEST(EnergyIsARead, Vee_FitDunlapStatesItsFitsWholeError)
{
    const MoleculeRig rig;
    std::shared_ptr<const BasisSet::rFIT_CD_ABS> fit(qchem::BasisSet::RequireDFT(&*rig.bs, "test").CreateCDFitBasisSet(&rig.mol, {.fitFile="A1_coul"}));
    ASSERT_TRUE(Fitting::ExactHartree::CanMeasure(*rig.bs));
    const auto& J4=dynamic_cast<const BasisSet::Orbital_HF_IBS<double>&>(*rig.block);
    for (auto con : {Fitting::DensityFitConstraint::Charge, Fitting::DensityFitConstraint::None})
    {
        const Vee_FitDunlap term (Fitting::MakeDunlapDensityFitter(qchem::BasisSet::RequireDFT(&*rig.bs, "test"), fit, con), 10.0, std::make_unique<const Fitting::ExactHartree>(*rig.bs, 1e-10));
        const Vee_FitDunlap plain(Fitting::MakeDunlapDensityFitter(qchem::BasisSet::RequireDFT(&*rig.bs, "test"), fit, con), 10.0);
        for (double phase : {0.5,1.9})
        {
            const auto cd=rig.Density(phase);
            term.RefreshForDensity(cd.get()); plain.RefreshForDensity(cd.get());
            EnergyBreakdown e, p;
            term.GetEnergy(e, cd.get()); plain.GetEnergy(p, cd.get());
            EXPECT_FALSE(p.ErrorEstimate(ErrorSource::CoulombFit));
            EXPECT_EQ(e["Eee"], p["Eee"]) << "the probe entered the energy";
            const rsmat_t D=SomeD<double>(rig.block->GetNumFunctions(), phase);
            rsmat_t J(D.rows());
            for (size_t i=0;i<D.rows();i++) for (size_t j=i;j<D.rows();j++) J(i,j)=0.0;
            J4.AccumulateDirect(J, D, &J4);
            double EH=0.0;
            for (size_t i=0;i<D.rows();i++) for (size_t j=0;j<D.rows();j++) EH+=0.5*D(i,j)*J(i,j);
            const double error=e.ErrorEstimate(ErrorSource::CoulombFit).value();
            EXPECT_GT(error, 0.0);
            EXPECT_NEAR(e["Eee"]+error, EH, 1e-9*std::fabs(EH)+2e-10);
        }
    }
}

TEST(EnergyIsARead, Vee_FitOnAMolecule)
{
    const MoleculeRig rig;
    const Vee_Fit<double> term(Fitting::MakeDeltaProjectionDensityFitter(qchem::BasisSet::RequireDFT(&*rig.bs, "test"), rig.delta, rig.quad.GetMesh()), 10.0);
    ExpectTheEnergyIsARead<double>(term, *rig.Density(0.5), *rig.Density(1.9));
}

TEST(EnergyIsARead, Vee_FitOnACrystal)
{
    const CrystalRig rig;
    std::shared_ptr<const BasisSet::cFIT_CD_ABS> fb(rig.block->CreateCDFitBasisSet(&rig.cell, {}));
    const Vee_Fit<dcmplx> term(Fitting::MakeGSpaceDensityFitter(qchem::tests::pw::LooseBlocks<dcmplx>(rig.block.get()), fb), 0.0, fb);
    ExpectTheEnergyIsARead<dcmplx>(term, *rig.Density(0.5), *rig.Density(1.9));
}

TEST(EnergyIsARead, Vxc_DFT)
{
    const auto slater=std::make_shared<SlaterExchange>(2.0/3.0);
    for (SpinGroup g : {SpinGroup::UnPolarized, SpinGroup::Polarized})   // the sampler's two shapes
    {
        const MoleculeRig m;
        const tVxc_DFT<double> molecular(slater, ChargeDensity::MakeDensitySampler(qchem::BasisSet::RequireDFT(&*m.bs, "test"), m.delta, m.quad), g);
        ExpectTheEnergyIsARead<double>(molecular, *m.Density(0.5), *m.Density(1.9));
        const CrystalRig c;
        const tVxc_DFT<dcmplx> periodic(slater, ChargeDensity::MakeDensitySampler(qchem::tests::pw::LooseBlocks<dcmplx>(c.block.get()), c.raster), g);
        ExpectTheEnergyIsARead<dcmplx>(periodic, *c.Density(0.5), *c.Density(1.9));
    }
}

TEST(EnergyIsARead, Vxc_DFT_GGA)
{
    const MoleculeRig m;
    const tVxc_DFT_GGA<double> molecular(PBE(), ChargeDensity::MakeDensityGradientSampler(qchem::BasisSet::RequireDFT(&*m.bs, "test"), m.delta, m.quad), SpinGroup::UnPolarized);
    ExpectTheEnergyIsARead<double>(molecular, *m.Density(0.5), *m.Density(1.9));
    const CrystalRig c;
    const tVxc_DFT_GGA<dcmplx> periodic(PBE(), ChargeDensity::MakeDensityGradientSampler(qchem::tests::pw::LooseBlocks<dcmplx>(c.block.get()), c.raster), SpinGroup::UnPolarized);
    ExpectTheEnergyIsARead<dcmplx>(periodic, *c.Density(0.5), *c.Density(1.9));
}

// +U differs in ONE way: its occupations are sized by the projectors, which exist only once the term saw the basis (BuildBlocks).  A refresh
// without the basis before that cannot build them, so the energy still refuses -- it used to answer whatever E_U it held.
TEST(EnergyIsARead, Hubbard_U)
{
    const CrystalRig rig;
    HubbardManifold p{0, 1, 0.2};   // site 0, l = 1, U = 0.2 Ha
    p.atomicFunction={{1.0, 0, 0.25}};
    const Hubbard_U term(std::shared_ptr<const Structure>(rig.cell.Clone()), {p}, SpinGroup::UnPolarized);
    const qchem::tests::pw::OneBlockBS<dcmplx> whole(rig.block.get());
    const auto a=rig.Density(0.5), b=rig.Density(1.9);
    term.RefreshForDensity(a.get());
    EXPECT_THROW(EnergyOf<dcmplx>(term, *a), std::logic_error) << "refreshed before the term saw the basis: no projectors, no occupations";
    ExpectTheEnergyIsARead<dcmplx>(term, *a, *b, [&](const ChargeDensity::cDM_CD& cd){term.RefreshForDensity(&cd); term.BuildBlocks(&whole, &cd);});
    term.RefreshForDensity(b.get());   // the energy pass: the density alone, no basis
    EXPECT_NO_THROW(EnergyOf<dcmplx>(term, *b));
    EXPECT_THROW(EnergyOf<dcmplx>(term, *a), std::logic_error);
}
