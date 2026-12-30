// File: src/ChargeDensity/tests/KerkerMix.C  The Kerker density-mixing preconditioner (KerkerStep on a field).
//
// Kerker: rho_mix(G) = rho_in(G) + alpha * f_K(G) * (rho_out(G) - rho_in(G)),  f_K = G^2/(G^2+G0^2) for G!=0.
// The factor throttles the low-G (charge-transfer) update and passes the high-G detail -- damping the ionic
// slosh that limit-cycles a linear mix (doc/GPWPlan sec 0).  NOTE: unlike plane-wave Kerker, G=0 is NOT frozen
// (f_K=1): in GPW rho-tilde is a fit-basis PROJECTION whose (0,0,0) is shape-dependent (not the fixed charge --
// the SCF diagonalization conserves charge), so G=0 must evolve.  These are fast, no-SCF checks of the math.
#include "gtest/gtest.h"
#include <cmath>
#include <memory>
#include <complex>
#include <stdexcept>
#include <cstdlib>   // setenv/unsetenv (ScopedEnv)
#include <string>
#include <algorithm>

import qchem.DensityMixing.FourierMixCD;         // FourierMixCD, ΔG_Map
import qchem.DensityMixing.Internal.FieldMixer;  // KerkerStep (tests may import Internal)
import qchem.DensityMixing.Internal.GSpaceMixer;   // the ρ̃ mixer: its channel count is the factory's polarized product
import qchem.DensityMixing.DensityMixer;         // KerkerMixerFactory, KerkerParams
import qchem.BasisSet.GSpaceDensityProjector;    // ρ̃ through the one projection face
import qchem.ChargeDensity.SeedCD;               // PolarizedSeedCD (the spin-SAD seed, no SCF)
import qchem.Blocked_CD;                   // tBlocked_CD -- the SCF density (one composite over full Irreps, V1.37)
import qchem.ChargeDensity.Imp.IrrepCD;     // FiniteIrrepCD -- a mixable density that is NOT a composite
import qchem.BasisSet.Lattice.BasisSet;     // BasisSet::Lattice::Factory(PW) -- the cheapest periodic basis with a fit factory
import qchem.Lattice_3D;                    // Lattice_3D
import qchem.UnitCell;                      // UnitCell + MakeReciprocal
import qchem.ReciprocalLattice;             // ReciprocalLattice, GetReciprocalLattice
import qchem.Mesh;                          // qcMesh::MeshParams (the fit factories' argument)
import qchem.Types;                         // dcmplx, ivec3_t, rvec3_t
import qchem.BasisSet.Orbital_DFT_IBS;      // Orbital_DFT_IBS<dcmplx> (the PW block the accepted-lineage leaves sit on)
import qchem.Structure.MeshFactory;   // MakeMesh: the geometry's mesh, by overload on its concrete type (V-MESH-FACTORY step 4)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;
using namespace qchem::ChargeDensity;
using namespace qchem::DensityMixing;

namespace
{
// A simple-cubic cell (a) -> reciprocal lattice; |G(dm)| = 2*pi*|dm|/a.
ReciprocalLattice Recip(double a) { UnitCell cell(a); return ReciprocalLattice(cell.MakeReciprocal()); }
}

// G=0 MIXES fully (f_K=1) -- NOT frozen.  The total charge N is carried explicitly (the diagonalization conserves
// it), so the mix leaves GetTotalCharge unchanged even though rho-tilde(0) itself evolves.
//! How many ρ̃ channels the factory's G-space mixer carries (0: not a G-space mixer).  Tests may cast to a concrete.
static size_t PerChannel(const tDensityMixer<dcmplx>* m)
{
    const auto* g=dynamic_cast<const GSpaceMixer*>(m);
    return g ? g->NumChannels() : 0;
}

TEST(KerkerMix, GZeroMixesFullyChargeCarriedExplicitly)
{
    const double a=10.0, N=8.0, alpha=0.7;
    ΔG_Map in, out;
    in [ivec3_t(0,0,0)] = dcmplx(0.5, 0.0);   // a fit-projection G=0 (NOT N/Omega -- shape-dependent)
    out[ivec3_t(0,0,0)] = dcmplx(0.9, 0.0);   // a DIFFERENT G=0 from the fresh density
    const ΔG_Map mix = KerkerStep(in, out, alpha, /*G0*/1.0, Recip(a)).mix;
    // G=0 mixes fully: rho~_mix(0) = 0.5 + 0.7*(0.9-0.5) = 0.78 (would be frozen at 0.5 under PW Kerker).
    EXPECT_NEAR(std::real(dcmplx(mix.at(ivec3_t(0,0,0)))), 0.5 + alpha*(0.9-0.5), 1e-12);
    // The charge is carried by the PRESENTATION, explicitly -- not by rho~(0), which evolved above.
    FourierMixCD presented(mix, Recip(a), N);
    EXPECT_NEAR(presented.GetTotalCharge(), N, 1e-12);
}

// THE BATCHED SAMPLER IS THE SAME SERIES (OpenWork §4, the rho-tilde sampler): the mesh-wide operator() is a type-2
// NUFFT, the single-point operator() the direct G-sum.  A TRICLINIC cell (the fractional-coordinate mapping is the
// part a cubic cell cannot test), a ball of G with NO conjugate symmetry (a mixer that broke it must still be sampled
// exactly) and a ReScale, at points outside the home cell.  Against ||c||_1, the norm the NUFFT width is stated against.
TEST(KerkerMix, BatchedSamplerEqualsTheDirectSeries)
{
    UnitCell cell(7.3, 8.1, 9.4, 81.0, 97.0, 112.0);
    const ReciprocalLattice recip(cell.MakeReciprocal());
    ΔG_Map rho;
    double l1=0.0;
    for (int x=-6; x<=6; x++) for (int y=-6; y<=6; y++) for (int z=-6; z<=6; z++)
        if (x*x+y*y+z*z<=36)
        {
            // NO symmetry between c(k) and c(-k) on purpose: a series with c(-k) = -conj(c(k)) is purely IMAGINARY, and its real part -- what
            // a sampler returns -- is identically zero (this test's first series was, and passed vacuously).
            const dcmplx c((std::cos(1.3*x+0.7*y-0.4*z)+0.4*std::sin(0.9*x-1.1*y+0.3*z))/(1.0+x*x+y*y+z*z),
                           (std::sin(0.9*x-1.1*y+0.3*z)+0.2*std::cos(1.3*x+0.7*y-0.4*z))/(2.0+x*x+y*y+z*z));
            rho[ivec3_t(x,y,z)]=c; l1+=std::abs(c);
        }
    FourierMixCD cd(rho, recip, 3.0);
    cd.ReScale(1.7);
    rvec3vec_t r(64);
    for (size_t p=0; p<r.size(); p++) r[p]=rvec3_t(-11.0+0.73*p, 4.0-0.41*p, 0.29*p*p/16.0-6.0);
    const rvec_t batched=cd(r);
    for (size_t p=0; p<r.size(); p++) EXPECT_NEAR(batched[p], cd(r[p]), 1.7e-13*l1) << "point " << p;
    // ...and ON A POINT SET the set chooses: the cell's uniform raster answers with the exact inverse FFT (round-off).
    const qcMesh::Mesh raster=MakeMesh(cell, {.nUniform=8, .cellKind=qcMesh::UnitCellKind::Uniform});
    const rvec_t onRaster=cd(raster);
    for (size_t p=0; p<raster.size(); p+=5) EXPECT_NEAR(onRaster[p], cd(raster.Points()[p]), 1.7e-14*l1) << "raster point " << p;
}

// THE PERIODIC DENSITIES DIFFERENTIATE (V-SCALARFUNCTION-GRADIENT, user ruling 2026-12-09: "H1: densities all differentiate"): each
// density's Gradient(r) is the central difference of its own values.  Until this ruling FourierMixCD and PeriodicIrrepCD THREW.
// Step h = 1e-5: truncation h^2/6 |d^3 rho| and roundoff eps |rho| / h both sit far below the 1e-6 relative gate; the largest derivative
// probed must be 0.01 or more, so a dropped factor or sign would show.
namespace
{
template <class F> double CheckGradientIsFD(const F& f, const rvec3vec_t& pts, const std::string& who)
{
    const double h=1e-5;
    double largest=0.0;
    for (const rvec3_t& r : pts)
    {
        const rvec3_t g=f.Gradient(r);
        for (int k=0;k<3;k++)
        {
            rvec3_t p=r, m=r; (k==0 ? p.x : k==1 ? p.y : p.z)+=h; (k==0 ? m.x : k==1 ? m.y : m.z)-=h;
            const double fd=(f(p)-f(m))/(2*h), an=(k==0 ? g.x : k==1 ? g.y : g.z);
            EXPECT_NEAR(an, fd, 1e-6*std::max(1.0,std::fabs(fd))) << who << ": axis " << k << " at " << r;
            largest=qchem::NanMax(largest, std::fabs(fd));
        }
    }
    return largest;
}
}

// FourierMixCD: grad rho = Sum iG c e^{iG.r}, on the triclinic cell and the asymmetric ball of BatchedSamplerEqualsTheDirectSeries, rescaled.
TEST(KerkerMix, AFourierDensitysGradientIsTheFiniteDifferenceOfItsValues)
{
    UnitCell cell(7.3, 8.1, 9.4, 81.0, 97.0, 112.0);
    const ReciprocalLattice recip(cell.MakeReciprocal());
    ΔG_Map rho;
    for (int x=-4; x<=4; x++) for (int y=-4; y<=4; y++) for (int z=-4; z<=4; z++)
        if (x*x+y*y+z*z<=16)
            rho[ivec3_t(x,y,z)]=dcmplx((std::cos(1.3*x+0.7*y-0.4*z)+0.4*std::sin(0.9*x-1.1*y+0.3*z))/(1.0+x*x+y*y+z*z),
                                       (std::sin(0.9*x-1.1*y+0.3*z)+0.2*std::cos(1.3*x+0.7*y-0.4*z))/(2.0+x*x+y*y+z*z));
    FourierMixCD cd(rho, recip, 3.0);
    cd.ReScale(1.7);
    rvec3vec_t pts(12);
    for (size_t p=0; p<pts.size(); p++) pts[p]=rvec3_t(-11.0+1.73*p, 4.0-0.91*p, 0.29*p*p/4.0-6.0);
    EXPECT_GT(CheckGradientIsFD(cd, pts, "FourierMixCD"), 0.01) << "the derivatives probed are not trivially small";
}

// PeriodicIrrepCD: grad rho = Re[grad phi^T D conj(phi) + phi^T D conj(grad phi)], on a plane-wave Bloch block (genuinely complex
// functions) with a full Hermitian D (complex off-diagonals, so a dropped conj would show), at points inside and outside the home cell.
TEST(KerkerMix, APeriodicBlockDensitysGradientIsTheFiniteDifferenceOfItsValues)
{
    namespace L3 = ::qchem::BasisSet::Lattice;
    UnitCell   cell(6.0);
    cell.AddAtom(14, rvec3_t(0,0,0));
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    std::unique_ptr<BasisSet::Complex_BS> bs(L3::Factory(L3::Type::PW, lat, 2.0, std::make_shared<qcMesh::RasterGridRegistry>()));
    const auto* ftbs = dynamic_cast<const BasisSet::Orbital_DFT_IBS<dcmplx>*>((*bs)[0]);
    ASSERT_TRUE(ftbs);
    const size_t n=ftbs->GetNumFunctions();
    ASSERT_GT(n, 3u);
    hmat_t<dcmplx> D(n);
    for (size_t i=0; i<n; i++) for (size_t j=0; j<=i; j++)
    {
        const double v=std::sin(0.3+1.3*i+0.7*j)/(1.0+0.1*(i+j));
        D(i,j)= i==j ? dcmplx(v) : dcmplx(v, std::cos(0.3+0.9*i-0.4*j)/(1.0+0.1*(i+j)));
    }
    const PeriodicIrrepCD<dcmplx> cd(std::move(D), ftbs, ReadOnly<hmat_t<dcmplx>>(ftbs->MakeOverlap()), Irrep());
    rvec3vec_t pts(10);
    for (size_t p=0; p<pts.size(); p++) pts[p]=rvec3_t(-4.0+1.37*p, 2.5-0.83*p, 0.21*p*p-3.0);
    EXPECT_GT(CheckGradientIsFD(cd, pts, "PeriodicIrrepCD<dcmplx> (PW block)"), 0.01) << "the derivatives probed are not trivially small";
}

// The interior factor: mix = in + alpha*f_K*(out-in), f_K=|G|^2/(|G|^2+G0^2).  Low-G damped, high-G ~full.
TEST(KerkerMix, DampsLowGPassesHighG)
{
    const double a=10.0, alpha=1.0, G0=1.0;
    const double gLow  = 2.0*M_PI*1.0/a;    // |G(1,0,0)| ~ 0.628
    const double gHigh = 2.0*M_PI*8.0/a;    // |G(8,0,0)| ~ 5.03
    const double fLow  = gLow*gLow/(gLow*gLow+G0*G0);    // ~0.283
    const double fHigh = gHigh*gHigh/(gHigh*gHigh+G0*G0);// ~0.962
    ASSERT_LT(fLow, 0.4);
    ASSERT_GT(fHigh, 0.9);

    ΔG_Map in, out;
    in [ivec3_t(1,0,0)] = dcmplx(0.0,0.0);       out[ivec3_t(1,0,0)] = dcmplx(1.0,0.0);   // update = +1
    in [ivec3_t(8,0,0)] = dcmplx(0.0,0.0);       out[ivec3_t(8,0,0)] = dcmplx(1.0,0.0);   // update = +1

    const ΔG_Map mix = KerkerStep(in, out, alpha, G0, Recip(a)).mix;
    // mix = 0 + 1.0*f_K*(1-0) = f_K.  Low-G strongly damped, high-G nearly full.
    EXPECT_NEAR(std::real(dcmplx(mix.at(ivec3_t(1,0,0)))), fLow,  1e-9);
    EXPECT_NEAR(std::real(dcmplx(mix.at(ivec3_t(8,0,0)))), fHigh, 1e-9);
    EXPECT_LT(std::real(dcmplx(mix.at(ivec3_t(1,0,0)))),          // low-G update is throttled
              std::real(dcmplx(mix.at(ivec3_t(8,0,0)))));         // vs the high-G one
}

// G0 -> 0 recovers plain linear mixing (f_K -> 1 for every G): mix = in + alpha*(out-in).
TEST(KerkerMix, G0ZeroIsLinearMixing)
{
    const double a=10.0, alpha=0.5;
    ΔG_Map in, out;
    in [ivec3_t(2,0,0)] = dcmplx(1.0,0.0);       out[ivec3_t(2,0,0)] = dcmplx(3.0,0.0);
    const ΔG_Map mix = KerkerStep(in, out, alpha, /*G0*/0.0, Recip(a)).mix;
    EXPECT_NEAR(std::real(dcmplx(mix.at(ivec3_t(2,0,0)))), 1.0 + alpha*(3.0-1.0), 1e-12); // 2.0
}

//---------------------------------------------------------------------------------------
//  THE MIXER'S LINEAGE CONTRACT (R2.5's remainder, 2026-09-09; generalized by V1.37).
//
//  `MixIn`/`GetChangeFrom` are BINARY operations on a hierarchy: both operands must be the same
//  representation before the algebra means anything, and no single-dispatch signature can say so.  A
//  composite density handed a lone leaf used to print to `cerr` and call `exit(-1)` (the polarized
//  container) or plain assert (the composite) — the first kills the pybind GUI and the test runner
//  outright, the second is compiled out under NDEBUG, which is where every production run lives.  It now
//  THROWS, and this pins that.  V1.37: a POLARIZED density is a composite over Up AND Down blocks, so the
//  same guard also refuses a partner with a different block set (the other imposed spin subgroup).
TEST(MixerLineage, CompositeRefusesALeafPartner)
{
    Irrep up; up.ms=Spin::Up;
    Irrep dn; dn.ms=Spin::Down;
    tBlocked_CD<double> pol;                    // a polarized density: one Up block, one Down block
    pol.Insert(std::make_unique<FiniteIrrepCD>(), up);
    pol.Insert(std::make_unique<FiniteIrrepCD>(), dn);
    FiniteIrrepCD plain;                          // mixable, but NOT a composite

    EXPECT_THROW(pol.MixIn(plain, 0.5),   std::runtime_error);
    EXPECT_THROW(pol.GetChangeFrom(plain), std::runtime_error);

    // ...nor a composite built under the OTHER imposed spin subgroup (one Spin::None block)...
    tBlocked_CD<double> unpol;
    unpol.Insert(std::make_unique<FiniteIrrepCD>(), Irrep());
    EXPECT_THROW(pol.GetChangeFrom(unpol), std::runtime_error);

    // ...and the same-lineage call is accepted, so the guard is not simply refusing everything.  An accepted call
    // REACHES the leaves, so they need a real basis (a default leaf has none: its GetChangeFrom dereferences a null
    // basis, which the live assert does under -DQCHEM_RELCHECKED=ON) -- the cheapest is a PW block, hence dcmplx.
    namespace L3 = ::qchem::BasisSet::Lattice;
    UnitCell   cell(10.0);
    cell.AddAtom(14, rvec3_t(0,0,0));
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    std::unique_ptr<BasisSet::Complex_BS> bs(L3::Factory(L3::Type::PW, lat, 2.0, std::make_shared<qcMesh::RasterGridRegistry>()));
    const auto* ftbs = dynamic_cast<const BasisSet::Orbital_DFT_IBS<dcmplx>*>((*bs)[0]);
    ASSERT_TRUE(ftbs);
    const size_t n=ftbs->GetNumFunctions();
    auto block=[&](const Irrep& q) {return std::make_unique<PeriodicIrrepCD<dcmplx>>(hmat_t<dcmplx>(n), ftbs, ReadOnly<hmat_t<dcmplx>>(ftbs->MakeOverlap()), q);};
    tBlocked_CD<dcmplx> polK, other;
    polK .Insert(block(up), up); polK .Insert(block(dn), dn);
    other.Insert(block(up), up); other.Insert(block(dn), dn);
    EXPECT_NO_THROW(polK.GetChangeFrom(other));
}

// THE CP2K Δρ MEASURE KEEPS A NaN (D-NAN-SWALLOW-PROD): GetMaxChangeFrom is the SCF gate under Measure::MaxΔD, and std::max dropped a NaN
// element (the block read Δρ = 0) and a NaN block (the composite read the other blocks), so a NaN iterate read as converged.  The NaN sits in
// the SECOND block's off-diagonal, behind a finite change in the first: both levels of the max must keep it.
TEST(CompositeChannels, TheMaxDensityChangeKeepsANaNElementAndANaNBlock)
{
    Irrep up; up.ms=Spin::Up;
    Irrep dn; dn.ms=Spin::Down;
    namespace L3 = ::qchem::BasisSet::Lattice;
    UnitCell   cell(10.0);
    cell.AddAtom(14, rvec3_t(0,0,0));
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    std::unique_ptr<BasisSet::Complex_BS> bs(L3::Factory(L3::Type::PW, lat, 2.0, std::make_shared<qcMesh::RasterGridRegistry>()));
    const auto* ftbs = dynamic_cast<const BasisSet::Orbital_DFT_IBS<dcmplx>*>((*bs)[0]);
    ASSERT_TRUE(ftbs);
    const size_t n=ftbs->GetNumFunctions();
    ASSERT_GE(n, 2u);
    auto block=[&](const Irrep& q, hmat_t<dcmplx> D) {return std::make_unique<PeriodicIrrepCD<dcmplx>>(std::move(D), ftbs, ReadOnly<hmat_t<dcmplx>>(ftbs->MakeOverlap()), q);};
    hmat_t<dcmplx> zero(n), moved(n), poisoned(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) { zero(i,j)=0.0; moved(i,j)=0.0; poisoned(i,j)=0.0; }
    moved(0,0)=1e-3;
    poisoned(0,1)=dcmplx(std::numeric_limits<double>::quiet_NaN(), 0.0);
    tBlocked_CD<dcmplx> now, before;
    now   .Insert(block(up, moved), up); now   .Insert(block(dn, poisoned), dn);
    before.Insert(block(up, zero),  up); before.Insert(block(dn, zero),     dn);
    EXPECT_TRUE(std::isnan(now.GetMaxChangeFrom(before))) << "a NaN density change must FAIL the MaxΔD gate, never read as 1e-3";
    tBlocked_CD<dcmplx> clean;
    clean.Insert(block(up, moved), up); clean.Insert(block(dn, zero), dn);
    EXPECT_EQ(clean.GetMaxChangeFrom(before), 1e-3) << "the control: a finite change reads as itself";
}

// THE CHANNEL VIEWS (V1.37): a polarized composite answers its Up/Down blocks as composite views that share
// the parent's blocks (same serials, same total when summed); a spin-agnostic composite answers null.
TEST(CompositeChannels, ViewsFilterByIrrepSpin)
{
    Irrep up; up.ms=Spin::Up;
    Irrep dn; dn.ms=Spin::Down;
    tBlocked_CD<double> pol;
    pol.Insert(std::make_unique<FiniteIrrepCD>(), up);
    pol.Insert(std::make_unique<FiniteIrrepCD>(), dn);
    const auto* cu=pol.GetChannel(Spin::Up);
    const auto* cd=pol.GetChannel(Spin::Down);
    ASSERT_TRUE(cu && cd);
    EXPECT_NE(cu, cd);
    EXPECT_EQ(cu->Version(), pol.Version()) << "the Up view shares the total's first block, hence its serial";
    EXPECT_NE(cd->Version(), pol.Version());
    EXPECT_TRUE(dynamic_cast<const rDM_CD*>(cu)) << "a channel view carries the matrix face";
    const auto* cuSR=dynamic_cast<const SpinResolved_CD*>(cu);
    ASSERT_TRUE(cuSR);
    EXPECT_EQ(cuSR->GetChannel(Spin::Up), cu) << "a single-spin composite IS its channel";

    tBlocked_CD<double> unpol;
    unpol.Insert(std::make_unique<FiniteIrrepCD>(), Irrep());
    EXPECT_EQ(unpol.GetChannel(Spin::Up),   nullptr) << "imposed SU(2): no Up channel to hand out";
    EXPECT_EQ(unpol.GetChannel(Spin::Down), nullptr);
    EXPECT_EQ(unpol.GetTotalSpin(), 0.0);
}

//---------------------------------------------------------------------------------------
//  THE POLARIZED ρ̃ MIXER IS A FACTORY PROPERTY (doc/TestSuitePlan.md §7, 2026-09-15).
//
//  The MnO AFM-II collapse (2026-08-07): a ρ̃ mixer carried ONE FourierMixCD -- the ↑+↓ total -- and
//  drove every Fock from it, so the spin-native XC engine found no channels, took its ρ↑=ρ↓=ρ/2 branch,
//  and a polarized run was silently unpolarized from iteration 1.  The cure is in the factory: handed a
//  seed that RESOLVES spin, it builds one field PER CHANNEL (GSpaceMixer's ChannelBasis) and the density it
//  presents to the Fock carries the channels.  That is what these tests pin -- on a plane-wave Mn box with
//  the library's Hund pair, no SCF, no pseudopotential, no Hamiltonian.  They replace
//  GPW_SCF.PolarizedRunKeepsItsSpin (12 Mn-sextet SCF iterations on a Becke mesh, 217 s, 27% of the whole
//  suite) which asked the same question through an energy.
//
//  The negative control -- KerkerParams::spinBlind, the test-only argument that re-creates the collapse on
//  demand -- is pinned too, so the valve itself cannot rot silently.
//---------------------------------------------------------------------------------------
namespace
{
//! One Mn atom (Z=25: the library carries its 4s²3d⁵ Hund pair, 2S=5) in a 10-bohr cubic box on the
//! cheapest plane-wave basis: enough to build a spin-resolved SAD seed and a ρ̃ mixer, and nothing more.
struct MnBox
{
    UnitCell cell{10.0};
    Lattice_3D lat;
    std::shared_ptr<const Structure> st;
    std::unique_ptr<BasisSet::Complex_BS> bs;
    std::shared_ptr<const BasisSet::cFIT_CD_ABS> fitCD;   //!< the seed's density-fit basis
    std::shared_ptr<const BasisSet::cFIT_SF_ABS> fitSF;   //!< the ρ̃ readers' face: the density fit's own (V-MIXER-GBALL)
    const qchem::ChargeDensity::SeedKey key{"LDA", {{25,7}}};   //!< the library holds Mn q7 AND q15: name the variant
    MnBox() : lat((cell.AddAtom(25, rvec3_t(0.5,0.5,0.5)), cell), ivec3_t(1,1,1))
            , st(lat.GetStructure())
            , bs(BasisSet::Lattice::Factory(BasisSet::Lattice::Type::PW, lat, /*Ecut*/4.0, std::make_shared<qcMesh::RasterGridRegistry>()))
            , fitCD(qchem::BasisSet::RequireDFT(&*bs, "test").CreateCDFitBasisSet (st.get(), {}))
            , fitSF(BasisSet::ProjectionFaceOf(fitCD))
    {}
};

//! Scoped environment variable: set on construction, removed on destruction, whatever the test does.
struct ScopedEnv
{
    const char* name;
    ScopedEnv(const char* n, const char* v) : name(n) { setenv(n, v, 1); }
    ~ScopedEnv() { unsetenv(name); }
};
// The CHANNEL BASIS a test contracts is a stated KerkerParams::mixRhoM: (up,dn) = false, (rho,m) = true.  Since N3's promotion
// (2026-09-20) the default is (rho,m), and the per-channel-leaf contracts below are (up,dn) statements.

//! A channel density's ρ̃ on \a fit, through the one projection face (V-ONE-OF-N 3c; it was a FourierDensity cast).
ΔG_Map RhoTildeOf(const BasisSet::Complex_BS& bs, const ρ* cd, const BasisSet::cFIT_SF_ABS& fit)
{
    if (!cd) throw std::runtime_error("test: no channel density");
    std::shared_ptr<const BasisSet::cFIT_SF_ABS> view(&fit, [](const BasisSet::cFIT_SF_ABS*){});   // non-owning: the box owns the basis
    return cd->Project(*BasisSet::MakeGSpaceDensityProjector(qchem::BasisSet::RequireDFT(&bs, "test"), view)).GMap();
}
//! Two ρ̃ maps agree entry for entry (same G set, same coefficients to \a tol).
void ExpectSameMap(const ΔG_Map& a, const ΔG_Map& b, double tol, const char* what)
{
    ASSERT_EQ(a.size(), b.size()) << what;
    for (const auto& [g,v] : a)
    {
        auto it=b.find(g);
        ASSERT_NE(it, b.end()) << what << ": G=("<<g.x<<","<<g.y<<","<<g.z<<") missing";
        EXPECT_NEAR(std::abs(dcmplx(v)-dcmplx(it->second)), 0.0, tol) << what;
    }
}

//! A polarized WORKING density for the mixer to read: two FourierMixCD channels and nothing else.  The
//! mixer reaches the channels through the face (ChannelOf) and each channel's ρ̃ through Project,
//! which is all a Mix step touches; the binary lineage operations are never called and say so.
class TwoChannelWorking : public virtual tMixableDensity<dcmplx>, public virtual SpinResolved_CD
{
public:
    TwoChannelWorking(ΔG_Map up, ΔG_Map dn, const ReciprocalLattice& recip, double qUp, double qDn)
        : itsUp(std::move(up), recip, qUp), itsDn(std::move(dn), recip, qDn), itsVersion(NextDensityVersion()) {}
    const ρ* GetChannel(const Spin& s) const override
    {
        if (s==Spin::Up)   return &itsUp;
        if (s==Spin::Down) return &itsDn;
        return this;
    }
    double  operator()(const rvec3_t& r) const override { return itsUp(r)+itsDn(r); }
    rvec3_t Gradient  (const rvec3_t& r) const override { return itsUp.Gradient(r)+itsDn.Gradient(r); }
    double  GetTotalCharge() const override { return itsUp.GetTotalCharge()+itsDn.GetTotalCharge(); }
    size_t  Version() const override { return itsVersion; }
    void    ReScale(double) override { throw std::logic_error("TwoChannelWorking: not a mixable target"); }
    void    Axpy(double, const tMixableDensity<dcmplx>&) override { throw std::logic_error("TwoChannelWorking: the G-space mixers never Axpy"); }
    std::unique_ptr<tMixableDensity<dcmplx>> MakeCopy() const override { throw std::logic_error("TwoChannelWorking: the G-space mixers never copy D"); }
    double  Dot(const tMixableDensity<dcmplx>&) const override { throw std::logic_error("TwoChannelWorking: the G-space mixers never Dot"); }
    double  GetChangeFrom(const tMixableDensity<dcmplx>&) const override { throw std::logic_error("TwoChannelWorking: the G-space mixers never GetChangeFrom"); }
    double  GetMaxChangeFrom(const tMixableDensity<dcmplx>&) const override { throw std::logic_error("TwoChannelWorking: the G-space mixers never GetMaxChangeFrom"); }
private:
    FourierMixCD itsUp, itsDn;
    size_t itsVersion;
};
} // anonymous

// A seed that RESOLVES SPIN gets a mixer that resolves spin: the factory composes one Kerker leaf per
// channel, and the density it presents to the very first Fock (iteration 0, before any Mix) carries the
// seed's channels -- same ρ̃ per channel, same charges, so the S=5/2 moment reaches v_xc intact.
TEST(KerkerMix, PolarizedSeedComposesPerChannel)
{
    MnBox box;
    PolarizedSeedCD seed(box.fitCD, box.lat.GetUnitCell(), box.key);
    ASSERT_GT(seed.GetTotalSpin(), 4.0) << "the instrument itself: the Mn Hund pair must carry its 2S=5";

    auto mixer=KerkerMixerFactory(KerkerParams{.relax=0.5, .G0=1.0, .mixRhoM=false}, box.bs.get(), box.lat.GetUnitCell(), &seed);
    ASSERT_EQ(PerChannel(mixer.get()), 2u)
        << "a polarized seed must compose the per-channel mixer, never a single-map one";

    tBlocked_CD<dcmplx> untouched;             // iteration 0: FockDensity runs before any Mix and reads nothing
    const ρ* fock=mixer->FockDensity(untouched);
    ASSERT_NE(fock, nullptr);
    const ρ* up=ChannelOf(fock, Spin::Up);
    const ρ* dn=ChannelOf(fock, Spin::Down);
    ASSERT_TRUE(up && dn) << "the Fock density must answer its spin channels -- this is the collapse";
    EXPECT_NEAR(fock->GetTotalCharge(), seed.GetTotalCharge(), 1e-12);
    EXPECT_NEAR(up->GetTotalCharge()-dn->GetTotalCharge(), seed.GetTotalSpin(), 1e-12)
        << "the presented moment is the seed's moment";
    ExpectSameMap(RhoTildeOf(*box.bs, up, *box.fitSF),
                  RhoTildeOf(*box.bs, ChannelOf(&seed, Spin::Up), *box.fitSF), 1e-12, "up channel at iteration 0");
    ExpectSameMap(RhoTildeOf(*box.bs, dn, *box.fitSF),
                  RhoTildeOf(*box.bs, ChannelOf(&seed, Spin::Down), *box.fitSF), 1e-12, "down channel at iteration 0");
}

// THE MIXER'S G-SPACE IS THE DENSITY'S (OOD V-MIXER-GBALL, 2026-12-06): the factory reads ρ̃ on the run's DENSITY fit (the Hartree
// ball), not on the Vxc fit it borrowed until that date.  The presented channels at iteration 0 are the seed's channels projected on the
// density fit, entry for entry.  And on this lineage the two balls are ONE ball (both 4 Ecut), bit for bit: the move changed no number.
TEST(KerkerMix, TheMixersGSpaceIsTheDensityFits)
{
    MnBox box;
    PolarizedSeedCD seed(box.fitCD, box.lat.GetUnitCell(), box.key);
    auto mixer=KerkerMixerFactory(KerkerParams{.relax=0.5, .G0=1.0, .mixRhoM=false}, box.bs.get(), box.lat.GetUnitCell(), &seed);
    tBlocked_CD<dcmplx> untouched;
    const ρ* fock=mixer->FockDensity(untouched);
    ASSERT_NE(fock, nullptr);
    const auto rhoFace=BasisSet::ProjectionFaceOf(box.fitCD);
    for (Spin s : {Spin::Up, Spin::Down})
        ExpectSameMap(RhoTildeOf(*box.bs, ChannelOf(fock, s), *rhoFace), RhoTildeOf(*box.bs, ChannelOf(&seed, s), *rhoFace), 1e-12,
                      "a presented channel is the seed's on the density fit");
    const std::shared_ptr<const BasisSet::cFIT_SF_ABS> vxcFit(qchem::BasisSet::RequireDFT(&*box.bs, "test").CreateVxcFitBasisSet(box.st.get(), BasisSet::VxcFit::Auto, {}));
    ExpectSameMap(RhoTildeOf(*box.bs, ChannelOf(&seed, Spin::Up), *rhoFace), RhoTildeOf(*box.bs, ChannelOf(&seed, Spin::Up), *vxcFit), 0.0,
                  "on plane-wave orbitals the density fit and the old Vxc-fit borrow are one ball");
}

// The step itself mixes EACH channel against its OWN output: a fresh density whose channels moved the
// G=0 coefficient by ±Δ (total unchanged, moment shifted by 2Δ) comes back with each channel moved by
// α·Δ (G=0 passes the Kerker filter at f=1), so the moment follows at α and the total stays put.  A
// spin-blind step would move the total's G=0 by nothing and the channels not at all.
TEST(KerkerMix, PolarizedStepMovesEachChannelAtAlpha)
{
    MnBox box;
    PolarizedSeedCD seed(box.fitCD, box.lat.GetUnitCell(), box.key);
    const double alpha=0.5, delta=0.4;
    auto mixer=KerkerMixerFactory(KerkerParams{.relax=alpha, .G0=1.0, .mixRhoM=false}, box.bs.get(), box.lat.GetUnitCell(), &seed);
    ASSERT_EQ(PerChannel(mixer.get()), 2u);

    const ΔG_Map up0=RhoTildeOf(*box.bs, ChannelOf(&seed, Spin::Up  ), *box.fitSF);
    const ΔG_Map dn0=RhoTildeOf(*box.bs, ChannelOf(&seed, Spin::Down), *box.fitSF);
    const ivec3_t G0(0,0,0);
    ASSERT_TRUE(up0.count(G0) && dn0.count(G0));
    ΔG_Map upOut=up0, dnOut=dn0;
    upOut[G0]=dcmplx(upOut[G0])+delta;
    dnOut[G0]=dcmplx(dnOut[G0])-delta;
    const double qUp=ChannelOf(&seed, Spin::Up)->GetTotalCharge(), qDn=ChannelOf(&seed, Spin::Down)->GetTotalCharge();
    TwoChannelWorking out(upOut, dnOut, ReciprocalLattice(box.lat.GetUnitCell().MakeReciprocal()), qUp, qDn);

    const double resid=mixer->Mix(out, out);
    EXPECT_NEAR(resid, delta, 1e-12) << "the residual is the worse channel's ‖ρ̃_out−ρ̃_in‖∞";

    const ρ* fock=mixer->FockDensity(out);
    const ΔG_Map upMix=RhoTildeOf(*box.bs, ChannelOf(fock, Spin::Up  ), *box.fitSF);
    const ΔG_Map dnMix=RhoTildeOf(*box.bs, ChannelOf(fock, Spin::Down), *box.fitSF);
    EXPECT_NEAR(std::real(dcmplx(upMix.at(G0))), std::real(dcmplx(up0.at(G0)))+alpha*delta, 1e-12);
    EXPECT_NEAR(std::real(dcmplx(dnMix.at(G0))), std::real(dcmplx(dn0.at(G0)))-alpha*delta, 1e-12);
    EXPECT_NEAR(std::real(dcmplx(upMix.at(G0))+dcmplx(dnMix.at(G0))),
                std::real(dcmplx(up0.at(G0))+dcmplx(dn0.at(G0))), 1e-12) << "the total's G=0 is untouched";
    // The other G's saw no update, so they stay exactly where the seed put them.
    for (const auto& [g,v] : up0) if (g!=G0) EXPECT_NEAR(std::abs(dcmplx(upMix.at(g))-dcmplx(v)), 0.0, 1e-12);
    for (const auto& [g,v] : dn0) if (g!=G0) EXPECT_NEAR(std::abs(dcmplx(dnMix.at(g))-dcmplx(v)), 0.0, 1e-12);
}

// THE PROMOTED DEFAULT (N3, 2026-09-20): in the (rho,m) basis the same +-Delta step is a pure MOMENT move --
// rho's G=0 is untouched, m's G=0 moved by 2*Delta -- so the residual is the m channel's 2*Delta (not the worse
// spin channel's Delta), m follows LINEARLY at alpha (no Kerker on m: there is no 4pi/G^2 to justify damping
// the magnetisation), and each spin channel, rebuilt from (rho,m), lands at the same +-alpha*Delta as (up,dn)
// would put it: at G=0 the Kerker filter is 1, so the two bases agree there and differ only where the filter
// bites -- which is the whole point of the basis.
TEST(KerkerMix, PolarizedStepInRhoMBasisMovesTheMomentLinearly)
{
    MnBox box;
    PolarizedSeedCD seed(box.fitCD, box.lat.GetUnitCell(), box.key);
    const double alpha=0.5, delta=0.4;
    auto mixer=KerkerMixerFactory(KerkerParams{.relax=alpha, .G0=1.0, .mixRhoM=true}, box.bs.get(), box.lat.GetUnitCell(), &seed);
    ASSERT_EQ(PerChannel(mixer.get()), 2u);

    const ΔG_Map up0=RhoTildeOf(*box.bs, ChannelOf(&seed, Spin::Up  ), *box.fitSF);
    const ΔG_Map dn0=RhoTildeOf(*box.bs, ChannelOf(&seed, Spin::Down), *box.fitSF);
    const ivec3_t G0(0,0,0);
    ΔG_Map upOut=up0, dnOut=dn0;
    upOut[G0]=dcmplx(upOut[G0])+delta;
    dnOut[G0]=dcmplx(dnOut[G0])-delta;
    const double qUp=ChannelOf(&seed, Spin::Up)->GetTotalCharge(), qDn=ChannelOf(&seed, Spin::Down)->GetTotalCharge();
    TwoChannelWorking out(upOut, dnOut, ReciprocalLattice(box.lat.GetUnitCell().MakeReciprocal()), qUp, qDn);

    const double resid=mixer->Mix(out, out);
    EXPECT_NEAR(resid, 2*delta, 1e-12) << "the residual is the m channel's: the whole step was a moment move";

    const ρ* fock=mixer->FockDensity(out);
    const ΔG_Map upMix=RhoTildeOf(*box.bs, ChannelOf(fock, Spin::Up  ), *box.fitSF);
    const ΔG_Map dnMix=RhoTildeOf(*box.bs, ChannelOf(fock, Spin::Down), *box.fitSF);
    EXPECT_NEAR(std::real(dcmplx(upMix.at(G0))), std::real(dcmplx(up0.at(G0)))+alpha*delta, 1e-12) << "m at alpha, rebuilt into up";
    EXPECT_NEAR(std::real(dcmplx(dnMix.at(G0))), std::real(dcmplx(dn0.at(G0)))-alpha*delta, 1e-12) << "m at alpha, rebuilt into down";
    EXPECT_NEAR(std::real(dcmplx(upMix.at(G0))+dcmplx(dnMix.at(G0))),
                std::real(dcmplx(up0.at(G0))+dcmplx(dn0.at(G0))), 1e-12) << "rho's G=0 is untouched";
    for (const auto& [g,v] : up0) if (g!=G0) EXPECT_NEAR(std::abs(dcmplx(upMix.at(g))-dcmplx(v)), 0.0, 1e-12);
    for (const auto& [g,v] : dn0) if (g!=G0) EXPECT_NEAR(std::abs(dcmplx(dnMix.at(g))-dcmplx(v)), 0.0, 1e-12);
}

// THE NEGATIVE CONTROL.  spinBlind forces the single-map path on a polarized seed: the factory hands back
// a leaf, and the density it presents answers NO spin channels -- exactly the state the XC engine's ρ/2
// branch was written for.  Pinned so the A/B instrument keeps re-creating the defect it was built to show.
TEST(KerkerMix, SpinBlindValveCollapsesTheChannels)
{
    MnBox box;
    PolarizedSeedCD seed(box.fitCD, box.lat.GetUnitCell(), box.key);
    auto mixer=KerkerMixerFactory(KerkerParams{.relax=0.5, .G0=1.0, .spinBlind=true}, box.bs.get(), box.lat.GetUnitCell(), &seed);
    EXPECT_EQ(PerChannel(mixer.get()), 1u) << "the valve must select the single-map path";

    tBlocked_CD<dcmplx> untouched;
    const ρ* fock=mixer->FockDensity(untouched);
    ASSERT_NE(fock, nullptr);
    EXPECT_EQ(ChannelOf(fock, Spin::Up),   nullptr) << "spin-blind: the Fock sees a total with no channels";
    EXPECT_EQ(ChannelOf(fock, Spin::Down), nullptr);
    EXPECT_NEAR(fock->GetTotalCharge(), seed.GetTotalCharge(), 1e-12) << "...but the right total";
}

// N4 (doc/Pins.md pin 28) on the PULAY arm, in BOTH channel bases: XC is fed rho[D] + (rho_mix - rho_fit) PER SPIN, so each
// presented spin channel carries the correction mix_sigma - out_sigma against the LATEST output -- in (rho,m) formed by the
// polarized mixer from the rebuilt channels (its rho and m leaves present none).  At the fixed point (out = in) it vanishes,
// which is what makes XC see rho[D] exactly there; and with the flag off no correction is built at all.
TEST(KerkerMix, CuspDeficitIsPerSpinOnThePulayArmInEitherChannelBasis)
{
    auto corrOf=[](const BasisSet::Complex_BS& bs, const ρ* ch, const auto& fit)
    {
        auto* src=dynamic_cast<const cDM_Sourced_CD*>(ch);
        if (!src) throw std::runtime_error("test: a presented channel must carry the DM-sourced face");
        auto c=src->XCCorrection();
        return c ? RhoTildeOf(bs, c.get(), fit) : ΔG_Map{};
    };
    for (bool rhoM : {false, true})
        for (bool cusp : {true, false})
        {
            MnBox box;
            PolarizedSeedCD seed(box.fitCD, box.lat.GetUnitCell(), box.key);
            PulayParams p; p.relax=0.5; p.G0=1.0; p.cuspDeficit=cusp; p.mixRhoM=rhoM; p.depth=8; p.start=3;   // step 1 primes: plain Kerker
            auto mixer=PulayMixerFactory(p, box.bs.get(), box.lat.GetUnitCell(), &seed);
            const ΔG_Map up0=RhoTildeOf(*box.bs, ChannelOf(&seed, Spin::Up  ), *box.fitSF);
            const ΔG_Map dn0=RhoTildeOf(*box.bs, ChannelOf(&seed, Spin::Down), *box.fitSF);
            const double qUp=ChannelOf(&seed, Spin::Up)->GetTotalCharge(), qDn=ChannelOf(&seed, Spin::Down)->GetTotalCharge();
            const ivec3_t G0(0,0,0);
            ΔG_Map upOut=up0, dnOut=dn0;
            upOut[G0]=dcmplx(upOut[G0])+0.4;
            dnOut[G0]=dcmplx(dnOut[G0])-0.1;
            TwoChannelWorking out(upOut, dnOut, ReciprocalLattice(box.lat.GetUnitCell().MakeReciprocal()), qUp, qDn);
            (void)mixer->Mix(out, out);
            const ρ* fock=mixer->FockDensity(out);
            const std::string tag=std::string(rhoM ? "(rho,m)" : "(up,dn)")+(cusp ? " cusp" : " no cusp");
            for (Spin s : {Spin::Up, Spin::Down})
            {
                const ρ* ch=ChannelOf(fock, s);
                const ΔG_Map corr=corrOf(*box.bs, ch, *box.fitSF);
                if (!cusp) { EXPECT_TRUE(corr.empty()) << tag << ": the correction must not even be formed"; continue; }
                const ΔG_Map mix=RhoTildeOf(*box.bs, ch, *box.fitSF);
                const ΔG_Map& o=(s==Spin::Up) ? upOut : dnOut;
                ΔG_Map expect=mix;
                for (const auto& [g,v] : o) expect[g]=dcmplx(expect[g])-dcmplx(v);
                ExpectSameMap(corr, expect, 1e-12, (tag+": corr = mix - out").c_str());
                EXPECT_GT(std::abs(dcmplx(corr.at(G0))), 1e-3) << tag << ": a real step leaves a real deficit";
            }
            if (!cusp) continue;
            // THE FIXED POINT: feed back exactly what the mixer presented, so out = in -- the deficit is zero.
            const ΔG_Map upIn=RhoTildeOf(*box.bs, ChannelOf(fock, Spin::Up  ), *box.fitSF);
            const ΔG_Map dnIn=RhoTildeOf(*box.bs, ChannelOf(fock, Spin::Down), *box.fitSF);
            TwoChannelWorking same(upIn, dnIn, ReciprocalLattice(box.lat.GetUnitCell().MakeReciprocal()), qUp, qDn);
            (void)mixer->Mix(same, same);
            const ρ* fock2=mixer->FockDensity(same);
            for (Spin s : {Spin::Up, Spin::Down})
                for (const auto& [g,v] : corrOf(*box.bs, ChannelOf(fock2, s), *box.fitSF))
                    EXPECT_NEAR(std::abs(dcmplx(v)), 0.0, 1e-12) << tag << ": the deficit vanishes at the fixed point";
        }
}

// THE STEP FLOOR (SCFParams::MinRelaxRo, 2026-11-02): a retraction (a step that made [F,D] worse) shrinks linear D-mixing's α by
// 0.8, never below the floor; 0 keeps the old unbounded shrink; a floor above the ceiling is a deck error, refused (not asserted).
TEST(LinearMixer, ARetractionNeverShrinksTheStepBelowTheFloor)
{
    namespace L3 = ::qchem::BasisSet::Lattice;
    UnitCell   cell(10.0);
    cell.AddAtom(14, rvec3_t(0,0,0));
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    std::unique_ptr<BasisSet::Complex_BS> bs(L3::Factory(L3::Type::PW, lat, 2.0, std::make_shared<qcMesh::RasterGridRegistry>()));
    const auto* ftbs = dynamic_cast<const BasisSet::Orbital_DFT_IBS<dcmplx>*>((*bs)[0]);
    ASSERT_TRUE(ftbs);
    const size_t n=ftbs->GetNumFunctions();
    auto density=[&]{auto c=std::make_unique<tBlocked_CD<dcmplx>>(); c->Insert(std::make_unique<PeriodicIrrepCD<dcmplx>>(hmat_t<dcmplx>(n), ftbs, ReadOnly<hmat_t<dcmplx>>(ftbs->MakeOverlap()), Irrep()), Irrep()); return c;};
    auto relaxAfterRetractions=[&](double floor, int k)
    {
        auto m=LinearMixerFactory<dcmplx>(0.5, 1.0, floor);
        auto* adapt=dynamic_cast<tAdaptiveMixer<dcmplx>*>(m.get());
        if (!adapt) throw std::logic_error("the linear mixer adapts its step");
        const auto out=density();
        for (int i=0; i<k; ++i) adapt->Adapt(MixSignals{.E=0.0, .FD=2.0, .FDold=1.0}, *out);
        return m->GetRelax();
    };
    EXPECT_NEAR(relaxAfterRetractions(0.0,  1), 0.4,  1e-15) << "no floor: 0.8 x 0.5";
    EXPECT_NEAR(relaxAfterRetractions(0.0,  5), 0.5*std::pow(0.8,5), 1e-15);
    EXPECT_NEAR(relaxAfterRetractions(0.45, 1), 0.45, 1e-15) << "the floor stops the first shrink";
    EXPECT_NEAR(relaxAfterRetractions(0.45, 5), 0.45, 1e-15) << "...and every later one";
    EXPECT_THROW((void)LinearMixerFactory<dcmplx>(0.5, 0.3, 0.4), std::invalid_argument) << "a floor above the ceiling";
}
