// File: CrystalOrbitals.C  A converged crystal draws a level and a band, not only rho and m (OpenWork §2 "Crystal orbitals in the GUI's
// 3D view"; lane G design note lane-g-crystal-orbitals-DESIGN.md, the user's picks 2026-12-09).
//
// The gates (controller 2026-12-09): the band density of every occupied band IS rho (it goes through the run's own density maker, so
// this checks the k weights, the symmetry average and the capacities at once), and the band density of ONE degenerate level at one k is
// that level's |psi|^2 weighted by its k weight and capacity.  Beside them: |psi|^2 = (signed psi)^2 at a TRIM, the spin channels add up,
// and the refusals name their reason.
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <map>
#include <memory>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
import qchem.SolidCalculation;
import qchem.Lattice_3D;
import qchem.Structure;
import qchem.UnitCell;
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.SCFParams;
import qchem.Types;
import qchem.ScalarFunction;
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)

using namespace qchem;
namespace {

using LF=SolidCalculation::LevelField;
using SC=SolidCalculation::SpinChannel;
using BW=SolidCalculation::BandWindow;

//! The SolidState gates' Si: diamond, SIPP_SR on MnD, 8 electrons, densityEcut 20, k222 (Γ and the L-type TRIMs), converged tightly.
struct SiRun
{
    std::unique_ptr<Lattice_3D>               lat;
    std::shared_ptr<const BasisSet::Real_BS>  mol;
    std::shared_ptr<const SolidSetup>         setup;
    std::shared_ptr<qchem::testsupport::ScratchDir>  dir;     //!< the state's directory, removed when the cache goes at process exit
    std::string                               saved;   //!< the converged state, for a view of it
    std::unique_ptr<SolidCalculation>         calc;
};
SiRun& Si(bool polarized, bool complexBlocks, int multiplicity=1)
{
    // A MUTABLE STATIC, justified: it holds one converged Si run per (spin, block type, multiplicity) arm, so a TestMate or ITMain-style run of the
    // whole suite converges each arm once, not once per case (ctest runs each case in its own process, where it holds one).  The runs
    // are a pure function of the fixed inputs above; gtest runs cases on one thread, so nothing races.
    static std::map<std::tuple<bool,bool,int>, SiRun> cache;
    auto key=std::make_tuple(polarized, complexBlocks, multiplicity);
    if (auto i=cache.find(key); i!=cache.end()) return i->second;
    SiRun& r=cache[key];
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    r.lat=std::make_unique<Lattice_3D>(cell, ivec3_t(2,2,2));
    r.mol=std::shared_ptr<const BasisSet::Real_BS>(
        BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::SIPP_SR, &cell, BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    SCFParams p;
    p.NMaxIter=80; p.MinΔρPerElectron=1e-8; p.MinΔE=1e-11; p.MinΔFD=1e-8; p.MinVirial=std::nullopt; p.MinFD=std::nullopt;
    r.dir=std::make_shared<qchem::testsupport::ScratchDir>("SiRun");
    r.saved=r.dir->File(std::string("crystal_orbitals_")+(polarized?"p":"u")+(complexBlocks?"c":"r")+std::to_string(multiplicity)+".h5");
    RunOptions o{.Nelec=8, .multiplicity=polarized ? multiplicity : 0, .spin=polarized ? SpinGroup::Polarized : SpinGroup::UnPolarized, .species={{"Si",4}},
                 .label="crystal orbitals", .saveStateTo=r.saved, .scf=p, .solid={.densityEcut=20.0}};
    auto s=std::make_shared<SolidSetup>(*SolidSetup::Resolve(*r.lat, r.mol, o));
    if (complexBlocks) s->realTRIMBlocks=false;
    r.setup=s;
    r.calc=SolidCalculation::Prepare(s).TakeValue();
    EXPECT_TRUE(r.calc->Converge()) << "the Si reference run must converge";
    return r;
}

//! Points spread over the cell (off the atoms and off the symmetry planes).
rvec3vec_t Points(const SiRun& si)
{
    const UnitCell& cell=si.lat->GetUnitCell();
    rvec3vec_t pts(4*4*4);
    size_t q=0;
    for (int a=0;a<4;a++) for (int b=0;b<4;b++) for (int c=0;c<4;c++) pts[q++]=cell.ToCartesian(rvec3_t((a+0.31)/4, (b+0.17)/4, (c+0.43)/4));
    return pts;
}

//! max |f - g| over the points, relative to max |g|.
double RelDiff(const ScalarFunction<double>& f, const ScalarFunction<double>& g, const rvec3vec_t& pts, double scale=1.0)
{
    double d=0.0, m=0.0;
    for (const rvec3_t& r : pts) {const double gv=scale*g(r); d=qchem::NanMax(d, std::abs(f(r)-gv)); m=qchem::NanMax(m, std::abs(gv));}
    return d/std::max(m, 1e-300);
}

//! The occupied band count of an insulator: the levels holding electrons at the lowest level's k and spin (the same at every k).
long OccupiedBands(const SolidCalculation& c)
{
    long n=0;
    const auto L=c.MakeLevels();
    const rvec3_t k0=L.front().k;
    for (const auto& l : L)
        if (std::abs(l.k.x-k0.x)<1e-10 && std::abs(l.k.y-k0.y)<1e-10 && std::abs(l.k.z-k0.z)<1e-10 && l.spin==L.front().spin && l.occupation>0) n++;
    return n;
}

void ExpectEveryOccupiedBandIsRho(bool polarized, bool complexBlocks)
{
    SiRun& si=Si(polarized, complexBlocks);
    ASSERT_TRUE(si.calc->Result());
    const long nocc=OccupiedBands(*si.calc);
    ASSERT_EQ(nocc, 4) << "Si has 4 valence bands per spin";
    auto C=si.calc->MakeBandDensity({.kind=BW::Kind::Bands, .lo=0, .hi=double(nocc-1)}, SC::Total);
    ASSERT_TRUE(C) << C.Error().details;
    const auto pts=Points(si);
    EXPECT_LT(RelDiff(**C, si.calc->Result()->Density(), pts), 1e-10) << "the band density of every occupied band must be rho";
}

TEST(CrystalOrbitals, EveryOccupiedBandIsRho_UnPol_Real)    {ExpectEveryOccupiedBandIsRho(false, false);}
TEST(CrystalOrbitals, EveryOccupiedBandIsRho_UnPol_Complex) {ExpectEveryOccupiedBandIsRho(false, true);}
TEST(CrystalOrbitals, EveryOccupiedBandIsRho_Pol_Complex)   {ExpectEveryOccupiedBandIsRho(true, true);}

//! One degenerate level at Γ: its band density (an energy window around it, which only Γ reaches: Si's VBM is at Γ) is
//! w_Γ g |psi|^2 summed over the set.  Γ's star is itself, so the symmetry average leaves the set's sum alone.
TEST(CrystalOrbitals, OneLevelsBandDensityIsItsModulusWeighted)
{
    SiRun& si=Si(false, true);
    const auto L=si.calc->MakeLevels();
    size_t vbm=0;
    for (size_t i=0;i<L.size();i++) if (L[i].occupation>0) vbm=i;
    ASSERT_NEAR(L[vbm].k.x, 0.0, 1e-12); ASSERT_NEAR(L[vbm].k.y, 0.0, 1e-12); ASSERT_NEAR(L[vbm].k.z, 0.0, 1e-12) << "Si's VBM is at Γ";
    auto A=si.calc->MakeLevelField(vbm, LF::Modulus2);
    ASSERT_TRUE(A) << A.Error().details;
    auto C=si.calc->MakeBandDensity({.kind=BW::Kind::VBM}, SC::Total);
    ASSERT_TRUE(C) << C.Error().details;
    const double g=2.0;   // unpolarized: each level holds two electrons
    EXPECT_LT(RelDiff(**C, **A, Points(si), L[vbm].weight*g), 1e-10);
}

//! At a TRIM ψ is real up to one phase, so |ψ|^2 is the signed orbital squared -- on complex blocks (the phase fix) and on real ones.
void ExpectModulusIsSignedSquared(bool complexBlocks)
{
    SiRun& si=Si(false, complexBlocks);
    const auto L=si.calc->MakeLevels();
    size_t pick=L.size();   // the lowest level at a TRIM other than Γ: a single band there (its set is one orbital)
    for (size_t i=0;i<L.size() && pick==L.size();i++)
        if (std::abs(L[i].k.x)+std::abs(L[i].k.y)+std::abs(L[i].k.z)>1e-8) pick=i;
    ASSERT_LT(pick, L.size());
    ASSERT_TRUE(SolidCalculation::IsTimeReversalInvariant(L[pick].k));
    auto A=si.calc->MakeLevelField(pick, LF::Modulus2);
    auto B=si.calc->MakeLevelField(pick, LF::Signed);
    ASSERT_TRUE(A) << A.Error().details;
    ASSERT_TRUE(B) << B.Error().details;
    double d=0.0, m=0.0;
    for (const rvec3_t& r : Points(si)) {const double b=(**B)(r), a=(**A)(r); d=qchem::NanMax(d, std::abs(a-b*b)); m=std::max(m, a);}
    EXPECT_LT(d/m, 1e-10);
    EXPECT_GT(m, 0.0);
}
TEST(CrystalOrbitals, ModulusIsSignedSquaredAtATRIM_Real)    {ExpectModulusIsSignedSquared(false);}
TEST(CrystalOrbitals, ModulusIsSignedSquaredAtATRIM_Complex) {ExpectModulusIsSignedSquared(true);}

//! The spin channels of a band density add up: up + down = total, up - down = moment; an unpolarized run's up is half its total.
//! THE POLARIZED CELL IS A TRIPLET (lane G's mutation pass, 2026-12-15): a polarized SINGLET Si has up == down, so a moment drawn with
//! the wrong sign (down - up) passed every gate here, and its "moment = the run's m" check compared two zeros.  The fixed-moment triplet
//! has up != down in every band (asserted), so the moment identity is live.  The run's m is then rebuilt from the band fields: a window
//! counts every level it picks FULL (by design, VASP PARCHG's convention: \c MakeBandDensity), and the triplet's fixed moment part-fills
//! degenerate down levels (f 0.5 at k222), so m = the up window of the full up levels - the down window of the full down levels + the
//! part-filled levels, each degenerate set's |psi|^2 weighted by w_k f (\c MakeLevelField).
TEST(CrystalOrbitals, TheSpinChannelsAddUp)
{
    SiRun& si=Si(true, true, 3);
    const BW w{.kind=BW::Kind::Bands, .lo=0, .hi=3};
    auto T=si.calc->MakeBandDensity(w, SC::Total), U=si.calc->MakeBandDensity(w, SC::Up), D=si.calc->MakeBandDensity(w, SC::Down),
         M=si.calc->MakeBandDensity(w, SC::Moment);
    ASSERT_TRUE(T && U && D && M);
    double ds=0.0, dm=0.0, t=0.0, split=0.0;
    for (const rvec3_t& r : Points(si))
    {
        ds=qchem::NanMax(ds, std::abs((**U)(r)+(**D)(r)-(**T)(r)));
        dm=qchem::NanMax(dm, std::abs((**U)(r)-(**D)(r)-(**M)(r)));
        split=qchem::NanMax(split, std::abs((**U)(r)-(**D)(r)));
        t=std::max(t, (**T)(r));
    }
    ASSERT_GT(split/t, 1e-3) << "the triplet's up and down bands must differ, or the moment gate below is vacuous";
    EXPECT_LT(ds/t, 1e-12);
    EXPECT_LT(dm/t, 1e-12);

    // m from the band fields: each spin's FULL levels through an energy window cut below its first part-filled level, plus the part-filled
    // degenerate sets one by one (a window would count them full).
    using Level=Calculation::Level;
    const auto L=si.calc->MakeLevels();
    auto cut=[&](Spin s)
    {
        double full=-1e300, part=1e300;
        for (const Level& l : L) if (l.spin==s) {if (l.occupation>=1.0-1e-10) full=std::max(full, l.e); else part=std::min(part, l.e);}
        EXPECT_LT(full, part) << "aufbau: every full level lies below every part-filled or empty one";
        return 0.5*(full+part);
    };
    auto Uf=si.calc->MakeBandDensity({.kind=BW::Kind::Energies, .lo=-1e3, .hi=cut(Spin::Up)},   SC::Up);
    auto Df=si.calc->MakeBandDensity({.kind=BW::Kind::Energies, .lo=-1e3, .hi=cut(Spin::Down)}, SC::Down);
    ASSERT_TRUE(Uf && Df);
    std::vector<std::pair<std::unique_ptr<ScalarFunction<double>>, double>> partial;   // a degenerate set's |psi|^2 and its +-w f
    std::vector<const Level*> done;
    for (size_t i=0;i<L.size();i++)
    {
        const Level& l=L[i];
        if (l.occupation<=1e-10 || l.occupation>=1.0-1e-10) continue;
        auto same=[&](const Level* d){ return d->spin==l.spin && std::abs(d->e-l.e)<1e-6 && norm(d->k-l.k)<1e-10; };
        if (std::any_of(done.begin(), done.end(), same)) continue;   // its set is already in
        done.push_back(&l);
        auto f=si.calc->MakeLevelField(i, LF::Modulus2);
        ASSERT_TRUE(f) << f.Error().details;
        partial.push_back({f.TakeValue(), (l.spin==Spin::Up ? 1.0 : -1.0)*l.weight*l.occupation});
    }
    ASSERT_FALSE(partial.empty()) << "the triplet part-fills a degenerate level (the case this check is for)";
    const ScalarFunction<double>& m=si.calc->Result()->SpinDensity();
    double dmr=0.0, mm=0.0;
    for (const rvec3_t& r : Points(si))
    {
        double v=(**Uf)(r)-(**Df)(r);
        for (const auto& [psi2, wf] : partial) v+=wf*(*psi2)(r);
        dmr=qchem::NanMax(dmr, std::abs(v-m(r))); mm=qchem::NanMax(mm, std::abs(m(r)));
    }
    std::printf("  [spin channels] triplet: max|up-down|/max rho %.2e, %zu part-filled sets, m from the bands vs the run's %.2e\n",
                split/t, partial.size(), dmr/mm);
    ASSERT_GT(mm, 1e-3*t) << "the triplet's m is not small";
    EXPECT_LT(dmr/mm, 1e-8) << "full windows + part-filled sets = the run's spin density";

    SiRun& un=Si(false, true);
    auto Tu=un.calc->MakeBandDensity(w, SC::Total), Uu=un.calc->MakeBandDensity(w, SC::Up), Mu=un.calc->MakeBandDensity(w, SC::Moment);
    ASSERT_TRUE(Tu && Uu && Mu);
    EXPECT_LT(RelDiff(**Uu, **Tu, Points(un), 0.5), 1e-14);
    for (const rvec3_t& r : Points(un)) EXPECT_EQ((**Mu)(r), 0.0);
}

//! The refusals say why: an index past the levels, an empty window, a conduction band drawn (it is a band density, counted full).
TEST(CrystalOrbitals, RefusalsNameTheirReason)
{
    SiRun& si=Si(false, false);
    const auto L=si.calc->MakeLevels();
    auto far=si.calc->MakeLevelField(L.size(), LF::Modulus2);
    ASSERT_FALSE(far);
    EXPECT_EQ(far.Error().why, SolidCalculation::FieldRefusal::Why::OutOfRange);
    auto none=si.calc->MakeBandDensity({.kind=BW::Kind::Energies, .lo=1e3, .hi=2e3}, SC::Total);
    ASSERT_FALSE(none);
    EXPECT_EQ(none.Error().why, SolidCalculation::FieldRefusal::Why::EmptyWindow);
    auto cbm=si.calc->MakeBandDensity({.kind=BW::Kind::CBM}, SC::Total);
    ASSERT_TRUE(cbm) << cbm.Error().details;
    double m=0.0;
    for (const rvec3_t& r : Points(si)) m=std::max(m, (**cbm)(r));
    EXPECT_GT(m, 0.0) << "an EMPTY band draws: a band density counts its levels full";
    EXPECT_FALSE(SolidCalculation::IsTimeReversalInvariant(rvec3_t(0.25, 0, 0)));
    EXPECT_TRUE (SolidCalculation::IsTimeReversalInvariant(rvec3_t(0.5, -0.5, 0)));
}

//! A REOPENED crystal draws what the live run draws (StateView, from the saved C, eps, f through the same choices and the same density
//! maker): its band edges, one level's |psi|^2 and, at a TRIM on complex blocks, the signed orbital up to its sign.
void ExpectTheViewDrawsWhatTheRunDraws(bool polarized)
{
    SiRun& si=Si(polarized, true);
    ASSERT_TRUE(std::filesystem::exists(si.saved));
    auto v=SolidCalculation::ViewState(si.saved, si.setup);
    ASSERT_TRUE(v) << v.Error().details;
    const auto pts=Points(si);
    for (auto kind : {BW::Kind::VBM, BW::Kind::CBM})
        for (auto ch : polarized ? std::vector<SC>{SC::Total, SC::Up, SC::Moment} : std::vector<SC>{SC::Total})
        {
            auto live=si.calc->MakeBandDensity({.kind=kind}, ch);
            auto back=(*v)->MakeBandDensity({.kind=kind}, ch);
            ASSERT_TRUE(live && back);
            double d=0.0, m=0.0;
            for (const rvec3_t& r : pts) {const double a=(**live)(r), b=(**back)(r); d=qchem::NanMax(d, std::abs(a-b)); m=qchem::NanMax(m, std::abs(a));}
            EXPECT_LE(d, 1e-10*std::max(m, 1e-3)) << "window " << int(kind) << " channel " << int(ch);
        }
    const auto L=si.calc->MakeLevels();
    ASSERT_EQ(L.size(), (*v)->GetLevels().size());
    size_t trim=L.size();
    for (size_t i=0;i<L.size() && trim==L.size();i++) if (std::abs(L[i].k.x)+std::abs(L[i].k.y)+std::abs(L[i].k.z)>1e-8) trim=i;
    ASSERT_LT(trim, L.size());
    auto A=si.calc->MakeLevelField(trim, LF::Modulus2), Av=(*v)->MakeLevelField(trim, LF::Modulus2);
    auto B=si.calc->MakeLevelField(trim, LF::Signed),   Bv=(*v)->MakeLevelField(trim, LF::Signed);
    ASSERT_TRUE(A && Av && B && Bv) << (Bv ? "" : Bv.Error().details);
    EXPECT_LT(RelDiff(**Av, **A, pts), 1e-10);
    double d=0.0, m=0.0;
    for (const rvec3_t& r : pts) {const double a=(**B)(r), b=(**Bv)(r); d=qchem::NanMax(d, std::abs(std::abs(a)-std::abs(b))); m=qchem::NanMax(m, std::abs(a));}
    EXPECT_LT(d/m, 1e-9) << "the signed orbital, up to its sign";
}
TEST(CrystalOrbitals, TheViewDrawsWhatTheRunDraws_UnPol) {ExpectTheViewDrawsWhatTheRunDraws(false);}
TEST(CrystalOrbitals, TheViewDrawsWhatTheRunDraws_Pol)   {ExpectTheViewDrawsWhatTheRunDraws(true);}

} // namespace
