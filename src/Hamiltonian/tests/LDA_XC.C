// File: LDA_XC_UT.C  Pointwise validation of hand-coded LDA exchange-correlation vs libxc.
//
// DFT-upgrade oracle groundwork (see doc + project_dft_upgrade_plan): hand-code the LDA functionals so
// we have full control, and pin them against libxc to machine precision at fixed densities.  If the
// hand-coded functionals match libxc, the XC FUNCTIONAL is correct -- so any disagreement with the NIST
// atomic LDA energies is NOT functional.  (The historical Z=36 exchange fudge factor that masked such a
// disagreement turned out to be the lumped 3/4 exchange-virial CORRELATION energy, not grid/fit: computing
// E_c = integral eps_c rho via a separate FittedVcorr term cut the libxc Kr error from ~213 ppm to ~1 ppm.
// The fudge is gone; see A_DFT_U and the Libxc_LDA wrapper.)
//
//   Exchange (Dirac/Slater, spin-unpolarized):  eps_x = -3/4 (3/pi)^{1/3} rho^{1/3},  v_x = -(3/pi)^{1/3} rho^{1/3}
//   Correlation (VWN5 paramagnetic):            Vosko-Wilk-Nusair, Can.J.Phys 58, 1200 (1980), functional V.
#include <cmath>
#include <src/xc.h>
#include "gtest/gtest.h"

import qchem.Hamiltonian.Internal.VWN_Correlation;   // the production functional under test
import qchem.Hamiltonian.Internal.ExFunctional;      // the kernel face (GetFxc, H3)
import qchem.Hamiltonian.Internal.SlaterExchange;    // its Enzyme kernel override
import qchem.Hamiltonian.Internal.Libxc_LDA;         // the libxc wrapper's XC_POLARIZED face
import qchem.Symmetry.Spin;                          // Spin::Up / Spin::Down for the polarized face
using namespace qchem;

namespace
{
constexpr double kPi = 3.14159265358979323846;

// --- Dirac exchange (unpolarized) ---
double DiracEps_x(double rho) { return -0.75*std::cbrt(3.0/kPi)*std::cbrt(rho); }   // energy / particle
double DiracV_x  (double rho) { return     -std::cbrt(3.0/kPi)*std::cbrt(rho); }    // potential = 4/3 eps

// --- VWN5 correlation (paramagnetic), eps_c(rho) and v_c(rho) ---
// A in Hartree (= A_Rydberg/2); b,c,x0 dimensionless.  rs = (3/4 pi rho)^{1/3}, x = sqrt(rs).
struct VWN
{
    static constexpr double A  = 0.0310907;
    static constexpr double b  = 3.72744;
    static constexpr double c  = 12.9352;
    static constexpr double x0 = -0.10498;
    static double X(double x) { return x*x + b*x + c; }

    static double Eps_c(double rho)
    {
        double rs=std::cbrt(3.0/(4.0*kPi*rho)), x=std::sqrt(rs);
        double Q=std::sqrt(4.0*c-b*b), Xx=X(x), X0=X(x0);
        double at=std::atan(Q/(2.0*x+b));
        double beta=b*x0/X0;
        double t1=std::log(x*x/Xx) + (2.0*b/Q)*at;
        double t2=std::log((x-x0)*(x-x0)/Xx) + (2.0*(b+2.0*x0)/Q)*at;
        return A*(t1 - beta*t2);
    }

    // v_c = eps_c - (x/6) d eps_c / dx   (since rs = x^2, v_c = eps_c - (rs/3) d eps_c/d rs)
    static double V_c(double rho)
    {
        double rs=std::cbrt(3.0/(4.0*kPi*rho)), x=std::sqrt(rs);
        double Xx=X(x);
        double beta=b*x0/X0_();
        // d eps_c/dx = A[ 2/x - (2x+2b)/X - beta( 2/(x-x0) - (2x+2b+2 x0)/X ) ]   (arctan terms cancel to -b/X form)
        double depsdx=A*( 2.0/x - (2.0*x+2.0*b)/Xx
                         - beta*( 2.0/(x-x0) - (2.0*x+2.0*b+2.0*x0)/Xx ) );
        return Eps_c(rho) - (x/6.0)*depsdx;
    }
    static double X0_() { return X(x0); }
};

// libxc exc & vxc for a functional id at one density (unpolarized).
void Libxc(int id, double rho, double& exc, double& vxc)
{
    xc_func_type f;
    ASSERT_EQ(xc_func_init(&f, id, XC_UNPOLARIZED), 0);
    double r[1]={rho}, e[1]={0}, v[1]={0};
    xc_lda_exc_vxc(&f, 1, r, e, v);
    exc=e[0]; vxc=v[0];
    xc_func_end(&f);
}

// libxc POLARIZED exc & (v_up, v_down) for a functional id at one (rho_up, rho_down).
void LibxcPol(int id, double rup, double rdn, double& exc, double& vup, double& vdn)
{
    xc_func_type f;
    ASSERT_EQ(xc_func_init(&f, id, XC_POLARIZED), 0);
    double r[2]={rup,rdn}, e[1]={0}, v[2]={0,0};   // rho=[up,down]; vxc=[v_up,v_down]
    xc_lda_exc_vxc(&f, 1, r, e, v);
    exc=e[0]; vup=v[0]; vdn=v[1];
    xc_func_end(&f);
}
} // namespace

class LDA_XC : public ::testing::Test {};

// Dirac exchange must equal libxc LDA_X (id 1) to machine precision -- exchange is parameter-free.
TEST_F(LDA_XC, DiracExchangeMatchesLibxc)
{
    for (double rho : {0.01, 0.1, 0.5, 1.0, 5.0, 50.0})
    {
        double exc,vxc; Libxc(1, rho, exc, vxc);
        EXPECT_NEAR(DiracEps_x(rho), exc, 1e-12) << "rho="<<rho;
        EXPECT_NEAR(DiracV_x  (rho), vxc, 1e-12) << "rho="<<rho;
    }
}

// Hand-coded VWN5 must equal libxc LDA_C_VWN (id 7 = VWN5) to machine precision.
TEST_F(LDA_XC, VWN5CorrelationMatchesLibxc)
{
    for (double rho : {0.01, 0.1, 0.5, 1.0, 5.0, 50.0})
    {
        double exc,vxc; Libxc(7, rho, exc, vxc);
        EXPECT_NEAR(VWN::Eps_c(rho), exc, 1e-9) << "rho="<<rho;
        EXPECT_NEAR(VWN::V_c  (rho), vxc, 1e-9) << "rho="<<rho;
    }
}

// The DFT energy code (FittedVxc::GetEnergy) builds Exc = 3/4 <rho|Vxc>.  The 3/4 is the EXCHANGE
// virial: for Dirac exchange eps_x = 3/4 v_x EXACTLY, so that formula is exact for pure exchange.  But
// for correlation eps_c != 3/4 v_c, so the same formula is simply WRONG on the correlation part.  This
// is a formula confound for any Dirac+VWN energy -- independent of grid/fit -- and is a likely source of
// the historical exchange "fudge factor" (tuned to make the lumped 3/4<rho|Vxc> match NIST for one Z).
TEST_F(LDA_XC, ExchangeVirialIsExact_CorrelationVirialIsNot)
{
    for (double rho : {0.01, 0.1, 0.5, 1.0, 5.0})
    {
        // exchange: eps_x == 3/4 v_x to machine precision
        EXPECT_NEAR(DiracEps_x(rho), 0.75*DiracV_x(rho), 1e-13) << "rho="<<rho;

        // correlation: eps_c differs materially from 3/4 v_c
        double ec=VWN::Eps_c(rho), threeQuarterVc=0.75*VWN::V_c(rho);
        double rel=std::abs(ec-threeQuarterVc)/std::abs(ec);
        printf("rho=%6.2f  eps_c=% .6f  (3/4)v_c=% .6f  rel.diff=%.1f%%\n",
               rho, ec, threeQuarterVc, 100*rel);
        EXPECT_GT(rel, 0.05) << "rho="<<rho;   // correlation virial is off by >5% -- formula does not hold
    }
}

// The production VWN_Correlation functional (promoted from the validated formulas above) must reproduce
// libxc LDA_C_VWN for both the potential v_c (GetVxc) and the energy density eps_c (GetEpsXc).
TEST_F(LDA_XC, VWN_CorrelationClassMatchesLibxc)
{
    qchem::Hamiltonian::VWN_Correlation vwn;
    for (double rho : {0.01, 0.1, 0.5, 1.0, 5.0, 50.0})
    {
        double exc,vxc; Libxc(7, rho, exc, vxc);
        EXPECT_NEAR(vwn.GetEpsXc(rho), exc, 1e-9) << "rho="<<rho;   // energy density
        EXPECT_NEAR(vwn.GetVxc  (rho), vxc, 1e-9) << "rho="<<rho;   // potential
    }
}

// SPIN-NATIVE: the two-channel face eps_c(rho_up,rho_down) and v_c^{up,down} must reproduce libxc
// LDA_C_VWN (id 7 = VWN5) in XC_POLARIZED mode across the polarization range.  zeta=0 is the unpolarized
// collapse (rho_up=rho_down) and must also agree with the scalar face above.
TEST_F(LDA_XC, VWN5PolarizedMatchesLibxc)
{
    qchem::Hamiltonian::VWN_Correlation vwn;
    for (double rho  : {0.01, 0.1, 0.5, 1.0, 5.0})
    for (double zeta : {0.0, 0.25, 0.5, 0.75, 0.95})
    {
        double rup=0.5*rho*(1.0+zeta), rdn=0.5*rho*(1.0-zeta);
        double exc,vup,vdn; LibxcPol(7, rup, rdn, exc, vup, vdn);
        EXPECT_NEAR(vwn.GetEpsXc(rup,rdn,Spin::Up),            exc, 1e-9) << "rho="<<rho<<" zeta="<<zeta;
        EXPECT_NEAR(vwn.GetVxc(rup,rdn,Spin::Up),     vup, 1e-9) << "rho="<<rho<<" zeta="<<zeta;
        EXPECT_NEAR(vwn.GetVxc(rup,rdn,Spin::Down),   vdn, 1e-9) << "rho="<<rho<<" zeta="<<zeta;
    }
}

// The libxc WRAPPER's two-channel face (2026-10-21; was zeta=0-only): VWN5 (id 7) must reproduce raw libxc
// XC_POLARIZED AND the in-house spin-native VWN5; Dirac exchange (id 1) must give the in-house SlaterExchange's
// per-channel potential and the same energy density.  Exact zeta=0 stays byte-identical to the scalar face, and
// a negative channel is clamped to full polarization (finite), as VWN5 does.
TEST_F(LDA_XC, LibxcWrapperPolarizedFace)
{
    qchem::Hamiltonian::Libxc_LDA lc(7), lx(1);
    qchem::Hamiltonian::VWN_Correlation vwn;
    qchem::Hamiltonian::SlaterExchange slater(2.0/3.0);
    for (double rho  : {1e-8, 1e-6, 1e-4, 0.01, 0.1, 0.5, 1.0, 5.0})       // atomic tails included
    for (double zeta : {0.25, 0.5, 0.75, 0.95, 0.999, 1.0, -0.5})
    {
        const double rup=0.5*rho*(1.0+zeta), rdn=0.5*rho*(1.0-zeta);
        double exc,vup,vdn; LibxcPol(7, rup, rdn, exc, vup, vdn);
        EXPECT_DOUBLE_EQ(lc.GetEpsXc(rup,rdn,Spin::Up),   exc) << "rho="<<rho<<" zeta="<<zeta;
        EXPECT_DOUBLE_EQ(lc.GetEpsXc(rup,rdn,Spin::Down), exc);
        EXPECT_DOUBLE_EQ(lc.GetVxc(rup,rdn,Spin::Up),     vup);
        EXPECT_DOUBLE_EQ(lc.GetVxc(rup,rdn,Spin::Down),   vdn);
        EXPECT_NEAR(lc.GetVxc(rup,rdn,Spin::Up),   vwn.GetVxc(rup,rdn,Spin::Up),   1e-9);
        // At EXACTLY zeta=1 (rho_dn=0) libxc's v_dn and the in-house VWN5's differ by ~1e-5 (a zero-density
        // minority channel: no energy weight); libxc itself is still matched exactly above.
        if (zeta<1.0) EXPECT_NEAR(lc.GetVxc(rup,rdn,Spin::Down), vwn.GetVxc(rup,rdn,Spin::Down), 1e-9);
        EXPECT_NEAR(lc.GetExcDensity(rup,rdn),     vwn.GetExcDensity(rup,rdn),     1e-9);
        EXPECT_NEAR(lx.GetVxc(rup,rdn,Spin::Up),   slater.GetVxc(rup,rdn,Spin::Up),   1e-9) << "rho="<<rho<<" zeta="<<zeta;
        EXPECT_NEAR(lx.GetVxc(rup,rdn,Spin::Down), slater.GetVxc(rup,rdn,Spin::Down), 1e-9);
        EXPECT_NEAR(lx.GetExcDensity(rup,rdn),     slater.GetExcDensity(rup,rdn),     1e-9);
        // ...and the SAME per-channel split (the fitted energy Tr(D_s eps^s_fit) sees the split, not just the sum)
        EXPECT_NEAR(lx.GetEpsXc(rup,rdn,Spin::Up),   slater.GetEpsXc(rup,rdn,Spin::Up),   1e-9);
        EXPECT_NEAR(lx.GetEpsXc(rup,rdn,Spin::Down), slater.GetEpsXc(rup,rdn,Spin::Down), 1e-9);
        EXPECT_NEAR(lc.GetEpsXc(rup,rdn,Spin::Down), vwn.GetEpsXc(rup,rdn,Spin::Down),   1e-9);
    }
    for (double rho : {0.01, 1.0})                                  // exact zeta=0: the scalar face, bit for bit
    {
        EXPECT_EQ(lc.GetVxc(0.5*rho,0.5*rho,Spin::Up), lc.GetVxc(rho));
        EXPECT_EQ(lc.GetEpsXc(0.5*rho,0.5*rho,Spin::Down), lc.GetEpsXc(rho));
    }
    const double rdn=-1e-3, rup=1.0;                                // a ringing minority channel: clamped to 0
    EXPECT_DOUBLE_EQ(lc.GetVxc(rup,rdn,Spin::Down), lc.GetVxc(rup,0.0,Spin::Down));
    EXPECT_DOUBLE_EQ(lx.GetVxc(rup,rdn,Spin::Up),   slater.GetVxc(rup,rdn,Spin::Up));   // exchange: untouched
    EXPECT_TRUE(std::isfinite(lc.GetEpsXc(rup,rdn,Spin::Up)));
}

// A NEGATIVE spin channel must not poison the functional (2026-08-07, doc/SymmetryUpgradePlan.md 7 step 7).
// A band-limited rho-tilde (or any quadrature-represented density) rings slightly NEGATIVE in the tails, so
// a genuinely spin-resolved feed can hand the functional rho_sigma<0 with the TOTAL still positive -- i.e.
// |zeta|>1, which is not physics but arithmetic.  Unclamped it is FATAL rather than inaccurate: f(zeta)
// evaluates (1-zeta)^(4/3) through std::pow, NaN for a negative base, and ONE NaN mesh point makes the whole
// v_c matrix non-Hermitian (Blaze throws "Invalid assignment to diagonal matrix element" out of the Fock
// build).  This was unreachable until the spin-resolved rho-tilde mixer landed: before it, every polarized
// periodic run was fed rho_up=rho_down=rho/2 and zeta was identically 0.  So: finite everywhere, and the
// clamp must land exactly on the fully-polarized answer.
TEST_F(LDA_XC, NegativeChannelClampsToFullPolarization)
{
    qchem::Hamiltonian::VWN_Correlation vwn;
    for (double rho : {1e-6, 0.01, 0.1, 1.0})
    for (double over: {1e-12, 1e-6, 0.01, 0.5})     // how far the minority channel dips below zero
    {
        const double rdn=-over*rho, rup=rho-rdn, tot=rup+rdn;   // the TOTAL the functional actually sees
        ASSERT_GT((rup-rdn)/tot, 1.0) << "the probe must actually leave the physical zeta range";
        for (Spin s : {Spin::Up, Spin::Down})
            EXPECT_TRUE(std::isfinite(vwn.GetVxc(rup,rdn,s)))
                << "v_c must stay finite at rho="<<rho<<" rho_dn="<<rdn<<" (NaN here throws in the Fock build)";
        EXPECT_TRUE(std::isfinite(vwn.GetEpsXc(rup,rdn,Spin::Up))) << "rho="<<rho<<" rho_dn="<<rdn;
        // Clamped zeta==1 IS the fully-polarized state, so the answers must equal the (tot,0) ones exactly
        // (same total, zeta exactly 1 either way -- so both calls evaluate the identical (rs,zeta) point).
        EXPECT_DOUBLE_EQ(vwn.GetEpsXc(rup,rdn,Spin::Up),          vwn.GetEpsXc(tot,0.0,Spin::Up));
        EXPECT_DOUBLE_EQ(vwn.GetVxc(rup,rdn,Spin::Up),   vwn.GetVxc(tot,0.0,Spin::Up));
        EXPECT_DOUBLE_EQ(vwn.GetVxc(rup,rdn,Spin::Down), vwn.GetVxc(tot,0.0,Spin::Down));
    }
    // ...and the mirror image (majority DOWN) is the same statement with the channels swapped.
    EXPECT_DOUBLE_EQ(vwn.GetVxc(-1e-3,1.0,Spin::Down), vwn.GetVxc(0.0,1.0-1e-3,Spin::Down));
}

// The zeta=0 collapse of the spin-native face must equal the scalar (paramagnetic) face:
// rho_up=rho_down=rho/2  =>  eps_c(rho/2,rho/2)==GetEpsXc(rho), v_c^up==v_c^down==GetVxc(rho).
TEST_F(LDA_XC, SpinNativeCollapsesToScalarFace)
{
    qchem::Hamiltonian::VWN_Correlation vwn;
    for (double rho : {0.01, 0.1, 0.5, 1.0, 5.0, 50.0})
    {
        double h=0.5*rho;
        // eps_c collapse is exact (the zeta-dependent terms vanish identically at zeta=0);
        // v_c collapse is exact up to a few ULP (rs vs x*x reassociation in the r_s-derivative term).
        EXPECT_DOUBLE_EQ(vwn.GetEpsXc(h,h,Spin::Up),          vwn.GetEpsXc(rho)) << "rho="<<rho;
        EXPECT_NEAR(vwn.GetVxc(h,h,Spin::Up),   vwn.GetVxc(rho), 1e-12) << "rho="<<rho;
        EXPECT_NEAR(vwn.GetVxc(h,h,Spin::Down), vwn.GetVxc(rho), 1e-12) << "rho="<<rho;
    }
}

//=====================================================================================================
//  THE XC POTENTIAL AND KERNEL ARE DERIVATIVES (doc/LinearResponsePlan.md H3; Enzyme since 2026-11-09).
//  Slater and VWN write only their energy; v = de/drho_sigma is Enzyme's reverse mode, f = dv/drho_sigma'
//  forward mode over it.  These are the finite-difference gates every Enzyme derivative keeps (EnzymeAD/
//  Enzyme#3747, a SILENTLY wrong reverse-mode gradient, was fixed only at the cdd0d1c2 pin): v against the FD of e, f against
//  the FD of v.  (libxc's kernel, xc_lda_fxc, keeps the same gate: XCKernel.Libxc*.)
//=====================================================================================================
namespace {
double Dv(const qchem::Hamiltonian::ExFunctional& f, double up, double dn, Spin s, Spin t, double h)
{   // an independent, much finer six-point difference of the same v
    auto v=[&](double k){return t==Spin::Down ? f.GetVxc(up,dn+k*h,s) : f.GetVxc(up+k*h,dn,s);};
    return (45.0*(v(1)-v(-1)) - 9.0*(v(2)-v(-2)) + (v(3)-v(-3)))/(60.0*h);
}
}

//! v^sigma is the derivative of the energy per volume e = sum_sigma rho_sigma eps^sigma, for both LDA functionals, at a
//! spread of densities and polarisations, near-full polarization included (the AD's input there is the physical point).
TEST(XCKernel, VxcIsTheEnergysDerivative)
{
    qchem::Hamiltonian::VWN_Correlation vwn;
    qchem::Hamiltonian::SlaterExchange  x(2.0/3.0);
    for (const qchem::Hamiltonian::ExFunctional* f : {static_cast<const qchem::Hamiltonian::ExFunctional*>(&vwn),
                                                      static_cast<const qchem::Hamiltonian::ExFunctional*>(&x)})
        for (double rho : {1e-4, 0.05, 1.0, 20.0})
            for (double z : {0.0, 1e-3, 0.3, -0.7, 0.999})
            {
                const double up=0.5*rho*(1+z), dn=0.5*rho*(1-z);
                for (Spin s : {Spin::Up, Spin::Down})
                {
                    const double h=1e-4*(s==Spin::Down?dn:up);
                    auto e=[&](double k){return s==Spin::Down ? f->GetExcDensity(up,dn+k*h) : f->GetExcDensity(up+k*h,dn);};
                    const double ref=(45.0*(e(1)-e(-1)) - 9.0*(e(2)-e(-2)) + (e(3)-e(-3)))/(60.0*h);
                    // Tolerance = truncation (1e-8 relative) + the FD's ROUNDOFF bound: e(rho) carries BOTH channels, so a
                    // minority channel's step h = 1e-4 rho_sigma differences a number dominated by the majority's energy;
                    // the six-point stencil's roundoff is ~ (45+9+1)/30 eps_mach |e|/h <= 1e-15 |e|/h.  (Slater at zeta 0.999:
                    // AD agrees with the closed form to 1e-17, the FD reference is off by 1.2e-8 relative from roundoff.)
                    const double tol=1e-8*std::fabs(ref) + 1e-15*std::fabs(e(0))/h + 1e-12;
                    EXPECT_NEAR(f->GetVxc(up,dn,s), ref, tol) << (f==&x ? "Slater" : "VWN") << " rho=" << rho << " z=" << z << " s=" << int(s);
                }
            }
}

//! The kernel stays FINITE where the polarization is full or a channel rings negative: the plane-wave XC term evaluates it
//! at every raster point (PWTerms_XC.C), and a NaN there poisons the response.  f''(zeta) diverges at zeta = +-1, so the
//! minority channel is floored at a stated zeta threshold first; the same point twice gives the same kernel.
TEST(XCKernel, VWN_FxcIsFiniteAtFullPolarization)
{
    qchem::Hamiltonian::VWN_Correlation vwn;
    for (double rho : {1e-6, 0.01, 1.0})
        for (double dn : {0.0, -1e-3*rho})
            for (Spin s : {Spin::Up, Spin::Down})
                for (Spin t : {Spin::Up, Spin::Down})
                {
                    EXPECT_TRUE(std::isfinite(vwn.GetFxc(rho-dn,dn,s,t))) << "rho=" << rho << " dn=" << dn << " s,t=" << int(s) << int(t);
                    EXPECT_TRUE(std::isfinite(vwn.GetFxc(dn,rho-dn,s,t))) << "mirror rho=" << rho << " up=" << dn;
                }
    EXPECT_DOUBLE_EQ(vwn.GetFxc(1.25,-0.25,Spin::Up,Spin::Up), vwn.GetFxc(1.0,0.0,Spin::Up,Spin::Up));   // same total, exactly
}

//! An atom's far tail reaches SUBNORMAL densities (1e-323 in the H atom on an SG mesh), and every face must stay finite there.
//! Written with the constant inside a cube root, cbrt(c rho) underflows (Slater: AD's cbrt(x)/(3x) = 0/0) or cbrt(c/rho)
//! overflows (VWN: x = sqrt(rs) = inf); the H atom's first Fock matrix was NaN until the constants moved out (2026-11-09).
TEST(XCKernel, LDA_IsFiniteInTheSubnormalTail)
{
    qchem::Hamiltonian::SlaterExchange   x(2.0/3.0);
    qchem::Hamiltonian::VWN_Correlation vwn;
    for (double rho : {5e-324, 2e-323, 1e-310, 1e-300})
    {
        EXPECT_TRUE(std::isfinite(x.GetVxc(rho)))     << "Slater v  rho=" << rho;
        EXPECT_TRUE(std::isfinite(x.GetEpsXc(rho)))   << "Slater eps rho=" << rho;
        EXPECT_TRUE(std::isfinite(vwn.GetVxc(rho)))   << "VWN v  rho=" << rho;
        EXPECT_TRUE(std::isfinite(vwn.GetEpsXc(rho))) << "VWN eps rho=" << rho;
        for (Spin s : {Spin::Up, Spin::Down})
        {
            EXPECT_TRUE(std::isfinite(vwn.GetVxc(rho,0.0,s)))           << "VWN v_s (rho,0) rho=" << rho;
            EXPECT_TRUE(std::isfinite(vwn.GetEpsXc(rho,0.0,s)))         << "VWN eps (rho,0) rho=" << rho;
            EXPECT_TRUE(std::isfinite(vwn.GetFxc(rho,0.0,s,Spin::Up)))  << "VWN f (rho,0) rho=" << rho;
            EXPECT_TRUE(std::isfinite(x.GetFxc(rho,0.0,s,s)))           << "Slater f (rho,0) rho=" << rho;
        }
    }
}

//! VWN5 at a spread of densities and polarisations: GetFxc is the derivative of GetVxc, and f^{ud} = f^{du}
//! (v is the gradient of ONE energy -- Schwarz).
TEST(XCKernel, VWN_FxcIsTheDerivativeAndSymmetric)
{
    qchem::Hamiltonian::VWN_Correlation vwn;
    for (double rho : {1e-3, 0.05, 1.0, 20.0})
        for (double z : {0.0, 1e-3, 0.3, -0.7})
        {
            const double up=0.5*rho*(1+z), dn=0.5*rho*(1-z);
            for (Spin s : {Spin::Up, Spin::Down})
                for (Spin t : {Spin::Up, Spin::Down})
                {
                    const double f=vwn.GetFxc(up,dn,s,t), ref=Dv(vwn,up,dn,s,t,1e-4*(t==Spin::Down?dn:up));
                    EXPECT_NEAR(f, ref, 1e-6*std::fabs(ref)+1e-12) << "rho=" << rho << " z=" << z << " s,t=" << int(s) << int(t);
                }
            const double fud=vwn.GetFxc(up,dn,Spin::Up,Spin::Down), fdu=vwn.GetFxc(up,dn,Spin::Down,Spin::Up);
            EXPECT_NEAR(fud, fdu, 1e-6*std::fabs(fud)+1e-12) << "rho=" << rho << " z=" << z << ": f^ud != f^du";
        }
}

//! The zeta = 0 COLLAPSE: an unpolarized run differentiates the SCALAR path v(rho); the spin-native kernel must
//! reproduce it, (f^uu + f^ud)/2 = dv/drho.  This is what ties an unpolarized response to its ground state.
TEST(XCKernel, VWN_ZetaZeroCollapse)
{
    qchem::Hamiltonian::VWN_Correlation vwn;
    for (double rho : {1e-3, 0.05, 1.0, 20.0})
    {
        const double h=1e-4*rho;
        const double dvs=(45.0*(vwn.GetVxc(rho+h)-vwn.GetVxc(rho-h)) - 9.0*(vwn.GetVxc(rho+2*h)-vwn.GetVxc(rho-2*h))
                         + (vwn.GetVxc(rho+3*h)-vwn.GetVxc(rho-3*h)))/(60.0*h);
        const double collapse=0.5*(vwn.GetFxc(rho/2,rho/2,Spin::Up,Spin::Up)+vwn.GetFxc(rho/2,rho/2,Spin::Up,Spin::Down));
        EXPECT_NEAR(collapse, dvs, 1e-6*std::fabs(dvs)) << "rho=" << rho;
    }
}

//! Slater exchange's kernel (Enzyme's) must be the derivative of its own GetVxc, with no cross-spin term.
TEST(XCKernel, Slater_FxcIsTheDerivative)
{
    qchem::Hamiltonian::SlaterExchange x(2.0/3.0);
    for (double rho : {1e-3, 0.05, 1.0, 20.0})
        for (double z : {0.0, 0.3, -0.7})
        {
            const double up=0.5*rho*(1+z), dn=0.5*rho*(1-z);
            for (Spin s : {Spin::Up, Spin::Down})
                for (Spin t : {Spin::Up, Spin::Down})
                {
                    const double f=x.GetFxc(up,dn,s,t), ref=Dv(x,up,dn,s,t,1e-4*(t==Spin::Down?dn:up));
                    EXPECT_NEAR(f, ref, 1e-7*std::fabs(ref)+1e-12) << "rho=" << rho << " z=" << z << " s,t=" << int(s) << int(t);
                }
        }
}

//! libxc's analytic kernel (xc_lda_fxc, 2026-11-22) is the derivative of the wrapper's OWN GetVxc, symmetric, for an exchange id
//! (channel-separable: no cross term), a correlation id (XC_POLARIZED) and a whole-XC id, at a spread of densities and polarisations.
TEST(XCKernel, Libxc_FxcIsTheDerivativeAndSymmetric)
{
    for (int id : {1, 7, 12, 20})   // Dirac exchange, VWN5, PW92 correlation, Teter93 (exchange-correlation)
    {
        qchem::Hamiltonian::Libxc_LDA f(id);
        for (double rho : {1e-3, 0.05, 1.0, 20.0})
            for (double z : {0.0, 1e-3, 0.3, -0.7})
            {
                const double up=0.5*rho*(1+z), dn=0.5*rho*(1-z);
                for (Spin s : {Spin::Up, Spin::Down})
                    for (Spin t : {Spin::Up, Spin::Down})
                    {
                        const double k=f.GetFxc(up,dn,s,t), ref=Dv(f,up,dn,s,t,1e-4*(t==Spin::Down?dn:up));
                        EXPECT_NEAR(k, ref, 1e-6*std::fabs(ref)+1e-10) << "id=" << id << " rho=" << rho << " z=" << z << " s,t=" << int(s) << int(t);
                    }
                const double fud=f.GetFxc(up,dn,Spin::Up,Spin::Down), fdu=f.GetFxc(up,dn,Spin::Down,Spin::Up);
                EXPECT_NEAR(fud, fdu, 1e-12*std::fabs(fud)+1e-14) << "id=" << id << " rho=" << rho << " z=" << z << ": f^ud != f^du";
                if (id==1) EXPECT_EQ(fud, 0.0) << "exchange is channel-separable: no cross-spin kernel";
            }
    }
}

//! The same functional twice: libxc's VWN5 kernel equals the in-house VWN5's (Enzyme's), and libxc's Dirac exchange equals Slater
//! exchange at alpha 2/3 (Enzyme's), so two independent analytic routes agree, not just each with its own FD.
TEST(XCKernel, Libxc_FxcEqualsTheEnzymeKernelOfTheSameFunctional)
{
    qchem::Hamiltonian::Libxc_LDA lc(7), lx(1);
    qchem::Hamiltonian::VWN_Correlation vwn;
    qchem::Hamiltonian::SlaterExchange  x(2.0/3.0);
    for (double rho : {1e-3, 0.05, 1.0, 20.0})
        for (double z : {0.0, 0.3, -0.7})
        {
            const double up=0.5*rho*(1+z), dn=0.5*rho*(1-z);
            for (Spin s : {Spin::Up, Spin::Down})
                for (Spin t : {Spin::Up, Spin::Down})
                {
                    const double c=vwn.GetFxc(up,dn,s,t), e=x.GetFxc(up,dn,s,t);
                    EXPECT_NEAR(lc.GetFxc(up,dn,s,t), c, 1e-7*std::fabs(c)+1e-10) << "VWN5 rho=" << rho << " z=" << z << " s,t=" << int(s) << int(t);
                    EXPECT_NEAR(lx.GetFxc(up,dn,s,t), e, 1e-12*std::fabs(e)+1e-14) << "Dirac rho=" << rho << " z=" << z << " s,t=" << int(s) << int(t);
                }
        }
}

//! The zeta = 0 collapse ties libxc's spin kernel to its scalar contract: (f^uu + f^ud)/2 = dv/drho from XC_UNPOLARIZED xc_lda_fxc.
//! A negative channel is clamped (GetVxc does not move along it), and a vanishing density answers 0, finite everywhere.
TEST(XCKernel, Libxc_ZetaZeroCollapseAndClamps)
{
    for (int id : {1, 7, 12})
    {
        qchem::Hamiltonian::Libxc_LDA f(id);
        xc_func_type raw; ASSERT_EQ(xc_func_init(&raw, id, XC_UNPOLARIZED), 0);
        for (double rho : {1e-3, 0.05, 1.0, 20.0})
        {
            double dv; xc_lda_fxc(&raw, 1, &rho, &dv);
            const double collapse=0.5*(f.GetFxc(rho/2,rho/2,Spin::Up,Spin::Up)+f.GetFxc(rho/2,rho/2,Spin::Up,Spin::Down));
            EXPECT_NEAR(collapse, dv, 1e-10*std::fabs(dv)) << "id=" << id << " rho=" << rho;
        }
        xc_func_end(&raw);
        EXPECT_EQ(f.GetFxc(1.0,-0.1,Spin::Up,Spin::Down), 0.0) << "id=" << id << ": v does not move along a clamped channel";
        EXPECT_EQ(f.GetFxc(0.0,0.0,Spin::Up,Spin::Up), 0.0)    << "id=" << id << ": vanishing density";
        for (Spin s : {Spin::Up, Spin::Down})
            for (Spin t : {Spin::Up, Spin::Down})
                EXPECT_TRUE(std::isfinite(f.GetFxc(1.0,0.0,s,t))) << "id=" << id << " full polarization s,t=" << int(s) << int(t);
    }
}

//! The kernel is the derivative of the potential the SCF builds, so it must share the potential's vanishing-density guard and stay finite
//! wherever the potential is evaluated, at every polarization, down to the subnormals.  A kernel-only 1e-12 cutoff once cost Ne LDA's
//! kernel 1.2e-7 against the FD of its own Fock; dropping it exposed a NaN below 1.85e-232 that the old cutoff had hidden (lane A 2026-12-20).
TEST(XCKernel, VWN_KernelIsFiniteWhereverThePotentialIsAndSharesItsFloor)
{
    qchem::Hamiltonian::VWN_Correlation vwn;
    for (double z : {0.0, 0.3, -0.7, 0.999, -0.99999, 1.0})
        for (double rho=5e-324; rho<1.0; rho*=7)
        {
            const double up=rho*(1+z)/2, dn=rho*(1-z)/2;
            for (Spin s : {Spin::Up, Spin::Down})
            {
                const double v=vwn.GetVxc(up,dn,s);
                for (Spin t : {Spin::Up, Spin::Down})
                {
                    const double f=vwn.GetFxc(up,dn,s,t);
                    ASSERT_TRUE(std::isfinite(f)) << "rho=" << rho << " z=" << z;
                    if (v==0.0 && z==0.0) EXPECT_EQ(f, 0.0) << "the potential is floored here, so its derivative is 0: rho=" << rho;
                    if (v!=0.0 && rho<1e-12 && z==0.0 && s==t)
                        EXPECT_NE(f, 0.0) << "the potential moves here, so the kernel must too (no stricter guard): rho=" << rho;
                }
            }
        }
}

//! THE KERNEL IS THE DERIVATIVE OF THE POTENTIAL AS CODED ON BOTH SIDES OF AN EMPTY CHANNEL (2026-12-27).  A represented spin density can
//! dip below zero, and each functional's GetVxc maps such a point to a physical one; the kernel must differentiate that map, not the
//! functional at some other point.  VWN5 once answered f^dd = +3.4e5 at (1+d,-d), where v^dn moves by -0.04.  The step is a fraction of
//! |n_dn|, so the stencil never crosses zero; the tolerance is the stencil's roundoff on v plus a relative part.
//! NOT covered, each stated where it lives: VWN's positive minority below kZetaThreshold (1e-10 n), and libxc's below 1e-9 n (it forms
//! 1 - zeta from zeta).  libxc's relative part is 1e-3: its own zeta threshold moves v^dn's slope at (n,0) by up to 6e-4 (Teter93).
TEST(XCKernel, FxcIsTheDerivativeOnBothSidesOfAnEmptyChannel)
{
    qchem::Hamiltonian::VWN_Correlation vwn;
    qchem::Hamiltonian::SlaterExchange  x(2.0/3.0);
    qchem::Hamiltonian::Libxc_LDA l1(1), l7(7), l12(12), l20(20);
    struct Case {const char* name; const qchem::Hamiltonian::ExFunctional* f; double relative;};
    for (const Case& c : {Case{"VWN",&vwn,1e-4}, Case{"Slater",&x,1e-6}, Case{"libxc Dirac",&l1,1e-6}, Case{"libxc VWN5",&l7,1e-3},
                          Case{"libxc PW92",&l12,1e-3}, Case{"libxc Teter93",&l20,1e-3}})
        for (double n : {1e-4, 0.01, 1.0})
            for (double r : {-0.1, -1e-3, -1e-6, -1e-9, -1e-12, 1e-9, 1e-6, 1e-3, 0.1})   // n_minority / n
                for (bool upIsMinority : {false, true})
                {
                    const double major=n*(1-r), minor=n*r;
                    const double up = upIsMinority ? minor : major, dn = upIsMinority ? major : minor;
                    for (Spin s : {Spin::Up, Spin::Down})
                        for (Spin t : {Spin::Up, Spin::Down})
                        {
                            const double nt = t==Spin::Down ? dn : up;
                            const double h  = nt<0.0 ? 0.25*std::fabs(nt) : 1e-2*nt;
                            const double k=c.f->GetFxc(up,dn,s,t), ref=Dv(*c.f,up,dn,s,t,h);
                            const double tol=c.relative*std::fabs(ref) + 4e-15*std::fabs(c.f->GetVxc(up,dn,s))/h + 1e-9;
                            EXPECT_NEAR(k, ref, tol) << c.name << " n=" << n << " minority/n=" << r
                                                     << (upIsMinority ? " (up is the minority)" : "") << " s,t=" << int(s) << int(t);
                        }
                }
}

//! AT an empty channel (n_dn = 0, n_up > 0) v^dn has a kink: v^dn - v^dn(n,0) ~ n_dn^{1/3}, so the slope from above is infinite, and the one
//! from below, where GetVxc's map holds v^dn at the polarized point, is finite.  The kernel answers the one from BELOW (2026-12-27): the
//! only finite one, and an exactly empty channel has no density change to multiply it.  So it equals the kernel just below zero.
TEST(XCKernel, AtAnEmptyChannelTheKernelIsTheSlopeFromBelow)
{
    qchem::Hamiltonian::VWN_Correlation vwn;
    qchem::Hamiltonian::SlaterExchange  x(2.0/3.0);
    qchem::Hamiltonian::Libxc_LDA l1(1), l7(7);
    for (const qchem::Hamiltonian::ExFunctional* f : std::initializer_list<const qchem::Hamiltonian::ExFunctional*>{&vwn, &x, &l1, &l7})
        for (double n : {1e-4, 0.01, 1.0})
            for (Spin s : {Spin::Up, Spin::Down})
                for (Spin t : {Spin::Up, Spin::Down})
                {
                    const double below=f->GetFxc(n,-1e-12*n,s,t);
                    EXPECT_NEAR(f->GetFxc(n,0.0,s,t), below, 1e-9*std::fabs(below)) << "n=" << n << " s,t=" << int(s) << int(t);
                    const double mirror=f->GetFxc(-1e-12*n,n,s,t);
                    EXPECT_NEAR(f->GetFxc(0.0,n,s,t), mirror, 1e-9*std::fabs(mirror)) << "up empty, n=" << n << " s,t=" << int(s) << int(t);
                }
    // The kink itself, on the real side: v^dn's difference quotient grows without bound as n_dn -> 0+.
    auto quotient=[&](double d){return (vwn.GetVxc(1.0,d,Spin::Down)-vwn.GetVxc(1.0,0.0,Spin::Down))/d;};
    EXPECT_GT(quotient(1e-9), 50.0*quotient(1e-6));   // d^{-2/3}: a factor of 100
}
