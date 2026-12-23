// File: M_GridResolution.C  The grid builders' question asked of a Gaussian basis (V-BS-RASTER, user 2026-11-02): GridResolution on
// every molecular Gaussian block and its whole-basis reduction BasisSet::MakeResolution.
//
// Each tail is checked against its DEFINITION, evaluated independently of the formula that produced it: the spectrum of the sharpest
// pair product (a Gaussian of exponent 2*alpha_max) at the returned cutoff, and the most diffuse primitive at the returned radius,
// must both sit at eps.
#include "gtest/gtest.h"
#include <cmath>
#include <algorithm>
#include <limits>
#include <memory>
#include <stdexcept>
import qchem.BasisSet;
import qchem.BasisSet.GridResolution;
import qchem.BasisSet.AoLMultipletSource;                  // the LMultiplets (their l and exponents) the margin is checked over
import qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;   // GaussianSharpness: the exponent range the answer must agree with
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.BasisSet.Gaussian.Lattice.GPWTolerances;   // SpectralReach: the pair routing's per-pair spectral reach
import qchem.Structure;
import qchem.Types;
import qchem.Blaze;   // range-for over rvec_t (the exported iterator operator!=)

using namespace qchem;
using namespace qchem::BasisSet::Gaussian;

namespace
{
//! Water over DZVP: H and O blocks with different exponent ranges, so the whole-basis reduction has something to reduce.
std::unique_ptr<BasisSet::Real_BS> Water(const Molecule& m) {return std::unique_ptr<BasisSet::Real_BS>(Factory(BasisSetData::DZVP, &m));}
Molecule MakeWater()
{
    Molecule m;
    m.Insert(Site{8, Vector3D(0.0, 0.0, 0.0)});
    m.Insert(Site{1, Vector3D(0.0, 1.431, 1.107)});
    m.Insert(Site{1, Vector3D(0.0,-1.431, 1.107)});
    return m;
}
}

//! Every block answers, and each answer IS its definition: the sharpest pair's spectrum exp(-G^2/4p), p = 2 alpha_max, is eps at
//! 1/2 G^2 = cutoff; the most diffuse pair's at coarseCutoff; the most diffuse primitive exp(-alpha_min r^2) is eps at the radius.
TEST(GridResolution, AGaussianBlocksTailsSitAtEpsByDefinition)
{
    const Molecule m=MakeWater();
    const auto bs=Water(m);
    size_t n=0;
    for (const auto* ibs : bs->Iterate())
    {
        const auto* g=dynamic_cast<const BasisSet::GridResolution*>(ibs);
        const auto* s=dynamic_cast<const GaussianSharpness*>(ibs);
        ASSERT_NE(g, nullptr) << "a molecular Gaussian block must answer the grid builders' question";
        ASSERT_NE(s, nullptr);
        for (double eps : {1e-4, 1e-8, 1e-12})
        {
            const BasisSet::Resolution r=g->MakeResolution(eps);
            auto spectrum=[](double p, double halfG2){ return std::exp(-2.0*halfG2/(4.0*p)); };   // G^2 = 2*(1/2 G^2)
            EXPECT_NEAR(spectrum(2.0*s->MaxExponent(), r.cutoff)/eps,       1.0, 1e-12) << "cutoff, eps=" << eps;
            EXPECT_NEAR(spectrum(2.0*s->MinExponent(), r.coarseCutoff)/eps, 1.0, 1e-12) << "coarseCutoff, eps=" << eps;
            EXPECT_NEAR(std::exp(-s->MinExponent()*r.radius*r.radius)/eps,   1.0, 1e-12) << "radius, eps=" << eps;
            EXPECT_LE(r.coarseCutoff, r.cutoff);
        }
        n++;
    }
    EXPECT_GT(n, 0u);
}

//! The whole basis reduces over its blocks: the finest cutoff, the coarsest coarse cutoff, the widest radius -- each attained by some
//! block, none exceeded.  And a tighter eps only ever asks the grid to reach further.
TEST(GridResolution, AWholeBasisReducesOverItsBlocksAndTightensWithEps)
{
    const Molecule m=MakeWater();
    const auto bs=Water(m);
    const double eps=1e-10;
    const BasisSet::Resolution R=bs->MakeResolution(eps);
    bool hitCut=false, hitCoarse=false, hitRad=false;
    for (const auto* ibs : bs->Iterate())
    {
        const BasisSet::Resolution b=dynamic_cast<const BasisSet::GridResolution&>(*ibs).MakeResolution(eps);
        EXPECT_LE(b.cutoff, R.cutoff);
        EXPECT_GE(b.coarseCutoff, R.coarseCutoff);
        EXPECT_LE(b.radius, R.radius);
        hitCut   |= b.cutoff==R.cutoff;
        hitCoarse|= b.coarseCutoff==R.coarseCutoff;
        hitRad   |= b.radius==R.radius;
    }
    EXPECT_TRUE(hitCut && hitCoarse && hitRad) << "a reduced value no block attains";
    const BasisSet::Resolution T=bs->MakeResolution(eps*1e-4);
    EXPECT_GT(T.cutoff, R.cutoff);
    EXPECT_GT(T.radius, R.radius);
    EXPECT_GT(T.coarseCutoff, R.coarseCutoff) << "the diffuse pair's spectrum, too, reaches further at a tighter eps";
}

//! eps outside (0,1) has no tail to answer: a caller-reachable choice, refused (not an assert).
TEST(GridResolution, AnEpsOutsideTheUnitIntervalIsRefused)
{
    const Molecule m=MakeWater();
    const auto bs=Water(m);
    EXPECT_THROW((void)bs->MakeResolution(0.0), std::invalid_argument);
    EXPECT_THROW((void)bs->MakeResolution(1.0), std::invalid_argument);
    EXPECT_THROW((void)bs->MakeResolution(-1e-6), std::invalid_argument);
}

//! The s-formula answer and an l>0 Primitive (user note, 2026-11-02): r^l e^{-a r^2}, measured against ITS peak (r0^2 = l/2a), sits at
//! eps (2eL/l)^{l/2} at the returned radius -- above eps, but within that stated margin, for every Primitive of every block.
TEST(GridResolution, AnLMultipletsTailStaysWithinItsPrefactorMargin)
{
    const Molecule m=MakeWater();
    const auto bs=Water(m);
    const double eps=1e-10, L=std::log(1.0/eps);
    size_t nl=0;
    for (const auto* ibs : bs->Iterate())
    {
        const BasisSet::Resolution r=dynamic_cast<const BasisSet::GridResolution&>(*ibs).MakeResolution(eps);
        const auto* src=dynamic_cast<const BasisSet::AoLMultipletSource*>(ibs);
        ASSERT_NE(src, nullptr);
        for (const auto& sh : src->GetAoLMultiplets())
        {
            const int l=sh.rep->L();
            for (double a : sh.exponents)
            {
                const double rr=std::max(r.radius, std::sqrt(l/(2.0*a)));   // past the peak (the radius always is, for the diffuse end)
                const double r0=std::sqrt(l/(2.0*a));
                const double rel = l==0 ? std::exp(-a*rr*rr) : std::pow(rr/r0,l)*std::exp(-a*(rr*rr-r0*r0));
                const double margin = l==0 ? 1.0 : std::pow(2.0*std::exp(1.0)*L/l, 0.5*l);
                EXPECT_LE(rel, eps*margin*(1.0+1e-12)) << "l=" << l << " a=" << a;
                if (l>0) nl++;
            }
        }
    }
    EXPECT_GT(nl, 0u) << "DZVP water has p and d LMultiplets: the margin must have been exercised";
}

// THE PAIR ROUTING'S SPECTRAL REACH, against its DEFINITION (lane H 2026-12-22; OpenWork §3A, the routing row).  A primitive pair of degree L
// has, per axis, the transform H_L(u) e^{-u^2}, u = G/2 sqrt(p) (a degree-L monomial's transform; the top degree bounds the lower ones).  At
// the cutoff SpectralReach(p, L, eps) = 2 p t, i.e. u^2 = t, every |H_L(u)| e^{-u^2} beyond it must sit at or below eps of its own peak --
// evaluated here on a fine u grid by the Hermite recurrence, independently of the formula.  And today's s-pair bound 2 p ln(1/eps) must
// FAIL that for L >= 1: the gap the Li bcc TZV2P + d0.0725 + f0.127 run fell into (an f x diffuse-s pair seated on the 3.565 Ha level).
TEST(SpectralReach, AnLPairsTransformBeyondItsReachIsBelowEpsOfItsPeak)
{
    auto hermiteEnvelope=[](int L, double u)   // |H_L(u)| e^{-u^2}, physicists' Hermite by the three-term recurrence
    {
        double h0=1.0, h1=2.0*u;
        if (L==0) return std::exp(-u*u);
        for (int n=1; n<L; n++) { const double h2=2.0*u*h1-2.0*n*h0; h0=h1; h1=h2; }
        return std::abs(h1)*std::exp(-u*u);
    };
    for (const double eps : {2.72e-5, 1e-7, 1e-3})
        for (int L=0; L<=6; L++)
        {
            const double p=0.7;   // any p: the reach is linear in it
            double peak=0.0;
            for (int k=0; k<=120000; k++) peak=std::max(peak, hermiteEnvelope(L, 1e-4*k));
            auto tailBeyond=[&](double ecut)   // the largest |transform| / peak at u^2 >= ecut / 2p
            {
                const double uc=std::sqrt(ecut/(2.0*p));
                double t=0.0;
                for (int k=0; k<=120000; k++) { const double u=uc+1e-4*k; t=std::max(t, hermiteEnvelope(L, u)); }
                return t/peak;
            };
            EXPECT_LE(tailBeyond(SpectralReach(p, L, eps)), eps*(1.0+1e-6)) << "L " << L << ", eps " << eps;
            if (L>=1)
                EXPECT_GT(tailBeyond(2.0*p*std::log(1.0/eps)), 5.0*eps) << "L " << L << ", eps " << eps
                    << ": the s-pair bound 2 p ln(1/eps) under-reaches an l > 0 pair -- if this holds, the routing gap is closed by other means";
        }
    // The Li case in numbers: f(0.127) x s(0.0382), p 0.1652, L 3, at the derived eps 2.72e-5, against Li bcc's levels {3.565, 14.26} Ha.
    EXPECT_LT(SpectralReach(0.1652, 0, 2.72e-5), 3.565) << "the s-pair bound seated it on the coarse level";
    EXPECT_GT(SpectralReach(0.1652, 3, 2.72e-5), 3.565) << "its reach is past the coarse level: it routes to 14.26 Ha";
    EXPECT_THROW(SpectralReach(0.1, -1, 1e-5), std::invalid_argument);
    EXPECT_THROW(SpectralReach(0.0,  0, 1e-5), std::invalid_argument);
}
