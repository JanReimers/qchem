// File: src/Pseudopotential/tests/SeparableViews.C  The two radial views of a separable PP are consistent.
//
// SeparablePotential exposes a projector's radial function in two spectral views: the reciprocal leaf
// Projector(q) (plane-wave) and the real leaf RadialR(r) (molecular/atomic).  They MUST be the same function,
// related by the spherical-Bessel transform:
//     integral_0^inf BetaR_p(r) j_l(q r) r^2 dr  ==  Projector_p(q) / sqrt(4 pi).
// The 1/sqrt(4pi) is fixed by KB consistency: <plane wave|beta Y_lm> = (4pi/sqrt Omega) i^l Y*_lm(q) beta~(q),
// and summing |beta Y_lm><beta Y_lm| over m (addition theorem -> (2l+1)/4pi P_l) reproduces the reciprocal
// assembler's (2l+1) P_l Projector*Projector iff Projector = sqrt(4pi) beta~.  This nails the real-space
// normalisation (the KB energy is unforgiving) before any assembly relies on it.
#include "gtest/gtest.h"
#include <cmath>
#include <vector>
#include <initializer_list>
#include <memory>            // the multi-species router (SharpnessR forwarding)
#include <algorithm>         // std::max
#include <tuple>             // the slope test's species table

import qchem.Pseudopotential.GTH_Potentials;     // GetGTH, GTH_PP (real HGH parameters)
import qchem.Constants;   // Pi
import qchem.Mesh.Quadrature;                     // qcMesh::RadialMesh, MakeRadial
import qchem.Mesh.Recipe;   // MeshParams and the mesh kinds (V-MESH-FACTORY step 5: qchem.Mesh no longer re-exports it)
import qchem.Mesh.Radial;   // MakeRadial (V-MESH-FACTORY step 5: qchem.Mesh.Quadrature no longer re-exports the radial factory)
import qchem.SpecialFunctions;   // SphericalBessel (libc++ has no std::sph_bessel; ours is gated in UTCommon against a reference table)
using namespace qchem;

using namespace qchem::Pseudopotential;

// integral_0^inf BetaR_p(r) j_l(q r) r^2 dr, on a fine log radial mesh (the weights fold in r^2).
static double BesselTransform(const HGH_SeparablePotential& sep, int Z, size_t p, int l, double q,
                              const qcMesh::RadialMesh& mesh)
{
    const rvec_t& R=mesh.R();  const rvec_t& W=mesh.W();
    double s=0;
    for (size_t i=0;i<R.size();i++)
        s += W[i] * sep.RadialR(Z,p,R[i]) * qchem::SpecialFunctions::SphericalBessel(l, q*R[i])[l];
    return s;
}

TEST(SeparablePotentialViews, RealBesselTransformMatchesReciprocal)
{
    const int Z=14;                                  // Si
    GTH_PP pp = GetGTH("Si", "LDA", 4);              // real HGH q4 parameters (local + KB-separable)
    const HGH_SeparablePotential& sep = pp.nonlocal;
    ASSERT_GT(sep.Count(Z), 0u);

    // Fine log mesh: the HGH projectors are Gaussians (decay within a few r_loc ~ a couple of bohr).
    qcMesh::RadialMesh mesh = qcMesh::MakeRadial({.radial=qcMesh::RadialKind::Log, .nRadial=4000,
                                                  .logStart=1e-4, .logStop=12.0});
    const double s4pi = std::sqrt(4.0*Pi);

    for (size_t p=0;p<sep.Count(Z);++p)
    {
        int l = sep.L(Z,p);
        for (double q : {0.5, 1.0, 2.0, 3.0, 5.0})
        {
            double lhs = BesselTransform(sep, Z, p, l, q, mesh);   // real view, transformed: beta~(q)
            double rhs = sep.RadialQ(Z, p, q) / s4pi;            // reciprocal view: Projector/sqrt(4pi)
            EXPECT_NEAR(lhs, rhs, 1e-3*std::fabs(rhs) + 1e-5)
                << "projector p=" << p << " (l=" << l << ") at q=" << q;
        }
    }
}

// Real GTH parameters that actually carry an f channel: Cs q9 has l=0,1,2 AND an l=3 projector (as do the
// lanthanides/actinides).  Before the table grew past l=2 this channel hit assert(false); here the real
// f-projector's two radial views are checked consistent, end to end on database parameters.
TEST(SeparablePotentialViews, CesiumFChannelBesselTransformMatchesReciprocal)
{
    const int Z=55;
    GTH_PP pp = GetGTH("Cs", "LDA", 9);
    const HGH_SeparablePotential& sep = pp.nonlocal;
    int maxl=0; for (size_t p=0;p<sep.Count(Z);++p) maxl=std::max(maxl, sep.L(Z,p));
    ASSERT_EQ(maxl, 3) << "Cs q9 should carry an l=3 (f) projector";

    qcMesh::RadialMesh mesh = qcMesh::MakeRadial({.radial=qcMesh::RadialKind::Log, .nRadial=4000,
                                                  .logStart=1e-4, .logStop=12.0});
    const double s4pi = std::sqrt(4.0*Pi);
    for (size_t p=0;p<sep.Count(Z);++p)
    {
        int l = sep.L(Z,p);
        for (double q : {0.5, 1.0, 2.0, 3.0, 5.0})
            EXPECT_NEAR(BesselTransform(sep, Z, p, l, q, mesh), sep.RadialQ(Z, p, q)/s4pi,
                        1e-3*std::fabs(sep.RadialQ(Z,p,q)/s4pi) + 1e-5)
                << "Cs projector p=" << p << " (l=" << l << ") at q=" << q;
    }
}

// Exercise EVERY tabulated momentum-space polynomial Q_i^l -- in particular the higher projectors (l=1 i=2,
// l=2 i=1) and the f channel (l=3 i=0,1) that the analytic HGH table grew to cover.  A DIAGONAL h-matrix
// makes each KB projector a PURE single radial p_i^l (the eigenvectors are unit vectors), so the same
// real<->reciprocal Bessel-transform identity validates each Q_i^l individually.  (The real-space p_i^l is
// general in (l,i); this pins the matching closed-form Q_i^l, the part that was hand-tabulated.)
TEST(SeparablePotentialViews, AllChannelsBesselTransformMatchesReciprocal)
{
    const int Z=1;
    const double rl=0.42;
    auto diag=[](std::initializer_list<double> ds){
        std::vector<std::vector<double>> h(ds.size(), std::vector<double>(ds.size(), 0.0));
        size_t k=0; for (double d:ds) { h[k][k]=d; ++k; } return h;
    };
    HGH_SeparablePotential sep(Z);
    sep.AddChannel(1, rl, diag({ 1.3, -0.7,  0.4}));   // l=1: i=0,1,2
    sep.AddChannel(2, rl, diag({-0.9,  0.5}));         // l=2: i=0,1
    sep.AddChannel(3, rl, diag({ 0.8, -0.6}));         // l=3: i=0,1 (the f channel)

    qcMesh::RadialMesh mesh = qcMesh::MakeRadial({.radial=qcMesh::RadialKind::Log, .nRadial=4000,
                                                  .logStart=1e-4, .logStop=12.0});
    const double s4pi = std::sqrt(4.0*Pi);
    ASSERT_EQ(sep.Count(Z), 7u);               // 3 + 2 + 2
    for (size_t p=0;p<sep.Count(Z);++p)
    {
        int l = sep.L(Z,p);
        for (double q : {0.5, 1.0, 2.0, 3.0, 5.0})
        {
            double lhs = BesselTransform(sep, Z, p, l, q, mesh);
            double rhs = sep.RadialQ(Z, p, q) / s4pi;
            EXPECT_NEAR(lhs, rhs, 1e-3*std::fabs(rhs) + 1e-5)
                << "synthetic projector p=" << p << " (l=" << l << ") at q=" << q;
        }
    }
}

// The real view's SCALE (V2.5, 2026-09-14): a consumer that quadratures <chi|beta_p> on a uniform grid sizes
// it from SharpnessR, so the answer must be the exponent the closed Gaussian form actually carries -- every
// term of channel p shares 1/2r_l^2 -- and a multi-species router must hand back the sub-model's, not its own.
TEST(SeparablePotentialViews, SharpnessRIsTheGaussianExponent)
{
    GTH_PP mn = GetGTH("Mn", "LDA", 7);
    const HGH_SeparablePotential& sep = mn.nonlocal;
    double sharpest=0.0;
    for (size_t p=0;p<sep.Count(25);++p)
    {
        const auto terms = sep.AsGaussians(25,p);
        ASSERT_FALSE(terms.empty());
        for (const auto& t : terms) EXPECT_DOUBLE_EQ(sep.SharpnessR(25,p), t.alpha) << "projector p=" << p;
        sharpest=std::max(sharpest, sep.SharpnessR(25,p));
    }
    EXPECT_NEAR(sharpest, 0.5/(0.328*0.328), 0.1);   // the d channel, r_l=0.328 -> 4.65 (the sharpest of the three)

    MultiSpecies_SeparablePotential multi;
    multi.Add(25, std::make_shared<const HGH_SeparablePotential>(sep));
    for (size_t p=0;p<sep.Count(25);++p) EXPECT_DOUBLE_EQ(multi.SharpnessR(25,p), sep.SharpnessR(25,p));
}

// The long range of an HGH local potential IS the potential of the Gaussian charge it reports, and the short
// terms it reports ARE its short range.  The closed-form molecular route reads only these two faces.
TEST(LocalPotentialViews, ClosedFormFacesReproduceTheField)
{
    const HGH_LocalPotential v(9, 7.0, 0.2185, -21.3, 3.07, 0.4, -0.05);
    const auto q=v.AsGaussianCharge(9);
    for (double r : {0.05, 0.3, 1.0, 4.0})
    {
        EXPECT_NEAR(v.ValueR(9,r,BasisSet::FieldRange::Long), -q.q*std::erf(std::sqrt(q.alpha)*r)/r, 1e-12);
        double s=0;
        for (const auto& t : v.AsGaussians(9,BasisSet::FieldRange::Short)) s+=t.c*std::pow(r,2*t.n)*std::exp(-t.alpha*r*r);
        EXPECT_NEAR(v.ValueR(9,r,BasisSet::FieldRange::Short), s, 1e-10);
    }
}

// OOD D13: a single-species model refuses another species, on both faces.  It used to ignore Z, so swept over a two-species cell it
// gave one species' physics at every site, with no diagnostic (the "V_long defect" retracted 2026-08-14).
TEST(SingleSpeciesPotentials, RefuseAnotherSpecies)
{
    const auto si=GetGTH("Si","LDA",4);
    EXPECT_NO_THROW(si.local.Zion(14));
    EXPECT_THROW(si.local.Zion(8), std::logic_error);
    EXPECT_THROW(si.local.FormFactorLong(8,1.0), std::logic_error);
    EXPECT_THROW(si.local.VlocShort(8,1.0), std::logic_error);
    EXPECT_NO_THROW(si.nonlocal.Count(14));
    EXPECT_THROW(si.nonlocal.Count(8), std::logic_error);
    EXPECT_THROW(si.nonlocal.RadialQ(8,0,1.0), std::logic_error);
}

// THE q-SLOPES (doc/Records/CellHalf_Design.md §5): every closed-form slope a plane-wave stress reads is the central difference of its
// own value -- the local field's dṽ/d(q²) on both ranges, and every KB projector's dβ̃/dq -- over real GTH parameters that carry 1-3
// projectors per channel up to l = 3 (Cs q9), and the two analytic demonstrators.
TEST(PseudopotentialSlopes, EveryQSlopeIsTheFiniteDifferenceOfItsValue)
{
    using BasisSet::FieldRange;
    for (const auto& [el, Z, q] : {std::tuple<const char*,int,int>{"Si",14,4}, {"F",9,7}, {"Na",11,9}, {"Cs",55,9}, {"Mn",25,7}})
    {
        const GTH_PP pp=GetGTH(el, "LDA", q);
        EXPECT_TRUE(pp.local.CanSlopeQ()) << el;
        EXPECT_TRUE(pp.nonlocal.CanSlopeQ()) << el;
        for (double q2 : {0.3, 1.7, 6.0, 25.0})
        {
            const double h=1e-5*q2;
            for (FieldRange r : {FieldRange::Long, FieldRange::Short, FieldRange::Full})
            {
                const double fd=(pp.local.ValueQ(Z,q2+h,r)-pp.local.ValueQ(Z,q2-h,r))/(2*h), an=pp.local.SlopeQ(Z,q2,r);
                EXPECT_NEAR(an, fd, 1e-6*std::max(1.0,std::fabs(fd))) << el << " local, range " << int(r) << ", q² " << q2;
            }
        }
        for (size_t p=0;p<pp.nonlocal.Count(Z);p++)
            for (double x : {0.0, 0.4, 1.3, 3.0, 6.0})
            {
                const double h=1e-6, lo=std::max(0.0,x-h), fd=(pp.nonlocal.RadialQ(Z,p,x+h)-pp.nonlocal.RadialQ(Z,p,lo))/(x+h-lo);
                EXPECT_NEAR(pp.nonlocal.RadialQSlope(Z,p,x), fd, 1e-5*std::max(1.0,std::fabs(fd)))
                    << el << " projector " << p << " (l=" << pp.nonlocal.L(Z,p) << ") at q " << x;
            }
    }
    const GaussianSmearedNucleus g(0.7);  const BareCoulomb c;  const GaussianProjector b(0.6, -1.3, 1);
    for (double q2 : {0.3, 2.0})
    {
        const double h=1e-5*q2;
        EXPECT_NEAR(g.SlopeQ(3,q2,FieldRange::Full), (g.ValueQ(3,q2+h,FieldRange::Full)-g.ValueQ(3,q2-h,FieldRange::Full))/(2*h), 1e-6);
        EXPECT_NEAR(c.SlopeQ(3,q2,FieldRange::Full), (c.ValueQ(3,q2+h,FieldRange::Full)-c.ValueQ(3,q2-h,FieldRange::Full))/(2*h), 1e-5);
        EXPECT_NEAR(b.RadialQSlope(3,0,q2), (b.RadialQ(3,0,q2+h)-b.RadialQ(3,0,q2-h))/(2*h), 1e-7);
    }
}
