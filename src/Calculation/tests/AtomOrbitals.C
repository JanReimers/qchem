// File: AtomOrbitals.C  An atom's orbitals in 3-D: a level's radial orbital times a real Y_lm, display only (OpenWork §2 "an honest atomic
// op(r)"; lane G 2026-12-11, AtomCalculation::MakeOrbitalField).
//
// THE GATES.
//  (1) Each level's partner is a unit-normalised 3-D function, and two levels of one NLManifold with different m are orthogonal (the angle
//      alone separates them: an open shell's per-m blocks may carry different radial factors).  Quadrature: a radial trapezoid times a
//      product angular rule (Gauss-Legendre in cos(theta) x uniform phi), exact for products of real harmonics up to l = 3.
//  (2) THE DENSITY IDENTITY: the run's own rho(r) -- the spherical radial density the SCF converged -- is, at every radius, the sum over
//      levels of f x the sphere's average of psi_m^2 (each level its own m).  So the field's sqrt(4 pi), its Y_lm normalisation and the
//      radial factor it borrows are the run's own.  Unpolarized (O) and polarized (B).
//  (3) A p partner is lobed (the point of the change), and (4) the refusals name their reason.
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>
import qchem.AtomCalculation;
import qchem.SCFParams;
import qchem.Types;
import qchem.ScalarFunction;
import qchem.Symmetry.Spin;

using namespace qchem;
namespace {

using Why=AtomCalculation::OrbitalFieldRefusal::Why;

//! An atom converged on its defaults: Z, polarized or not (an atom's spin is its configuration's: no multiplicity is stated).
std::unique_ptr<AtomCalculation> Atom(int Z, bool polarized)
{
    RunOptions o;
    if (polarized) o.spin=SpinGroup::Polarized;
    auto c=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, o)).TakeValue();
    EXPECT_TRUE(c->Converge()) << "the Z=" << Z << " atom must converge";
    return c;
}

// 8-point Gauss-Legendre on [-1, 1], and 16 uniform azimuths: exact on the sphere for real-harmonic products up to degree 7.
constexpr double kX[8]={-0.9602898564975363,-0.7966664774136267,-0.5255324099163290,-0.1834346424956498,
                         0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
constexpr double kW[8]={ 0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
                         0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
constexpr int kNp=16;

//! The sphere's AVERAGE of f g at radius r.
double SphereAverage(const ScalarFunction<double>& f, const ScalarFunction<double>& g, double r)
{
    double ang=0.0;
    for (int it=0; it<8; it++)
    {
        const double ct=kX[it], st=std::sqrt(1.0-ct*ct);
        for (int ip=0; ip<kNp; ip++)
        {
            const double ph=2.0*M_PI*(ip+0.5)/kNp;
            const rvec3_t p(r*st*std::cos(ph), r*st*std::sin(ph), r*ct);
            ang+=kW[it]*(2.0*M_PI/kNp)*f(p)*g(p);
        }
    }
    return ang/(4.0*M_PI);
}

//! \f$\int f g\,d^3r\f$: a radial trapezoid to 40 bohr of 4 pi r^2 x the sphere's average (O's first p virtuals are diffuse: 0.4 % of
//! their norm lies past 20 bohr, measured 2026-12-11).
double Overlap(const ScalarFunction<double>& f, const ScalarFunction<double>& g)
{
    const int nr=8000;
    const double rmax=40.0, h=rmax/nr;
    double sum=0.0;
    for (int ir=1; ir<=nr; ir++)
    {
        const double r=ir*h;
        sum+=(ir==nr ? 0.5 : 1.0)*h*4.0*M_PI*r*r*SphereAverage(f, g, r);
    }
    return sum;
}

//! The levels of \a A with l = \a l, in MakeLevels' order.
std::vector<size_t> LevelsWithL(const AtomCalculation& A, int l)
{
    std::vector<size_t> out;
    for (size_t i=0;i<A.MakeLevels().size();i++) if (A.LevelL(i)==l) out.push_back(i);
    return out;
}

//! Each level's own partner is normalised; two p levels with different m are orthogonal (O: its OCCUPIED 2p levels and the first p
//! virtual, split by m -- what a HOMO / LUMO view draws).
TEST(AtomOrbitals, PartnersAreOrthonormal)
{
    auto O=Atom(8, false);
    const auto L=O->MakeLevels();
    std::vector<size_t> p;
    for (size_t i : LevelsWithL(*O, 1)) if (L[i].occupation>0.0 || p.empty() || L[p.back()].occupation>0.0) p.push_back(i);
    ASSERT_GE(p.size(), 2u) << "O's 2p (split by m)";
    std::vector<std::unique_ptr<ScalarFunction<double>>> psi;
    std::vector<int> ms;
    for (size_t i : p)
    {
        const std::vector<int> P=O->LevelPartners(i);
        ASSERT_FALSE(P.empty());
        auto f=O->MakeOrbitalField(i, P.front());
        ASSERT_TRUE(f) << f.Error().details;
        psi.push_back(f.TakeValue());
        ms.push_back(P.front());
    }
    for (size_t a=0;a<psi.size();a++) for (size_t b=a;b<psi.size();b++)
        if (a==b || ms[a]!=ms[b])
            EXPECT_NEAR(Overlap(*psi[a], *psi[b]), a==b ? 1.0 : 0.0, 2e-5) << "levels " << p[a] << " (m=" << ms[a] << "), " << p[b] << " (m=" << ms[b] << ")";
    auto s=O->MakeOrbitalField(0, 0);   // 1s: spherical
    ASSERT_TRUE(s) << s.Error().details;
    EXPECT_NEAR(Overlap(**s, **s), 1.0, 2e-5);
}

//! THE DENSITY IDENTITY: rho(r) = sum_levels f x <psi_m^2>_sphere(r), each level its own m, at radii from the core to the tail.
void ExpectTheOrbitalsAverageToTheDensity(int Z, bool polarized)
{
    auto A=Atom(Z, polarized);
    const auto L=A->MakeLevels();
    const auto& rho=A->LastAttemptDensity();
    std::vector<std::unique_ptr<ScalarFunction<double>>> psi;
    std::vector<double> f;
    for (size_t i=0;i<L.size();i++)
    {
        if (L[i].occupation<=0.0) continue;
        auto F=A->MakeOrbitalField(i, A->LevelPartners(i).front());
        ASSERT_TRUE(F) << F.Error().details;
        psi.push_back(F.TakeValue());
        f.push_back(L[i].occupation);
    }
    for (double r : {0.05, 0.3, 0.9, 1.7, 3.2})
    {
        double sum=0.0;
        for (size_t j=0;j<psi.size();j++) sum+=f[j]*SphereAverage(*psi[j], *psi[j], r);
        const double want=rho(rvec3_t(0.0, 0.0, r));
        EXPECT_NEAR(sum, want, 1e-10*std::max(1.0, want)) << "at r = " << r;
    }
}
TEST(AtomOrbitals, OrbitalsAverageToTheDensity_UnPol) {ExpectTheOrbitalsAverageToTheDensity(8, false);}
TEST(AtomOrbitals, OrbitalsAverageToTheDensity_Pol)   {ExpectTheOrbitalsAverageToTheDensity(5, true);}

//! A p partner is LOBED: the real harmonic of the level's own m is x/r (m = 1), y/r (m = -1) or z/r (m = 0), so the orbital vanishes on
//! the plane normal to that axis and changes sign through it (B's occupied 2p, polarized: one electron, in m = 1).
TEST(AtomOrbitals, APPartnerIsLobed)
{
    auto B=Atom(5, true);
    const auto L=B->MakeLevels();
    bool seen=false;
    for (size_t i : LevelsWithL(*B, 1))
    {
        if (L[i].occupation<=0.0) continue;
        const int m=B->LevelPartners(i).front();
        auto f=B->MakeOrbitalField(i, m);
        ASSERT_TRUE(f) << f.Error().details;
        const rvec3_t axis = m==1 ? rvec3_t(1,0,0) : m==-1 ? rvec3_t(0,1,0) : rvec3_t(0,0,1);
        const rvec3_t off(0.3, 0.7, 0.5), onPlane=off-(off*axis)*axis;
        EXPECT_NEAR((**f)(onPlane), 0.0, 1e-14) << "m = " << m << ": zero on the nodal plane";
        EXPECT_LT((**f)(onPlane+axis)*(**f)(onPlane-axis), 0.0) << "m = " << m << ": odd through it";
        EXPECT_GT(std::abs((**f)(onPlane+axis)), 1e-4) << "and not zero off it";
        seen=true;
    }
    EXPECT_TRUE(seen) << "B has an occupied 2p level";
}

//! The ANALYTIC gradient (sqrt(4 pi) [grad phi Y + phi grad Y], controller 2026-12-11) is the central finite difference of the field, for s
//! and p levels of O and B, at points off the axes and at the nucleus (where a p orbital is linear).
TEST(AtomOrbitals, TheGradientIsTheFiniteDifference)
{
    for (int Z : {8, 5})
    {
        auto A=Atom(Z, Z==5);
        const auto L=A->MakeLevels();
        for (size_t i=0;i<L.size() && i<8;i++)
        {
            const int m=A->LevelPartners(i).front();
            auto f=A->MakeOrbitalField(i, m);
            ASSERT_TRUE(f) << f.Error().details;
            const auto& F=**f;
            for (const rvec3_t& r : {rvec3_t(0.31,0.17,-0.12), rvec3_t(-0.7,0.4,0.9), rvec3_t(1.3,-0.2,0.5), rvec3_t(0,0,0)})
            {
                // central FD, Richardson-extrapolated (4 D(h/2) - D(h))/3: at the nucleus a Slater p orbital's phi/r has a LINEAR term, so
                // a plain central difference there is off by ~zeta h
                auto D=[&](double h){ return rvec3_t((F(r+rvec3_t(h,0,0))-F(r-rvec3_t(h,0,0)))/(2*h),
                                                     (F(r+rvec3_t(0,h,0))-F(r-rvec3_t(0,h,0)))/(2*h),
                                                     (F(r+rvec3_t(0,0,h))-F(r-rvec3_t(0,0,h)))/(2*h)); };
                // at the nucleus psi(-h) = -psi(h) for a p level (nothing cancels), so a far smaller step is exact to roundoff there
                const double h=norm(r)==0.0 ? 1e-7 : 1e-5;
                const rvec3_t g=F.Gradient(r), fd=(4.0*D(h/2)-D(h))/3.0;
                const double scale=std::max(1.0, norm(fd));
                EXPECT_LT(norm(g-fd), 1e-6*scale) << "Z=" << Z << " level " << i << " (l=" << A->LevelL(i) << ", m=" << m << ") at " << r
                                                  << ": analytic " << g << " vs FD " << fd;
            }
        }
    }
}

TEST(AtomOrbitals, RefusalsNameTheirReason)
{
    auto O=Atom(8, false);
    const auto L=O->MakeLevels();
    auto far=O->MakeOrbitalField(L.size(), 0);
    ASSERT_FALSE(far);
    EXPECT_EQ(far.Error().why, Why::OutOfRange);
    auto bigM=O->MakeOrbitalField(0, 1);   // level 0 is 1s: l = 0
    ASSERT_FALSE(bigM);
    EXPECT_EQ(bigM.Error().why, Why::OutOfRange);
    for (size_t i : LevelsWithL(*O, 1))   // a split p level refuses the partners its block does not hold
    {
        const auto P=O->LevelPartners(i);
        if (P.size()==3) continue;
        int other=-1;
        while (std::find(P.begin(), P.end(), other)!=P.end()) other++;
        auto np=O->MakeOrbitalField(i, other);
        ASSERT_FALSE(np);
        EXPECT_EQ(np.Error().why, Why::NoPartner);
        break;
    }
    auto none=AtomCalculation::Prepare(AtomSetup::Resolve(8, 0, RunOptions{})).TakeValue();
    auto noState=none->MakeOrbitalField(0, 0);
    ASSERT_FALSE(noState);
    EXPECT_EQ(noState.Error().why, Why::NoState);
}

} // namespace

