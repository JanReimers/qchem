// File: Hamiltonian/tests/Dispersion.C  qchem.Hamiltonian.Dispersion: the D3 evaluation in the CODE's conventions (lattice vectors as
// columns, the force = minus the gradient, the virial dE/dε not divided by Ω) and its radius convergence (doc/Pins.md pin 1).
//
// The library's own conventions are pinned by cmake/Dftd3Smoke.cpp (its CLI and finite differences, lane G).  These gates check OUR
// mapping onto them -- a transposed lattice or a sign slip would pass the smoke and fail here -- by finite differences of OUR EvaluateD3 in
// OUR coordinates.  Without simple-dftd3 in the build, every evaluation must be a refusal naming the fix (lane G's ruling): the first gate
// asserts that refusal, and the gates that need the library's numbers SKIP saying "not built" (a build without an OPTIONAL dependency is not
// a failure; controller 2026-12-03, after the cloud toolchain image ran the short tier without it).
#include <gtest/gtest.h>
import std.compat;
import qchem.Hamiltonian.Dispersion;
import qchem.Types;

using namespace qchem;
using namespace qchem::Hamiltonian;

namespace
{
// CoO₂ O1 (lane H's QE relax: a 2.826 Å, c 4.921 Å), Co and one O pushed off their sites so no gradient or virial component vanishes by
// symmetry; the cell is sheared a little for the same reason (a hexagonal cell's virial is otherwise diagonal).
D3Geometry CoO2()
{
    const double bohr=0.529177210903, a=2.826/bohr, c=4.921/bohr, z=0.23;
    rmat3d_t A(a, -a/2, 0.3,
               0, a*std::sqrt(3.0)/2, -0.2,
               0, 0, c);   // columns are the lattice vectors (row-major ctor: A(1,1) A(1,2) A(1,3) / A(2,·) / A(3,·))
    D3Geometry g;
    g.lattice=A;
    const double frac[3][3]={{0.0,0.0,0.0},{1.0/3,2.0/3,z},{2.0/3,1.0/3,-z}};
    g.Z={27,8,8};
    g.R.resize(3);
    for (size_t n=0;n<3;n++) g.R[n]=A*rvec3_t(frac[n][0],frac[n][1],frac[n][2]);
    g.R[0]+=rvec3_t(0.05,-0.03,0.02); g.R[1]+=rvec3_t(0.02,0.04,-0.01);
    return g;
}
// The PBE D3(BJ) fit (Grimme, Ehrlich & Goerigk 2011, 10.1002/jcc.21759), two-body or with ATM.
D3Params PBE(bool atm)
{
    D3Params p; p.s6=1.0; p.s8=0.7875; p.a1=0.4289; p.a2=4.4407; p.s9=atm ? 1.0 : 0.0; p.alp=14.0; p.functional="pbe";
    return p;
}
constexpr double kR2=60.0, kR3=40.0;   // fixed radii: the finite differences must not move the radius
}

// Without the library: every evaluation is a refusal naming the fix.  With it: the evaluation is the library's at OUR parameter record (the
// library's own PBE loader, three-body off, gives the same numbers to roundoff -- the two-body "D3(BJ)" is s9 = 0, stated).
TEST(Dispersion, OurParameterRecordIsTheLibrarysOwnPBEFitAndTwoBodyIsAtmOff)
{
    const D3Geometry g=CoO2();
    if (!D3Available())
    {
        const auto r=EvaluateD3(g, PBE(false), 1e-6);
        ASSERT_FALSE(r);
        EXPECT_NE(r.Error().find("scripts/deps-install"),std::string::npos) << r.Error();
        return;
    }
    for (bool atm : {false, true})
    {
        const auto ours=EvaluateD3AtRadius(g, PBE(atm), kR2, kR3);
        const auto lib =EvaluateD3LibraryParams(g, "pbe", atm, kR2, kR3);
        ASSERT_TRUE(ours) << ours.Error(); ASSERT_TRUE(lib) << lib.Error();
        EXPECT_NEAR(ours->energy, lib->energy, 1e-14) << "atm " << atm;
        for (size_t a=0;a<3;a++) EXPECT_NEAR(norm(ours->gradient[a]-lib->gradient[a]), 0.0, 1e-14);
        for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) EXPECT_NEAR(ours->virial(i,j), lib->virial(i,j), 1e-14);
        EXPECT_LT(ours->energy, 0.0) << "dispersion binds";
    }
    const auto two=EvaluateD3AtRadius(g, PBE(false), kR2, kR3), three=EvaluateD3AtRadius(g, PBE(true), kR2, kR3);
    EXPECT_GT(std::fabs(two->energy-three->energy), 1e-7) << "the ATM term is really off in D3(BJ) and on in D3(BJ)-ATM";
}

// THE CN RADIUS IS HARD (it is the model's, Dispersion.C): a strain h carries ~4π r_cn² (h r_cn) n N ≈ 3 pairs across r_cn = 40 bohr here
// (n = 0.014 bohr^-3, N = 3, h = 1e-4), each moving a coordination number by the counting function's floor 1.1e-7, so E jumps by
// (pairs) x 1.1e-7 x |dE/dCN| and its central difference by that over 2h -- no boundary term in the analytic virial covers it.  MEASURED
// (2026-12-02): 1.8e-8 Ha on the c-axis strain (the shortest period), < 1e-9 on every other component and on every gradient (the hard
// CN radius is the reference implementation's too).  The gate allows 2.5x the measured worst.
constexpr double kCNJump=5e-8;

// THE CONVENTIONS by finite differences of OUR evaluation in OUR coordinates: dE/dR_A = the returned gradient; dE/dε_ab under R -> (1+ε)R and
// A -> (1+ε)A (A's columns) = the returned virial (symmetric ε).  Central differences, h = 1e-4: the truncation error is O(h^2 E''') ~ 1e-9.
TEST(Dispersion, TheGradientAndVirialAreTheFiniteDifferencesOfTheEnergyInOurCoordinates)
{
    if (!D3Available()) GTEST_SKIP() << "not built: " << D3Unavailable() << " (the refusal is gated by the test above)";
    const D3Geometry g0=CoO2();
    for (bool atm : {false, true})
    {
        const D3Params p=PBE(atm);
        const auto r0=EvaluateD3AtRadius(g0, p, kR2, kR3);
        ASSERT_TRUE(r0) << r0.Error();
        auto E=[&](const D3Geometry& g){ return EvaluateD3AtRadius(g, p, kR2, kR3)->energy; };
        const double h=1e-4;
        for (size_t a=0;a<3;a++)
            for (int k=0;k<3;k++)
            {
                D3Geometry gp=g0, gm=g0;
                double& xp = k==0 ? gp.R[a].x : k==1 ? gp.R[a].y : gp.R[a].z;
                double& xm = k==0 ? gm.R[a].x : k==1 ? gm.R[a].y : gm.R[a].z;
                xp+=h; xm-=h;
                const double fd=(E(gp)-E(gm))/(2*h);
                const double an = k==0 ? r0->gradient[a].x : k==1 ? r0->gradient[a].y : r0->gradient[a].z;
                EXPECT_NEAR(an, fd, 1e-8) << "atom " << a << " direction " << k << " atm " << atm;
            }
        for (size_t i=1;i<=3;i++)
            for (size_t j=i;j<=3;j++)
            {
                auto strained=[&](double e)
                {
                    rmat3d_t F(1,0,0, 0,1,0, 0,0,1);
                    if (i==j) F(i,j)+=e; else { F(i,j)+=e/2; F(j,i)+=e/2; }
                    D3Geometry g=g0;
                    for (size_t n=0;n<g.R.size();n++) g.R[n]=F*g.R[n];
                    g.lattice=F*(*g0.lattice);
                    return g;
                };
                const double fd=(E(strained(h))-E(strained(-h)))/(2*h);
                EXPECT_NEAR(r0->virial(i,j), fd, kCNJump) << "virial (" << i << "," << j << ") atm " << atm;
                EXPECT_NEAR(r0->virial(i,j), r0->virial(j,i), 1e-12) << "symmetric";
            }
    }
}

// THE RADIUS (doc/Pins.md pin 1): EvaluateD3 grows the sum's radius until one step changes E and tr V by <= eps/2 per atom, so the radius
// grows as eps falls and two eps levels agree to the looser one.  A finite structure (no lattice) converges at the first step past its size,
// with no virial.
TEST(Dispersion, TheRealSpaceSumIsConvergedToEpsNotCut)
{
    if (!D3Available()) GTEST_SKIP() << "not built: " << D3Unavailable();
    const D3Geometry g=CoO2();
    const auto loose=EvaluateD3(g, PBE(false), 1e-6), tight=EvaluateD3(g, PBE(false), 1e-9);
    ASSERT_TRUE(loose) << loose.Error(); ASSERT_TRUE(tight) << tight.Error();
    std::cout << "[D3 radius] eps 1e-6: " << loose->radius2 << " bohr, E " << std::setprecision(12) << loose->energy
              << "; eps 1e-9: " << tight->radius2 << " bohr, E " << tight->energy << std::endl;
    EXPECT_GT(tight->radius2, loose->radius2) << "a tighter eps sums further";
    EXPECT_LT(std::fabs(loose->energy-tight->energy)/3.0, 1e-6) << "the loose sum is within its eps of the tight one";
    EXPECT_LE(2*tight->tailBound, 1e-9);
    D3Geometry mol=g; mol.lattice.reset();
    const auto m=EvaluateD3(mol, PBE(false), 1e-12);
    ASSERT_TRUE(m) << m.Error();
    EXPECT_EQ(m->tailBound, 0.0) << "a finite structure: no pair beyond the first radius";
    for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) EXPECT_EQ(m->virial(i,j), 0.0);
}

// THE ORACLE: Quantum ESPRESSO's D3(BJ) (vdw_corr='dft-d3', dftd3_version=4 -- its port of Grimme's own dftd3 code, an implementation
// independent of simple-dftd3) on lane H's two cathode cells, SHEARED and DISPLACED so no force or stress component vanishes by symmetry,
// two-body (dftd3_threebody=.false.) and with ATM (.true.).  QE sums with HARD radii, √9000 bohr two-body and the 40 bohr coordination
// radius three-body (QE dft-d3/api.f90 rthr, cn_thr; its input has no knob), so the like-for-like comparison is OUR evaluation at those hard
// radii.  RECORDS: ~/Code/qe-runs/{CoO2,LiCoO2}/d3oracle_tb{false,true}.{in,out} (2026-12-02, pw.x, Γ, 30 Ry: D3 depends on the geometry
// alone).  Tolerances are half of QE's last printed digit: E to 1e-8 Ry, forces to 1e-8 Ry/bohr, the stress to 0.01 kbar (QE's sigma = -V/Ω).
namespace
{
struct QEPoint { bool atm; double E_Ry; std::vector<std::array<double,3>> F_Ry; double sigma_kbar[3][3]; };
void ExpectQE(const char* cell, const D3Geometry& g, const QEPoint& o)
{
    const rmat3d_t& A=*g.lattice;
    const double Omega=std::fabs(A(1,1)*(A(2,2)*A(3,3)-A(2,3)*A(3,2))-A(1,2)*(A(2,1)*A(3,3)-A(2,3)*A(3,1))+A(1,3)*(A(2,1)*A(3,2)-A(2,2)*A(3,1)));
    const double kbarPerHaBohr3=2.9421015697e5;
    const auto r=EvaluateD3AtRadius(g, PBE(o.atm), std::sqrt(9000.0), 40.0, D3Radius::Hard);
    ASSERT_TRUE(r) << r.Error();
    std::cout << "[D3 vs QE] " << cell << " atm " << o.atm << std::setprecision(10) << ": E " << 2*r->energy << " Ry (QE " << o.E_Ry << ")" << std::endl;
    EXPECT_NEAR(2*r->energy, o.E_Ry, 1e-8) << cell << " atm " << o.atm;
    ASSERT_EQ(o.F_Ry.size(), g.Z.size());
    for (size_t a=0;a<g.Z.size();a++)
    {
        const rvec3_t F=-2.0*r->gradient[a];   // Ry/bohr, the force
        EXPECT_NEAR(F.x, o.F_Ry[a][0], 1e-8) << cell << " atom " << a << " atm " << o.atm;
        EXPECT_NEAR(F.y, o.F_Ry[a][1], 1e-8) << cell << " atom " << a << " atm " << o.atm;
        EXPECT_NEAR(F.z, o.F_Ry[a][2], 1e-8) << cell << " atom " << a << " atm " << o.atm;
    }
    for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++)
        EXPECT_NEAR(-r->virial(i,j)/Omega*kbarPerHaBohr3, o.sigma_kbar[i-1][j-1], 0.01) << cell << " sigma (" << i << "," << j << ") atm " << o.atm;
}
// LiCoO2 R-3m (lane H's QE cell, ~/Code/qe-runs/LiCoO2/k6_400_U0.in: ibrav 5, a 9.353622 bohr, cos α 0.838532, z_O 0.2396), sheared and
// displaced as the records state: Cartesian bohr, columns of A the lattice vectors.
D3Geometry LiCoO2()
{
    D3Geometry g;
    g.lattice=rmat3d_t( 2.657712813866, 0.000000000000,-2.507712813866,
                       -1.634431208514, 3.068862417029,-1.534431208514,
                        8.835854683291, 8.835854683291, 8.835854683291);
    g.Z={27,3,8,8};
    g.R.resize(4);
    g.R[0]=rvec3_t( 0.115000000000,-0.070000000000,13.283782024936);
    g.R[1]=rvec3_t(-0.030000000000, 0.050000000000, 0.010000000000);
    g.R[2]=rvec3_t( 0.055940000000,-0.013960000000, 6.311212346350);
    g.R[3]=rvec3_t( 0.114060000000,-0.076040000000,20.156351703523);
    return g;
}
}

TEST(Dispersion, D3BJMatchesQuantumEspressosOwnD3OnCoO2AndLiCoO2TwoBodyAndWithATM)
{
    if (!D3Available()) GTEST_SKIP() << "not built: " << D3Unavailable();
    ExpectQE("CoO2", CoO2(), {false, -0.02949701, {{ 0.00000384,-0.00000526, 0.00000892},{ 0.00000305,-0.00000045, 0.00024666},{-0.00000688, 0.00000571,-0.00025558}},
                                                  {{-19.60,-0.05,-0.00},{-0.05,-19.63, 0.01},{-0.00, 0.01,-20.26}}});
    ExpectQE("CoO2", CoO2(), {true,  -0.02784412, {{ 0.00000361,-0.00000497, 0.00000888},{ 0.00000284,-0.00000047, 0.00024847},{-0.00000645, 0.00000545,-0.00025734}},
                                                  {{-17.40,-0.04,-0.00},{-0.04,-17.42, 0.01},{-0.00, 0.01,-18.05}}});
    ExpectQE("LiCoO2", LiCoO2(), {false, -0.06954534, {{ 0.00000619,-0.00000708, 0.00000268},{-0.00000765, 0.00000799, 0.00000835},
                                                       { 0.00001066, 0.00000981, 0.00011843},{-0.00000920,-0.00001071,-0.00012945}},
                                                      {{-49.96,-0.06, 0.04},{-0.06,-49.82, 0.02},{ 0.04, 0.02,-49.86}}});
    ExpectQE("LiCoO2", LiCoO2(), {true,  -0.06283810, {{ 0.00000614,-0.00000678, 0.00000171},{-0.00000695, 0.00000715, 0.00000978},
                                                       { 0.00001065, 0.00001033, 0.00013698},{-0.00000984,-0.00001070,-0.00014847}},
                                                      {{-40.44,-0.06, 0.05},{-0.06,-40.31, 0.03},{ 0.05, 0.03,-40.64}}});
}
