#include <cmath>
#include <algorithm>
#include <memory>
#include <memory>
#include <vector>
#include <ranges>
#include <algorithm>
#include <iterator>
#include "gtest/gtest.h"

using std::cout;
using std::endl;

import qchem.Structure;
import qchem.Constants;   // Pi
import qchem.Symmetry.Group;   // HasLattice, kAdmissionTolerance (is the structure periodic?)
import qchem.UnitCell;
import qchem.Structure.Report;   // ReportStructure
import qchem.Reporting;
import qchem.Lattice_3D;
import qchem.Ewald;
import qchem.Matrix3D;   // Matrix3D (the rhombohedral MnO AFM-II cell, EwaldFarApartHomeAtoms)
import qchem.Types;   // rvec_t
import qchem.LatticePoints;   // LatticePointsInSphere (V-STRUCTURE-ISP F2: images off the cell)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
using namespace qchem;

//  The storage-agnostic index iterator must model a full forward iterator so
//  that range-based for AND the C++20 <ranges> adaptors both work on it.
static_assert(std::forward_iterator<SiteRange::iterator>);
static_assert(std::ranges::forward_range<SiteRange>);

class StructureTests : public ::testing::Test
{};

TEST_F(StructureTests, Atom)
{
    Atom B(5,0);
    Atom F_minus(9,-1);
    Atom Na_plus(11,1,{1,1,1});
    EXPECT_EQ(B.GetNumElectrons(),5);
    EXPECT_EQ(F_minus.GetNumElectrons(),10);
    EXPECT_EQ(Na_plus.GetNumElectrons(),10);
  
}

TEST_F(StructureTests, AtomValueSemantics)
{
    //  With the dummy/self-pointer kludge gone, an Atom is a plain value type:
    //  it can be stored by value and relocated (vector growth moves elements),
    //  and it still iterates as a one-element structure consisting of itself.
    Atom na(11,1,{1,2,3});
    std::vector<Atom> v;
    for (int i=0;i<8;i++) v.push_back(na); //Forces reallocation -> moves.
    v[2].MoveSites({{7,8,9}});
    EXPECT_EQ(v[0].Sites()[0].R,rvec3_t(1,2,3));
    EXPECT_EQ(v[2].Sites()[0].R,rvec3_t(7,8,9));
    EXPECT_EQ(v[2].GetNumAtoms(),1u);
    for (const Site& a : v[2].Sites()) EXPECT_EQ(a.R,rvec3_t(7,8,9)); //self-range after moves.
}

TEST_F(StructureTests, RangeIteration)
{
    Molecule h2o;
    h2o.Insert(Site{8, {0,0,0}});
    h2o.Insert(Site{1, {0,0,1}});
    h2o.Insert(Site{1, {0,1,0}});

    //  Plain range-based for over the read-only site view.
    int n=0,Zsum=0;
    for (const Site& a : h2o.Sites()) {n++; Zsum+=a.Z;}
    EXPECT_EQ(n,3);
    EXPECT_EQ(Zsum,10);

    //  C++20 <ranges> adaptors now compose on a Structure with no storage exposed.
    EXPECT_EQ(std::ranges::count_if(h2o.Sites(),[](const Site& a){return a.Z==1;}),2);
    auto Zs=h2o.Sites() | std::views::transform([](const Site& a){return a.Z;});
    EXPECT_EQ(std::ranges::max(Zs),8);
}

TEST_F(StructureTests, UnitCell)
{
    //  Geometry is compared with EXPECT_NEAR: A-matrix vs metric-tensor routes
    //  to the same value differ at the ULP level, which is physically irrelevant.
    UnitCell cubic(4,4,4,90,90,90);
    EXPECT_NEAR(cubic.GetCellVolume(),64,1e-9);
    EXPECT_NEAR(cubic.GetMinimumCellEdge(),4,1e-9);
    EXPECT_NEAR(cubic.GetDistance(rvec3_t{1,1,1}),4*sqrt(3),1e-9);
    EXPECT_EQ(LatticePointBounds(cubic, 9),Vector3D<int>(3,3,3));
    rvec3_t rc=cubic.ToCartesian({0.5,0.5,0.5}); // r = A f
    EXPECT_NEAR(rc.x,2,1e-12); EXPECT_NEAR(rc.y,2,1e-12); EXPECT_NEAR(rc.z,2,1e-12);

    UnitCell ortho(4,5,6,90,90,90);
    EXPECT_NEAR(ortho.GetCellVolume(),120,1e-9);
    EXPECT_NEAR(ortho.GetMinimumCellEdge(),4,1e-9);
    EXPECT_NEAR(ortho.GetDistance(rvec3_t{1,1,1}),sqrt(4*4+5*5+6*6),1e-9);
    EXPECT_EQ(LatticePointBounds(ortho, 9),Vector3D<int>(3,2,2));
    rvec3_t ro=ortho.ToCartesian({1,1,1});
    EXPECT_NEAR(ro.x,4,1e-12); EXPECT_NEAR(ro.y,5,1e-12); EXPECT_NEAR(ro.z,6,1e-12);

    UnitCell tri(4,5,6,80,95,75);
    EXPECT_NEAR(tri.GetCellVolume(),113.04412274615466,1e-9);
    EXPECT_NEAR(tri.GetMinimumCellEdge(),4,1e-9);
    EXPECT_NEAR(tri.GetDistance(rvec3_t{1,1,1}),9.6740982428456377,1e-9);
    EXPECT_EQ(LatticePointBounds(tri, 12),Vector3D<int>(4,3,3)); //interplanar spacing, not edge length

    //  Reciprocal cell B = 2π A⁻ᵀ: volume is (2π)³/V, and reciprocal-of-
    //  reciprocal returns the original cell (the 2π convention round-trips).
    CellGeometry recip=tri.MakeReciprocal();
    EXPECT_NEAR(recip.GetCellVolume(),pow(2*Pi,3)/tri.GetCellVolume(),1e-12);
    CellGeometry back=recip.MakeReciprocal();
    EXPECT_NEAR(back.GetCellVolume(),tri.GetCellVolume(),1e-9);
    EXPECT_NEAR(back.GetDistance({1,0,0}),tri.GetDistance({1,0,0}),1e-9);
    EXPECT_NEAR(back.GetDistance({1,1,1}),tri.GetDistance({1,1,1}),1e-9);
}

TEST_F(StructureTests, Lattice_3D)
{
    double a_0=0.529177; //Ångstrom
    UnitCell SiCell(5.43/a_0); //Convert Ångstrom to atomic units a.u.
    SiCell.Insert(Site{14, rvec3_t{ 0, 0, 0}});
    SiCell.Insert(Site{14, rvec3_t{.5,.5, 0}});
    SiCell.Insert(Site{14, rvec3_t{ 0,.5,.5}});
    SiCell.Insert(Site{14, rvec3_t{.5, 0,.5}});
    SiCell.Insert(Site{14, rvec3_t{.25,.25,.25}});
    SiCell.Insert(Site{14, rvec3_t{.75,.75,.25}});
    SiCell.Insert(Site{14, rvec3_t{.25,.75,.75}});
    SiCell.Insert(Site{14, rvec3_t{.75,.25,.75}});
    Lattice_3D Si(SiCell,ivec3_t(2,2,2));
    // cout << "Si lattice = " << Si << endl;
    EXPECT_EQ(SiCell.GetNumAtoms(),8);
    EXPECT_EQ(SiCell.GetNuclearCharge(),8*14);
    EXPECT_EQ(SiCell.GetNetCharge(),0);
    EXPECT_EQ(SiCell.GetNumElectrons(),8*14);
    EXPECT_NEAR(Si.GetLatticeVolume(),pow(2*5.43/a_0,3),1e-6); //2x2x2 supercell = (2*edge)^3
    EXPECT_EQ(Si.GetNumSites(),64);
    EXPECT_EQ(Si.GetNumBasisSites(),8);
    EXPECT_EQ(Si.GetNumUnitCells(),8);
    EXPECT_EQ(Si.GetSiteNumber (rvec3_t(1.75,0.75,1.25)),45);
    EXPECT_EQ(Si.GetBasisNumber(rvec3_t(1.75,0.75,1.25)),5);
    EXPECT_EQ(Si.GetBasisNumber(13),5);

    for (size_t i=0;i<Si.GetNumSites();i++)
        EXPECT_EQ(Si.GetSiteNumber(Si.GetCoordinate(i)),i);
 
    //  Reciprocal lattice: a distinct type now (no longer a punned Lattice).
    double Emax=2.0;
    ReciprocalLattice Rl=Si.Reciprocal();
    EXPECT_NEAR(Rl.GetCell().GetCellVolume(),pow(2*Pi,3)/SiCell.GetCellVolume(),1e-9);
    std::vector<ivec3_t> Gs=Rl.GetGVectors(Emax);
    EXPECT_GT(Gs.size(),1u);
    for (auto m:Gs) EXPECT_LT(Rl.GetGLength(m),Emax);

    //  Brillouin-zone sampling: a 2x2x2 Monkhorst-Pack (Γ-centred) grid, weights sum to 1.
    KMesh ks=Si.MakeKMesh();
    EXPECT_EQ(ks.size(),8u);
    double wsum=0; for (auto& kp:ks) wsum+=kp.weight;
    EXPECT_NEAR(wsum,1.0,1e-12);
}

//================================ Ewald ion-ion sum ====================================================

// The split parameter η is a pure convergence knob: a correct Ewald total is η-INDEPENDENT.  This only
// holds if the real, reciprocal, self, and background terms all carry the right coefficients and signs,
// so it is a strong end-to-end correctness check.  Silicon (covalent, two +4 ion cores, FCC primitive).
TEST_F(StructureTests, EwaldEtaIndependence)
{
    FCCUnitCell si(10.26);                 // Si lattice constant in bohr
    si.AddAtom(14,{0.0,0.0,0.0});
    si.AddAtom(14,{0.25,0.25,0.25});
    rvec_t q{4.0,4.0};                      // Zion = 4 per Si (covalent: both cores positive)

    double eAuto=EwaldEnergy(si,q);         // balanced default η
    double eLo  =EwaldEnergy(si,q,0.15);    // under-split (real sum reaches far)
    double eHi  =EwaldEnergy(si,q,0.50);    // over-split (reciprocal sum reaches far)
    cout << "Si FCC ion-ion Ewald (Zion=4): " << eAuto << " Ha  (η-scan "
         << eLo << " / " << eHi << ")\n";
    // η-independence to ~1e-8: for a NET-CHARGED cell (Q=8 here) the η-dependent background term
    // (~-5 Ha) cancels against the real/reciprocal sums, costing ~8 digits in double precision; the
    // neutral CsCl test below has no such cancellation and agrees to machine precision.
    EXPECT_NEAR(eAuto,eLo,1e-7);
    EXPECT_NEAR(eAuto,eHi,1e-7);
    EXPECT_LT(eAuto,0.0);                    // ion-ion Madelung energy is negative

    // Rigid translation of the whole basis leaves the lattice energy unchanged.
    FCCUnitCell si2(10.26);
    si2.AddAtom(14,{0.10,0.20,0.30});
    si2.AddAtom(14,{0.35,0.45,0.55});
    EXPECT_NEAR(EwaldEnergy(si2,q),eAuto,1e-9);
}

// THE ION-ION FORCES (GeometryOptimizationPlan §13.2; lane B 2026-11-08): EwaldForces against the central difference of EwaldEnergy on a
// distorted Si cell (net charge 8) and a distorted neutral CsCl cell, η-independent, summing to zero; and the finite pair sum's
// IonIonForces against the FD of its IonIonEnergy.  The energy's own truncation (e^{-34}) and the FD's h²/6 |E‴| at h = 1e-4 put the
// difference far below 1e-7.
TEST_F(StructureTests, EwaldForcesAreTheFiniteDifferenceOfTheEnergyAndEtaIndependent)
{
    auto check=[](const UnitCell& cell, const rvec_t& q, const char* what)
    {
        const std::vector<rvec3_t> F=EwaldForces(cell,q), Flo=EwaldForces(cell,q,0.15), Fhi=EwaldForces(cell,q,0.50);
        std::vector<rvec3_t> R; cell.ForEachSite([&](int, const rvec3_t& r, bool){ R.push_back(r); });
        const double h=1e-4; rvec3_t sum(0,0,0); double largest=0.0;
        for (size_t a=0;a<R.size();a++)
        {
            sum+=F[a];
            EXPECT_LT(norm(F[a]-Flo[a]), 1e-8) << what << ": η-independence, atom " << a;
            EXPECT_LT(norm(F[a]-Fhi[a]), 1e-8) << what << ": η-independence, atom " << a;
            for (int k=0;k<3;k++)
            {
                auto E=[&](double s){ auto Rs=R; (k==0 ? Rs[a].x : k==1 ? Rs[a].y : Rs[a].z)+=s;
                                      std::shared_ptr<Structure> m=cell.Clone(); m->MoveSites(Rs);
                                      return EwaldEnergy(dynamic_cast<const UnitCell&>(*m),q); };
                const double fd=-(E(h)-E(-h))/(2*h), an = k==0 ? F[a].x : k==1 ? F[a].y : F[a].z;
                EXPECT_NEAR(an, fd, 1e-7*std::max(1.0,std::fabs(fd))) << what << ", atom " << a << " axis " << k;
                largest=qchem::NanMax(largest, std::fabs(fd));
            }
        }
        EXPECT_GT(largest, 1e-3) << what << ": the distorted cell has forces (far above the 1e-7 gate, so a sign would show)";
        EXPECT_LT(norm(sum), 1e-9) << what << ": the forces sum to zero";
    };
    FCCUnitCell si(10.26);
    si.AddAtom(14,{0.0,0.0,0.0});
    si.AddAtom(14,{0.27,0.24,0.26});
    check(si, rvec_t{4.0,4.0}, "Si");
    UnitCell cscl(7.0);
    cscl.AddAtom(55,{0.0,0.0,0.0});
    cscl.AddAtom(17,{0.53,0.46,0.51});
    check(cscl, rvec_t{1.0,-1.0}, "CsCl");
    // The structure's own face routes to the same sums: Ewald for a cell, the pair sum's closed form for a molecule.
    const auto Fsi=si.IonIonForces([](int){return 4.0;});
    const auto Esi=EwaldForces(si, rvec_t{4.0,4.0});
    for (size_t a=0;a<Esi.size();a++) EXPECT_LT(norm(Fsi[a]-Esi[a]), 1e-14);
    Molecule m; m.Insert(Site{8,rvec3_t(0,0,0.1)}); m.Insert(Site{1,rvec3_t(0,1.4,-0.9)}); m.Insert(Site{1,rvec3_t(0.2,-1.3,-0.8)});
    auto zid=[](int Z){return double(Z);};
    const auto Fm=m.IonIonForces(zid);
    std::vector<rvec3_t> R; m.ForEachSite([&](int, const rvec3_t& r, bool){ R.push_back(r); });
    for (size_t a=0;a<R.size();a++) for (int k=0;k<3;k++)
    {
        auto E=[&](double s){ auto Rs=R; (k==0 ? Rs[a].x : k==1 ? Rs[a].y : Rs[a].z)+=s; std::shared_ptr<Structure> c=m.Clone(); c->MoveSites(Rs); return c->IonIonEnergy(zid); };
        const double fd=-(E(1e-5)-E(-1e-5))/(2e-5), an = k==0 ? Fm[a].x : k==1 ? Fm[a].y : Fm[a].z;
        EXPECT_NEAR(an, fd, 1e-7*std::max(1.0,std::fabs(fd))) << "molecule, atom " << a << " axis " << k;
    }
}

// THE ION-ION VIRIAL (doc/Records/CellHalf_Design.md §5; user ruling §6.2, 2026-11-10): EwaldVirial against the central difference of
// EwaldEnergy under each of the nine strain components ε_ij (A → (1+ε)A, the fractional positions held), on the same distorted Si and CsCl
// cells; η-independent; symmetric (a rotation moves nothing); and the pair sum's IonIonVirial against the FD of a strained water.
TEST_F(StructureTests, EwaldVirialIsTheStrainFiniteDifferenceOfTheEnergyAndEtaIndependent)
{
    auto strained=[](const Matrix3D<double>& Fm, const UnitCell& cell)
    {
        UnitCell s(Fm*cell.GetCellMatrix());
        cell.ForEachSite([&](int Z, const rvec3_t& r, bool){ s.AddAtom(Z, cell.ToFractional(r)); });
        return s;
    };
    auto check=[&](const UnitCell& cell, const rvec_t& q, const char* what)
    {
        const rmat3d_t V=EwaldVirial(cell,q), Vlo=EwaldVirial(cell,q,0.15), Vhi=EwaldVirial(cell,q,0.50);
        const double h=1e-5; double largest=0.0;
        for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++)
        {
            EXPECT_NEAR(V(i,j), Vlo(i,j), 1e-8) << what << ": η-independence (" << i << "," << j << ")";
            EXPECT_NEAR(V(i,j), Vhi(i,j), 1e-8) << what << ": η-independence (" << i << "," << j << ")";
            EXPECT_NEAR(V(i,j), V(j,i), 1e-9) << what << ": symmetric (" << i << "," << j << ")";
            auto E=[&](double s){ Matrix3D<double> Fm; Fm(i,j)+=s; return EwaldEnergy(strained(Fm,cell),q); };
            const double fd=(E(h)-E(-h))/(2*h);
            EXPECT_NEAR(V(i,j), fd, 1e-6*std::max(1.0,std::fabs(fd))) << what << ", component (" << i << "," << j << ")";
            largest=qchem::NanMax(largest, std::fabs(fd));
        }
        EXPECT_GT(largest, 1e-2) << what << ": the cell is stressed (far above the gate, so a sign would show)";
    };
    FCCUnitCell si(10.26);
    si.AddAtom(14,{0.0,0.0,0.0});
    si.AddAtom(14,{0.27,0.24,0.26});
    check(si, rvec_t{4.0,4.0}, "Si");
    UnitCell cscl(7.0);
    cscl.AddAtom(55,{0.0,0.0,0.0});
    cscl.AddAtom(17,{0.53,0.46,0.51});
    check(cscl, rvec_t{1.0,-1.0}, "CsCl");
    const rmat3d_t Vsi=si.IonIonVirial([](int){return 4.0;}), Esi=EwaldVirial(si, rvec_t{4.0,4.0});
    for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) EXPECT_EQ(Vsi(i,j), Esi(i,j)) << "the cell's face routes to the Ewald sum";
    Molecule m; m.Insert(Site{8,rvec3_t(0,0,0.1)}); m.Insert(Site{1,rvec3_t(0,1.4,-0.9)}); m.Insert(Site{1,rvec3_t(0.2,-1.3,-0.8)});
    auto zid=[](int Z){return double(Z);};
    const rmat3d_t Vm=m.IonIonVirial(zid);
    std::vector<rvec3_t> R; m.ForEachSite([&](int, const rvec3_t& r, bool){ R.push_back(r); });
    for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++)
    {
        auto E=[&](double s){ Matrix3D<double> Fm; Fm(i,j)+=s; auto Rs=R; for (auto& r : Rs) r=Fm*r;
                              std::shared_ptr<Structure> c=m.Clone(); c->MoveSites(Rs); return c->IonIonEnergy(zid); };
        const double h=1e-5, fd=(E(h)-E(-h))/(2*h);
        EXPECT_NEAR(Vm(i,j), fd, 1e-6*std::max(1.0,std::fabs(fd))) << "the pair sum, component (" << i << "," << j << ")";
    }
}

// Absolute anchor against a textbook Madelung constant.  CsCl = a simple-cubic cell with a +1 cation at
// the origin and a -1 anion at the body centre (an IONIC ±1 lattice; net charge 0 so the background term
// vanishes -- a clean, convention-free check).  The electrostatic energy per ion is -α q²/R with the CsCl
// Madelung constant α=1.762675 and R the nearest-neighbour distance a√3/2.  EwaldEnergy returns the total
// per cell = ½ΣΣ; with two equivalent ions (each at Madelung potential -α/R) that already equals the
// per-ion energy, so α = -E_cell·R (no further ½).
TEST_F(StructureTests, EwaldCsClMadelung)
{
    const double a=2.0;
    UnitCell cscl(a);                       // simple cubic, edge a
    cscl.AddAtom(55,{0.0,0.0,0.0});         // Cs site (Z cosmetic; charge comes from q)
    cscl.AddAtom(17,{0.5,0.5,0.5});         // Cl site
    rvec_t q{+1.0,-1.0};

    double eCell  = EwaldEnergy(cscl,q);
    double R      = a*sqrt(3.0)/2.0;        // nearest-neighbour distance
    double alphaCsCl = 1.7626748;           // CsCl Madelung constant (nearest-neighbour convention)
    cout << "CsCl Ewald/cell=" << eCell << "  Madelung α=" << -eCell*R
         << " (lit " << alphaCsCl << ")\n";
    EXPECT_NEAR(-eCell*R, alphaCsCl, 1e-6);

    // η-independence holds for the neutral lattice too.
    EXPECT_NEAR(EwaldEnergy(cscl,q,0.3), eCell, 1e-8);
    EXPECT_NEAR(EwaldEnergy(cscl,q,0.9), eCell, 1e-8);
}

// FAR-APART HOME ATOMS (doc/Pins.md pin 29; OpenWork §3 "MnO accuracy", 2026-10-23).  The two tests above use one-formula-unit cells
// whose atoms sit close together, so a real-space sum that enumerated |R| <= rcut instead of the PAIR distance |τa−τb+R| <= rcut
// passed them -- and lost 47 mHa on MnO AFM-II's 2-f.u. rhombohedral cell, where the O at (¾,¾,¾) sits 21.8 bohr from the Mn at the
// origin.  Two checks on that cell: rocksalt ±1 must give the textbook Madelung constant (1.747565, nearest-neighbour d = a/2, two
// ion pairs per cell), and the Zion = 7,7,6,6 cell must be η-independent and equal an independent Ewald (Python, validated on the
// same Madelung constant and η-independent to 8 digits): −57.2917665 Ha.
TEST_F(StructureTests, EwaldFarApartHomeAtoms)
{
    const double a=8.40;
    Matrix3D<double> Amat(a, a/2, a/2,  a/2, a, a/2,  a/2, a/2, a);
    UnitCell mno(Amat);
    mno.AddAtom(25,{0.0,0.0,0.0});
    mno.AddAtom(25,{0.5,0.5,0.5});
    mno.AddAtom( 8,{0.25,0.25,0.25});
    mno.AddAtom( 8,{0.75,0.75,0.75});
    const rvec_t ionic{+1.0,+1.0,-1.0,-1.0};
    const double eM=EwaldEnergy(mno,ionic);
    cout << "MnO-cell rocksalt Madelung α=" << -eM/2*(a/2) << " (lit 1.747565)\n";
    EXPECT_NEAR(-eM/2*(a/2), 1.747565, 1e-6);
    const rvec_t zion{7.0,7.0,6.0,6.0};
    const double e=EwaldEnergy(mno,zion);
    cout << "MnO-cell Zion Ewald = " << e << " (independent -57.2917665)\n";
    EXPECT_NEAR(e, -57.2917665, 1e-7);
    EXPECT_NEAR(EwaldEnergy(mno,zion,0.15), e, 1e-8);
    EXPECT_NEAR(EwaldEnergy(mno,zion,0.50), e, 1e-8);
}

// The three questions isFinite() used to switch on (V-STRUCTURE-ISP F3), each answered by the structure itself:
// does its group hold a lattice (HasLattice), the G=0 background (0 finite, (1/Omega) Sum_a f periodic) and the
// ion-ion energy (direct pairs finite, Ewald periodic).
TEST_F(StructureTests, PeriodicAnswersVsFinite)
{
    Atom h(1,0,{0,0,0});
    EXPECT_FALSE(h.MakeSymmetry(Symmetry::kAdmissionTolerance)->HasLattice());
    Molecule m;
    m.Insert(Site{1, {0,0,0}});
    m.Insert(Site{1, {0,0,1.4}});
    EXPECT_FALSE(m.MakeSymmetry(Symmetry::kAdmissionTolerance)->HasLattice());
    FCCUnitCell si(10.26);
    si.AddAtom(14,{0,0,0});
    si.AddAtom(14,{0.25,0.25,0.25});
    EXPECT_TRUE(si.MakeSymmetry(Symmetry::kAdmissionTolerance)->HasLattice());

    const auto f=[](int Z){return 0.5*Z;};
    EXPECT_EQ(h.G0Background(f), 0.0);                                   // finite: no background, exactly 0
    EXPECT_EQ(m.G0Background(f), 0.0);
    EXPECT_NEAR(si.G0Background(f), (0.5*14+0.5*14)/si.GetCellVolume(), 1e-15);

    const auto zid=[](int Z){return double(Z);};
    EXPECT_EQ(h.IonIonEnergy(zid), 0.0);                                 // one site: no pair
    EXPECT_NEAR(m.IonIonEnergy(zid), 1.0/1.4, 1e-14);                    // H2: Z1 Z2 / R
    EXPECT_EQ(si.IonIonEnergy([](int){return 4.0;}), EwaldEnergy(si, rvec_t{4.0,4.0}));   // periodic: the Ewald sum
}

//=====================================================================================================
//  SUPERCELL -- replication for the size question (doc/ParallelAndOraclePlan.md 2.1) and, later, for the
//  lattice-gas guest lattices.  The contract is small on purpose: same crystal, bigger box.
//=====================================================================================================

TEST(Supercell, ReplicatesAtomCountAndVolume)
{
    FCCUnitCell si(10.26);
    si.AddAtom(14,{0.00,0.00,0.00});
    si.AddAtom(14,{0.25,0.25,0.25});
    const double v1=fabs(Determinant(si.GetCellMatrix()));

    UnitCell s222=Supercell(si, ivec3_t(2,2,2));
    EXPECT_EQ(s222.GetNumAtoms(), 8u*si.GetNumAtoms());              // 2 atoms x 8 replicas
    EXPECT_NEAR(fabs(Determinant(s222.GetCellMatrix())), 8.0*v1, 1e-8*8.0*v1);

    UnitCell s211=Supercell(si, ivec3_t(2,1,1));                     // anisotropic replication
    EXPECT_EQ(s211.GetNumAtoms(), 2u*si.GetNumAtoms());
    EXPECT_NEAR(fabs(Determinant(s211.GetCellMatrix())), 2.0*v1, 1e-8*2.0*v1);
}

// n=(1,1,1) must be a faithful copy: same atoms, same CARTESIAN positions, same cell.  This is the case a
// caller hits when a ladder starts at its own base, and a silent fold-into-the-first-replica bug would
// show up here first.
TEST(Supercell, UnitReplicationIsACopy)
{
    FCCUnitCell si(10.26);
    si.AddAtom(14,{0.00,0.00,0.00});
    si.AddAtom(14,{0.25,0.25,0.25});
    UnitCell one=Supercell(si, ivec3_t(1,1,1));
    ASSERT_EQ(one.GetNumAtoms(), si.GetNumAtoms());
    auto i=si.Sites().begin(); auto j=one.Sites().begin();
    for (; i!=si.Sites().end() && j!=one.Sites().end(); ++i, ++j)
    {
        EXPECT_EQ((*j).Z, (*i).Z);
        EXPECT_NEAR(norm((*j).R - (*i).R), 0.0, 1e-10);
    }
}

// THE PHYSICS THE REPLICATION MUST PRESERVE: the atoms land on the SAME infinite lattice.  Every supercell
// atom, expressed in PRIMITIVE fractional coordinates, must be an integer translation of some primitive
// atom -- which is the statement that a supercell is the same crystal in a bigger box, and the thing a
// coordinate slip (folding, or scaling the wrong axis) breaks.
TEST(Supercell, AtomsLieOnTheSamePrimitiveLattice)
{
    FCCUnitCell si(10.26);
    si.AddAtom(14,{0.00,0.00,0.00});
    si.AddAtom(14,{0.25,0.25,0.25});
    UnitCell sup=Supercell(si, ivec3_t(2,1,3));

    for (const Site& a : sup.Sites())
    {
        const rvec3_t fp=si.ToFractional(a.R);     // in the PRIMITIVE cell's coordinates
        bool matched=false;
        for (const Site& b : si.Sites())
        {
            const rvec3_t fb=si.ToFractional(b.R);
            const rvec3_t d(fp.x-fb.x, fp.y-fb.y, fp.z-fb.z);
            if (fabs(d.x-round(d.x))<1e-9 && fabs(d.y-round(d.y))<1e-9 && fabs(d.z-round(d.z))<1e-9)
                {matched=true; break;}
        }
        EXPECT_TRUE(matched) << "supercell atom is not an integer translation of any primitive atom";
    }
}

// The spinFlip decoration rides along to every replica -- the faithful replication of the input.  (A
// caller wanting a different magnetic stacking in the larger cell re-decorates; see the declaration.)
TEST(Supercell, SpinFlipDecorationRidesAlong)
{
    UnitCell afm(8.0);
    afm.AddAtom(25,{0.0,0.0,0.0}, /*spinFlip*/false);
    afm.AddAtom(25,{0.5,0.5,0.5}, /*spinFlip*/true);
    UnitCell sup=Supercell(afm, ivec3_t(2,1,1));
    ASSERT_EQ(sup.GetNumAtoms(), 4u);
    size_t flipped=0;
    for (const Site& a : sup.Sites()) if (a.spinFlip) flipped++;
    EXPECT_EQ(flipped, 2u);                            // one per replica, not lost and not smeared
}

//! THE STRUCTURE IN THE RUN REPORT (Reporting R7), one level in to the caller's section: a monoclinic cell's edges, angle and volume against their
//! closed forms, each site in atom-index order in Cartesian bohr, and the ion charge with the core a pseudopotential run added taken off.
TEST_F(StructureTests, TheReportStatesTheAtomsTheIonsAndTheCell)
{
    const double a=6.0, b=7.0, c=8.0, β=100.0;
    UnitCell cell(a,b,c,90.0,β,90.0);
    cell.AddAtom(11, {0,0,0});
    cell.AddAtom( 9, {0.5,0.5,0});
    const auto core=[](int Z){return Z==11 ? 10.0 : 2.0;};
    cell.AddNetCharges([](int Z){return Z==11 ? 1.0 : -1.0;});   // the ions as stated: Na+, F-
    cell.AddNetCharges(core);                                    // then as a pseudopotential run holds them: Z - Zion added
    report::Run run("structure report");
    {
        const report::Section here("structure");
        ReportStructure(cell, core);
    }
    const report::json r=report::CurrentRunReport();
    ASSERT_TRUE(r.contains("structure")) << r.dump(1);
    const report::json& s=r["structure"];
    EXPECT_EQ(s["nAtoms"], 2);
    const report::json& box=s["cell"];
    const double tol=1e-12;
    EXPECT_NEAR(box["vectors"][0]["length"].get<double>(), a, tol*a);
    EXPECT_NEAR(box["vectors"][1]["length"].get<double>(), b, tol*b);
    EXPECT_NEAR(box["vectors"][2]["length"].get<double>(), c, tol*c);
    EXPECT_NEAR(box["alpha"].get<double>(), 90.0, tol*180);
    EXPECT_NEAR(box["beta" ].get<double>(), β,    tol*180);
    EXPECT_NEAR(box["gamma"].get<double>(), 90.0, tol*180);
    EXPECT_NEAR(box["volume"].get<double>(), a*b*c*std::sin(β*std::acos(-1.0)/180), tol*a*b*c);
    ASSERT_EQ(s["atoms"].size(), 2u);
    const char*  elements[]={"Na","F"};
    const double charges []={1.0,-1.0};
    for (size_t i=0;i<2;i++)
    {
        const report::json& row=s["atoms"][i];
        EXPECT_EQ(row["element"], elements[i]);
        EXPECT_EQ(row["netCharge"].get<double>(), charges[i]);
        const rvec3_t R=cell.Sites()[i].R;
        EXPECT_EQ(row["x"].get<double>(), R.x); EXPECT_EQ(row["y"].get<double>(), R.y); EXPECT_EQ(row["z"].get<double>(), R.z);
    }
}
