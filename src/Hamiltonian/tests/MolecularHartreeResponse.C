// File: src/Hamiltonian/tests/MolecularHartreeResponse.C  THE MOLECULAR FITTED HARTREES' LINEAR RESPONSE (lane A 2026-12-19; the T-generic
// response's step 4).  Dunlap's fit: J_ab = sum_f c_f (ab|f), c the Coulomb-metric fit of rho constrained to the FIXED electron count N.  c is
// affine in D, so the response is exact: delta J = sum_f delta c_f (ab|f), delta c the same fit of delta rho at Delta N = 0.  The first-order
// delta fit (Vee_Fit<double>: rho at the mesh points, its potential through the basis's Coulomb operator, or the analytic (ij|delta_g) route)
// is linear in D outright.  Each is gated against the central difference of the term's own Fock, and the ground-state fit is left untouched.
#include <cmath>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <gtest/gtest.h>
import qchem.Hamiltonian.Internal.Terms;              // Vee_FitDunlap (tests may cheat-import internals)
import qchem.Hamiltonian;
import qchem.Hamiltonian.Types;
import qchem.Fitting.CoulombOperator;                 // MakeDunlapDensityFitter, DensityFitConstraint
import qchem.ChargeDensity;
import qchem.ChargeDensity.Factory;
import qchem.ChargeDensity.TransitionDensity;         // the q = 0 transition density the response reads
import qchem.Symmetry.SelectionRule;                  // Invariant
import qchem.BasisSet;
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.Tests.PW_Fields;                         // OneBlockBS: a one-block whole basis for the refresh
import qchem.Structure;
import qchem.Symmetry.Irrep;
import qchem.Types;
import qchem.Blaze;
import qchem.BasisSet.CoulombDeltaFit_IBS;            // a delta basis with its Coulomb integrals (the operator route)
import qchem.Structure.MeshFactory;                   // MakeMeshMaker: the delta basis's quadrature
import qchem.Mesh;
import qchem.Symmetry.Unit;                           // UnitQN: the molecular fit lineage's trivial irrep
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;
using namespace qchem::Hamiltonian;

namespace
{
Molecule H2O()
{
    Molecule m;
    m.Insert(Site{8, rvec3_t( 0.000, 0.000, 0.000)});
    m.Insert(Site{1, rvec3_t( 1.430, 1.107, 0.000)});
    m.Insert(Site{1, rvec3_t(-1.430, 1.107, 0.000)});
    return m;
}
hmat_t<double> SomeD(size_t n, double phase)
{
    hmat_t<double> D(n);
    for (size_t i=0; i<n; i++) for (size_t j=0; j<=i; j++)
    {
        double s=0.0;
        for (size_t m=0; m<5; m++) s+=std::sin(phase+1.1*i+0.7*m)*std::sin(phase+1.1*j+0.7*m);
        D(i,j)=2.0*s/double(n);
    }
    return D;
}
struct Rig
{
    Molecule                                     mol=H2O();
    std::unique_ptr<BasisSet::Real_BS>           bs;
    const BasisSet::Orbital_1E_IBS<double>*      block=nullptr;
    std::shared_ptr<const BasisSet::rFIT_CD_ABS> fit;
    Rig()
    {
        bs.reset(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::DZVP, &mol,
                                             BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
        block=dynamic_cast<const BasisSet::Orbital_1E_IBS<double>*>((*bs)[0]);
        fit.reset(qchem::BasisSet::RequireDFT(&*bs, "test").CreateCDFitBasisSet(&mol, {}));
    }
    Irrep Ir() const {return bs->GetIrreps(Spin::None)[0];}
    ReadOnly<hmat_t<double>> S() const {return bs->GetOverlap().Of<double>()[SpatialIrrep(block->GetSymt())];}
    std::unique_ptr<ChargeDensity::tDM_CD<double>> Density(const hmat_t<double>& D) const
    {return std::unique_ptr<ChargeDensity::tDM_CD<double>>(ChargeDensity::IrrepCD_Factory<double>(D, block, S(), Ir(), ChargeDensity::RhoRoute::Direct));}
    //! The term's Fock block at \a D, through the refresh the SCF drives.
    //! The molecular delta fit basis, as the production factory builds it (a small mesh: the gates are identities, not accuracy).
    std::shared_ptr<const BasisSet::rFIT_SF_ABS> DeltaBasis(BasisSet::FitQuadrature& quad) const
    {
        const qcMesh::MeshParams mp{.radial=qcMesh::RadialKind::MHL, .nRadial=30, .mhl_m=3, .mhl_alpha=2.0,
                                    .angular=qcMesh::AngularKind::Lebedev, .angularDegree=11, .beckeOrder=2};
        quad=MakeMeshMaker(mol)->Make(mp, qcMesh::NoSymmetry());
        return std::shared_ptr<const BasisSet::rFIT_SF_ABS>(qchem::BasisSet::RequireDFT(&*bs, "test").CreateVxcFitBasisSet(&mol, BasisSet::VxcFit::Delta, {.quad=&quad}));
    }
    hmat_t<double> Fock(const tDynamic_HT<double>& t, const hmat_t<double>& D) const
    {
        const auto cd=Density(D);
        qchem::tests::pw::OneBlockBS<double> one(block);
        t.RefreshForDensity(cd.get());
        t.BuildBlocks(&one, cd.get());
        return t.GetMatrix(block, Spin::None, DensityID(cd.get())).Ref();
    }
};
double MaxAbs(const mat_t<double>& a)
{double m=0.0; for (size_t i=0;i<a.rows();i++) for (size_t j=0;j<a.columns();j++) m=qchem::NanMax(m, std::fabs(a(i,j))); return m;}
//! The response of \a term along \a dD at \a D0 against the central difference of its own Fock (h = 1e-2: the term is affine in D, so the
//! residual is roundoff, scaling as 1/h), and the ground-state Fock at D0 unchanged by building the response.  Returns the response.
mat_t<double> CheckResponse(const Rig& rig, const tDynamic_HT<double>& term, const hmat_t<double>& D0, const hmat_t<double>& dD, const char* name)
{
    const size_t n=rig.block->GetNumFunctions();
    auto delta=ChargeDensity::AO_TransitionDensity_Factory<double>({{rig.Ir(), rig.Ir(), rig.block, rig.block, mat_t<double>(dD), rig.S()}},
                                                                   std::make_shared<Symmetry::Invariant>());
    const hmat_t<double> F0=rig.Fock(term, D0);
    const auto d0=rig.Density(D0);   // Linearise ignores it (the fit is affine)
    const auto* lin=dynamic_cast<const tResponse_HT<double>*>(&term);
    if (!lin) {ADD_FAILURE() << name << ": no response face"; return mat_t<double>();}
    const mat_t<double> A=lin->Linearise(rig.bs.get(), d0.get())->ForDelta(*delta)->GetMatrix(rig.block, rig.block, Spin::None);
    const double scale=MaxAbs(A);
    EXPECT_GT(scale, 1e-3) << name << ": not a comparison of two zeros";
    EXPECT_EQ(MaxAbs(mat_t<double>(rig.Fock(term, D0)-F0)), 0.0) << name << ": the ground-state fit is untouched by the response";
    const double h=1e-2;
    hmat_t<double> Dp=D0, Dm=D0;
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) {Dp(i,j)+=h*dD(i,j); Dm(i,j)-=h*dD(i,j);}
    const hmat_t<double> Fp=rig.Fock(term, Dp), Fm=rig.Fock(term, Dm);
    double fd=0.0;
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) fd=qchem::NanMax(fd, std::fabs(A(i,j)-(Fp(i,j)-Fm(i,j))/(2*h)));
    EXPECT_LT(fd/scale, 1e-9) << name << ": the response vs the central difference of the term's own Fock";
    std::printf("  [Hartree response] %s: |dJ| %.3e, vs FD %.2e relative\n", name, scale, fd/scale);
    return A;
}
} //anon

// (1) delta J = the central difference of the term's own Fock along delta D at fixed N, for the charge-constrained fit (Dunlap's, Delta N = 0
// in the response) and the unconstrained one; the fit is affine in D, so the difference is exact to roundoff.  (2) The two differ when delta D
// carries charge (Tr(delta D S) != 0): the constraint is live in the response, not dropped.  (3) Building a response leaves the ground-state
// fit alone: the Fock at D0 read after it is the one read before, bit for bit.
TEST(Vee_FitDunlap, ResponseIsTheDerivativeOfItsFixedNFockAndLeavesTheGroundStateFitAlone)
{
    Rig rig;
    const size_t n=rig.block->GetNumFunctions();
    const double N=10.0;
    const hmat_t<double> D0=SomeD(n, 0.5), dD=SomeD(n, 1.9);
    double charge=0.0;
    {const auto S=rig.S(); for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) charge+=dD(i,j)*S.Ref()(i,j);}
    ASSERT_GT(std::fabs(charge), 1e-2) << "delta D must carry charge for the constraint to show";
    mat_t<double> R[2];
    for (const auto con : {Fitting::DensityFitConstraint::Charge, Fitting::DensityFitConstraint::None})
    {
        Vee_FitDunlap term(Fitting::MakeDunlapDensityFitter(qchem::BasisSet::RequireDFT(&*rig.bs, "test"), rig.fit, con), N);
        R[con==Fitting::DensityFitConstraint::Charge ? 0 : 1]=
            CheckResponse(rig, term, D0, dD, con==Fitting::DensityFitConstraint::Charge ? "Dunlap constrained" : "Dunlap unconstrained");
    }
    EXPECT_GT(MaxAbs(mat_t<double>(R[0]-R[1])), 1e-3*MaxAbs(R[0])) << "a charged delta D: the Delta N = 0 constraint changes the response";
}

// The first-order delta fit (Vee_Fit<double>), on both realizations a molecule runs: the OPERATOR route (rho at the points, v = K(w rho) through
// the basis's Coulomb operator -- here the direct sum -- and H = O^T(w v)), and the ANALYTIC route (the two legs 1/2 (w v~)<ij|delta> +
// 1/2 q (ij|delta), both linear in D).  Each: delta J = the central difference of its own Fock, the ground state untouched.
TEST(Vee_Fit, AMoleculesDeltaFitResponseIsTheDerivativeOfItsFockOnBothRoutes)
{
    Rig rig;
    const size_t n=rig.block->GetNumFunctions();
    const hmat_t<double> D0=SomeD(n, 0.5), dD=SomeD(n, 1.9);
    BasisSet::FitQuadrature quad;
    const auto fb=rig.DeltaBasis(quad);
    {
        auto withCoulomb=std::make_shared<const BasisSet::CoulombDeltaFit_IBS>(std::make_shared<BasisSet::BasisCache>(),
            BasisSet::RequireDiagonalMetric(fb, "the test"), qcMesh::MakeDirectSumCoulomb(*quad.GetMesh()), sym_t(new UnitQN));
        Vee_Fit<double> term(Fitting::MakeDeltaDensityFitter(qchem::BasisSet::RequireDFT(&*rig.bs, "test"), withCoulomb, quad), 10.0);
        CheckResponse(rig, term, D0, dD, "delta fit, direct-sum operator");
    }
    {
        Vee_Fit<double> term(Fitting::MakeDeltaProjectionDensityFitter(qchem::BasisSet::RequireDFT(&*rig.bs, "test"), fb, quad.GetMesh()), 10.0);
        CheckResponse(rig, term, D0, dD, "delta fit, analytic (ij|delta)");
    }
}
