// File: Response/tests/Kernel.C  The response kernel against its FINITE-DIFFERENCE oracle
// (doc/LinearResponsePlan.md §3 H1/H2, ruling D6).
//
// THE ORACLE.  δF = [F(D0 + hδD) - F(D0 - hδD)] / 2h, built from the Hamiltonian's PUBLIC GetMatrix and
// ordinary densities: it knows nothing about how any term linearises, so it checks every analytic
// tResponse_HT the same way.  It lives here, in the test tree (D6), and reads δD's AO blocks through the one
// friend src/forward.H grants it -- the TransitionDensity face never hands its matrices out.
//
// For HF the gate needs NO SCF: F = h + J[D] - K[D] is exactly linear in D, so the central difference is exact
// (to rounding) at ANY D0.  Random D0 and random δD therefore test the whole chain -- transition density ->
// HF sweep face -> the term's response slot -> the kernel fold -> the TransitionFock -- on real ERIs.
#include "gtest/gtest.h"
#include <optional>   // std::nullopt: an OFF SCF gate
#include <functional>
#include <cmath>
#include <cstdlib>
#include <complex>
#include <iostream>
#include <limits>
#include <memory>
#include <random>
#include <chrono>
#include <stdexcept>
#include <vector>
#include <thread>     // two δ in flight (V-RESPONSE-STATE stage 2)
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include "forward.H"
import qchem.Hamiltonian.Factory;
import qchem.Hamiltonian.Internal.Terms;   // Vee_HF: the two-δ gate asks one term directly (tests may cheat)
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.ChargeDensity.Factory;                   // IrrepCD_Factory, RhoRoute
import qchem.Blocked_CD;
import qchem.ChargeDensity.Internal.TransitionDensity; // the concrete the friend reads (tests may cheat)
import qchem.Structure;
import qchem.MoleculeCalculation;
import qchem.AtomCalculation;                         // the within-block atom response door (lane A 2026-12-20)
import qchem.Reporting;                               // report::Run: the response's policy rows reach the console inside a run
import qchem.SolidCalculation;                        // the converged GPW solid the periodic gates run on (R2)
import qchem.Lattice_3D;
import qchem.BasisSet.Lattice.BasisSet;                             // the converged H2O the FD-driven polarisability runs on
import qchem.Response;                                // Reference / frame / probe / LinearResponse
import qchem.Orbitals;                                // the ground-state density blocks the FD kernel displaces
import qchem.SCFParams;
import qchem.Mesh;                                    // qcMesh::MeshParams (the LDA Hamiltonian's XC mesh)
import qchem.Types;
import qchem.Blaze;
import qchem.Symmetry.Factory;                           // BlochFactory (the q-star fold test's k-point)
import qchem.SCFAccelerator.Factory;                    // SCFAccelerators::Type (the GDM-finished-stage audit)
import qchem.Parallel;                                 // ScopedWorkerThreads (the serial-vs-threaded bit gate)
import qchem.SCFCap;                                   // BoundedSCF (SiState: a deliberately bounded reference)
import qchem.BasisSet.Gaussian.Lattice.SphericalLatticeView;   // the d-augmented Si (orbital-resolved gate)
import qchem.BasisSet.OrbitalImageSource;               // OrbitalImage (KAxisPlan P4: the converged-state gate)
import qchem.Symmetry.Lattice_3D.BlochOperationRep;      // ImageOfK
import qchem.Symmetry.Lattice_3D.BlochQN;                // Getk (a block's fractional k)
import qchem.BasisSet.Gaussian.Point.BasisFiles;           // BasisFile: the data path of sipp_sr.bsd
import qchem.Structure.MeshFactory;   // MakeMeshMaker (the factory doors take the point's mesh maker and a symmetry source)
import qchem.Response.OrbitalHessian;   // the orbital Hessian (MinimumCheckPlan M2)
import qchem.LASolver.Davidson;          // its lowest eigenpairs
import qchem.MinimumCheckPolicy;   // the atom's step hand-off gate (M7)
import qchem.Policy;               // policy::Rows
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)

using namespace qchem;
using ChargeDensity::TransitionBlock;
using ChargeDensity::TransitionDensity;

//! THE FRIEND of qchem::MoleculeCalculation (src/forward.H): the converged run's Hamiltonian, wave function and basis.
class ResponseFacadeTests
{
public:
    static Hamiltonian::rHamiltonian&                   Ham  (MoleculeCalculation& c)       {return *c.Ham();}
    static const WaveFunction::tWaveFunction<double>&   WF   (const MoleculeCalculation& c) {return *c.Iterator()->GetWaveFunction();}
    static const BasisSet::Real_BS*                     Basis(const MoleculeCalculation& c) {return c.BasisView();}
    static const Structure&                             St   (const MoleculeCalculation& c) {return *c.itsStructure;}
    // The atom facade (lane A 2026-12-20): the FD oracle displaces its Hamiltonian about its converged blocks.
    static Hamiltonian::rHamiltonian&                   Ham  (AtomCalculation& c)       {return *c.Ham();}
    static const WaveFunction::tWaveFunction<double>&   WF   (const AtomCalculation& c) {return *c.Iterator()->GetWaveFunction();}
    static const BasisSet::Real_BS*                     Basis(const AtomCalculation& c) {return c.BasisView();}
    // M7: the atom's minimum-check hooks (private overrides; the step's hand-off has no reachable within-block saddle, so a test drives it).
    static bool StepOffSaddle(AtomCalculation& c, const policy::MinimumCheckReading& r, const SCFParams& p) {return c.StepOffSaddle(r, p, 1);}
    static std::optional<policy::MinimumCheckReading> CheckMinimum(AtomCalculation& c, const SCFParams& p) {return c.CheckMinimum(p);}
    static bool ConvergeStage(AtomCalculation& c, const SCFParams& p) {return bool(c.ConvergeStage(p));}
    // The periodic facade (R2): its Hamiltonian and wave function, through its private door.
    static Hamiltonian::cHamiltonian&                   Ham  (const SolidCalculation& c) {return c.ResponseHamiltonian();}
    static const WaveFunction::cWaveFunction&           WF   (const SolidCalculation& c) {return c.ResponseWaveFunction();}
    //! The run's +U handle (user ruling 2026-12-12): its channels and its writes; THROWS when the run has no +U term.
    static const Hamiltonian::HubbardHandle&            Hub  (const SolidCalculation& c)
    {
        const auto* h=c.ResponseHubbard();
        if (!h) throw std::logic_error("ResponseFacadeTests::Hub: this run has no +U term");
        return *h;
    }
};

//! THE FRIEND (src/forward.H): the one door to a transition density's AO blocks.
class TransitionDensityTests
{
public:
    template <class T> static const std::vector<TransitionBlock<T>>& Blocks(const TransitionDensity<T>& d)
    {
        auto* c=dynamic_cast<const ChargeDensity::AO_TransitionDensity<T>*>(&d);   // tests may cheat: abstract -> concrete
        if (!c) throw std::logic_error("TransitionDensityTests: not an AO transition density");
        if (c->itsBlocks.empty()) throw std::logic_error("TransitionDensityTests: a channel VIEW has no blocks of its own");
        return c->itsBlocks;
    }
};

namespace {

//! One block of a GROUND-STATE-shaped density (Hermitian D on one block): the FD oracle's linearisation point and
//! the q = 0 δD's these gates draw.  \c AsTransition makes the q = 0 transition density of such a list.
template <class T> struct GroundBlock
{
    Irrep                           irrep;
    const ChargeDensity::tobs_t<T>* bs=nullptr;
    hmat_t<T>                       D;
};
//! \a S: the run's whole-basis overlap (each q = 0 pair's ketS share: its block density holds it).
template <class T> std::vector<TransitionBlock<T>> AsTransition(const std::vector<GroundBlock<T>>& g, const SpatialBlockedMatrix& S)
{
    std::vector<TransitionBlock<T>> out;
    for (const auto& b : g) out.push_back({b.irrep, b.irrep, b.bs, b.bs, mat_t<T>(b.D), S.template Of<T>()[SpatialIrrep(b.bs->GetSymt())]});
    return out;
}

//! The finite-difference response kernel (D6): the oracle for every analytic tResponse_HT.
template <class T> class FD_ResponseKernel : public Hamiltonian::ResponseKernel<T>
{
public:
    //! \a D0 = the linearisation point, as AO blocks in the SAME order a transition density will list them.
    FD_ResponseKernel(Hamiltonian::tHamiltonian<T>& H, const Hamiltonian::tbs_t<T>* wholeBasis,
                      std::vector<GroundBlock<T>> D0, double h)
        : itsH(&H), itsWB(wholeBasis), itsD0(std::move(D0)), itsH_(h) {}

    virtual std::unique_ptr<Hamiltonian::TransitionFock<T>> InducedFock(const TransitionDensity<T>& delta) const override
    {
        const auto& dD=TransitionDensityTests::Blocks(delta);
        if (dD.size()!=itsD0.size()) throw std::logic_error("FD_ResponseKernel: δD and D0 have different block lists");
        // The FOUR-POINT stencil, O(h^4): [8(F(h)-F(-h)) - (F(2h)-F(-2h))] / 12h.  Measured on GPW Si (R2): the
        // two-point form bottoms out at ~2e-6 relative (h^2 truncation meets rounding near h = 1e-4), which is an
        // ORACLE floor, not a kernel error; four points move the floor below 1e-7.  (Exact for HF either way.)
        auto dF=std::make_unique<Hamiltonian::AO_TransitionFock<T>>(delta.Coupling());
        auto D1p=Displaced(dD, +itsH_), D1m=Displaced(dD, -itsH_), D2p=Displaced(dD, +2*itsH_), D2m=Displaced(dD, -2*itsH_);
        for (const auto& b : itsD0)
        {
            auto F=[&](const auto& D){itsH->RefreshForDensity(itsWB, D.get()); return mat_t<T>(itsH->MakeMatrix(b.bs, b.irrep.ms, D.get(), itsWB));};
            const mat_t<T> d1=F(D1p)-F(D1m), d2=F(D2p)-F(D2m);
            dF->Add(b.irrep, b.irrep, mat_t<T>((T(8.0)*d1-d2)/T(12.0*itsH_)));
        }
        return dF;
    }
private:
    std::unique_ptr<ChargeDensity::tBlocked_CD<T>> Displaced(const std::vector<TransitionBlock<T>>& dD, double h) const
    {
        auto cd=std::make_unique<ChargeDensity::tBlocked_CD<T>>();
        for (size_t b=0;b<itsD0.size();b++)
        {
            if (dD[b].ket<itsD0[b].irrep || itsD0[b].irrep<dD[b].ket)
                throw std::logic_error("FD_ResponseKernel: δD and D0 list their blocks in a different order");
            if (dD[b].bra.SequenceIndex()!=dD[b].ket.SequenceIndex())
                throw std::logic_error("FD_ResponseKernel: a (bra != ket) pair -- the FD oracle is q = 0 only");
            hmat_t<T> D=itsD0[b].D;
            for (size_t i=0;i<D.rows();i++) for (size_t j=i;j<D.columns();j++) D(i,j)+=T(h)*dD[b].dD(i,j);
            cd->Insert(std::unique_ptr<ChargeDensity::tDM_CD<T>>(
                ChargeDensity::IrrepCD_Factory<T>(D, itsD0[b].bs, itsWB->GetOverlap().template Of<T>()[SpatialIrrep(itsD0[b].bs->GetSymt())],
                                                  itsD0[b].irrep, ChargeDensity::RhoRoute::Direct)), itsD0[b].irrep);
        }
        return cd;
    }
    Hamiltonian::tHamiltonian<T>*       itsH;   // GetMatrix is non-const on the face
    const Hamiltonian::tbs_t<T>*        itsWB;
    std::vector<GroundBlock<T>>         itsD0;
    double                              itsH_;
};

std::shared_ptr<const Molecule> Water()      // M_Calculation's geometry, bohr
{
    auto w=std::make_shared<Molecule>();
    w->Insert(Site{8, Vector3D<double>(0,  0.0,   0.0)});
    w->Insert(Site{1, Vector3D<double>(0,  1.431, 1.107)});
    w->Insert(Site{1, Vector3D<double>(0, -1.431, 1.107)});
    return w;
}

rsmat_t RandomSymmetric(size_t n, std::mt19937& g, double scale)
{
    std::uniform_real_distribution<double> u(-scale, scale);
    rsmat_t M(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) M(i,j)=u(g);
    return M;
}

//! Build one block list over the whole basis for the spin irreps of \a g, filled by \a fill.
template <class Fill> std::vector<GroundBlock<double>> Blocks(const BasisSet::Real_BS& bs, SpinGroup g, Fill&& fill)
{
    std::vector<GroundBlock<double>> out;
    const std::vector<Spin> spins = g==SpinGroup::Polarized ? std::vector<Spin>{Spin::Up, Spin::Down}
                                                            : std::vector<Spin>{Spin::None};
    for (const Spin& s : spins)
        for (const auto* ob : bs.Iterate<Hamiltonian::robs_t>())
            out.push_back({ob->GetIrrep(s), ob, fill(ob->GetNumFunctions())});
    return out;
}

void AnalyticHF_EqualsFD(SpinGroup g)
{
    auto st=Water();
    std::unique_ptr<BasisSet::Real_BS> bs(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::DZVP, st.get()));
    std::unique_ptr<Hamiltonian::rHamiltonian> H(Hamiltonian::Factory(Hamiltonian::Model::HF, g, st));
    std::mt19937 rng(20260928);
    auto D0=Blocks(*bs, g, [&](size_t n){return RandomSymmetric(n, rng, 0.3);});
    auto dD=Blocks(*bs, g, [&](size_t n){return RandomSymmetric(n, rng, 1.0);});

    auto D0cd=std::make_unique<ChargeDensity::rBlocked_CD>();
    for (const auto& b : D0)
        D0cd->Insert(std::unique_ptr<ChargeDensity::rDM_CD>(
            ChargeDensity::IrrepCD_Factory<double>(b.D, b.bs, bs->GetOverlap().Of<double>()[SpatialIrrep(b.bs->GetSymt())], b.irrep, ChargeDensity::RhoRoute::Direct)), b.irrep);

    auto rule=std::make_shared<Symmetry::Invariant>();
    auto delta=ChargeDensity::AO_TransitionDensity_Factory<double>(AsTransition(dD, bs->GetOverlap()), rule);
    auto analytic=H->MakeResponseKernel(bs.get(), D0cd.get());
    FD_ResponseKernel<double> fd(*H, bs.get(), D0, 1e-3);
    auto A=analytic->InducedFock(*delta);
    auto F=fd.InducedFock(*delta);

    for (const auto& b : dD)
    {
        const rmat_t a=A->Matrix(b.irrep, b.irrep), f=F->Matrix(b.irrep, b.irrep);
        double diff=0, scale=0;
        for (size_t i=0;i<f.rows();i++)
            for (size_t j=0;j<f.columns();j++) {diff=qchem::NanMax(diff, std::fabs(a(i,j)-f(i,j))); scale=qchem::NanMax(scale, std::fabs(f(i,j)));}
        EXPECT_GT(scale, 1e-2) << b.irrep.Label();      // not a vacuous comparison of two zeros
        EXPECT_LT(diff/scale, 1e-9) << b.irrep.Label() << ": analytic J/K kernel vs finite difference";
    }
}

} // namespace

TEST(ResponseKernel, HF_AnalyticEqualsFiniteDifference_UnPol) {AnalyticHF_EqualsFD(SpinGroup::UnPolarized);}
TEST(ResponseKernel, HF_AnalyticEqualsFiniteDifference_Pol)   {AnalyticHF_EqualsFD(SpinGroup::Polarized);}

//! TWO δ IN FLIGHT (V-RESPONSE-STATE stage 2; user ruling 2026-12-12).  A term holds no response state: its linearisation and each δ's
//! response are objects the kernel owns.  So two δ answered AT ONCE -- two threads, each its own InducedFock on ONE kernel -- give exactly
//! the δF a serial pair gives, bit for bit; and a term's response to one δ is not disturbed by building another's.  Under the old face
//! both δ shared each term's one mutable slot: the second refresh overwrote the first's blocks mid-loop.
TEST(ResponseKernel, TwoDeltasInFlightEqualTheSerialPair)
{
    for (const SpinGroup g : {SpinGroup::UnPolarized, SpinGroup::Polarized})
    {
        auto st=Water();
        std::unique_ptr<BasisSet::Real_BS> bs(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::DZVP, st.get()));
        std::unique_ptr<Hamiltonian::rHamiltonian> H(Hamiltonian::Factory(Hamiltonian::Model::HF, g, st));
        std::mt19937 rng(20261212);
        auto D0=Blocks(*bs, g, [&](size_t n){return RandomSymmetric(n, rng, 0.3);});
        auto dD1=Blocks(*bs, g, [&](size_t n){return RandomSymmetric(n, rng, 1.0);});
        auto dD2=Blocks(*bs, g, [&](size_t n){return RandomSymmetric(n, rng, 1.0);});
        auto D0cd=std::make_unique<ChargeDensity::rBlocked_CD>();
        for (const auto& b : D0)
            D0cd->Insert(std::unique_ptr<ChargeDensity::rDM_CD>(
                ChargeDensity::IrrepCD_Factory<double>(b.D, b.bs, bs->GetOverlap().Of<double>()[SpatialIrrep(b.bs->GetSymt())], b.irrep, ChargeDensity::RhoRoute::Direct)), b.irrep);
        auto rule=std::make_shared<Symmetry::Invariant>();
        auto d1=ChargeDensity::AO_TransitionDensity_Factory<double>(AsTransition(dD1, bs->GetOverlap()), rule);
        auto d2=ChargeDensity::AO_TransitionDensity_Factory<double>(AsTransition(dD2, bs->GetOverlap()), rule);
        auto K=H->MakeResponseKernel(bs.get(), D0cd.get());

        const auto S1=K->InducedFock(*d1), S2=K->InducedFock(*d2);            // the serial pair
        std::unique_ptr<Hamiltonian::TransitionFock<double>> C1, C2;          // the same two, at once
        std::thread t1([&]{C1=K->InducedFock(*d1);}), t2([&]{C2=K->InducedFock(*d2);});
        t1.join(); t2.join();
        for (const auto& b : dD1)
        {
            const rmat_t s1=S1->Matrix(b.irrep, b.irrep), c1=C1->Matrix(b.irrep, b.irrep);
            const rmat_t s2=S2->Matrix(b.irrep, b.irrep), c2=C2->Matrix(b.irrep, b.irrep);
            double d1max=0, d2max=0, sep=0;
            for (size_t i=0;i<s1.rows();i++)
                for (size_t j=0;j<s1.columns();j++)
                {
                    d1max=qchem::NanMax(d1max, std::fabs(c1(i,j)-s1(i,j)));
                    d2max=qchem::NanMax(d2max, std::fabs(c2(i,j)-s2(i,j)));
                    sep  =qchem::NanMax(sep,   std::fabs(s1(i,j)-s2(i,j)));
                }
            EXPECT_EQ(d1max, 0.0) << b.irrep.Label() << ": δ1 answered beside δ2 differs from δ1 alone";
            EXPECT_EQ(d2max, 0.0) << b.irrep.Label() << ": δ2 answered beside δ1 differs from δ2 alone";
            EXPECT_GT(sep, 1e-3) << b.irrep.Label() << ": the two δ must give different δF, or the comparison is vacuous";
        }

        // One TERM, one linearisation: δ1's response is unchanged by building δ2's after it (no shared slot).
        const Hamiltonian::Vee_HF J;
        const Hamiltonian::tResponse_HT<double>& r=J;
        const auto lin=r.Linearise(bs.get(), D0cd.get());
        const auto R1=lin->ForDelta(*d1);
        const rmat_t before=R1->GetMatrix(dD1.front().bs, dD1.front().bs, dD1.front().irrep.ms);
        const auto R2=lin->ForDelta(*d2);
        const rmat_t after=R1->GetMatrix(dD1.front().bs, dD1.front().bs, dD1.front().irrep.ms);
        double moved=0;
        for (size_t i=0;i<before.rows();i++) for (size_t j=0;j<before.columns();j++) moved=qchem::NanMax(moved, std::fabs(after(i,j)-before(i,j)));
        EXPECT_EQ(moved, 0.0) << "building δ2's response moved δ1's";
    }
}

// (The kernel's refusal of a term with no response face is UTHamiltonian's Mixed.AHamiltonianWithATermThatCannotBeLinearisedRefusesItsKernelByName:
// every molecular SCF term answers the face since lane A 2026-12-19, so only a stub term is left to refuse.)

//=====================================================================================================
//  THE SOLVER WITH THE ORACLE KERNEL.  The same Reference / frame / dipole probe / GMRES as
//  MoleculeCalculation::StaticPolarizability, but the kernel is the finite difference of the Hamiltonian's own
//  GetMatrix about the CONVERGED density.  Two uses:
//   * HF: it must reproduce the analytic kernel's polarisability -- the FD kernel is trusted INSIDE the solver;
//   * LDA: the one route to an LDA polarisability until R2 gives the fitted terms an analytic face.
//=====================================================================================================
namespace {

const SCFParams tight = {.NMaxIter=80, .MinΔρPerElectron=1e-9, .MinΔFD=1e-10, .MinVirial=1e2};
const qcMesh::MeshParams dipoleMesh={.radial=qcMesh::RadialKind::MHL, .nRadial=80, .mhl_m=3, .mhl_alpha=2.0,
                                     .angular=qcMesh::AngularKind::Lebedev, .angularDegree=35, .beckeOrder=3};

//! The converged density matrix of every block, \f$\sum_i n_i c_ic_i^\dagger\f$, in the wave function's order.
std::vector<GroundBlock<double>> GroundDensity(const WaveFunction::tWaveFunction<double>& wf)
{
    std::vector<GroundBlock<double>> out;
    for (const auto& [ir, blk] : wf.OrbitalBlocks())
    {
        const auto* os=dynamic_cast<const Orbitals::TOrbitals<double>*>(&blk);
        const auto* bs=dynamic_cast<const Hamiltonian::robs_t*>(os->GetBasisSet());
        const size_t n=bs->GetNumFunctions();
        rsmat_t D(n);
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=0.0;
        for (const auto* o : os->Iterate<Orbitals::TOrbital<double>>())
        {
            const double occ=o->GetOccupation();
            if (occ==0.0) continue;
            const rvec_t& c=o->GetCoeff();
            for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)+=occ*c[i]*c[j];
        }
        out.push_back({ir, bs, D});
    }
    return out;
}

//! alpha = -chi of the dipole channels, with the finite-difference kernel of step \a h.
rmat_t FD_Polarizability(MoleculeCalculation& calc, double h)
{
    const auto& wf=ResponseFacadeTests::WF(calc);
    const Response::Reference ref=Response::MakeReference(wf, OccupationConfig{}, {.acrossK=true, .acrossSpin=false},
                                                          std::numeric_limits<double>::quiet_NaN());
    const auto frame=Response::MakeOrbitalFrame(ref, wf, ResponseFacadeTests::Basis(calc)->GetOverlap());
    const auto probe=Response::MakeDipoleProbe(ref, frame, wf, MakeMesh(dynamic_cast<const Molecule&>(ResponseFacadeTests::St(calc)), dipoleMesh));
    FD_ResponseKernel<double> fd(ResponseFacadeTests::Ham(calc), ResponseFacadeTests::Basis(calc), GroundDensity(wf), h);
    // tol 1e-8 (2026-10-31): the FD kernel's noise floor at h = 1e-4 sits just above 1e-9 once the fit bases carry their d LMultiplets
    // (GMRES stalled at ~1.1e-9); the analytic HF arm and h = 1e-3 are unaffected, and alpha moves < 1e-6 relative between the two.
    auto r=Response::LinearResponse(ref, frame, fd, probe, std::make_shared<Symmetry::Invariant>(), {.tol=1e-8});
    EXPECT_TRUE(r.IsOk()) << (r ? "" : r.Error().detail);
    rmat_t a(3,3,0.0);
    if (!r) return a;
    r->Write(std::cout);
    for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++) a(i,j)=-r->chi(i,j).real();
    return a;
}

} // namespace

//! The FD kernel INSIDE the solver reproduces the analytic HF polarisability (and so PySCF's).
TEST(ResponsePolarizability, HF_FD_Kernel_eqAnalytic)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(*Water(), {.model=Model::HF, .scf=tight, .molecule={.basis="dzvp"}})).TakeValue();
    ASSERT_TRUE(calc->Converge());   // on the setup's tight scf
    auto analytic=calc->StaticPolarizability(dipoleMesh);
    ASSERT_TRUE(analytic.IsOk()) << analytic.Error().detail;
    const rmat_t fd=FD_Polarizability(*calc, 1e-3);
    for (size_t i=0;i<3;i++) EXPECT_NEAR(fd(i,i), analytic.Value()(i,i), 1e-7*analytic.Value()(i,i)) << "alpha_" << i << i;
}

//! LDA (Slater + VWN5) CPKS through the FD kernel -- the only LDA kernel until R2.  A LOOSE oracle, and the
//! looseness is MEASURED to be the GROUND STATE's XC route, not the response (2026-09-28, H2O/dzvp):
//!     XC mesh                    E (Ha)       alpha xx / yy / zz  vs PySCF lda,vwn5 CPKS
//!     MHL 30 / Leb 5 (old dflt)  -75.93246    -0.2%  -1.2%  -2.0%
//!     MHL 80 / Leb 29 (default)  -75.87265    +0.6%  +1.4%  +0.7%      (22 s; the default since 2026-10-31)
//!     MHL 80 / Lebedev 35        -75.8726     +0.6%  +1.4%  +0.7%      (31 s)
//!     PySCF                      -75.87730    (3.44581  7.33076  5.91599)
//! The residual ~1% at a fine mesh is our FITTED Coulomb/XC against PySCF's exact J.  The FD step is NOT a
//! factor: h = 1e-3 and 1e-4 agree to 1e-6 (checked below).  Gated at 3% on the default (converged) mesh.
TEST(ResponsePolarizability, LDA_FD_Kernel_vsPySCF)
{
    const double pyscf[3]={3.44581010, 7.33075620, 5.91599197};   // PySCF RKS lda,vwn / dzvp(cart) CPKS
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(*Water(), {.model=Hamiltonian::Model::LDA, .scf=tight, .molecule={.basis="dzvp"}})).TakeValue();
    ASSERT_TRUE(calc->Converge());
    const rmat_t a=FD_Polarizability(*calc, 1e-4);
    const rmat_t b=FD_Polarizability(*calc, 1e-3);
    for (size_t i=0;i<3;i++)
    {
        EXPECT_NEAR(a(i,i), b(i,i), 1e-5*a(i,i)) << "alpha_" << i << i << " depends on the FD step: the kernel is not linearised";
        std::cout << "[LDA alpha] " << i << i << "  ours " << a(i,i) << "  PySCF " << pyscf[i]
                  << "  rel " << (a(i,i)-pyscf[i])/pyscf[i] << std::endl;
        EXPECT_NEAR(a(i,i), pyscf[i], 0.03*pyscf[i]) << "alpha_" << i << i;
    }
}

//! The ANALYTIC LDA kernel (lane A 2026-12-19: Dunlap ΔN = 0 + f_xc on the mesh) in the facade's solve gives the FD kernel's
//! polarisability, and so PySCF's to the same ~1% (the ground state's fitted Coulomb, the note above).
TEST(ResponsePolarizability, LDA_Analytic_eqFD_Kernel)
{
    const double pyscf[3]={3.44581010, 7.33075620, 5.91599197};   // PySCF RKS lda,vwn / dzvp(cart) CPKS
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(*Water(), {.model=Hamiltonian::Model::LDA, .scf=tight, .molecule={.basis="dzvp"}})).TakeValue();
    ASSERT_TRUE(calc->Converge());
    auto analytic=calc->StaticPolarizability(dipoleMesh, {.tol=1e-8});
    ASSERT_TRUE(analytic.IsOk()) << analytic.Error().detail;
    const rmat_t fd=FD_Polarizability(*calc, 1e-3);
    for (size_t i=0;i<3;i++)
    {
        const double a=analytic.Value()(i,i);
        std::cout << "[LDA alpha] " << i << i << "  analytic " << a << "  FD " << fd(i,i) << "  PySCF " << pyscf[i] << std::endl;
        EXPECT_NEAR(a, fd(i,i), 1e-5*a) << "alpha_" << i << i;
        EXPECT_NEAR(a, pyscf[i], 1e-5*pyscf[i]) << "alpha_" << i << i;   // measured 2026-12-19: 1-3e-6 (the default J is exact now)
    }
}


//=====================================================================================================
//  THE MOLECULAR DFT KERNEL (T-generic response, lane A 2026-12-19): the fitted Hartree (Dunlap, ΔN = 0) and the XC term's
//  f_xc on its atom-centred mesh, on a real q = 0 block, against the same FD oracle about a CONVERGED H2O (XC is nonlinear, so D0
//  must be a real, positive density).  δD is the occupied-subspace rotation C_occ X C_occ^T (X random symmetric): |δρ| ≤ ||X|| ρ0/2
//  point by point, so the displaced densities stay positive on the mesh's far tail (the R2 note: a random AO δD saturates the FD
//  on libxc's ρ and σ guards there -- an oracle limit, not a kernel error).  PBE0 is the mixer's sum: 0.25 K + the PBE child.
//=====================================================================================================
namespace {

std::vector<GroundBlock<double>> OccupiedRotation(const WaveFunction::tWaveFunction<double>& wf, std::mt19937& rng, double amp)
{
    std::uniform_real_distribution<double> u(-amp, amp);
    std::vector<GroundBlock<double>> out;
    for (const auto& [ir, blk] : wf.OrbitalBlocks())
    {
        const auto* os=dynamic_cast<const Orbitals::TOrbitals<double>*>(&blk);
        const auto* bs=dynamic_cast<const Hamiltonian::robs_t*>(os->GetBasisSet());
        std::vector<rvec_t> occ;
        for (const auto* o : os->Iterate<Orbitals::TOrbital<double>>()) if (o->GetOccupation()>0.0) occ.push_back(o->GetCoeff());
        const size_t n=bs->GetNumFunctions(), m=occ.size();
        rmat_t X(m, m);
        for (size_t a=0;a<m;a++) {X(a,a)=u(rng); for (size_t b=a+1;b<m;b++) {X(a,b)=u(rng); X(b,a)=X(a,b);}}
        rsmat_t D(n);
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
        {
            double t=0.0;
            for (size_t a=0;a<m;a++) for (size_t b=0;b<m;b++) t+=occ[a][i]*X(a,b)*occ[b][j];
            D(i,j)=t;
        }
        out.push_back({ir, bs, D});
    }
    return out;
}

std::unique_ptr<MoleculeCalculation> ConvergedWater(Hamiltonian::Model m, SpinGroup g)
{
    RunOptions o{.model=m, .scf=tight, .molecule={.basis="dzvp"}};
    o.spin=g;
    if (g==SpinGroup::Polarized) o.multiplicity=1;   // the explicit two-channel singlet: the polarized machinery at ζ = 0
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(*Water(), o)).TakeValue();
    EXPECT_TRUE(calc->Converge());
    return calc;
}

//! max|analytic - FD| / max|FD| per block, printed and gated at \a tol.  The gates are the atom gates' roundoff level, 1e-9 (the FD
//! stencil's roundoff ~1.5 eps |F| / h is <= 3e-10 relative at h = 1e-2; the derivation is at the atom gates).  Measured 2026-12-20
//! after the shared XC density floor (1b26822e7): 1.5e-12 .. 2.3e-11 relative over LDA / PBE / PBE0, UnPol and Pol (they sat at 1e-6).
void MolecularKernelEqualsFD(Hamiltonian::Model m, SpinGroup g, double h, double tol)
{
    auto calc=ConvergedWater(m, g);
    const auto& wf=ResponseFacadeTests::WF(*calc);
    auto& H=ResponseFacadeTests::Ham(*calc);
    const auto* bs=ResponseFacadeTests::Basis(*calc);
    std::mt19937 rng(20261219);
    const auto dD=OccupiedRotation(wf, rng, 0.05);
    const auto D0cd=wf.MakeChargeDensity();
    auto analytic=H.MakeResponseKernel(bs, D0cd.get());
    auto delta=ChargeDensity::AO_TransitionDensity_Factory<double>(AsTransition(dD, bs->GetOverlap()), std::make_shared<Symmetry::Invariant>());
    auto A=analytic->InducedFock(*delta);
    FD_ResponseKernel<double> fd(H, bs, GroundDensity(wf), h);
    auto F=fd.InducedFock(*delta);
    for (const auto& b : dD)
    {
        const rmat_t a=A->Matrix(b.irrep, b.irrep), f=F->Matrix(b.irrep, b.irrep);
        double diff=0, scale=0;
        for (size_t i=0;i<f.rows();i++)
            for (size_t j=0;j<f.columns();j++) {diff=qchem::NanMax(diff, std::fabs(a(i,j)-f(i,j))); scale=qchem::NanMax(scale, std::fabs(f(i,j)));}
        std::cout << "[molecular kernel] " << b.irrep.Label() << "  max|FD| " << scale << "  max|analytic-FD| " << diff << "  rel " << diff/scale << std::endl;
        EXPECT_GT(scale, 1e-3) << b.irrep.Label();
        EXPECT_LT(diff/scale, tol) << b.irrep.Label() << ": analytic fitted Hartree + XC kernel vs finite difference";
    }
}
//! The ANALYTIC hybrid and GGA kernels in the facade's solve against PySCF's CPKS (scripts/r1_h2o_polarizability.py's mol and
//! solver, xc 'pbe0' / 'pbe', grid level 5; PySCF 2.14.0, 2026-12-19: E_PBE0 = -76.34915230, E_PBE = -76.35019883).  The polarized
//! two-channel singlet gives the unpolarized alpha (the ζ = 0 collapse through the spin-native kernel).  Measured: 0.4-2.2e-6 relative.
void HybridAlphaEqualsPySCF(Hamiltonian::Model m, const double (&pyscf)[3], const char* name)
{
    rvec_t un(3);
    for (const SpinGroup g : {SpinGroup::UnPolarized, SpinGroup::Polarized})
    {
        auto calc=ConvergedWater(m, g);
        auto alpha=calc->StaticPolarizability(dipoleMesh, {.tol=1e-8});
        ASSERT_TRUE(alpha.IsOk()) << alpha.Error().detail;
        const char* gn = g==SpinGroup::Polarized ? "Pol" : "UnPol";
        for (size_t i=0;i<3;i++)
        {
            const double a=alpha.Value()(i,i);
            std::cout << "[" << name << " alpha] " << gn << " " << i << i << "  ours " << a << "  PySCF " << pyscf[i] << "  rel " << (a-pyscf[i])/pyscf[i] << std::endl;
            EXPECT_NEAR(a, pyscf[i], 1e-5*pyscf[i]) << name << " alpha_" << i << i << " " << gn;
            if (g==SpinGroup::UnPolarized) un[i]=a;
            else EXPECT_NEAR(a, un[i], 1e-6*un[i]) << name << " alpha_" << i << i << ": the polarized singlet must give the unpolarized alpha";
        }
    }
}
} // namespace

TEST(ResponseKernel, H2O_LDA_AnalyticEqualsFiniteDifference_UnPol)  {MolecularKernelEqualsFD(Hamiltonian::Model::LDA,  SpinGroup::UnPolarized, 1e-2, 1e-9);}
TEST(ResponseKernel, H2O_LDA_AnalyticEqualsFiniteDifference_Pol)    {MolecularKernelEqualsFD(Hamiltonian::Model::LDA,  SpinGroup::Polarized,   1e-2, 1e-9);}
TEST(ResponseKernel, H2O_PBE_AnalyticEqualsFiniteDifference_UnPol)  {MolecularKernelEqualsFD(Hamiltonian::Model::PBE,  SpinGroup::UnPolarized, 1e-2, 1e-9);}
TEST(ResponseKernel, H2O_PBE_AnalyticEqualsFiniteDifference_Pol)    {MolecularKernelEqualsFD(Hamiltonian::Model::PBE,  SpinGroup::Polarized,   1e-2, 1e-9);}
TEST(ResponseKernel, H2O_PBE0_AnalyticEqualsFiniteDifference_UnPol) {MolecularKernelEqualsFD(Hamiltonian::Model::PBE0, SpinGroup::UnPolarized, 1e-2, 1e-9);}
TEST(ResponseKernel, H2O_PBE0_AnalyticEqualsFiniteDifference_Pol)   {MolecularKernelEqualsFD(Hamiltonian::Model::PBE0, SpinGroup::Polarized,   1e-2, 1e-9);}

TEST(ResponsePolarizability, H2O_PBE0_Analytic_vsPySCF)
{
    const double pyscf[3]={3.38060192, 7.21511536, 5.76556184};
    HybridAlphaEqualsPySCF(Hamiltonian::Model::PBE0, pyscf, "PBE0");
}
TEST(ResponsePolarizability, H2O_PBE_Analytic_vsPySCF)
{
    const double pyscf[3]={3.46612437, 7.37146644, 5.93139369};
    HybridAlphaEqualsPySCF(Hamiltonian::Model::PBE, pyscf, "PBE");
}

//====================================================================================================
//  THE ORBITAL HESSIAN (doc/MinimumCheckPlan.md M2): Davidson on (ε_a - ε_i) + sqrt(w) K δD, against PySCF's stability matrix and
//  against the energy's own second derivative along a rotation (pin 32a: F = dE/dD, not only K = ∂F/∂D).
//====================================================================================================
namespace {

struct HessianParts
{
    std::unique_ptr<Response::Reference>          ref;     // on the heap: the frame holds a reference to it
    std::optional<Response::OrbitalFrame<double>> frame;
    std::unique_ptr<const ChargeDensity::tDM_CD<double>> D0;   // the linearisation point, kept alive beside the kernel
    std::unique_ptr<Hamiltonian::ResponseKernel<double>> K;
};
HessianParts MakeHessianParts(MoleculeCalculation& calc)
{
    const auto& wf=ResponseFacadeTests::WF(calc);
    const auto* bs=ResponseFacadeTests::Basis(calc);
    HessianParts parts;
    parts.ref=std::make_unique<Response::Reference>(Response::MakeReference(wf, OccupationConfig{}, {.acrossK=true, .acrossSpin=false},
                                                                            std::numeric_limits<double>::quiet_NaN()));
    parts.frame.emplace(Response::MakeOrbitalFrame(*parts.ref, wf, bs->GetOverlap()));
    parts.D0=wf.MakeChargeDensity();
    parts.K=ResponseFacadeTests::Ham(calc).MakeResponseKernel(bs, parts.D0.get());
    return parts;
}

//! exp(X) by its series (X small and antisymmetric here: the terms fall below 1e-17 of the sum within ~20).
rmat_t Expm(const rmat_t& X)
{
    const size_t m=X.rows();
    rmat_t U(m, m, 0.0), term(m, m, 0.0);
    for (size_t i=0;i<m;i++) {U(i,i)=1.0; term(i,i)=1.0;}
    for (int k=1; k<60; ++k)
    {
        term=term*X/double(k);
        U+=term;
        double tn=0.0; for (size_t i=0;i<m;i++) for (size_t j=0;j<m;j++) tn=qchem::NanMax(tn, std::abs(term(i,j)));
        if (tn<1e-18) break;
    }
    return U;
}

//! The total energy at the orbitals rotated by exp(t X), X_ai = -X_ia = y_k / sqrt(w_k) on each rotation k (the operator's κ).
//! The rotation is exact (unitary), so D stays idempotent with the same occupations: E(t) = E0 + t^2 y^T H y + O(t^3).
double EnergyAtRotation(MoleculeCalculation& calc, const std::vector<Response::OrbitalRotation>& rot, const vec_t<double>& y, double t)
{
    const auto& wf=ResponseFacadeTests::WF(calc);
    auto& H=ResponseFacadeTests::Ham(calc);
    const auto* wb=ResponseFacadeTests::Basis(calc);
    auto cd=std::make_unique<ChargeDensity::tBlocked_CD<double>>();
    size_t b=0;
    for (const auto& [ir, blk] : wf.OrbitalBlocks())
    {
        const auto* os=dynamic_cast<const Orbitals::TOrbitals<double>*>(&blk);
        const auto* bs=dynamic_cast<const Hamiltonian::robs_t*>(os->GetBasisSet());
        const size_t n=bs->GetNumFunctions();
        std::vector<rvec_t> c;
        std::vector<double> o;
        for (const auto* orb : os->Iterate<Orbitals::TOrbital<double>>()) {c.push_back(orb->GetCoeff()); o.push_back(orb->GetOccupation());}
        const size_t m=c.size();
        rmat_t X(m, m, 0.0);
        for (size_t k=0;k<rot.size();k++)
            if (rot[k].block==b) {const double kap=t*y[k]/std::sqrt(rot[k].weight); X(rot[k].a, rot[k].i)+=kap; X(rot[k].i, rot[k].a)-=kap;}
        const rmat_t U=Expm(X);
        rsmat_t D(n);
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=0.0;
        for (size_t p=0;p<m;p++)
        {
            if (o[p]==0.0) continue;
            rvec_t cp(n, 0.0);
            for (size_t q=0;q<m;q++) cp+=U(q,p)*c[q];
            for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)+=o[p]*cp[i]*cp[j];
        }
        cd->Insert(std::unique_ptr<ChargeDensity::tDM_CD<double>>(
            ChargeDensity::IrrepCD_Factory<double>(D, bs, wb->GetOverlap().template Of<double>()[SpatialIrrep(bs->GetSymt())], ir, ChargeDensity::RhoRoute::Direct)), ir);
        b++;
    }
    H.RefreshForDensity(wb, cd.get());
    return H.GetTotalEnergy(cd.get()).GetTotalEnergy();
}

//! The lowest \a nRoots eigenvalues by Davidson, the dense H built column by column (its asymmetry = pin 32a on the whole space), and
//! E''(0) along the lowest eigenvector and a random direction equal to 2 y^T H y.  Returns the Davidson values.
rvec_t CheckOrbitalHessian(MoleculeCalculation& calc, const char* name, size_t nRoots)
{
    auto parts=MakeHessianParts(calc);
    Response::OrbitalHessian<double> H(*parts.ref, *parts.frame, *parts.K);
    DavidsonParams p; p.nRoots=nRoots; p.tol=1e-9;
    auto out=SolveDavidson<double>(H, &H.GetDiagonal(), {}, p);
    EXPECT_TRUE(out.IsOk()) << (out ? "" : out.Error().detail);
    if (!out) return {};
    const auto& s=out.Value();
    const auto dom=H.Dominant(s.vectors[0]);
    std::cout << "[orbital hessian] " << name << " dim " << H.Dimension() << " applications " << s.iterations << " asym(subspace) " << s.asymmetry
              << " lowest"; for (double v : s.values) std::cout << " " << std::setprecision(10) << v;
    std::cout << "  soft direction " << dom.irrep.Label() << " " << dom.i << "->" << dom.a << " share " << dom.share << std::endl;

    // The dense H, column by column: symmetric to roundoff where every term's F = dE/dD.  The bound: each column is one Fock build,
    // whose roundoff is ~1e3 eps relative to its largest entry (a sum over ~n^4 integrals is far smaller than that in practice).
    const size_t n=H.Dimension();
    rmat_t M(n, n);
    for (size_t k=0;k<n;k++) {vec_t<double> e(n, 0.0); e[k]=1.0; const auto c=H.Apply(e, 0.0); for (size_t i=0;i<n;i++) M(i,k)=c[i];}
    double asym=0.0, scale=0.0;
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) {asym=qchem::NanMax(asym, std::abs(M(i,j)-M(j,i))); scale=qchem::NanMax(scale, std::abs(M(i,j)));}
    std::cout << "[orbital hessian] " << name << " dense max|H - H^T| " << asym << "  max|H| " << scale << std::endl;
    EXPECT_LT(asym, 1e3*std::numeric_limits<double>::epsilon()*scale) << name << ": the kernel is not a Hessian (pin 32a)";

    // E''(0) = 2 y^T H y along the soft direction and a random one, by the 5-point stencil at t = 1e-2.  Error budget: truncation
    // t^4 E^(6)/90 (curvatures O(1): ~1e-10) and roundoff ~64 x 1e-13 / (12 t^2) ~ 5e-9 on E ~ 76 Ha; gated at 1e-6 relative.
    std::mt19937 g(20261220);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    vec_t<double> r(n); double rn=0.0; for (size_t i=0;i<n;i++) {r[i]=u(g); rn+=r[i]*r[i];} r/=std::sqrt(rn);
    const auto rot=parts.ref->OrbitalRotations();
    for (const auto& [label, y] : {std::pair<const char*, vec_t<double>>{"soft", s.vectors[0]}, {"random", r}})
    {
        const auto Hy=H.Apply(y, 0.0);
        double yHy=0.0; for (size_t i=0;i<n;i++) yHy+=y[i]*Hy[i];
        const double t=1e-2;
        const double E0=EnergyAtRotation(calc, rot, y, 0.0), Ep=EnergyAtRotation(calc, rot, y, t), Em=EnergyAtRotation(calc, rot, y, -t),
                     E2p=EnergyAtRotation(calc, rot, y, 2*t), E2m=EnergyAtRotation(calc, rot, y, -2*t);
        const double d2E=(-E2p+16*Ep-30*E0+16*Em-E2m)/(12*t*t);
        std::cout << "[orbital hessian] " << name << " " << label << ": 2 y^T H y " << std::setprecision(12) << 2*yHy << "  E''(FD) " << d2E
                  << "  rel " << (d2E-2*yHy)/(2*yHy) << std::endl;
        EXPECT_NEAR(d2E, 2*yHy, 1e-6*std::abs(2*yHy)) << name << " " << label << ": the Hessian is not the energy's second derivative (pin 32a)";
    }
    return s.values;
}

std::unique_ptr<MoleculeCalculation> ConvergedWaterHF(SpinGroup g)
{
    RunOptions o{.model=Model::HF, .scf=tight, .molecule={.basis="dzvp"}};
    o.spin=g;
    if (g==SpinGroup::Polarized) o.multiplicity=1;
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(*Water(), o)).TakeValue();
    EXPECT_TRUE(calc->Converge());
    return calc;
}

} // namespace

//! H₂O/dzvp RHF at its converged answer: the lowest three eigenvalues equal those of PySCF's singlet stability matrix A + B built from
//! its own response (scripts/m2_h2o_orbital_hessian.py; PySCF 2.14.0, 2026-12-20, E = -76.0229031959 = ours to 1e-9).  PySCF's
//! \c stability.rhf_internal reports 4 x these (1.47726624 / 1.70531986 / 1.83637556): the same matrix in its unscaled metric.
//! Measured: 2e-9 from PySCF (whose own SCF moves them ~3e-9 run to run); gated at 1e-7.
TEST(OrbitalHessian, H2O_HF_LowestEigenvaluesEqualPySCFsStabilityMatrix_UnPol)
{
    auto calc=ConvergedWaterHF(SpinGroup::UnPolarized);
    const double pyscf[3]={0.3693164687, 0.4263282128, 0.4590934557};
    const rvec_t v=CheckOrbitalHessian(*calc, "HF UnPol", 3);
    ASSERT_EQ(v.size(), 3u);
    for (size_t r=0;r<3;r++) EXPECT_NEAR(v[r], pyscf[r], 1e-7) << "root " << r;
}
//! The same state as two spin channels: the rotations now include the spin-POLARISING ones, so the two lowest roots are PySCF's TRIPLET
//! (RHF -> UHF) stability eigenvalues (the same script, singlet=False; also what \c stability.rhf_external prints), and the singlet's
//! lowest root is still among the roots.  Measured: 4e-9 and 2e-8 from PySCF; gated at 1e-7.
TEST(OrbitalHessian, H2O_HF_PolarizedSingletHasTheTripletRootsBelowTheSinglet)
{
    auto calc=ConvergedWaterHF(SpinGroup::Polarized);
    const rvec_t v=CheckOrbitalHessian(*calc, "HF Pol", 4);
    ASSERT_EQ(v.size(), 4u);
    EXPECT_NEAR(v[0], 0.2894759026, 1e-7) << "the lowest triplet root";
    EXPECT_NEAR(v[1], 0.3213904178, 1e-7) << "the second triplet root";
    double nearest=1e300; for (double x : v) nearest=std::min(nearest, std::abs(x-0.3693164687));
    EXPECT_LT(nearest, 1e-7) << "the singlet's lowest root must be among the polarized roots";
}
//! PBE0 (fitted Hartree + Becke-mesh GGA + exact exchange through Mixed): against PySCF's A + B (xc 'pbe0', grid level 5, E =
//! -76.3491523005).  Our energy and α agree with PySCF to ~1e-6 relative (the mesh and fit), so the gate is 1e-5 relative.
//! Measured: 1.2e-6 relative (root 0).
TEST(OrbitalHessian, H2O_PBE0_LowestEigenvaluesEqualPySCFsStabilityMatrix_UnPol)
{
    auto calc=ConvergedWater(Model::PBE0, SpinGroup::UnPolarized);
    const double pyscf[3]={0.3297608074, 0.3917282716, 0.4157135260};
    const rvec_t v=CheckOrbitalHessian(*calc, "PBE0 UnPol", 3);
    ASSERT_EQ(v.size(), 3u);
    for (size_t r=0;r<3;r++) EXPECT_NEAR(v[r], pyscf[r], 1e-5*pyscf[r]) << "root " << r;
}

//! RHF -> UHF ON THE UNPOLARIZED RUN ITSELF (doc/MinimumCheckPlan.md M5 (a)): the spin-polarising rotations κ↑ = -κ↓ of the converged
//! closed shell, through the frame's spin-resolved door (\c RotationKind::SpinPolarising) -- no Polarized run is built.  Two routes: PySCF's
//! triplet stability matrix (scripts/m5_external_stability.py, PySCF 2.14.0 2026-12-21, = M2's banked triplet roots) and M2's Polarized run,
//! whose internal check reached the same roots (the gate just above).  The dense operator must be symmetric to roundoff (pin 32a).  Gated
//! at 1e-7, the Real gates' PySCF run-to-run spread.
TEST(OrbitalHessian, H2O_HF_SpinPolarisingRotationsOfAnUnPolarizedRunArePySCFsTripletRoots)
{
    auto calc=ConvergedWaterHF(SpinGroup::UnPolarized);
    auto parts=MakeHessianParts(*calc);
    Response::OrbitalHessian<double> H(*parts.ref, *parts.frame, *parts.K, Response::RotationKind::SpinPolarising);
    DavidsonParams p; p.nRoots=3; p.tol=1e-9;
    auto out=SolveDavidson<double>(H, &H.GetDiagonal(), {}, p);
    ASSERT_TRUE(out.IsOk()) << out.Error().detail;
    std::cout << "[orbital hessian] HF UnPol SPIN-POLARISING lowest"; for (double v : out->values) std::cout << " " << std::setprecision(10) << v;
    std::cout << "  applications " << out->iterations << std::endl;
    const double pyscf[4]={0.2894759026, 0.3213904178, 0.3639885948, 0.3703545029};
    EXPECT_NEAR(out->values[0], pyscf[0], 1e-7) << "lambda_min, the root the check reads";
    // The dense operator: symmetric, and its lowest four eigenvalues are PySCF's.  (Davidson from the smallest-gap start vectors found
    // roots 1, 2 and 4: root 3's eigenvector has no component in its start space -- a symmetry the run does not impose -- so the
    // spectrum is gated on the dense matrix, and Davidson only on lambda_min.)
    const size_t n=H.Dimension();
    rsmat_t M(n);
    rmat_t A(n, n);
    for (size_t k=0;k<n;k++) {vec_t<double> e(n, 0.0); e[k]=1.0; const auto c=H.Apply(e, 0.0); for (size_t i=0;i<n;i++) A(i,k)=c[i];}
    double asym=0.0, scale=0.0;
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) {asym=qchem::NanMax(asym, std::abs(A(i,j)-A(j,i))); scale=qchem::NanMax(scale, std::abs(A(i,j)));}
    EXPECT_LT(asym, 1e3*std::numeric_limits<double>::epsilon()*scale) << "the spin-polarising operator is not symmetric (pin 32a)";
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) M(i,j)=0.5*(A(i,j)+A(j,i));
    rvec_t w; rmat_t U;
    blazem::eigen(M, w, U);
    for (size_t r=0;r<4;r++) EXPECT_NEAR(w[r], pyscf[r], 1e-7) << "dense root " << r;
}
//! A Polarized reference already holds these rotations (its internal check): the external operator refuses it, naming why.
TEST(OrbitalHessian, SpinPolarisingRotationsRefuseAPolarizedReference)
{
    auto calc=ConvergedWaterHF(SpinGroup::Polarized);
    auto parts=MakeHessianParts(*calc);
    try { Response::OrbitalHessian<double> H(*parts.ref, *parts.frame, *parts.K, Response::RotationKind::SpinPolarising); FAIL() << "accepted a Polarized reference"; }
    catch (const std::invalid_argument& e) { EXPECT_NE(std::string(e.what()).find("already resolves spin"), std::string::npos) << e.what(); }
}
//! RHF -> UKS ON THE UNPOLARIZED DFT RUN ITSELF (doc/MinimumCheckPlan.md M5 (a), lane A 2026-12-22): the UnPol XC term answers a spin-resolved
//! δ with the spin-resolved kernel f^{σσ'} at ζ = 0, so the spin-polarising rotations see f↑↑ - f↑↓.  Against PySCF's triplet stability
//! matrix (scripts/m5_external_stability.py, xc 'lda,vwn' / 'pbe' / 'pbe0', grid level 5).  Our energies and α agree with PySCF to ~1e-6
//! relative (the mesh and fit, the PBE0 Real gate above), so the gate is 1e-5 relative.  The dense operator must be symmetric (pin 32a).
void SpinPolarisingRootsArePySCFsTriplet(Hamiltonian::Model m, const char* label, const double pyscf[3])
{
    auto calc=ConvergedWater(m, SpinGroup::UnPolarized);
    auto parts=MakeHessianParts(*calc);
    Response::OrbitalHessian<double> H(*parts.ref, *parts.frame, *parts.K, Response::RotationKind::SpinPolarising);
    const size_t n=H.Dimension();
    rmat_t A(n, n);
    for (size_t k=0;k<n;k++) {vec_t<double> e(n, 0.0); e[k]=1.0; const auto c=H.Apply(e, 0.0); for (size_t i=0;i<n;i++) A(i,k)=c[i];}
    double asym=0.0, scale=0.0;
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) {asym=qchem::NanMax(asym, std::abs(A(i,j)-A(j,i))); scale=qchem::NanMax(scale, std::abs(A(i,j)));}
    std::cout << "[orbital hessian] " << label << " UnPol SPIN-POLARISING asym " << asym/scale;
    EXPECT_LT(asym, 1e-9*scale) << "the spin-polarising operator is not symmetric (pin 32a)";
    rsmat_t M(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) M(i,j)=0.5*(A(i,j)+A(j,i));
    rvec_t w; rmat_t U;
    blazem::eigen(M, w, U);
    std::cout << " lowest"; for (size_t r=0;r<3;r++) std::cout << " " << std::setprecision(10) << w[r];
    std::cout << std::endl;
    for (size_t r=0;r<3;r++) EXPECT_NEAR(w[r], pyscf[r], 1e-5*pyscf[r]) << label << " dense root " << r;
}
TEST(OrbitalHessian, H2O_LDA_SpinPolarisingRotationsOfAnUnPolarizedRunArePySCFsTripletRoots)
{const double p[3]={0.2628506665, 0.3308541809, 0.3450331527}; SpinPolarisingRootsArePySCFsTriplet(Model::LDA,  "LDA",  p);}
TEST(OrbitalHessian, H2O_PBE_SpinPolarisingRotationsOfAnUnPolarizedRunArePySCFsTripletRoots)
{const double p[3]={0.2566183479, 0.3233131872, 0.3350161349}; SpinPolarisingRootsArePySCFsTriplet(Model::PBE,  "PBE",  p);}
TEST(OrbitalHessian, H2O_PBE0_SpinPolarisingRotationsOfAnUnPolarizedRunArePySCFsTripletRoots)
{const double p[3]={0.2723085136, 0.3365664917, 0.3512695540}; SpinPolarisingRootsArePySCFsTriplet(Model::PBE0, "PBE0", p);}

//! THE MOLECULAR XC-MESH TRANSITION PAIR THREADED (lane A 2026-12-22, OpenWork §4 "minimum check on a molecule: the transition sampler on one
//! core"): the orbital Hessian of an UnPol H2O PBE run (dense Becke-mesh tables: the plain and gradient transition forward / adjoint) applied
//! to one fixed vector is BIT-IDENTICAL serial and threaded -- the forward writes disjoint row batches, the adjoint sums a FIXED group
//! partition in group order.  Both kinds (Internal, SpinPolarising: M5 (a)'s spin-resolved δ) take the same doors.  It also prints the per-application wall at each count.
TEST(OrbitalHessian, H2O_PBE_ApplyIsBitIdenticalAcrossThreads)
{
    auto calc=ConvergedWater(Model::PBE, SpinGroup::UnPolarized);
    auto parts=MakeHessianParts(*calc);
    for (auto kind : {Response::RotationKind::Internal, Response::RotationKind::SpinPolarising})
    {
        Response::OrbitalHessian<double> H(*parts.ref, *parts.frame, *parts.K, kind);
        vec_t<double> y(H.Dimension());
        for (size_t i=0;i<y.size();i++) y[i]=std::sin(1.0+0.37*double(i));   // fixed, every rotation touched
        auto apply=[&](int workers, double& wall)
        {
            qchem::ScopedWorkerThreads scope(workers);
            (void)H.Apply(y, 0.0);                                             // warm (tables, kernel arrays)
            const auto t0=std::chrono::steady_clock::now();
            auto r=H.Apply(y, 0.0);
            wall=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
            return r;
        };
        double w1=0.0, wn=0.0;
        const auto a=apply(1, w1);
        const auto b=apply(4, wn);
        size_t differing=0;
        for (size_t i=0;i<a.size();i++) differing += (a[i]!=b[i]);
        std::cout << "[transition threads] " << (kind==Response::RotationKind::Internal ? "Internal" : "SpinPolarising") << " apply wall 1 thread "
                  << w1 << " s, 4 threads " << wn << " s" << std::endl;
        EXPECT_EQ(differing, 0u) << "H y differs between 1 and 4 threads in " << differing << " of " << a.size() << " entries (a race or an unordered sum)";
    }
}

//! THE ROTATED STATE M4 steps to (Response::MakeRotatedDensity): its energy equals the M2 gate's own rotated-state energy (EnergyAtRotation:
//! a plain series exp and a hand-built density) along a random direction at a FINITE angle (t = 0.7, far past the quadratic regime, so a
//! wrong sign or weight in X shows), and at t = 0 the converged energy.  Both routes are exact rotations, so they differ by roundoff
//! only: two Fock builds on E ~ 76 Ha, ~1e3 eps x 76 ~ 2e-11; gated at 1e-9.
TEST(OrbitalHessian, H2O_HF_TheRotatedDensityIsTheExactRotationsDensity)
{
    auto calc=ConvergedWaterHF(SpinGroup::UnPolarized);
    const auto& wf=ResponseFacadeTests::WF(*calc);
    auto& H=ResponseFacadeTests::Ham(*calc);
    const auto* bs=ResponseFacadeTests::Basis(*calc);
    const Response::Reference ref=Response::MakeReference(wf, OccupationConfig{}, {.acrossK=true, .acrossSpin=false}, std::numeric_limits<double>::quiet_NaN());
    const auto rot=ref.OrbitalRotations();
    std::mt19937 g(20261221);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    vec_t<double> y(rot.size()); double yn=0.0; for (size_t i=0;i<y.size();i++) {y[i]=u(g); yn+=y[i]*y[i];} y/=std::sqrt(yn);
    const ChargeDensity::DensityMaker maker(ChargeDensity::RhoRoute::Direct);
    auto energyOf=[&](double t)
    {
        auto cd=Response::MakeRotatedDensity(ref, wf, bs->GetOverlap(), maker, y, t);
        EXPECT_NEAR(cd->GetTotalCharge(), 10.0, 1e-10) << "an exact rotation keeps every occupation: t = " << t;
        H.RefreshForDensity(bs, cd.get());
        return H.GetTotalEnergy(cd.get()).GetTotalEnergy();
    };
    const double e0=energyOf(0.0), e7=energyOf(0.7), ref7=EnergyAtRotation(*calc, rot, y, 0.7);
    std::cout << "[rotated density] E(0) " << std::setprecision(12) << e0 << "  E(0.7) " << e7 << "  M2 route " << ref7 << std::endl;
    EXPECT_NEAR(e0, calc->Energy(), 1e-9) << "no rotation is the converged state";
    EXPECT_NEAR(e7, ref7, 1e-9) << "MakeRotatedDensity is not the exact rotation's density";
    EXPECT_GT(e7-e0, 1e-3) << "a finite rotation of a MINIMUM raises E (lambda_min 0.37: ~0.37 t^2 at least to second order)";
}

//=====================================================================================================
//  THE ATOM'S WITHIN-BLOCK RESPONSE DOOR (lane A 2026-12-20; doc/Records/MinimumCheckDesign.md §1): AtomCalculation::MakeResponseKernel /
//  MakeResponseReference / MakeResponseFrame on the atom's own irrep blocks, about converged Ne (closed shell: integer fill, spherical).
//  δD is the occupied-subspace rotation per block (it keeps every block, so the radial-only DFT mesh and the l = 0 multipole Hartree
//  represent it exactly).  The kernel the DOOR builds must be the FD of the run's own Fock; the reference and frame must align with it.
//  GATE = ROUNDOFF: the four-point stencil's roundoff is ~1.5 eps |F_ij| / h, |F_ij| <~ 1e2 on Ne's core functions, so <~ 3e-12 absolute at
//  h = 1e-2, i.e. <~ 3e-10 of the smallest block response (>~ 1e-2); its h^4 truncation is below that at amplitude 0.05.  Gate 1e-9 relative.
//  MEASURED 2026-12-20 (h = 1e-2): HF 2e-12..2e-11, LDA (Slater + VWN, the default multipole Hartree) 2e-11..1e-10, PADE (libxc) 2e-11, in
//  every block.  The LDA p block once read 1.4e-8 (UnPol) / 1.2e-7 (Pol), FLAT in h: VWN's and libxc's KERNELS cut the density at 1e-12 while
//  their POTENTIALS did not, so the kernel missed the derivative of the Fock on the diffuse p function's tail.  The kernels now share the
//  potentials' guard (VWN: one floor for every face, XCKernel.VWN_KernelIsFiniteWhereverThePotentialIsAndSharesItsFloor).  (A stated Dunlap
//  Hartree on the atom gives an ERRATIC oracle, 2e-8..4e-7 non-monotonic in h: its Fock carries small fixed jumps, the GPW PBE note's
//  "jump/h"; not gated here.)
//=====================================================================================================
namespace {

std::unique_ptr<AtomCalculation> ConvergedNe(Hamiltonian::Model m, SpinGroup g)
{
    RunOptions o{.spin=g, .model=m};   // Polarized: Ne's closed shell in two channels (an atom's spin is its configuration's)
    o.scf=tight;
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(10, 0, o)).TakeValue();
    (void)calc->Converge();
    EXPECT_TRUE(calc->IsConverged());
    return calc;
}

void AtomKernelEqualsFD(Hamiltonian::Model m, SpinGroup g, double h, double tol)
{
    auto calc=ConvergedNe(m, g);
    const auto& wf=ResponseFacadeTests::WF(*calc);
    const auto* bs=ResponseFacadeTests::Basis(*calc);
    // The door's three pieces agree on the blocks, and the closed shell's gap is resolved.
    const Response::Reference ref=calc->MakeResponseReference();
    const auto frame=calc->MakeResponseFrame(ref);
    EXPECT_EQ(ref.NumBlocks(), frame.NumBlocks());
    EXPECT_EQ(ref.NumBlocks(), wf.OrbitalBlocks().size());
    const auto gap=ref.Gap(Symmetry::Invariant());
    ASSERT_TRUE(gap.IsOk()) << gap.Error().detail;
    EXPECT_GT(gap.Value().gap, 0.1) << "Ne's within-block HOMO-LUMO gap";
    auto analytic=calc->MakeResponseKernel();

    std::mt19937 rng(20261220);
    const auto dD=OccupiedRotation(wf, rng, 0.05);
    auto delta=ChargeDensity::AO_TransitionDensity_Factory<double>(AsTransition(dD, bs->GetOverlap()), std::make_shared<Symmetry::Invariant>());
    auto A=analytic->InducedFock(*delta);
    FD_ResponseKernel<double> fd(ResponseFacadeTests::Ham(*calc), bs, GroundDensity(wf), h);
    auto F=fd.InducedFock(*delta);
    for (const auto& b : dD)
    {
        const rmat_t a=A->Matrix(b.irrep, b.irrep), f=F->Matrix(b.irrep, b.irrep);
        double diff=0, scale=0;
        for (size_t i=0;i<f.rows();i++)
            for (size_t j=0;j<f.columns();j++) {diff=qchem::NanMax(diff, std::fabs(a(i,j)-f(i,j))); scale=qchem::NanMax(scale, std::fabs(f(i,j)));}
        std::cout << "[atom kernel] " << b.irrep.Label() << "  max|FD| " << scale << "  max|analytic-FD| " << diff << "  rel " << diff/scale << std::endl;
        EXPECT_GT(scale, 1e-3) << b.irrep.Label();
        EXPECT_LT(diff/scale, tol) << b.irrep.Label() << ": the atom door's kernel vs finite difference";
    }
}
} // namespace

TEST(ResponseKernel, Ne_HF_AtomDoorEqualsFiniteDifference_UnPol)   {AtomKernelEqualsFD(Hamiltonian::Model::HF,   SpinGroup::UnPolarized, 1e-2, 1e-9);}
TEST(ResponseKernel, Ne_HF_AtomDoorEqualsFiniteDifference_Pol)     {AtomKernelEqualsFD(Hamiltonian::Model::HF,   SpinGroup::Polarized,   1e-2, 1e-9);}
TEST(ResponseKernel, Ne_LDA_AtomDoorEqualsFiniteDifference_UnPol)  {AtomKernelEqualsFD(Hamiltonian::Model::LDA,  SpinGroup::UnPolarized, 1e-2, 1e-9);}
TEST(ResponseKernel, Ne_LDA_AtomDoorEqualsFiniteDifference_Pol)    {AtomKernelEqualsFD(Hamiltonian::Model::LDA,  SpinGroup::Polarized,   1e-2, 1e-9);}
TEST(ResponseKernel, Ne_PADE_AtomDoorEqualsFiniteDifference_UnPol) {AtomKernelEqualsFD(Hamiltonian::Model::PADE, SpinGroup::UnPolarized, 1e-2, 1e-9);}   // libxc's kernel guard
// (No PBE arm: an atom refuses a GGA at setup -- its radial-only mesh has no density-gradient sampling route yet.)

//=====================================================================================================
//  R2: THE PERIODIC KERNEL (GPW Hartree + ALDA f_xc, +U at U = 0) against the same FD oracle, on a CONVERGED
//  solid -- XC is nonlinear, so D0 must be a real, positive density (random D0 would sample f_xc at rho < 0).
//  Si diamond at Gamma (SCFTrace's cell), complex ansatz (the response faces serve complex blocks), and a
//  Si-p manifold at U = 0 so the run carries Hubbard channels for the facade's probe.
//=====================================================================================================
namespace {

//! \a U (Hartree) and \a alpha on site 0's p manifold; \a spectator adds site 1's p at U = 0 (a projector-set
//! member that carries no +U -- the §3d Q10 case: measured, not perturbed by default).
SCFParams SiParams()
{
    SCFParams par;
    // 200, not 80: the POLARIZED k211 ground state needs more than 80 (2026-09-29); a cap costs nothing unless hit (trap 3).
    par.NMaxIter=200; par.MinΔρPerElectron=1e-7; par.MinΔE=1e-10; par.MinΔFD=1e-7; par.MinVirial=std::nullopt; par.MinFD=std::nullopt;
    return par;
}
std::unique_ptr<SolidCalculation> ConvergedSi(SpinGroup g, double alpha=0.0, double U=0.0, bool spectator=false,
                                              ivec3_t kmesh=ivec3_t(1,1,1), bool impose=false,
                                              double alphaUp=0.0, double alphaDown=0.0,
                                              std::vector<double> alphaSlot={}, const Smearing& smearing={})
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    Lattice_3D lat(cell, kmesh);
    auto mol=std::shared_ptr<const BasisSet::Real_BS>(
        BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::SIPP_SR, &cell,
                                    BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    SCFParams par=SiParams();
    par.SmearingKind=smearing.kind; par.SmearingkT=smearing.width; par.SmearingOrder=smearing.order;
    RunOptions o{.Nelec=8, .multiplicity = g==SpinGroup::Polarized ? 1 : 0, .spin=g, .species={{"Si",4}}, .solid={.densityEcut=20.0, .hubbard={{.site=0, .l=1, .U=U, .alpha=alpha, .alphaUp=alphaUp, .alphaDown=alphaDown, .alphaSlot=alphaSlot, .projector=qchem::Hamiltonian::HubbardProjectorKind::SiteLMultiplets}}, .responseQMeshes={ivec3_t(1,1,1)}}};
    if (spectator) o.solid.hubbard.push_back({.site=1, .l=1, .U=0.0, .projector=qchem::Hamiltonian::HubbardProjectorKind::SiteLMultiplets});
    o.imposeSymmetry=impose;
    o.spins={0,0};   // Si is non-magnetic: the polarized +U arm states it (OpenWork §3, 2026-10-26)
    o.scf=par; auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(lat, mol, o)).TakeValue(); (void)calc->Converge();
    EXPECT_TRUE(calc->DidConverge());
    return calc;
}

//! THE +U HANDLE FOLLOWS ITS HAMILTONIAN (user ruling 2026-12-12; the controller's check).  The handle co-owns the +U term, so the
//! calculation must replace it WITH the Hamiltonian at every rebuild; a handle left behind would keep the old term alive and answer
//! for it.  Si Γ +U with the grids left to the pilot: every iteration records the handle the calculation holds, and after the run every
//! handle but the current one must be EXPIRED (nothing reachable still owns an old term).  The run must rebuild at least once, or
//! the check is vacuous.
TEST(ResponseKernel, GPW_Si_U_APilotRebuildLeavesNoHandleOnTheOldTerm)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    auto mol=std::shared_ptr<const BasisSet::Real_BS>(
        BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::SIPP_SR, &cell,
                                    BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    RunOptions o{.Nelec=8, .multiplicity=0, .spin=SpinGroup::UnPolarized, .species={{"Si",4}},
                 .solid={.hubbard={{.site=0, .l=1, .U=2.0/27.211386245988, .projector=qchem::Hamiltonian::HubbardProjectorKind::SiteLMultiplets}}}};
    o.scf=SiParams();
    auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(lat, mol, o)).TakeValue();
    std::vector<std::weak_ptr<const Hamiltonian::HubbardChannels>> seen;   // one per distinct handle (owner identity, not address)
    auto record=[&]
    {
        const auto& ch=ResponseFacadeTests::Hub(*calc).channels;
        for (const auto& w : seen) if (!w.owner_before(ch) && !ch.owner_before(w)) return;
        seen.push_back(ch);
    };
    record();
    calc->OnIteration([&](const auto&){record();});
    (void)calc->Converge();
    ASSERT_TRUE(calc->DidConverge());
    record();
    ASSERT_GE(seen.size(), 2u) << "the run never rebuilt its Hamiltonian, so this check proves nothing";
    const auto& now=ResponseFacadeTests::Hub(*calc).channels;
    for (const auto& w : seen)
    {
        const bool current=!w.owner_before(now) && !now.owner_before(w);
        if (!current) EXPECT_TRUE(w.expired()) << "an old +U term is still owned after the rebuild";
    }
}

//! The converged density matrix of every (complex) block, in the wave function's order.
std::vector<GroundBlock<dcmplx>> GroundDensity(const WaveFunction::cWaveFunction& wf)
{
    std::vector<GroundBlock<dcmplx>> out;
    for (const auto& [ir, blk] : wf.OrbitalBlocks())
    {
        const auto* os=dynamic_cast<const Orbitals::TOrbitals<dcmplx>*>(&blk);
        if (!os) throw std::logic_error("GroundDensity: a real block -- the ground state must plan a response (responseQMeshes)");
        const auto* bs=dynamic_cast<const Hamiltonian::cobs_t*>(os->GetBasisSet());
        const size_t n=bs->GetNumFunctions();
        chmat_t D(n);
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=0.0;
        for (const auto* o : os->Iterate<Orbitals::TOrbital<dcmplx>>())
        {
            const double occ=o->GetOccupation();
            if (occ==0.0) continue;
            const cvec_t& c=o->GetCoeff();
            for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)+=occ*c[i]*std::conj(c[j]);
        }
        out.push_back({ir, bs, D});
    }
    return out;
}

void PeriodicAnalyticEqualsFD(SpinGroup g)
{
    // The FD step: h*amp must sit in the oracle's LINEAR range.  Since the XC feed samples the completion rung's sharp pairs EXACTLY at
    // L0's points (lane A 2026-11-27) the polarized FD at h = 1e-3 (h*amp 5e-5) went nonlinear (rel 5e-2); at h = 1e-4 the gap is
    // 9.8e-6 / 7.4e-6, the same as at h = 1e-3 with amp 0.005, so it is the kernel's floor and not the oracle's.  UnPol stays at 1e-3:
    // at 1e-4 or amp 0.005 it meets FD roundoff (9.5e-6).  An ORACLE setting; the gate below is unchanged.
    const double h = g==SpinGroup::Polarized ? 1e-4 : 1e-3;
    auto calc=ConvergedSi(g);
    const auto& wf=ResponseFacadeTests::WF(*calc);
    auto& H=ResponseFacadeTests::Ham(*calc);
    const auto D0=GroundDensity(wf);
    std::mt19937 rng(20260928);
    std::uniform_real_distribution<double> u(-0.05, 0.05);
    std::vector<GroundBlock<dcmplx>> dD;
    for (const auto& b : D0)
    {
        const size_t n=b.bs->GetNumFunctions();
        chmat_t X(n);
        for (size_t i=0;i<n;i++) {X(i,i)=u(rng); for (size_t j=i+1;j<n;j++) X(i,j)=dcmplx(u(rng),u(rng));}
        dD.push_back({b.irrep, b.bs, X});
    }
    const auto D0cd=wf.MakeChargeDensity();
    auto analytic=H.MakeResponseKernel(&calc->Basis(), D0cd.get());
    FD_ResponseKernel<dcmplx> fd(H, &calc->Basis(), D0, h);      // 4-point stencil (h: see above)
    auto delta=ChargeDensity::AO_TransitionDensity_Factory<dcmplx>(AsTransition(dD, calc->Basis().GetOverlap()), std::make_shared<Symmetry::Invariant>());
    auto A=analytic->InducedFock(*delta);
    auto F=fd.InducedFock(*delta);
    for (const auto& b : dD)
    {
        const mat_t<dcmplx> a=A->Matrix(b.irrep, b.irrep), f=F->Matrix(b.irrep, b.irrep);
        double diff=0, scale=0;
        for (size_t i=0;i<f.rows();i++)
            for (size_t j=0;j<f.columns();j++) {diff=qchem::NanMax(diff, std::abs(a(i,j)-f(i,j))); scale=qchem::NanMax(scale, std::abs(f(i,j)));}
        std::cout << "[R2 kernel] " << b.irrep.Label() << "  max|FD| " << scale << "  max|analytic-FD| " << diff
                  << "  rel " << diff/scale << std::endl;
        EXPECT_GT(scale, 1e-3) << b.irrep.Label();
        // MEASURED 2026-09-28 (4-point FD, h=1e-3, uniform XC raster): UnPol 7.2e-7; Pol ~4e-6 in the perturbed-
        // spin block -- a floor flat in h (1e-4..1e-3), in the dD amplitude, and in every knob tried (+U off, D0
        // route, D-aware screen, screen eps 1e-14); the functional's own kernel passes XCKernel.* to 1e-7.  OPEN,
        // doc/LinearResponsePlan.md §5d; 1000x below what chi or U can resolve.  ⚠ Do NOT move this gate to the
        // Becke mesh with a RANDOM dD: its far-tail points put h*drho >> rho0 and the FD saturates on the rho>0
        // guards (measured 5e-3 at h*amp=5e-5, 3e-5 at 5e-7) -- an ORACLE limit, not a kernel error.
        EXPECT_LT(diff/scale, 1e-5) << b.irrep.Label() << ": analytic Hartree + ALDA kernel vs finite difference";
    }
}

} // namespace

TEST(ResponseKernel, GPW_Si_AnalyticEqualsFiniteDifference_UnPol) {PeriodicAnalyticEqualsFD(SpinGroup::UnPolarized);}
TEST(ResponseKernel, GPW_Si_AnalyticEqualsFiniteDifference_Pol)   {PeriodicAnalyticEqualsFD(SpinGroup::Polarized);}

//=====================================================================================================
//  THE COMPLEX ORBITAL HESSIAN (MinimumCheckPlan M6): OrbitalHessian<dcmplx> on a converged GPW Si, every block complex (responseQMeshes,
//  as the stated minimum check plans them).  Its parameters are (Re y, Im y) per pair.  Gates (pin 32a, the molecular M2 gates' twins):
//  the dense H symmetric to roundoff, and E''(0) along the lowest eigenvector and a random direction = 2 y^T H y, E from a HAND-BUILT exact
//  rotation (U = exp(X), X anti-Hermitian, D = C U n U^† C^†), an independent route from the operator's δD bookkeeping.
//=====================================================================================================
namespace {
//! exp(X) for an anti-Hermitian X: scaling and squaring on a plain series (the test's own, independent of the library's).
mat_t<dcmplx> ExpAntiHermitian(const mat_t<dcmplx>& X)
{
    const size_t m=X.rows();
    double nrm=0.0; for (size_t i=0;i<m;i++) for (size_t j=0;j<m;j++) nrm=std::max(nrm, std::abs(X(i,j)));
    nrm*=double(m);
    int s=0; while (nrm>0.5) {nrm*=0.5; s++;}
    const mat_t<dcmplx> A=X*std::ldexp(1.0, -s);
    mat_t<dcmplx> U(m, m, dcmplx(0.0)), term(m, m, dcmplx(0.0));
    for (size_t i=0;i<m;i++) {U(i,i)=1.0; term(i,i)=1.0;}
    for (int k=1;k<40;k++) {term=term*A/double(k); U+=term;}
    for (int k=0;k<s;k++) U=U*U;
    return U;
}
//! E at the exact rotation by t along y (parameters 2k = Re y_k, 2k+1 = Im y_k; X_ai = t y_k / sqrt(w_k), X_ia = -conj X_ai).
double EnergyAtComplexRotation(const SolidCalculation& calc, const std::vector<Response::OrbitalRotation>& rot, const vec_t<double>& y, double t)
{
    const auto& wf=ResponseFacadeTests::WF(calc);
    auto& H=ResponseFacadeTests::Ham(calc);
    const auto* wb=&calc.Basis();
    auto cd=std::make_unique<ChargeDensity::tBlocked_CD<dcmplx>>();
    size_t b=0;
    for (const auto& [ir, blk] : wf.OrbitalBlocks())
    {
        const auto* os=dynamic_cast<const Orbitals::TOrbitals<dcmplx>*>(&blk);
        if (!os) throw std::logic_error("EnergyAtComplexRotation: a real block");
        const auto* bs=dynamic_cast<const Hamiltonian::cobs_t*>(os->GetBasisSet());
        const size_t n=bs->GetNumFunctions(), m=os->GetNumOrbitals();
        mat_t<dcmplx> C(n, m); rvec_t o(m); size_t p=0;
        for (const auto* orb : os->Iterate<Orbitals::TOrbital<dcmplx>>()) {const cvec_t& c=orb->GetCoeff(); for (size_t a=0;a<n;a++) C(a,p)=c[a]; o[p]=orb->GetOccupation(); p++;}
        mat_t<dcmplx> X(m, m, dcmplx(0.0));
        for (size_t k=0;k<rot.size();k++)
            if (rot[k].block==b)
            {
                const dcmplx kappa=t*dcmplx(y[2*k], y[2*k+1])/std::sqrt(rot[k].weight);
                X(rot[k].a, rot[k].i)+=kappa; X(rot[k].i, rot[k].a)-=std::conj(kappa);
            }
        const mat_t<dcmplx> CU=C*ExpAntiHermitian(X);
        const double wk=ir.sym->GetWeight();   // the block's BZ weight: a block's density matrix carries it (TOrbitals::MakeChargeDensity)
        chmat_t D(n);
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
        {
            dcmplx d=0.0;
            for (size_t q=0;q<m;q++) if (o[q]!=0.0) d+=o[q]*CU(i,q)*std::conj(CU(j,q));
            D(i,j)=wk*d;
        }
        cd->Insert(std::unique_ptr<ChargeDensity::tDM_CD<dcmplx>>(
            ChargeDensity::IrrepCD_Factory<dcmplx>(D, bs, wb->GetOverlap().template Of<dcmplx>()[SpatialIrrep(bs->GetSymt())], ir, ChargeDensity::RhoRoute::Direct)), ir);
        b++;
    }
    H.RefreshForDensity(wb, cd.get());
    return H.GetTotalEnergy(cd.get()).GetTotalEnergy();
}

void CheckComplexOrbitalHessian(const SolidCalculation& calc, const char* name)
{
    const auto& wf=ResponseFacadeTests::WF(calc);
    auto& Ham=ResponseFacadeTests::Ham(calc);
    const Response::Reference ref=Response::MakeReference(wf, OccupationConfig{}, {.acrossK=true, .acrossSpin=false}, std::numeric_limits<double>::quiet_NaN());
    const auto frame=Response::MakeOrbitalFrame(ref, wf, calc.Basis().GetOverlap());
    const auto D0=wf.MakeChargeDensity();
    const auto K=Ham.MakeResponseKernel(&calc.Basis(), D0.get());
    const Response::OrbitalHessian<dcmplx> H(ref, frame, *K);
    const size_t n=H.Dimension();
    ASSERT_EQ(n, 2*ref.OrbitalRotations().size()) << "a complex block has (Re, Im) per pair";
    // Symmetry: the dense H on a small space (each column one induced-Fock build); past 200 parameters, u_i^T H u_j = u_j^T H u_i on
    // four random unit vectors (the same pin-32a reading at 4 applications instead of n).
    double asym=0.0, scale=0.0;
    if (n<=200)
    {
        rmat_t M(n, n);
        for (size_t k=0;k<n;k++) {vec_t<double> e(n, 0.0); e[k]=1.0; const auto c=H.Apply(e, 0.0); for (size_t i=0;i<n;i++) M(i,k)=c[i];}
        for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) {asym=qchem::NanMax(asym, std::abs(M(i,j)-M(j,i))); scale=qchem::NanMax(scale, std::abs(M(i,j)));}
    }
    else
    {
        std::mt19937 gs(20261223);
        std::uniform_real_distribution<double> us(-1.0, 1.0);
        std::vector<vec_t<double>> u(4, vec_t<double>(n)), Hu;
        for (auto& v : u) {double vn=0.0; for (size_t i=0;i<n;i++) {v[i]=us(gs); vn+=v[i]*v[i];} v/=std::sqrt(vn); Hu.push_back(H.Apply(v, 0.0));}
        for (size_t a=0;a<4;a++) for (size_t b=0;b<4;b++)
        {
            double x=0.0, y=0.0; for (size_t i=0;i<n;i++) {x+=u[a][i]*Hu[b][i]; y+=u[b][i]*Hu[a][i];}
            asym=qchem::NanMax(asym, std::abs(x-y)); scale=qchem::NanMax(scale, std::abs(x));
        }
    }
    DavidsonParams p; p.nRoots=1; p.tol=1e-8;
    auto out=SolveDavidson<double>(H, &H.GetDiagonal(), {}, p);
    ASSERT_TRUE(out.IsOk()) << (out ? "" : out.Error().detail);
    const auto dom=H.Dominant(out->vectors[0]);
    std::cout << "[complex orbital hessian] " << name << " dim " << n << " lowest " << std::setprecision(10) << out->values[0]
              << " soft " << dom.irrep.Label() << " " << dom.i << "->" << dom.a << " share " << dom.share
              << "  max asymmetry " << asym << "  max|H| " << scale << std::endl;
    // The bound: a column is one induced-Fock build on the GPW grids; its roundoff is far below 1e3 eps of its largest entry (the
    // molecular gate's derivation; the grids' sums are of the same size).
    EXPECT_LT(asym, 1e3*std::numeric_limits<double>::epsilon()*scale) << name << ": the complex kernel is not a Hessian (pin 32a)";
    std::mt19937 g(20261222);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    vec_t<double> r(n); double rn=0.0; for (size_t i=0;i<n;i++) {r[i]=u(g); rn+=r[i]*r[i];} r/=std::sqrt(rn);
    const auto rot=ref.OrbitalRotations();
    for (const auto& [label, y] : {std::pair<const char*, vec_t<double>>{"soft", out->vectors[0]}, {"random", r}})
    {
        const auto Hy=H.Apply(y, 0.0);
        double yHy=0.0; for (size_t i=0;i<n;i++) yHy+=y[i]*Hy[i];
        const double t=1e-2;
        const double E0=EnergyAtComplexRotation(calc, rot, y, 0.0), Ep=EnergyAtComplexRotation(calc, rot, y, t), Em=EnergyAtComplexRotation(calc, rot, y, -t),
                     E2p=EnergyAtComplexRotation(calc, rot, y, 2*t), E2m=EnergyAtComplexRotation(calc, rot, y, -2*t);
        const double d2E=(-E2p+16*Ep-30*E0+16*Em-E2m)/(12*t*t);
        std::cout << "[complex orbital hessian] " << name << " " << label << ": 2 y^T H y " << std::setprecision(12) << 2*yHy << "  E''(FD) " << d2E
                  << "  rel " << (d2E-2*yHy)/(2*yHy) << std::endl;
        // Error budget: truncation t^4 E^(6)/90 ~ 1e-10; roundoff ~64 x 1e-13 / (12 t^2) ~ 5e-9 on E ~ 8 Ha; the grids' own linearity
        // (the R2 kernel gates' 7e-7 FD floor on Si): gated at 1e-5 relative.
        EXPECT_NEAR(d2E, 2*yHy, 1e-5*std::abs(2*yHy)) << name << " " << label << ": the Hessian is not the energy's second derivative (pin 32a)";
    }
}
} // namespace

TEST(OrbitalHessian, GPW_Si_Γ_ComplexBlocksAreTheEnergysSecondDerivative)      {auto c=ConvergedSi(SpinGroup::UnPolarized); CheckComplexOrbitalHessian(*c, "Si Γ");}
TEST(OrbitalHessian, GPW_Si_k311_ComplexBlocksAreTheEnergysSecondDerivative)   {auto c=ConvergedSi(SpinGroup::UnPolarized, 0.0, 0.0, false, ivec3_t(3,1,1)); CheckComplexOrbitalHessian(*c, "Si k311");}

//=====================================================================================================
//  GGA STAGE 6: THE PBE KERNEL (Hartree + the GGA f_xc with its gradient terms) against the same FD oracle, on a PBE Si at Γ on the
//  free Becke δ route (the only one a GGA takes).  The state is the bounded SiState: the identity holds about ANY positive ρ0, and an
//  unstated GGA mesh would make the pilot climb it (8-14 min a test, measured; this is ~1.5 min).  δD is the OCCUPIED-SUBSPACE rotation C_occ X C_occ† (X random Hermitian): its
//  |δρ| ≤ ||X|| ρ0/2 point by point (Cauchy-Schwarz), so the displaced densities stay positive on the Becke mesh's far tail, where a
//  random AO δD drives h·δρ past ρ0 and the FD saturates on libxc's ρ and σ guards (an ORACLE limit, the R2 note above).
//=====================================================================================================
namespace {
// The bounded Si state the q != 0 Hermiticity gates use (defined with them, below).
std::unique_ptr<SolidCalculation> SiState(ivec3_t kmesh, qcMesh::UnitCellKind xc, SpinGroup g, bool coarseBecke=false, bool pbe=false);

//! Per block, C_occ X C_occ† with X random Hermitian (entries in ±\a amp) over the block's occupied orbitals.
std::vector<GroundBlock<dcmplx>> OccupiedRotation(const WaveFunction::cWaveFunction& wf, std::mt19937& rng, double amp)
{
    std::uniform_real_distribution<double> u(-amp, amp);
    std::vector<GroundBlock<dcmplx>> out;
    for (const auto& [ir, blk] : wf.OrbitalBlocks())
    {
        const auto* os=dynamic_cast<const Orbitals::TOrbitals<dcmplx>*>(&blk);
        const auto* bs=dynamic_cast<const Hamiltonian::cobs_t*>(os->GetBasisSet());
        std::vector<cvec_t> occ;
        for (const auto* o : os->Iterate<Orbitals::TOrbital<dcmplx>>()) if (o->GetOccupation()>0.0) occ.push_back(o->GetCoeff());
        const size_t n=bs->GetNumFunctions(), m=occ.size();
        mat_t<dcmplx> X(m, m);
        for (size_t a=0;a<m;a++) {X(a,a)=u(rng); for (size_t b=a+1;b<m;b++) {X(a,b)=dcmplx(u(rng),u(rng)); X(b,a)=std::conj(X(a,b));}}
        chmat_t D(n);
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
        {
            dcmplx s=0.0;
            for (size_t a=0;a<m;a++) for (size_t b=0;b<m;b++) s+=occ[a][i]*X(a,b)*std::conj(occ[b][j]);
            D(i,j)=s;
        }
        out.push_back({ir, bs, D});
    }
    return out;
}

void PBEAnalyticEqualsFD(SpinGroup g)
{
    auto calc=SiState(ivec3_t(1,1,1), qcMesh::UnitCellKind::Becke, g, false, true);
    const auto& wf=ResponseFacadeTests::WF(*calc);
    auto& H=ResponseFacadeTests::Ham(*calc);
    const auto D0=GroundDensity(wf);
    std::mt19937 rng(20261130);
    const auto dD=OccupiedRotation(wf, rng, 0.05);
    const auto D0cd=wf.MakeChargeDensity();
    auto analytic=H.MakeResponseKernel(&calc->Basis(), D0cd.get());
    auto delta=ChargeDensity::AO_TransitionDensity_Factory<dcmplx>(AsTransition(dD, calc->Basis().GetOverlap()), std::make_shared<Symmetry::Invariant>());
    auto A=analytic->InducedFock(*delta);
    // The FD step: the oracle's Fock build carries small FIXED jumps (its D-aware screens switch as D moves), so its error goes as
    // jump/h and a SMALL step is the bad one.  Measured on this state (2026-11-30), max|analytic-FD|/max|FD| at h = 4e-3, 1.6e-2,
    // 3.2e-2, 6.4e-2, 1.28e-1: polarized 2.1e-5, 1.6e-5, 1.9e-6, 5.9e-7, 6.4e-7 (↓; ↑ alike); on the converged PBE state the
    // unpolarized gap went as 1/h from 1.25e-4 (4.2e-4) to 8e-3 (7.6e-6).  So h = 6.4e-2 (h*amp 3.2e-3) sits on the floor, where the
    // O(h^4) truncation has not yet set in (there: unpolarized 2.9e-6, polarized 5.9e-7 / 6.7e-7).  An ORACLE setting; the gate is the LDA kernel's.
    FD_ResponseKernel<dcmplx> fd(H, &calc->Basis(), D0, 6.4e-2);
    auto F=fd.InducedFock(*delta);
    for (const auto& b : dD)
    {
        const mat_t<dcmplx> a=A->Matrix(b.irrep, b.irrep), f=F->Matrix(b.irrep, b.irrep);
        double diff=0, scale=0;
        for (size_t i=0;i<f.rows();i++)
            for (size_t j=0;j<f.columns();j++) {diff=qchem::NanMax(diff, std::abs(a(i,j)-f(i,j))); scale=qchem::NanMax(scale, std::abs(f(i,j)));}
        std::cout << "[GGA6 kernel] " << b.irrep.Label() << "  max|FD| " << scale << "  max|analytic-FD| " << diff << "  rel " << diff/scale << std::endl;
        EXPECT_GT(scale, 1e-3) << b.irrep.Label();
        EXPECT_LT(diff/scale, 1e-5) << b.irrep.Label() << ": analytic Hartree + PBE kernel vs finite difference";
    }
}
} // namespace

TEST(ResponseKernel, GPW_Si_PBE_AnalyticEqualsFiniteDifference_UnPol) {PBEAnalyticEqualsFD(SpinGroup::UnPolarized);}
TEST(ResponseKernel, GPW_Si_PBE_AnalyticEqualsFiniteDifference_Pol)   {PBEAnalyticEqualsFD(SpinGroup::Polarized);}

//=====================================================================================================
//  THE KERNEL IS LINEAR -- at every SCALE of δD (LinearResponsePlan §3e open item).  GMRES assumes a fixed linear
//  map, and on NiO its recurrence estimate ran 100x below the TRUE residual.  Suspect: a screen with an ABSOLUTE
//  tolerance (the D-aware collocation screen), which a Krylov solve probes with unit-norm vectors of tiny
//  components.  The R2 FD gate varied the knobs but never the SCALE.  So: K[s δ]/s must equal K[δ] down to
//  s = 1e-8, and K[δ1+δ2] = K[δ1]+K[δ2].  Multi-k (w_k = 1/2), NiO's shape.
//=====================================================================================================
TEST(ResponseKernel, GPW_Si_k211_KernelIsLinear_AtEveryScale)
{
    // The U = 2 eV state, +U FROZEN: on SiParams the k211 Si ground state converges at U = 2 eV (59 iterations) but
    // not at U = 0 nor polarized (200 iterations, 2026-09-29 -- an SCF-recipe matter).  The frozen +U kernel is zero,
    // and the screen under test is spin-agnostic, so the claim is unchanged.
    auto calc=ConvergedSi(SpinGroup::UnPolarized, 0.0, 2.0/27.211386245988, false, ivec3_t(2,1,1));
    const auto& wf=ResponseFacadeTests::WF(*calc);
    auto& H=ResponseFacadeTests::Ham(*calc);
    ResponseFacadeTests::Hub(*calc).target->FreezeOccupations(true);
    const auto D0=GroundDensity(wf);
    const auto D0cd=wf.MakeChargeDensity();
    auto K=H.MakeResponseKernel(&calc->Basis(), D0cd.get());
    std::mt19937 rng(20260929);
    std::uniform_real_distribution<double> u(-0.05, 0.05);
    auto random=[&]()
    {
        std::vector<GroundBlock<dcmplx>> dD;
        for (const auto& b : D0)
        {
            const size_t n=b.bs->GetNumFunctions();
            chmat_t X(n);
            for (size_t i=0;i<n;i++) {X(i,i)=u(rng); for (size_t j=i+1;j<n;j++) X(i,j)=dcmplx(u(rng),u(rng));}
            dD.push_back({b.irrep, b.bs, X});
        }
        return dD;
    };
    auto apply=[&](std::vector<GroundBlock<dcmplx>> dD, double scale)
    {
        for (auto& b : dD) b.D*=scale;
        auto delta=ChargeDensity::AO_TransitionDensity_Factory<dcmplx>(AsTransition(dD, calc->Basis().GetOverlap()), std::make_shared<Symmetry::Invariant>());
        auto F=K->InducedFock(*delta);
        std::vector<mat_t<dcmplx>> out;
        for (const auto& b : dD) out.push_back(mat_t<dcmplx>(F->Matrix(b.irrep, b.irrep)/scale));
        return out;
    };
    auto relDiff=[](const std::vector<mat_t<dcmplx>>& a, const std::vector<mat_t<dcmplx>>& b)
    {
        double d=0, sc=0;
        for (size_t k=0;k<a.size();k++)
            for (size_t i=0;i<a[k].rows();i++)
                for (size_t j=0;j<a[k].columns();j++) {d=qchem::NanMax(d, std::abs(a[k](i,j)-b[k](i,j))); sc=qchem::NanMax(sc, std::abs(b[k](i,j)));}
        return d/sc;
    };
    const auto d1=random(), d2=random();
    const auto K1=apply(d1, 1.0);
    // (a) THE RAW KERNEL.  Through R2 it rode the ground-state collocation, whose D-aware screen has an ABSOLUTE
    // tolerance, so it was scale-dependent (2026-09-29: 2.6e-7 at s = 1e-2, 6.9e-5 at 1e-5, 3.9% at 1e-8) and only
    // printed here.  Since R3 step 3 the transition collocations (B1/B2) take the GEOMETRY-ONLY screen by
    // construction, and the kernel is homogeneous outright (measured 2.5e-15 at every scale): now asserted.
    for (double sc : {1e-2, 1e-5, 1e-8})
    {
        const double r=relDiff(apply(d1, sc), K1);
        std::cout << "[linearity] RAW K[s dD]/s vs K[dD]  s=" << sc << "  rel " << r << std::endl;
        EXPECT_LT(r, 1e-12) << "the raw kernel is not homogeneous at scale " << sc;
    }
    auto d12=d1;
    for (size_t k=0;k<d12.size();k++) d12[k].D+=d2[k].D;
    const auto K12=apply(d12, 1.0), K2=apply(d2, 1.0);
    std::vector<mat_t<dcmplx>> sum;
    for (size_t k=0;k<K1.size();k++) sum.push_back(mat_t<dcmplx>(K1[k]+K2[k]));
    const double add=relDiff(K12, sum);
    std::cout << "[linearity] RAW K[d1+d2] vs K[d1]+K[d2]  rel " << add << std::endl;
    EXPECT_LT(add, 1e-7) << "the kernel is not additive at unit scale";

    // (b) THE OPERATOR GMRES USES (InducedFockMO: rescaled to unit max-norm in, scaled back out) -- exactly
    // homogeneous by construction, at every scale a Krylov vector can have.
    const Response::Reference ref=Response::MakeReference(wf, OccupationConfig{}, {.acrossK=true, .acrossSpin=false},
                                                          std::numeric_limits<double>::quiet_NaN());
    const auto frame=Response::MakeOrbitalFrame(ref, wf, calc->Basis().GetOverlap());
    const auto rule=std::make_shared<Symmetry::Invariant>();
    Response::BlockPairs x;
    for (size_t b=0;b<ref.NumBlocks();b++)
    {
        const size_t n=ref.NumOrbitals(b);
        Response::cmat_t X(n, n);
        for (size_t i=0;i<n;i++) {X(i,i)=u(rng); for (size_t j=i+1;j<n;j++) {X(i,j)=dcmplx(u(rng),u(rng)); X(j,i)=std::conj(X(i,j));}}
        x.m.push_back(X);
    }
    auto opApply=[&](double sc)
    {
        Response::BlockPairs y=x;
        for (auto& m : y.m) m*=sc;
        Response::BlockPairs F=Response::InducedFockMO(frame, *K, y, rule);
        std::vector<mat_t<dcmplx>> out;
        for (auto& m : F.m) out.push_back(mat_t<dcmplx>(m/sc));
        return out;
    };
    const auto O1=opApply(1.0);
    for (double sc : {1e-2, 1e-5, 1e-8})
    {
        const double r=relDiff(opApply(sc), O1);
        std::cout << "[linearity] OPERATOR (rescaled) s=" << sc << "  rel " << r << std::endl;
        EXPECT_LT(r, 1e-13) << "the response operator is not homogeneous at scale " << sc;
    }
}

//! R2 end to end through the facade: the q = 0 SELF-CONSISTENT response of GPW Si over a Si-p manifold at U = 0
//! (the U_0 case: +U answers zero).  Physics gates that need no oracle: chi is Hermitian, SCREENED
//! (|chi| < |chi0| on the diagonal, same sign -- Hartree + ALDA reduce an insulator's response), and the Krylov
//! solve converged.  UnPol and Pol must agree (the closed shell imposed polarized).
TEST(ResponsePolarizability, GPW_Si_HubbardLinearResponse_Screened)
{
    std::vector<mat_t<dcmplx>> chis;
    for (SpinGroup g : {SpinGroup::UnPolarized, SpinGroup::Polarized})
    {
        auto calc=ConvergedSi(g);
        auto r=calc->HubbardLinearResponse();
        ASSERT_TRUE(r.IsOk()) << r.Error().detail;
        const size_t n=r->labels.size();
        ASSERT_GT(n, 0u);
        for (size_t I=0;I<n;I++)
        {
            EXPECT_LT(r->chi0(I,I).real(), 0.0) << r->labels[I];
            EXPECT_LT(r->chi (I,I).real(), 0.0) << r->labels[I];
            EXPECT_LT(std::abs(r->chi(I,I)), std::abs(r->chi0(I,I))) << r->labels[I] << ": the kernel must SCREEN";
            for (size_t J=0;J<n;J++) EXPECT_NEAR(std::abs(r->chi(I,J)-std::conj(r->chi(J,I))), 0.0, 1e-8) << "chi not Hermitian";
            EXPECT_LE(r->residual[I], 1e-8);
        }
        chis.push_back(r->chi);
    }
    for (size_t I=0;I<chis[0].rows();I++) EXPECT_NEAR(std::abs(chis[0](I,I)-chis[1](I,I)), 0.0, 1e-6*std::abs(chis[0](I,I))) << "Pol != UnPol";
}

//! ORBITAL-RESOLVED CHANNELS (OpenWork §2 "Response: REPORT orbital-resolved channels", 2026-10-21).  Si with ONE added
//! d LMultiplet (spherical view) and a U = 0 manifold on site 0's d: at the Td site d -> E + T2, the e_g / t2g pair.  Gates
//! needing no oracle: (1) the slot channels are the +U term's two U slots, with the e_g / t2g COMPOSITIONS on the cubic
//! axes; (2) they SPAN the manifold, so chi_MM = Sum_cc' chi_cc' over them, for chi0 AND chi; (3) each irrep occurs once,
//! so the eigen channels are the slot channels; (4) the resolved chi0 and chi are NEGATIVE DEFINITE (a physical response;
//! the invariant the removed "orbital-diagonal" inversion broke).
namespace {
std::unique_ptr<SolidCalculation> ConvergedSiWithD()
{
    // sipp_sr.bsd + one d LMultiplet on Si, as a scratch file.
    const std::string src=BasisSet::Gaussian::BasisFile("sipp_sr.bsd");
    std::ifstream in(src); std::stringstream all; all<<in.rdbuf();
    std::string txt=all.str();
    const size_t si=txt.find(" SI "); const size_t end=txt.find(" ****", si);
    EXPECT_NE(si, std::string::npos); EXPECT_NE(end, std::string::npos);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    txt.insert(end, " D   1  1.00\n      0.55000000      1.00000000\n");   // a d LMultiplet on its own exponent (sharing a p exponent would be fine too: the reader keeps every l since e7cd6cab)
    const std::string path=scratch.File("sipp_sr_plus_d.bsd");
    std::ofstream(path)<<txt;
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    Lattice_3D lat(cell, ivec3_t(2,1,1));                      // k211: at Gamma alone the E channel carries no weight (chi0 ~ 1e-12)
    std::shared_ptr<const BasisSet::Real_BS> mol(BasisSet::Gaussian::FactoryFromFile(path, &cell));
    mol=BasisSet::Gaussian::PG_Spherical::MakeSphericalLatticeView(std::move(mol));
    RunOptions o{.Nelec=8, .multiplicity=0, .species={{"Si",4}}, .solid={.densityEcut=20.0, .hubbard={{.site=0, .l=2, .U=0.0, .projector=qchem::Hamiltonian::HubbardProjectorKind::SiteLMultiplets}}, .responseQMeshes={ivec3_t(1,1,1)}}};
    o.scf=SiParams(); auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(lat, mol, o)).TakeValue(); (void)calc->Converge();
    EXPECT_TRUE(calc->DidConverge());
    return calc;
}
} // namespace

TEST(ResponsePolarizability, GPW_Si_dManifold_SlotChannelsSpanTheManifold)
{
    auto calc=ConvergedSiWithD();
    const KrylovParams kp{.tol=1e-9};
    auto rM=calc->HubbardLinearResponse(ivec3_t(1,1,1), kp, {}, Response::HubbardResolution::Manifold);
    auto rS=calc->HubbardLinearResponse(ivec3_t(1,1,1), kp, {}, Response::HubbardResolution::Slot);
    auto rE=calc->HubbardLinearResponse(ivec3_t(1,1,1), kp, {}, Response::HubbardResolution::Eigen);
    ASSERT_TRUE(rM && rS && rE);
    const auto& m=rM->atQ[0]; const auto& sl=rS->atQ[0]; const auto& ei=rE->atQ[0];
    ASSERT_EQ(m.labels.size(), 1u);
    ASSERT_EQ(sl.labels.size(), 2u) << "Td: d = E + T2";
    ASSERT_EQ(sl.perturbed.size(), 2u);
    EXPECT_EQ(rS->group, (std::vector<size_t>{0,0}));
    // (2) the channels span the manifold: chi_MM = Sum over the slot block.
    for (const char* which : {"chi0","chi"})
    {
        const bool c0=std::string(which)=="chi0";
        dcmplx sum=0.0; for (size_t I=0;I<2;I++) for (size_t J=0;J<2;J++) sum += c0 ? sl.chi0(I,J) : sl.chi(I,J);
        const dcmplx ref = c0 ? m.chi0(0,0) : m.chi(0,0);
        EXPECT_NEAR(std::abs(sum-ref), 0.0, 1e-7*std::abs(ref)) << which << ": the slot channels must span the manifold";
    }
    // (3) one copy of each irrep: the eigen channels ARE the slot channels.
    ASSERT_EQ(ei.labels.size(), 2u);
    const double scale0=std::abs(m.chi0(0,0)), scale=std::abs(m.chi(0,0));
    for (size_t I=0;I<2;I++) for (size_t J=0;J<2;J++)
    {
        EXPECT_NEAR(std::abs(ei.chi0(I,J)-sl.chi0(I,J)), 0.0, 1e-8*scale0);
        EXPECT_NEAR(std::abs(ei.chi (I,J)-sl.chi (I,J)), 0.0, 1e-7*scale);
    }
    for (size_t c=0;c<2;c++) EXPECT_GT(std::abs(sl.chi0(c,c)), 1e-3*scale0) << sl.labels[c] << ": a channel with no response tests nothing";
    // (1) what the slots ARE: e_g = {z2, x2-y2}, t2g = {xy, yz, xz} on the cubic axes, each fully inside its channel.
    const auto& wf=ResponseFacadeTests::WF(*calc);
    const auto* hub=ResponseFacadeTests::Hub(*calc).channels.get();
    const Response::Reference ref=Response::MakeReference(wf, OccupationConfig{}, {}, std::numeric_limits<double>::quiet_NaN());
    const auto hp=Response::MakeHubbardProbe(ref, wf, *hub, Response::HubbardResolution::Slot);
    ASSERT_EQ(hp.composition.size(), 2u);
    std::vector<std::string> comp=hp.composition;
    std::sort(comp.begin(), comp.end());
    EXPECT_EQ(comp[0], "xy:1.00 yz:1.00 xz:1.00");
    EXPECT_EQ(comp[1], "z2:1.00 x2-y2:1.00");
    // (4) negative definite, and the 1x1 inversion is 1/chi0_cc - 1/chi_cc of the real-space diagonal.
    const rmat_t X0=rS->Chi0RealSpace(), X=rS->ChiRealSpace();
    for (const rmat_t* M : {&X0, &X})
    {
        rsmat_t S(M->rows()); for (size_t a=0;a<M->rows();a++) for (size_t b=a;b<M->rows();b++) S(a,b)=0.5*((*M)(a,b)+(*M)(b,a));
        rvec_t lam; rmat_t v; blazem::eigen(S, lam, v);
        for (size_t i=0;i<lam.size();i++) EXPECT_LT(lam[i], 0.0) << "a response matrix must be negative definite";
    }
    const rvec_t uF=rS->U(), u1=rS->UScalar();
    ASSERT_EQ(u1.size(), 2u);
    for (size_t c=0;c<2;c++) EXPECT_NEAR(u1[c], 1.0/X0(c,c)-1.0/X(c,c), 1e-12*std::abs(u1[c]));
    std::cout << "[gate] U(eV) full " << uF[0]*27.211386 << " " << uF[1]*27.211386 << "  1x1 " << u1[0]*27.211386 << " " << u1[1]*27.211386
              << "  manifold " << rM->U()[0]*27.211386 << std::endl;
}

//! GATE (b), R2: the self-consistent chi is dn/dalpha -- LR-cDFT's own definition (Cococcioni & de Gironcoli 2005,
//! Timrov §III): converge at alpha = +-a on the Si-p projector (HubbardManifold::alpha, QE's Hubbard_alpha) and
//! difference the manifold occupation.  An INDEPENDENT route: no kernel, no solver, just two SCFs.  The
//! occupation is read through the same projector amplitudes the probe perturbs with (Adjoint/Forward).
namespace {
double ManifoldOccupation(const SolidCalculation& calc)
{
    const auto& wf=ResponseFacadeTests::WF(calc);
    const auto* hub=ResponseFacadeTests::Hub(calc).channels.get();
    const Response::Reference ref=Response::MakeReference(wf, OccupationConfig{}, {}, std::numeric_limits<double>::quiet_NaN());
    const auto probe=Response::MakeHubbardProbe(ref, wf, *hub);
    Response::BlockPairs D;                                    // the ground state in its own MO basis: diag(occupation)
    for (const auto& [ir, blk] : wf.OrbitalBlocks())
    {
        const auto* os=dynamic_cast<const Orbitals::TOrbitals<dcmplx>*>(&blk);
        const size_t n=os->GetNumOrbitals();
        Response::cmat_t X(n, n, dcmplx(0.0));
        size_t i=0;
        for (const auto* o : os->Iterate<Orbitals::TOrbital<dcmplx>>()) {X(i,i)=o->GetOccupation(); i++;}
        D.m.push_back(X);
    }
    return probe.Measure(Symmetry::Invariant(), D)[0].real();
}
} // namespace

TEST(ResponsePolarizability, GPW_Si_Chi_eqFiniteDifferenceCDFT)
{
    const double a=1e-3;                                       // Ha
    auto c0=ConvergedSi(SpinGroup::UnPolarized);
    auto r=c0->HubbardLinearResponse();
    ASSERT_TRUE(r.IsOk()) << r.Error().detail;
    const double chiLR=r->chi(0,0).real();
    auto cp=ConvergedSi(SpinGroup::UnPolarized, +a), cm=ConvergedSi(SpinGroup::UnPolarized, -a);
    const double np=ManifoldOccupation(*cp), nm=ManifoldOccupation(*cm), n0=ManifoldOccupation(*c0);
    const double chiFD=(np-nm)/(2*a);
    std::cout << "[R2 cDFT] n(-a) " << nm << "  n(0) " << n0 << "  n(+a) " << np << "  chi FD " << chiFD
              << "  chi LR " << chiLR << "  rel " << (chiLR-chiFD)/chiFD << std::endl;
    EXPECT_NEAR(chiLR, chiFD, 1e-4*std::fabs(chiFD));
}

//! THE SAME cDFT GATE ON A SMEARED SI, EVERY FLAVOUR (2026-12-10, OpenWork §3E: linear response under MP / cold smearing).  sigma 0.03 Ha
//! makes Si's Gamma frontier fractional, so the response carries the intraband weight f'(e) at the reference's chemical potential and
//! the q = 0 Fermi shift -- for MP and cold smearing -delta((e - mu)/sigma)/sigma.  chi from the linear response against the finite
//! difference of two re-converged +-alpha SCFs filled with the same flavour.  MEASURED 2026-12-10 (lane H): chi LR vs FD relative
//! 2.3e-6 (FD, -TS -0.205 Ha), 6.2e-6 (cold), 1.1e-5 (MP1); the integer gate above reads 7.7e-6.  103 s: the long tier (ResponseRing's
//! MetalChi0UnderEverySmearing carries the same weights and Fermi shift in the short tier, against an exact oracle).
TEST(ResponsePolarizability, GPW_Si_Smear_Chi_eqFiniteDifferenceCDFT_EveryFlavour_Long)
{
    const double a=1e-3;
    using K=Smearing::Kind;
    for (const Smearing& sm : {Smearing{K::FermiDirac,0.03,1}, Smearing{K::MarzariVanderbilt,0.03,1}, Smearing{K::MethfesselPaxton,0.03,1}})
    {
        auto c0=ConvergedSi(SpinGroup::UnPolarized, 0.0, 0.0, false, ivec3_t(1,1,1), false, 0.0, 0.0, {}, sm);
        const double mTS=c0->LastIterateTerms()["MinusTS"];
        EXPECT_GT(std::fabs(mTS), 1e-5) << sm.Name() << ": the frontier must be fractional for the gate to test the smearing";
        auto r=c0->HubbardLinearResponse();
        ASSERT_TRUE(r.IsOk()) << sm.Name() << ": " << r.Error().detail;
        const double chiLR=r->chi(0,0).real();
        auto cp=ConvergedSi(SpinGroup::UnPolarized, +a, 0.0, false, ivec3_t(1,1,1), false, 0.0, 0.0, {}, sm);
        auto cm=ConvergedSi(SpinGroup::UnPolarized, -a, 0.0, false, ivec3_t(1,1,1), false, 0.0, 0.0, {}, sm);
        const double chiFD=(ManifoldOccupation(*cp)-ManifoldOccupation(*cm))/(2*a);
        std::cout << "[smeared cDFT] " << sm.Name() << "  -TS " << mTS << "  chi FD " << chiFD << "  chi LR " << chiLR
                  << "  rel " << (chiLR-chiFD)/chiFD << std::endl;
        EXPECT_NEAR(chiLR, chiFD, 1e-4*std::fabs(chiFD)) << sm.Name();
    }
}

//=====================================================================================================
//  THE SPIN-RESOLVED alpha*P (2026-10-26, beta-MnO2 spin-channel probe): alphaUp / alphaDown shift ONE spin
//  channel's manifold.  On non-magnetic Si (polarized, siteSpins 0) three claims: (1) up = down = a IS alpha = a
//  (the same shift, digit-for-digit); (2) up-only and down-only are spin MIRRORS (same energy); (3) a one-spin
//  shift costs HALF the energy of the both-spin one to first order (dE = a Tr n_sigma, Tr n_up = Tr n_down) --
//  so it reached exactly one channel, neither none nor both.  a = 1e-5 Ha, the LINEAR regime: at a one-spin
//  a = 1e-3 this cell JUMPS to a spin-polarized state 46 uHa below the m = 0 one in E_KS (measured 2026-10-26:
//  up-only +-1e-3 give the same KS density, mirrored; +-1e-5 give chi_upup ~ -6 / Ha, stable) -- OpenWork §3.
//=====================================================================================================
TEST(ResponsePolarizability, GPW_Si_SpinResolvedAlpha_ShiftsOneChannel)
{
    const double a=1e-5;                                       // Ha -- the linear regime, see above
    const auto Pol=SpinGroup::Polarized;
    const ivec3_t G(1,1,1);
    auto c0  =ConvergedSi(Pol);
    auto both=ConvergedSi(Pol, a);
    auto pair=ConvergedSi(Pol, 0.0, 0.0, false, G, false, a, a);
    auto up  =ConvergedSi(Pol, 0.0, 0.0, false, G, false, a, 0.0);
    auto dn  =ConvergedSi(Pol, 0.0, 0.0, false, G, false, 0.0, a);
    auto E=[](const SolidCalculation& c) { auto r=c.Result(); EXPECT_TRUE(r.IsOk()); return r ? r->Energy() : 0.0; };
    const double E0=E(*c0), dBoth=E(*both)-E0, dPair=E(*pair)-E0, dUp=E(*up)-E0, dDn=E(*dn)-E0;
    std::cout << "[spin alpha] dE both " << dBoth << "  up=down " << dPair << "  up " << dUp << "  down " << dDn << std::endl;
    EXPECT_GT(dBoth, 1e-6) << "alpha*P on an occupied manifold must cost a*Tr n";
    EXPECT_NEAR(dPair, dBoth, 1e-11) << "alphaUp = alphaDown = a is alpha = a";
    EXPECT_NEAR(dUp, dDn, 1e-10) << "non-magnetic Si: the up-only and down-only shifts are spin mirrors";
    EXPECT_NEAR(dUp, 0.5*dBoth, 1e-3*dBoth) << "a one-spin shift reaches ONE channel (first order: half the both-spin cost)";
    EXPECT_ANY_THROW(ConvergedSi(SpinGroup::UnPolarized, 0.0, 0.0, false, G, false, a, 0.0)) << "a spin-resolved alpha on an unpolarized run";
}

//=====================================================================================================
//  PANEL #10 (doc/SCFRobustnessPlan.md §4; OpenWork §3 "Polarized Γ Si JUMPS"): non-magnetic Si under a one-spin
//  alphaUp = 1e-3 Ha on site 0's p must KEEP the m = 0 state -- the shift is a small static field on one channel of a
//  0.07 Ha-gap sp insulator.  RED today: the cell jumps to a spin-polarized state (n_up 1.59 / n_dn 1.41, measured
//  2026-10-26).  The readout is the Si-p manifold's integrated spin moment through the +U term's own projectors
//  (SolidCalculation::MakeHubbardMoments): this fixture's XC mesh is UNIFORM, so there are no Becke basins to integrate over.
//  SHORT tier as a known red (root CMakeLists QCHEM_KNOWNRED_SHORT, user ruling 2026-12-03): it asserts its KNOWN failure, see the body.
//=====================================================================================================
TEST(ResponsePolarizability, GPW_Si_Γ_Pol_OneSpinAlpha_KeepsZeroMoment_Panel)
{
    auto c=ConvergedSi(SpinGroup::Polarized, 0.0, 0.0, false, ivec3_t(1,1,1), false, 1e-3, 0.0);
    const std::vector<double> m=c->MakeHubbardMoments();
    ASSERT_EQ(m.size(), 1u) << "one manifold: site 0's p";
    std::cout << "[panel #10] Si one-spin alpha 1e-3 Ha: Si-p manifold moment " << m[0] << " e" << std::endl;
    // THE GATE, as stated: Si must keep m = 0 under a 1e-3 Ha one-spin shift (OpenWork §3 "Polarized Γ Si JUMPS").
    const bool gate=std::abs(m[0])<1e-4;
    // KNOWN RED (root CMakeLists QCHEM_KNOWNRED_SHORT: user rulings 2026-11-29 "Yes, specific asserts and move to nightly", 2026-12-03 "So I think they should move into the short tier"): the cell JUMPS to the
    // spin-polarized state, moment 0.1906 e.  Measured on main 662b1164 / 7cc66bd3 / 9acca3c3 (panel, 4 threads): 0.190583, identical.  The
    // case asserts the gate still fails BY THAT JUMP, so the fix (m = 0) or a different state is red.
    EXPECT_FALSE(gate) << "FIXED: Si keeps m = 0 -- take this case off QCHEM_KNOWNRED_SHORT, restore the plain gate and close the row";
    EXPECT_NEAR(m[0], 0.1906, 0.01) << "known: the jump to the polarized state, m 0.19 e";
    std::cout << "[known red] ResponsePolarizability.GPW_Si_Γ_Pol_OneSpinAlpha_KeepsZeroMoment_Panel: Si-p moment " << m[0] << " e" << std::endl;
}

//=====================================================================================================
//  THE SLOT-RESOLVED alpha*P (2026-10-27, beta-MnO2 orbital-channel probe): alphaSlot puts alpha_k on each U slot's
//  FIXED isotypic projector P_k.  The slots partition the manifold (Sum_k P_k = 1), so every slot at the same a IS
//  alpha = a -- on Si's p (3 site LMultiplets) under T_d that is ONE slot of dim 9; and a count that does not match the [+U]
//  slot table throws.  W agrees with alpha's to roundoff, but a 1e-16 difference in W walks a different SCF path: the
//  two energies agree to the SCF's convergence floor (~4e-9 Ha measured), not digit-for-digit -- hence a = 1e-4
//  (unpolarized Si is linear there; the 1e-3 jump is a polarized-run one) and a 1e-4 relative tolerance.
//=====================================================================================================
TEST(ResponsePolarizability, GPW_Si_SlotResolvedAlpha_PartitionsTheManifold)
{
    const double a=1e-4;
    const auto UnPol=SpinGroup::UnPolarized;
    const ivec3_t G(1,1,1);
    auto c0  =ConvergedSi(UnPol);
    auto both=ConvergedSi(UnPol, a);
    auto slot=ConvergedSi(UnPol, 0.0, 0.0, false, G, false, 0.0, 0.0, {a});
    auto E=[](const SolidCalculation& c) { auto r=c.Result(); EXPECT_TRUE(r.IsOk()); return r ? r->Energy() : 0.0; };
    const double E0=E(*c0), dBoth=E(*both)-E0, dSlot=E(*slot)-E0;
    std::cout << "[slot alpha] dE alpha " << dBoth << "  alphaSlot " << dSlot << std::endl;
    EXPECT_GT(dBoth, 1e-5) << "alpha*P on an occupied manifold must cost a*Tr n";
    EXPECT_NEAR(dSlot, dBoth, 1e-4*dBoth) << "every slot at a is alpha = a (the slots partition the manifold)";
    EXPECT_ANY_THROW(ConvergedSi(UnPol, 0.0, 0.0, false, G, false, 0.0, 0.0, {a, a})) << "alphaSlot count != the slot table's";
}

//=====================================================================================================
//  §3d STEP 1: +U FROZEN (Q6) and the PERTURBED set (Q10), at U != 0.  Linear-response U is DEFINED with V_Hub
//  held at its ground-state value (Timrov eq 20); the finite-difference LRT cross-check must then hold it too.
//  Si-p at U = 2 eV on site 0 (perturbed by default: it carries U) + site 1's p at U = 0 (a spectator: measured,
//  not perturbed).  Three claims: (1) frozen LR chi == frozen FD chi, every measured row; (2) the freeze MATTERS
//  here -- an UNFROZEN FD chi (fresh +-alpha runs, as R2's gate) differs by far more than the tolerance, so (1)
//  is not vacuous; (3) the run's +U term comes back unfrozen.
//=====================================================================================================
namespace {
//! \a densityMixing: the +-alpha SCFs run on the Kerker/Pulay recipe (the TMO one) instead of SiParams' linear
//! D-mixing, which is not robust on a restart (see below).  \a tol: the FD oracle's own limit (its SCFs converge to
//! Δρ ~ 1e-7).  \a requireRestore: assert the closing unfrozen SCF converged -- on the k211 recipe it sits at the ground
//! state's energy to 10 digits yet never meets ΔE/E < 1e-10 (a criterion floor, not the gate's claim).
void FrozenChiEqFiniteDifference(ivec3_t kmesh, bool densityMixing, double tol, bool requireRestore)
{
    const double U=2.0/27.211386245988, a=1e-3;
    auto c=ConvergedSi(SpinGroup::UnPolarized, 0.0, U, /*spectator*/true, kmesh);
    auto r=c->HubbardLinearResponse();
    ASSERT_TRUE(r.IsOk()) << r.Error().detail;
    ASSERT_EQ(r->labels.size(), 2u);
    EXPECT_EQ(r->perturbed, std::vector<size_t>{0}) << "Q10: only the manifold that carries U is perturbed by default";
    EXPECT_EQ(r->chi.columns(), 1u);
    EXPECT_FALSE(ResponseFacadeTests::Hub(*c).target->OccupationsFrozen()) << "the freeze was not restored";

    // RELAX 0.2 for the +-alpha SCFs (user's diagnosis, 2026-09-29): SiParams mixes at relax 1.0, which DIIS hides
    // from the seed but not on a restart, where the error vectors are ONE mode and DIIS keeps 2 of them -- the
    // restarted iteration then grew ~1.3x per two steps.  At 0.2 every restart converges (16/22/14) and FD == LR
    // to 1e-6; at 0.4 the unfrozen restore still failed.
    // WHY U = 2 eV, not 4 (measured 2026-09-29): Dudarev's +U ANTI-screens (unfrozen chi -22.5 vs frozen -14.3 at
    // 4 eV), and at 4 eV the UNFROZEN Si SCF sits near that instability -- its convergence depended on the start
    // (the closing restore wandered for 200 iterations).  2 eV keeps the freeze's effect far above the tolerance.
    SCFParams fdp=SiParams(); fdp.NMaxIter=200; fdp.StartingRelaxRo=0.2; fdp.Mixer=SCFParams::Mixing::Linear;
    if (densityMixing) {fdp.Mixer=SCFParams::Mixing::Pulay;}
    if (densityMixing) {fdp.PulayDepth=8; fdp.PulayStart=5; fdp.KerkerG0=1.0; fdp.StartingRelaxRo=0.45;}
    auto fd=c->HubbardFiniteDifferenceChi(0, a, fdp);
    ASSERT_TRUE(fd.IsOk()) << fd.Error().details;
    if (requireRestore) EXPECT_TRUE(fd->restored);
    else std::cout << "[step1 LRT] restore " << (fd->restored ? "converged" : "NOT converged (criterion floor; not asserted)") << std::endl;
    EXPECT_FALSE(ResponseFacadeTests::Hub(*c).target->OccupationsFrozen()) << "the FD run left +U frozen";
    for (size_t I=0;I<2;I++)
    {
        const double lr=r->chi(I,0).real();
        std::cout << "[step1 LRT] " << r->labels[I] << "  chi LR (frozen) " << lr << "  chi FD (frozen) " << fd->chi[I]
                  << "  rel " << (lr-fd->chi[I])/fd->chi[0] << std::endl;
        EXPECT_NEAR(lr, fd->chi[I], tol*std::fabs(fd->chi[0])) << r->labels[I];
    }
    // (2) the unfrozen FD: +U follows the density, so its kernel screens the response differently.
    auto cp=ConvergedSi(SpinGroup::UnPolarized, +a, U, true, kmesh), cm=ConvergedSi(SpinGroup::UnPolarized, -a, U, true, kmesh);
    const double chiUnfrozen=(ManifoldOccupation(*cp)-ManifoldOccupation(*cm))/(2*a);
    std::cout << "[step1 LRT] unfrozen FD chi " << chiUnfrozen << " vs frozen " << fd->chi[0] << std::endl;
    EXPECT_GT(std::fabs(chiUnfrozen-fd->chi[0]), 100*1e-4*std::fabs(fd->chi[0])) << "the freeze made no difference: the gate is vacuous";
}
} // namespace
TEST(ResponsePolarizability, GPW_Si_U2_FrozenChi_eqFiniteDifferenceLRT) {FrozenChiEqFiniteDifference(ivec3_t(1,1,1), false, 1e-5, true);}
//! The same claim on a MULTI-k mesh (w_k = 1/2): the gate that would have caught the missing BZ weight in the
//! transition density (NiO k222, 2026-09-29) -- every other kernel gate is Γ-only, where w = 1.  Measured: LR == FD
//! to 9e-6.  The FD SCFs take the Kerker/Pulay recipe: SiParams' linear D-mixing did not converge the +-alpha runs on
//! this mesh from either start (restart at relax 0.2, or the seed).
TEST(ResponsePolarizability, GPW_Si_k211_U2_FrozenChi_eqFiniteDifferenceLRT_Long) {FrozenChiEqFiniteDifference(ivec3_t(2,1,1), true, 3e-5, false);}


//=====================================================================================================
//  R3 STEP 3: THE KERNEL AT q != 0 (doc/LinearResponsePlan.md §3d).  No finite-difference oracle exists for a
//  (k+q, k) transition density -- it is not a density -- so the claim is structural: the whole kernel (Hartree at
//  G+q + ALDA f_xc) is a HERMITIAN operator on the pairs, <X, K Y> = conj <Y, K X>, because each term is A^† M A
//  with M real (4π/|G+q|^2, w f_xc).  That holds ONLY if every B2 forward/adjoint pair is exact AND the terms
//  route bra and ket the right way round, so a swapped phase, a missing conjugate or a mis-keyed pair breaks it.
//  At a NON-TRIM q (1/3 on a 3x1x1 mesh: complex phases, feedback_complex_type_vs_value), on BOTH XC samplers
//  (the uniform raster's raw pair route, and the Becke point route), polarized as well.  The ground state need not
//  be converged: Hermiticity is an operator identity at any positive ρ0.  (The supercell equivalence, step 4, is
//  what then checks the VALUES.)
//=====================================================================================================
namespace {
std::unique_ptr<SolidCalculation> SiState(ivec3_t kmesh, qcMesh::UnitCellKind xc, SpinGroup g, bool coarseBecke, bool pbe)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    Lattice_3D lat(cell, kmesh);
    auto mol=std::shared_ptr<const BasisSet::Real_BS>(
        BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::SIPP_SR, &cell,
                                    BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    SCFParams par=SiParams();
    par.NMaxIter=12;                                         // not converged, and need not be (see above)
    RunOptions o{.Nelec=8, .multiplicity = g==SpinGroup::Polarized ? 1 : 0, .spin=g, .species={{"Si",4}}, .solid={.densityEcut=20.0, .responseQMeshes={ivec3_t(1,1,1)}}};
    SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(xc);
    // The pre-2026-11-01 bare-Becke mesh (30, 1.0, Lebedev 5), stated: the Fock thread identity holds bit for bit only there -- on the
    // calibrated BeckeXCParams() mesh 21 of 1728 near-zero elements differ at 5e-30 (an order-dependent sum, doc/OpenWork.md §3).
    if (coarseBecke) { SolidQuadratureMesh(o).nRadial=30; SolidQuadratureMesh(o).mhl_alpha=1.0; SolidQuadratureMesh(o).angularDegree=5; }
    if (pbe) {o.model=Hamiltonian::Model::PBE; o.pp=std::string("gth-pbe-valence");}   // GGA stage 6: the GGA kernel (Becke only)
    qchem::BoundedSCF bounded("the kernel identities (Hermiticity, linearity, thread identity) hold about ANY positive rho0: "
                              "12 iterations only supply one");
    o.scf=par;
    auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(lat, mol, o)).TakeValue();
    (void)calc->Converge();
    return calc;
}

void KernelIsHermitianAtNonTrimQ(qcMesh::UnitCellKind xc, SpinGroup g, bool pbe=false)
{
    auto calc=SiState(ivec3_t(3,1,1), xc, g, false, pbe);
    const auto& wf=ResponseFacadeTests::WF(*calc);
    auto& H=ResponseFacadeTests::Ham(*calc);
    const auto D0cd=wf.MakeChargeDensity();
    auto K=H.MakeResponseKernel(&calc->Basis(), D0cd.get());
    const Response::Reference ref=Response::MakeReference(wf, OccupationConfig{}, {.acrossK=true, .acrossSpin=false},
                                                          std::numeric_limits<double>::quiet_NaN());
    auto qs=ref.QMesh(ivec3_t(3,1,1));
    ASSERT_TRUE(qs.IsOk()) << qs.Error().detail;
    std::shared_ptr<const Symmetry::Lattice_3D::MeshShift> rule;
    for (const auto& q : qs.Value()) if (q.Steps().x==1) rule=std::make_shared<const Symmetry::Lattice_3D::MeshShift>(q);
    ASSERT_TRUE(rule);
    // The (k+q, k) pairs over the wave function's blocks, and two random δD sets on them.
    struct Blk {Irrep ir; const Hamiltonian::cobs_t* bs;};
    std::vector<Blk> blocks;
    for (const auto& [ir, blk] : wf.OrbitalBlocks())
    {
        const auto* os=dynamic_cast<const Orbitals::TOrbitals<dcmplx>*>(&blk);
        blocks.push_back({ir, dynamic_cast<const Hamiltonian::cobs_t*>(os->GetBasisSet())});
    }
    std::mt19937 rng(20260929);
    std::uniform_real_distribution<double> u(-0.05, 0.05);
    auto random=[&]()
    {
        std::vector<TransitionBlock<dcmplx>> out;
        for (const auto& ket : blocks)
            for (const auto& bra : blocks)
            {
                if (bra.ir.ms!=ket.ir.ms || !rule->Couples(*bra.ir.sym, *ket.ir.sym)) continue;
                mat_t<dcmplx> X(bra.bs->GetNumFunctions(), ket.bs->GetNumFunctions());
                for (size_t i=0;i<X.rows();i++) for (size_t j=0;j<X.columns();j++) X(i,j)=dcmplx(u(rng),u(rng));
                out.push_back({bra.ir, ket.ir, bra.bs, ket.bs, X});
            }
        return out;
    };
    const auto X=random(), Y=random();
    ASSERT_EQ(X.size(), blocks.size()) << "every ket block needs exactly one (k+q) partner";
    auto FX=K->InducedFock(*ChargeDensity::AO_TransitionDensity_Factory<dcmplx>(X, rule));
    auto FY=K->InducedFock(*ChargeDensity::AO_TransitionDensity_Factory<dcmplx>(Y, rule));
    auto pair=[](const std::vector<TransitionBlock<dcmplx>>& A, const Hamiltonian::TransitionFock<dcmplx>& F)
    {
        dcmplx s=0.0;
        for (const auto& p : A)
        {
            const mat_t<dcmplx> f=F.Matrix(p.bra, p.ket);
            for (size_t i=0;i<f.rows();i++) for (size_t j=0;j<f.columns();j++) s+=std::conj(p.dD(i,j))*f(i,j);
        }
        return s;
    };
    const dcmplx xy=pair(X, *FY), yx=pair(Y, *FX), xx=pair(X, *FX);
    std::cout << "[R3 kernel q=1/3] <X,KY> " << xy << "  conj<Y,KX> " << std::conj(yx) << "  rel "
              << std::abs(xy-std::conj(yx))/std::abs(xy) << "   <X,KX> " << xx << std::endl;
    EXPECT_GT(std::abs(xy), 1e-6) << "a vacuous comparison";
    EXPECT_LT(std::abs(xy-std::conj(yx)), 1e-11*std::abs(xy)) << "the q != 0 kernel is not Hermitian";
    EXPECT_LT(std::fabs(xx.imag()), 1e-11*std::abs(xx)) << "<X,KX> must be real";
}
} // namespace

//=====================================================================================================
//  doc/KAxisPlan.md P1: THE KERNEL APPLICATION THREADED OVER ITS BLOCK PAIRS IS BIT-IDENTICAL TO SERIAL.  One ground state,
//  one δD; InducedFock serial (1 worker) and threaded with the worker count <= the NARROWEST outer loop's width, which is the
//  per-SPIN pair count (the polarized XC refresh projects each spin channel's pairs on their own).  Then every threaded region
//  inside InducedFock is an OUTER loop -- per-pair slots summed in pair order -- and the inner regions run serial.  Above that
//  bound a loop narrower than the thread count hands the threads to its inner regions (the ruled policy, KAxisPlan §5.2), which
//  sum in arrival order: rounding-level, run-to-run (measured 2e-15 at 6 workers on 3-pair channels).  Compared with
//  ==, not a tolerance: a data race or an order-dependent sum shows up as a differing bit.  A FRESH δ per application, since
//  the terms key their refresh on its Version().
//=====================================================================================================
namespace {
void KernelIsBitIdenticalAcrossThreads(qcMesh::UnitCellKind xc, SpinGroup g)
{
    auto calc=SiState(ivec3_t(3,1,1), xc, g);
    const auto& wf=ResponseFacadeTests::WF(*calc);
    auto& H=ResponseFacadeTests::Ham(*calc);
    const auto D0cd=wf.MakeChargeDensity();
    auto K=H.MakeResponseKernel(&calc->Basis(), D0cd.get());
    const Response::Reference ref=Response::MakeReference(wf, OccupationConfig{}, {.acrossK=true, .acrossSpin=false},
                                                          std::numeric_limits<double>::quiet_NaN());
    auto qs=ref.QMesh(ivec3_t(3,1,1));
    ASSERT_TRUE(qs.IsOk()) << qs.Error().detail;
    std::shared_ptr<const Symmetry::Lattice_3D::MeshShift> rule;
    for (const auto& q : qs.Value()) if (q.Steps().x==1) rule=std::make_shared<const Symmetry::Lattice_3D::MeshShift>(q);
    ASSERT_TRUE(rule);
    std::mt19937 rng(20261027);
    std::uniform_real_distribution<double> u(-0.05, 0.05);
    std::vector<TransitionBlock<dcmplx>> X;
    for (const auto& [ket, kblk] : wf.OrbitalBlocks())
        for (const auto& [bra, bblk] : wf.OrbitalBlocks())
        {
            if (bra.ms!=ket.ms || !rule->Couples(*bra.sym, *ket.sym)) continue;
            auto bs=[&](const Irrep& ir){return dynamic_cast<const Hamiltonian::cobs_t*>(
                                             dynamic_cast<const Orbitals::TOrbitals<dcmplx>*>(wf.GetOrbitals(ir))->GetBasisSet());};
            mat_t<dcmplx> M(bs(bra)->GetNumFunctions(), bs(ket)->GetNumFunctions());
            for (size_t i=0;i<M.rows();i++) for (size_t j=0;j<M.columns();j++) M(i,j)=dcmplx(u(rng),u(rng));
            X.push_back({bra, ket, bs(bra), bs(ket), M});
        }
    const int nPairs=int(X.size());
    const int perSpin = g==SpinGroup::Polarized ? nPairs/2 : nPairs;   // the narrowest outer loop (a spin channel's pairs)
    ASSERT_GE(perSpin, 3);
    auto apply=[&](int workers)
    {
        qchem::ScopedWorkerThreads scope(workers);
        return K->InducedFock(*ChargeDensity::AO_TransitionDensity_Factory<dcmplx>(X, rule));
    };
    const auto F1=apply(1);
    for (int workers : {perSpin, 2})
    {
        const auto Fn=apply(workers);
        size_t differing=0;
        double worst=0.0, scale=0.0;
        for (const auto& p : X)
        {
            const mat_t<dcmplx> a=F1->Matrix(p.bra, p.ket), b=Fn->Matrix(p.bra, p.ket);
            for (size_t i=0;i<a.rows();i++) for (size_t j=0;j<a.columns();j++)
            {
                differing += (a(i,j)!=b(i,j));
                worst=qchem::NanMax(worst, std::abs(a(i,j)-b(i,j)));
                scale=qchem::NanMax(scale, std::abs(a(i,j)));
            }
        }
        EXPECT_EQ(differing, 0u) << workers << " workers over " << perSpin << " pairs per spin: δF differs from serial in " << differing
                                 << " elements, max |Δ|/max|δF| = " << worst/scale
                                 << " (rounding-level = an order-dependent sum; large = a race)";
    }
}
} // namespace

TEST(ResponseKernel, GPW_Si_k311_q13_KernelIsBitIdenticalAcrossThreads_Raster_Pol)  {KernelIsBitIdenticalAcrossThreads(qcMesh::UnitCellKind::Uniform, SpinGroup::Polarized);}
TEST(ResponseKernel, GPW_Si_k311_q13_KernelIsBitIdenticalAcrossThreads_Becke_UnPol) {KernelIsBitIdenticalAcrossThreads(qcMesh::UnitCellKind::Becke,   SpinGroup::UnPolarized);}
//=====================================================================================================
//  doc/KAxisPlan.md P2 / OOD V1.41 stage 1: THE SCF FOCK LOOP THREADED OVER ITS BASIS BLOCKS IS BIT-IDENTICAL TO SERIAL.  The
//  loop of tBlocked_WF::AssembleFock, read through the Hamiltonian AT a density (H.RefreshFor): one task per basis block with its spin
//  children together, the first block alone (it makes the density's shared projections), the rest an OUTER loop.  A FRESH
//  density per pass: its projections and the terms' per-block caches refill.  Compared with ==: a race, or a memo freed under a
//  reader, shows up as a differing bit.
//=====================================================================================================
namespace {
void FockIsBitIdenticalAcrossThreads(qcMesh::UnitCellKind xc, SpinGroup g)
{
    auto calc=SiState(ivec3_t(3,1,1), xc, g, /*coarseBecke*/xc==qcMesh::UnitCellKind::Becke);
    const auto& wf=ResponseFacadeTests::WF(*calc);
    const auto& H=ResponseFacadeTests::Ham(*calc);
    std::vector<std::vector<std::pair<const Hamiltonian::cobs_t*,Spin>>> blocks;   // per basis block: (block, spin) per child
    for (const auto& [ir, blk] : wf.OrbitalBlocks())
    {
        auto* bs=dynamic_cast<const Hamiltonian::cobs_t*>(dynamic_cast<const Orbitals::TOrbitals<dcmplx>*>(&blk)->GetBasisSet());
        ASSERT_TRUE(bs);
        auto it=std::find_if(blocks.begin(), blocks.end(), [&](const auto& b){return b.front().first==bs;});
        if (it==blocks.end()) blocks.push_back({{bs, ir.ms}}); else it->push_back({bs, ir.ms});
    }
    const int width=int(blocks.size())-1;   // the outer loop's width (the first block runs alone)
    ASSERT_GE(width, 2);
    // ONLY THE OUTER LOOP VARIES.  The first block runs alone at the SAME inner thread count in both passes (width): it is where the
    // density's projections are made, and the threaded GPW scatter is deterministic at a fixed thread count but NOT thread-count
    // invariant (one accumulator per thread, PG_Cart_MnD/Evaluator.C; CleanCode "short tier is NOT green at 4 threads").  Until
    // 2026-12-06 the evaluator's D-value CollocMemo carried the threaded pass's rho into the serial pass, which hid that confounder;
    // the density now keeps its own projections (lane G option A), so each pass collocates for itself.  Inside the outer loop every
    // item's inner regions run on 1 thread in both passes (an outer item, or a 1-worker scope).
    auto fock=[&](int workers)
    {
        qchem::ScopedWorkerThreads first(width);
        const auto cd=wf.MakeChargeDensity();
        const auto At=H.RefreshFor(&calc->Basis(), cd.get());
        std::vector<std::vector<chmat_t>> F(blocks.size());
        auto block=[&](size_t b){for (const auto& [bs,s] : blocks[b]) F[b].push_back(At.MakeMatrix(bs, s));};
        block(0);
        qchem::ScopedWorkerThreads outer(workers);
        qchem::OuterFor(blocks.size()-1, [&](size_t i){block(i+1);});
        return F;
    };
    const auto Fn=fock(width), F1=fock(1);
    size_t differing=0, compared=0;
    double worst=0.0, scale=0.0;
    for (size_t b=0;b<F1.size();b++)
        for (size_t c=0;c<F1[b].size();c++)
            for (size_t i=0;i<F1[b][c].rows();i++) for (size_t j=0;j<F1[b][c].columns();j++)
            {
                const dcmplx a=F1[b][c](i,j), n=Fn[b][c](i,j);
                differing += (a!=n);
                worst=qchem::NanMax(worst, std::abs(a-n)); scale=qchem::NanMax(scale, std::abs(a));
                compared++;
            }
    EXPECT_GT(compared, 0u);
    EXPECT_EQ(differing, 0u) << width << " workers over " << blocks.size() << " blocks: F differs from serial in " << differing
                             << " of " << compared << " elements, max |Δ| = " << worst << ", max |Δ|/max|F| = " << worst/scale
                             << " (rounding-level = an order-dependent sum; large = a race, or a memo freed under a reader)";
}
} // namespace

TEST(ResponseKernel, GPW_Si_k311_FockIsBitIdenticalAcrossThreads_Raster_Pol)  {FockIsBitIdenticalAcrossThreads(qcMesh::UnitCellKind::Uniform, SpinGroup::Polarized);}
TEST(ResponseKernel, GPW_Si_k311_FockIsBitIdenticalAcrossThreads_Becke_UnPol) {FockIsBitIdenticalAcrossThreads(qcMesh::UnitCellKind::Becke,   SpinGroup::UnPolarized);}
// Becke x POLARIZED (2026-11-02, OpenWork §3 "THREADED multi-k run HANGS FOREVER"): the hanging configuration -- the XC sampler builds
// one delta fitter per spin field, every block contracts against each, and the threaded pass runs FIRST, so the fitters' per-block
// integrator maps are first filled concurrently (unlocked, bcc Li k8 at 8 threads spun 10 h in a corrupted std::map).
TEST(ResponseKernel, GPW_Si_k311_FockIsBitIdenticalAcrossThreads_Becke_Pol)   {FockIsBitIdenticalAcrossThreads(qcMesh::UnitCellKind::Becke,   SpinGroup::Polarized);}
//=====================================================================================================
//  OpenWork §3 "After a stage that ENDS ON A GDM STEP, the live orbitals and ε are not a valid reference" (2026-10-27).
//  The SAME Si k211 ground state reached by a diagonalizing stage (Null) and by a stage that ends on a GDM step: the
//  response's reference must not care.  Per block, what each leaves in the wave function: C†SC − I, the occupied-virtual
//  block of C†FC (the gradient), and diag(C†FC) − ε -- the sum over states R0 assumes C are eigenvectors of F with ε.
//=====================================================================================================
namespace {
std::unique_ptr<SolidCalculation> SiK211(SCFAccelerators::Type acc)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    Lattice_3D lat(cell, ivec3_t(2,1,1));
    auto mol=std::shared_ptr<const BasisSet::Real_BS>(
        BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::SIPP_SR, &cell,
                                    BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    RunOptions o{.Nelec=8, .multiplicity=0, .species={{"Si",4}}, .solid={.densityEcut=20.0, .responseQMeshes={ivec3_t(1,1,1)}}};
    o.accelerator=acc;
    o.solid.hubbard={{.site=0,.l=1,.U=0.0},{.site=1,.l=1,.U=0.0}};
    o.scf=SiParams();
    auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(lat, mol, o)).TakeValue();
    (void)calc->Converge();
    return calc;
}
struct BlockAudit { double orth=0, gradient=0, epsOcc=0, epsVir=0; };
BlockAudit AuditReference(const SolidCalculation& calc)
{
    const auto& wf=ResponseFacadeTests::WF(calc);
    auto& H=ResponseFacadeTests::Ham(calc);
    const auto D=wf.MakeChargeDensity();
    H.RefreshForDensity(&calc.Basis(), D.get());   // the contract (KAxisPlan P2)
    BlockAudit a;
    for (const auto& [ir, blk] : wf.OrbitalBlocks())
    {
        const auto* os=dynamic_cast<const Orbitals::TOrbitals<dcmplx>*>(&blk);
        const auto* bs=dynamic_cast<const Hamiltonian::cobs_t*>(os->GetBasisSet());
        const size_t n=bs->GetNumFunctions();
        std::vector<const Orbitals::TOrbital<dcmplx>*> orbs;
        for (const auto* o : os->template Iterate<Orbitals::TOrbital<dcmplx>>()) orbs.push_back(o);
        mat_t<dcmplx> C(n, orbs.size());
        for (size_t i=0;i<orbs.size();i++) for (size_t m=0;m<n;m++) C(m,i)=orbs[i]->GetCoeff()[m];
        const mat_t<dcmplx> S(bs->MakeOverlap()), F(H.MakeMatrix(bs, ir.ms, D.get(), &calc.Basis()));
        const mat_t<dcmplx> CSC=blazem::ctrans(C)*S*C, CFC=blazem::ctrans(C)*F*C;
        for (size_t i=0;i<orbs.size();i++)
        {
            const bool iOcc=orbs[i]->GetOccupation()>0.5;
            const double de=std::abs(CFC(i,i).real()-orbs[i]->GetEigenEnergy());
            (iOcc ? a.epsOcc : a.epsVir)=std::max(iOcc ? a.epsOcc : a.epsVir, de);
            for (size_t j=0;j<orbs.size();j++)
            {
                a.orth=qchem::NanMax(a.orth, std::abs(CSC(i,j)-dcmplx(i==j)));
                if (iOcc!=(orbs[j]->GetOccupation()>0.5)) a.gradient=qchem::NanMax(a.gradient, std::abs(CFC(i,j)));
            }
        }
    }
    return a;
}
} // namespace

TEST(ResponseKernel, GPW_Si_k211_GDMFinishedStage_OrbitalsAreEigenpairs)
{
    for (auto acc : {SCFAccelerators::Type::Null, SCFAccelerators::Type::GDM})
    {
        auto calc=SiK211(acc);
        const BlockAudit a=AuditReference(*calc);
        const char* who = acc==SCFAccelerators::Type::GDM ? "GDM " : "Null";
        std::cout << "[audit " << who << "] max|C†SC-I| " << a.orth
                  << "  max|occ-vir C†FC| " << a.gradient << "  max|diag C†FC - eps| occ " << a.epsOcc
                  << " vir " << a.epsVir << std::endl;
        EXPECT_LT(a.orth, 1e-10) << who;
        EXPECT_LT(a.gradient, 1e-6) << who << ": the occupied-virtual coupling is the converged gradient";
        EXPECT_LT(std::max(a.epsOcc, a.epsVir), 1e-6) << who << ": eps must be F's diagonal (measured before the fix: GDM vir 2.7 Ha)";
    }
}

//! KAxisPlan P4: the orbital image on a CONVERGED state.  Si k222 with Fd-3m IMPOSED on the Becke XC mesh (an imposed run
//! folds the mesh to an invariant one): for every stored block k and every op g whose image block k' = W^{-T}k is stored, the
//! converged Fock and density matrices carry over, M^H F_{k'} M = F_k and D_{k'} = M D_k M^H (D = C f C^H in the AO basis) --
//! the second is the MEASUREMENT KAxisPlan ruling 1 reduces a run by.  Both hold to the SCF's convergence (measured 2.9e-9 /
//! 7.5e-8).  ⚠ Measured 2026-10-27 and logged in doc/OpenWork.md §3: the SAME state on the default uniform-raster XC route
//! breaks F by 7.4e-3 Ha (ops off the primitive-axis permutations), and a FREE run on either mesh by 5e-4 (Becke) -- the
//! XC numerics, not M (S, T, KB and V_short carry over to 1e-14 on every op).
namespace
{
struct CarryOver { size_t blocks, checked; double dF, dD; };
//! The converged Si k222 Becke state's F and D carried over by M under every op whose image block is stored.
CarryOver SiK222BeckeCarryOver(bool impose)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    Lattice_3D lat(cell, ivec3_t(2,2,2));
    const auto ops=lat.ShubnikovOps({0,0});
    if (ops.size()!=48u) throw std::runtime_error("Si: expected the 48 ops of Fd-3m");
    auto mol=std::shared_ptr<const BasisSet::Real_BS>(
        BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::SIPP_SR, &cell,
                                    BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    RunOptions o{.Nelec=8, .multiplicity=0, .species={{"Si",4}}, .solid={.densityEcut=20.0, .responseQMeshes={ivec3_t(1,1,1)}}};
    o.imposeSymmetry=impose;
    o.solid.littleGroupResponse=true;   // the consumer this gate stands for (ruling 1's measurement): policy QuadratureMeshInvariance builds the free run's mesh invariant
    SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);
    o.scf=SiParams(); auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(lat, mol, o)).TakeValue(); (void)calc->Converge();

    const auto& wf=ResponseFacadeTests::WF(*calc);
    auto& H=ResponseFacadeTests::Ham(*calc);
    const auto cd=wf.MakeChargeDensity();
    H.RefreshForDensity(&calc->Basis(), cd.get());
    struct Block { rvec3_t k; const BasisSet::OrbitalImageSource* img; mat_t<dcmplx> F, D; };
    std::vector<Block> blocks;
    for (const auto& [ir, blk] : wf.OrbitalBlocks())
    {
        const auto* os=dynamic_cast<const Orbitals::TOrbitals<dcmplx>*>(&blk);
        const auto* bs=dynamic_cast<const Hamiltonian::cobs_t*>(os->GetBasisSet());
        const size_t n=bs->GetNumFunctions();
        mat_t<dcmplx> D(n, n, dcmplx(0.0));
        for (const auto* orb : os->template Iterate<Orbitals::TOrbital<dcmplx>>())
        {
            const auto& c=orb->GetCoeff();
            const double f=orb->GetOccupation();
            if (f==0.0) continue;
            for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) D(i,j)+=f*c[i]*std::conj(c[j]);
        }
        blocks.push_back({Symmetry::Lattice_3D::Getk(ir.sym), dynamic_cast<const BasisSet::OrbitalImageSource*>(bs),
                          mat_t<dcmplx>(H.MakeMatrix(bs, ir.ms, cd.get(), &calc->Basis())), D});
        if (!blocks.back().img) throw std::runtime_error("a GPW block must answer OrbitalImage");
    }
    auto stored=[&](const rvec3_t& k)->const Block*          // the IBZ of an imposed run: an image may not be stored
    {
        for (const auto& b : blocks)
        {
            const rvec3_t d=b.k-k;
            if (std::abs(d.x-std::round(d.x))<1e-9 && std::abs(d.y-std::round(d.y))<1e-9 && std::abs(d.z-std::round(d.z))<1e-9) return &b;
        }
        return nullptr;
    };
    auto maxAbs=[](const mat_t<dcmplx>& A)
    { double m=0; for (size_t i=0;i<A.rows();i++) for (size_t j=0;j<A.columns();j++) m=qchem::NanMax(m, std::abs(A(i,j))); return m; };
    double dF=0, dD=0;
    size_t checked=0;
    for (const auto& b : blocks)
        for (const auto& g : ops)
        {
            const Block* bp=stored(Symmetry::Lattice_3D::ImageOfK(g, b.k));
            if (!bp) continue;
            const mat_t<dcmplx> M=b.img->OrbitalImage(g);
            dF=std::max(dF, maxAbs(mat_t<dcmplx>(blazem::ctrans(M)*bp->F*M-b.F)));
            dD=std::max(dD, maxAbs(mat_t<dcmplx>(bp->D-M*b.D*blazem::ctrans(M))));
            checked++;
        }
    return {blocks.size(), checked, dF, dD};
}
} // namespace

TEST(OrbitalImage, GPW_Si_k222_ImposedBecke_FockAndDensityCarryOver)
{
    const CarryOver c=SiK222BeckeCarryOver(true);
    std::cout << "[orbital image, imposed Si k222 Becke] " << c.blocks << " blocks, " << c.checked << " (block, op) pairs:"
              << "  max|M^H F_k' M - F_k| " << c.dF << "  max|D_k' - M D_k M^H| " << c.dD << std::endl;
    EXPECT_EQ(c.checked, 76u) << "the IBZ is Γ, X, L: little groups of order 48 + 16 + 12";
    EXPECT_LT(c.dF, 1e-7) << "the converged Fock matrix must carry over under every op";
    EXPECT_LT(c.dD, 1e-6) << "the converged density matrix must carry over under every op";
}

//! KAxisPlan ruling 1's precondition (user, 2026-10-27): a FREE run's XC mesh is built invariant under the detected group
//! (symmetric numerics, the density NOT averaged), so a state that keeps the symmetry passes the ~1e-6 measurement under
//! every op of every block.  Measured before the invariant free mesh: F 5.1e-4, D 2.3e-3 -- every op would be rejected.
TEST(OrbitalImage, GPW_Si_k222_Becke_FreeRunCarriesOver)
{
    const CarryOver c=SiK222BeckeCarryOver(false);
    std::cout << "[orbital image, FREE Si k222 Becke] " << c.blocks << " blocks, " << c.checked << " (block, op) pairs:"
              << "  max|M^H F_k' M - F_k| " << c.dF << "  max|D_k' - M D_k M^H| " << c.dD << std::endl;
    EXPECT_EQ(c.checked, 8u*48u) << "a free run stores every block of the mesh, so every op's image is stored";
    EXPECT_LT(c.dF, 1e-6) << "ruling 1: a symmetric free state must pass under every op";
    EXPECT_LT(c.dD, 1e-6) << "ruling 1: a symmetric free state must pass under every op";
}

//! KAxisPlan P3 (Q9): the q-star FOLD itself, no SCF.  Si (Fd-3m) on a 2x2x2 q-mesh: Γ, the three X-type points (one star) and
//! the four L-type points (one star) -- 3 representatives.  The audit of a real response is the gate on the PHASE convention
//! (Si k222 q222: generated == solved to 5e-15, U identical to the full mesh); this pins the folding.
TEST(ResponseQStars, SiQ222FoldsIntoThreeStars)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    Lattice_3D lat(cell, ivec3_t(2,2,2));
    const auto ops=lat.ShubnikovOps({0,0});
    const rmat3d_t Ainv=Invert(cell.GetCellMatrix());
    std::vector<rvec3_t> frac;
    lat.GetStructure()->ForEachSite([&](int, const rvec3_t& r, bool)
    { frac.push_back(rvec3_t(Ainv(1,1)*r.x+Ainv(1,2)*r.y+Ainv(1,3)*r.z, Ainv(2,1)*r.x+Ainv(2,2)*r.y+Ainv(2,3)*r.z,
                             Ainv(3,1)*r.x+Ainv(3,2)*r.y+Ainv(3,3)*r.z)); });
    auto qs=Symmetry::Lattice_3D::CommensurateShifts(*Symmetry::BlochFactory(ivec3_t(2,2,2), ivec3_t(0,0,0)), ivec3_t(2,2,2));
    ASSERT_TRUE(qs.IsOk());
    const std::vector<Symmetry::Lattice_3D::MeshShift>& q=qs.Value();
    const Response::QStars st=Response::FoldQMesh(q, ops, frac, {{0,1},{1,1}}, {0,1});
    EXPECT_EQ(st.NumReps(), 3u);
    EXPECT_TRUE(st.IsRep(0)) << "Γ is its own star";
    for (size_t i=0;i<q.size();i++)                       // every member: a PERMUTATION of the channels, from a solved rep
    {
        EXPECT_TRUE(st.IsRep(st.member[i].rep)) << "q " << i << " points at a non-representative";
        const auto& P=st.member[i].perm;
        EXPECT_TRUE(P.size()==2 && P[0]!=P[1]) << "q " << i;
    }
}

TEST(ResponseKernel, GPW_Si_k311_q13_KernelIsHermitian_Raster_UnPol) {KernelIsHermitianAtNonTrimQ(qcMesh::UnitCellKind::Uniform, SpinGroup::UnPolarized);}
TEST(ResponseKernel, GPW_Si_k311_q13_KernelIsHermitian_Raster_Pol)   {KernelIsHermitianAtNonTrimQ(qcMesh::UnitCellKind::Uniform, SpinGroup::Polarized);}
TEST(ResponseKernel, GPW_Si_k311_q13_KernelIsHermitian_Becke_UnPol)  {KernelIsHermitianAtNonTrimQ(qcMesh::UnitCellKind::Becke,   SpinGroup::UnPolarized);}
// GGA stage 6: the PBE kernel's gradient terms (the transition gradient pair and the σ blocks of f_xc) keep it Hermitian at q != 0.
TEST(ResponseKernel, GPW_Si_k311_q13_PBE_KernelIsHermitian_Becke_UnPol) {KernelIsHermitianAtNonTrimQ(qcMesh::UnitCellKind::Becke, SpinGroup::UnPolarized, true);}
TEST(ResponseKernel, GPW_Si_k311_q13_PBE_KernelIsHermitian_Becke_Pol)   {KernelIsHermitianAtNonTrimQ(qcMesh::UnitCellKind::Becke, SpinGroup::Polarized,   true);}

//! §3d FINDING 5, CLOSED (R3 step 3): an IMPOSED Γ run on the uniform raster -- the T3 stream fold and the raster
//! star-average both armed -- gives the FREE run's chi.  Before step 3 the transition density rode the ground-state
//! composite, whose leaves folded δD and star-averaged δρ under a group the one-site perturbation breaks, so
//! HubbardLinearResponse REFUSED this configuration.  The pair route has no fold in it, so the refusal is gone.
TEST(ResponsePolarizability, GPW_Si_ImposedGamma_Raster_eqFreeChi)
{
    auto f=ConvergedSi(SpinGroup::UnPolarized);
    auto i=ConvergedSi(SpinGroup::UnPolarized, 0.0, 0.0, false, ivec3_t(1,1,1), /*impose*/true);
    auto rf=f->HubbardLinearResponse(), ri=i->HubbardLinearResponse();
    ASSERT_TRUE(rf.IsOk()) << rf.Error().detail;
    ASSERT_TRUE(ri.IsOk()) << ri.Error().detail;
    const double cf=rf->chi(0,0).real(), ci=ri->chi(0,0).real(), c0f=rf->chi0(0,0).real(), c0i=ri->chi0(0,0).real();
    std::cout << "[finding 5] chi0 free " << c0f << " imposed " << c0i << "   chi free " << cf << " imposed " << ci
              << "  rel " << (ci-cf)/cf << std::endl;
    // MEASURED 2026-09-29: chi0 5e-6, chi 9.5e-6 relative.  That is the two GROUND STATES' agreement (E differs by
    // 4e-7 Ha; chi0 has no kernel in it and already differs by 5e-6), not the kernel.  A symmetrized δρ -- the
    // one-site probe averaged with its image on the other Si -- changes the kernel's INPUT at O(1), so 5e-5 keeps
    // the gate far below the defect it guards against while clear of the ground-state floor.
    EXPECT_NEAR(c0i, c0f, 5e-5*std::fabs(c0f));
    EXPECT_NEAR(ci,  cf,  5e-5*std::fabs(cf)) << "an imposed run's response differs from the free run's";
}

//! THE FOLDED k MESH (lane H 2026-12-16, OpenWork "+U occupations are WRONG on an imposed, folded k mesh", remainder (2)): an IMPOSED
//! k222 ground state keeps only its irreducible k-blocks (the k-fold), and the one-site probe breaks the group the fold used, so the
//! response needs the full mesh.  Measured: it never produced a wrong chi -- Response::Reference threw on the k-star > 1 block.  Since
//! that is reachable from a deck, the facade now REFUSES it as an Outcome, by name, before any work.  (The Γ gate above is one block:
//! nothing folded, so it still runs.)  Claim: the imposed k222 run refuses as a Configuration failure naming the fold; the free run solves.
TEST(ResponsePolarizability, GPW_Si_k222_Imposed_RefusesByName)
{
    auto i=ConvergedSi(SpinGroup::UnPolarized, 0.0, 0.0, false, ivec3_t(2,2,2), /*impose*/true);
    auto ri=i->HubbardLinearResponse();
    ASSERT_FALSE(ri.IsOk()) << "an imposed, folded ground state must not answer a one-site response";
    EXPECT_EQ(ri.Error().why, Response::ResponseFailure::Why::Configuration);
    EXPECT_NE(ri.Error().detail.find("folded k mesh"), std::string::npos) << ri.Error().detail;
    auto f=ConvergedSi(SpinGroup::UnPolarized, 0.0, 0.0, false, ivec3_t(2,2,2), /*impose*/false);
    auto rf=f->HubbardLinearResponse();
    EXPECT_TRUE(rf.IsOk()) << "the free k222 run answers: " << (rf.IsOk() ? std::string() : rf.Error().detail);
}

//=====================================================================================================
//  ACBN0'S MATRIX RENORMALISATION (user ruling 2026-12-17, OpenWork 3E option (a)) at a FIXED D: the converged free Si k222 +U.  Every
//  occupied orbital has f = 2 (an insulator), so ANY rotation among them is the same density.  The test feeds the estimator by hand,
//  once with the SCF's orbitals and once with each block's occupied set rotated by a chain of Givens rotations (orthonormal, same span).
//=====================================================================================================
namespace
{
void FeedACBN0(Hamiltonian::ACBN0Estimator& est, const WaveFunction::cWaveFunction& wf, bool rotate)
{
    auto feed=[&]<class U>(const Irrep& ir, const Orbitals::TOrbitals<U>& os)
    {
        const auto* blk=dynamic_cast<const BasisSet::Orbital_DFT_IBS<U,dcmplx>*>(os.GetBasisSet());
        ASSERT_TRUE(blk);
        std::vector<const Orbitals::TOrbital<U>*> occ;
        for (const auto* o : os.template Iterate<Orbitals::TOrbital<U>>()) if (o->GetOccupation()!=0.0) occ.push_back(o);
        const size_t n=occ.size();
        mat_t<U> C(blk->GetNumFunctions(), n);
        rvec_t f(n);
        for (size_t i=0;i<n;i++)
        {
            const vec_t<U>& c=occ[i]->GetCoeff();
            for (size_t a=0;a<c.size();a++) C(a,i)=c[a];
            f[i]=occ[i]->GetOccupation();
        }
        for (size_t i=1;i<n;i++) ASSERT_EQ(f[i], f[0]) << "the gate needs equal occupations (an insulator)";
        if (rotate)
            for (size_t i=0;i+1<n;i++)
            {
                const double th=0.3+0.1*double(i), c0=std::cos(th), s0=std::sin(th);
                for (size_t r=0;r<C.rows();r++) { const U x=C(r,i), y=C(r,i+1); C(r,i)=c0*x-s0*y; C(r,i+1)=s0*x+c0*y; }
            }
        est.Accumulate(*blk, ir.ms, ir.sym->GetWeight(), C, f);
    };
    for (const auto& [ir, blk] : wf.OrbitalBlocks())
    {
        if (const auto* r=dynamic_cast<const Orbitals::TOrbitals<double>*>(&blk)) feed(ir, *r);
        else if (const auto* c=dynamic_cast<const Orbitals::TOrbitals<dcmplx>*>(&blk)) feed(ir, *c);
        else ADD_FAILURE() << "an orbital block of neither scalar type";
    }
}
} // namespace

//! GATE: the matrix form's U is a function of D -- it does not move when the occupied orbitals are rotated among themselves -- and
//! the paper's per-orbital form DOES move, so the gate bites.  Roundoff: U-bar is a ratio of sums of O(10^3) O(1) products, so
//! 1e-12 relative is ~10^3 machine eps.
TEST(ACBN0Occupancy, GPW_Si_k222_Matrix_IsAFunctionOfTheDensity)
{
    auto calc=ConvergedSi(SpinGroup::UnPolarized, 0.0, 2.0/27.211386245988, /*spectator*/true, ivec3_t(2,2,2), /*impose*/false);
    const auto& wf=ResponseFacadeTests::WF(*calc);
    const auto& hub=ResponseFacadeTests::Hub(*calc);
    auto run=[&](Hamiltonian::ACBN0Occupancy occ, bool rotate)
    {
        auto e=hub.makeACBN0(occ);
        FeedACBN0(*e, wf, rotate);
        return e->Details();
    };
    using O=Hamiltonian::ACBN0Occupancy;
    const auto m0=run(O::Matrix, false), m1=run(O::Matrix, true), p0=run(O::PerOrbital, false), p1=run(O::PerOrbital, true);
    ASSERT_EQ(m0.size(), 2u) << "site 0 (U) and site 1 (spectator): one equivalence set of two";
    double moved=0.0;
    for (size_t M=0;M<m0.size();M++)
    {
        std::cout<<std::setprecision(12)<<"[gate] manifold "<<M<<": U_eff matrix "<<m0[M].Ueff()<<" rotated "<<m1[M].Ueff()
                 <<";  per-orbital "<<p0[M].Ueff()<<" rotated "<<p1[M].Ueff()<<";  bare "<<m0[M].UbarBare-m0[M].JbarBare<<std::endl;
        EXPECT_NEAR(m1[M].Ubar,     m0[M].Ubar,     1e-12*std::abs(m0[M].Ubar)) << "manifold "<<M;
        EXPECT_NEAR(m1[M].Jbar,     m0[M].Jbar,     1e-12*std::abs(m0[M].Ubar)) << "manifold "<<M;
        EXPECT_NEAR(m1[M].chargeUp, m0[M].chargeUp, 1e-12*m0[M].chargeUp)       << "manifold "<<M;
        EXPECT_NEAR(m0[M].UbarBare, p0[M].UbarBare, 0.0) << "the bare sums do not depend on the renormalisation";
        moved=qchem::NanMax(moved, std::abs(p1[M].Ueff()-p0[M].Ueff()));
    }
    EXPECT_GT(moved, 1e-6) << "the per-orbital form did not move under the rotation: the gate tests nothing";
}

namespace
{
//! KAxisPlan P5 (D5-a): the response on the LITTLE GROUP of (q, J) equals the full-mesh response.  Free Si k222 on the (now
//! invariant) Becke mesh, a Si-p manifold on site 0 perturbed, the whole q222 mesh: the reduced solve works on one k-block per
//! orbit of the ops that keep q and the site, and unfolds.  Its packing is an isometry of the full problem's symmetric subspace,
//! so GMRES takes the SAME steps -- the iteration counts must match, and chi0 / chi to the solve's tolerance.
void LittleGroupEqualsFull(ivec3_t Nq, qcMesh::UnitCellKind xc=qcMesh::UnitCellKind::Becke)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    Lattice_3D lat(cell, ivec3_t(2,2,2));
    auto mol=std::shared_ptr<const BasisSet::Real_BS>(
        BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::SIPP_SR, &cell,
                                    BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    RunOptions o{.Nelec=8, .multiplicity=0, .species={{"Si",4}}, .solid={.densityEcut=20.0, .hubbard={{.site=0, .l=1, .U=0.0, .projector=qchem::Hamiltonian::HubbardProjectorKind::SiteLMultiplets}}, .responseQMeshes={ivec3_t(1,1,1)}}};
    o.spins={0,0};
    o.solid.littleGroupResponse=true;   // the reduced solve below: policy QuadratureMeshInvariance builds the free run's mesh invariant, as a deck stating littleGroupK does
    SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(xc);
    o.scf=SiParams(); auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(lat, mol, o)).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->DidConverge());
    const KrylovParams kp{.tol=1e-9};
    const auto t0=std::chrono::steady_clock::now();
    auto full=calc->HubbardLinearResponse(Nq, kp, {}, Response::HubbardResolution::Manifold, false, false);
    const auto t1=std::chrono::steady_clock::now();
    auto red =calc->HubbardLinearResponse(Nq, kp, {}, Response::HubbardResolution::Manifold, false, true);
    const auto t2=std::chrono::steady_clock::now();
    std::cout << "[little group gate] wall: full " << std::chrono::duration<double>(t1-t0).count() << " s, reduced "
              << std::chrono::duration<double>(t2-t1).count() << " s" << std::endl;
    ASSERT_TRUE(full.IsOk()) << full.Error().detail;
    ASSERT_TRUE(red .IsOk()) << red .Error().detail;
    ASSERT_EQ(full->atQ.size(), red->atQ.size());
    double d0=0, d1=0, s0=0, s1=0;
    for (size_t i=0;i<full->atQ.size();i++)
    {
        const auto& f=full->atQ[i]; const auto& r=red->atQ[i];
        for (size_t I=0;I<f.chi.rows();I++) for (size_t J=0;J<f.chi.columns();J++)
        {
            d0=qchem::NanMax(d0, std::abs(f.chi0(I,J)-r.chi0(I,J))); s0=qchem::NanMax(s0, std::abs(f.chi0(I,J)));
            d1=qchem::NanMax(d1, std::abs(f.chi (I,J)-r.chi (I,J))); s1=qchem::NanMax(s1, std::abs(f.chi (I,J)));
        }
        // The packing is an isometry, so GMRES takes the same steps up to rounding at the stopping threshold (measured: 2 of
        // 8 q stop one application earlier, 7 vs 8).
        for (size_t c=0;c<f.iterations.size();c++)
            EXPECT_LE(std::abs(int(f.iterations[c])-int(r.iterations[c])), 1) << "q " << i << ": the reduced solve takes the full solve's steps";
    }
    std::cout << "[little group gate] max|chi0 red - full|/max|chi0| " << d0/s0 << "  max|chi red - full|/max|chi| " << d1/s1 << std::endl;
    EXPECT_LT(d0/s0, 1e-8) << "chi0 needs no kernel: only the unfolding";
    EXPECT_LT(d1/s1, 1e-7) << "the reduced response must equal the full-mesh response";
}
} // namespace

//! The whole q222 mesh (measured 2026-10-27: chi 6.7e-9 relative, chi0 exact; wall 106 s full vs 30 s reduced at 4 threads).
TEST(ResponseLittleGroup, GPW_Si_k222_q222_Becke_ReducedEqualsFull_Long) {LittleGroupEqualsFull(ivec3_t(2,2,2));}
//! The short-tier twin: Γ (Td of the site, 24 ops) and X.
TEST(ResponseLittleGroup, GPW_Si_k222_q211_Becke_ReducedEqualsFull)      {LittleGroupEqualsFull(ivec3_t(2,1,1));}
//! The SAFETY NET (ruling 1): the uniform-raster XC route breaks the group numerically (OpenWork §3, F off by up to 7e-3 Ha), so
//! the orbital measurement must REJECT the ops it breaks -- and the reduced answer still equals the full one.
TEST(ResponseLittleGroup, GPW_Si_k222_q211_ReducedEqualsFull_Long) {LittleGroupEqualsFull(ivec3_t(2,1,1), qcMesh::UnitCellKind::Uniform);}

//! POLICY LittleGroupOnAPlainMesh (with QuadratureMeshInvariance, lane S 2026-12-03): a little-group response asked of a FREE run whose Becke
//! mesh resolved PLAIN (no consumer stated at setup) reduces nothing -- the measurement rejects the ops the mesh breaks, so the answer
//! is the full mesh's -- and says so by name (WARN AND RUN: the number is right, the speed-up is lost).  The twin states the consumer
//! and is silent.  Si Γ (one block): the row is the setup's mesh, not the k count.
namespace {
std::string LittleGroupConsole(bool consumerStated)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    auto mol=std::shared_ptr<const BasisSet::Real_BS>(
        BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::SIPP_SR, &cell,
                                    BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    RunOptions o{.Nelec=8, .multiplicity=0, .species={{"Si",4}}, .solid={.densityEcut=20.0, .hubbard={{.site=0, .l=1, .U=0.0, .projector=qchem::Hamiltonian::HubbardProjectorKind::SiteLMultiplets}}, .responseQMeshes={ivec3_t(1,1,1)}}};
    o.spins={0,0};
    o.solid.littleGroupResponse=consumerStated;
    SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);
    o.scf=SiParams(); auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(lat, mol, o)).TakeValue(); (void)calc->Converge();
    EXPECT_TRUE(calc->DidConverge());
    const qchem::report::Run run("littleGroupOnAPlainMesh");   // the response's policy rows file into this run's report
    testing::internal::CaptureStdout();
    auto r=calc->HubbardLinearResponse(ivec3_t(1,1,1), KrylovParams{.tol=1e-9}, {}, Response::HubbardResolution::Manifold, false, true);
    const std::string out=testing::internal::GetCapturedStdout()+qchem::report::CurrentRunReport().dump();   // the console and the run's json
    EXPECT_TRUE(r.IsOk()) << "the response runs either way: " << (r.IsOk() ? std::string() : r.Error().detail);
    return out;
}
} // namespace
TEST(ResponseLittleGroup, GPW_Si_Γ_Becke_OnAPlainMeshWarnsByName)
{
    const std::string out=LittleGroupConsole(false);
    EXPECT_NE(out.find("LittleGroupOnAPlainMesh"), std::string::npos) << "a reduction the plain mesh cannot give must say so by name";
}
TEST(ResponseLittleGroup, GPW_Si_Γ_Becke_ConsumerStatedIsSilent)
{
    const std::string out=LittleGroupConsole(true);
    EXPECT_EQ(out.find("LittleGroupOnAPlainMesh"), std::string::npos) << "the consumer stated at setup: the mesh is invariant, nothing to warn";
}


//=====================================================================================================
//  M7: THE ATOM'S STEP HAND-OFF, DRIVEN.  No within-block saddle is reachable on an atom: each l block fills aufbau and the kernel does not
//  beat the within-block gap (doc/MinimumCheckPlan.md M7), so a converged atom never asks to step.  This gate runs the SAME code a saddle
//  would: from a LOOSELY converged Ne HF state (off the minimum, a nonzero orbital gradient) it hands StepOffSaddle a soft direction that
//  is the measured DOWNHILL one (y = -g/|g|, g by central differences of E over the rotations), and checks: the step row shows a lower E,
//  the rotated density drives the next stage, which converges to the cold tight answer, and the final check reads a minimum.
//=====================================================================================================
TEST(MinimumCheck, Ne_HF_AtomStepHandsTheRotatedDensityToTheNextStage)
{
    auto atomOpts=[](const SCFParams& p){ RunOptions o{.spin=SpinGroup::UnPolarized, .model=Hamiltonian::Model::HF}; o.scf=p; return o; };
    report::Run run("Ne HF step hand-off");
    // ONE iteration from the core guess: the orbitals of F[seed], far from the minimum (an atom converges in a handful of iterations, so
    // any loose gate still lands within 1e-5 of it).  The bound is the subject's starting point, not a recipe.
    auto calc=[&]{ qchem::BoundedSCF bounded("the step hand-off needs a state OFF the minimum: one core-guess iteration");
                   auto o=atomOpts({.NMaxIter=1, .MinΔρPerElectron=1e-9, .MinΔFD=std::nullopt, .MinVirial=1e2});
                   o.seed=ChargeDensity::SeedStrategy::CoreGuess;
                   auto c=AtomCalculation::Prepare(AtomSetup::Resolve(10, 0, o)).TakeValue(); (void)c->Converge(); return c; }();
    const auto& wf=ResponseFacadeTests::WF(*calc);
    const Response::Reference ref=calc->MakeResponseReference();
    const auto rot=ref.OrbitalRotations();
    const size_t n=rot.size();
    ASSERT_GT(n, 0u);
    auto energyAt=[&](const vec_t<double>& y, double t)
    {
        auto cd=Response::MakeRotatedDensity(ref, wf, ResponseFacadeTests::Basis(*calc)->GetOverlap(), calc->GetSetup().densityMaker, y, t);
        auto& H=ResponseFacadeTests::Ham(*calc);
        H.RefreshForDensity(ResponseFacadeTests::Basis(*calc), cd.get());
        return H.GetTotalEnergy(cd.get()).GetTotalEnergy();
    };
    vec_t<double> g(n, 0.0);
    constexpr double h=1e-3;
    for (size_t k=0;k<n;k++) { vec_t<double> e(n, 0.0); e[k]=1.0; g[k]=(energyAt(e, h)-energyAt(e, -h))/(2*h); }
    double gn=0.0; for (size_t k=0;k<n;k++) gn+=g[k]*g[k]; gn=std::sqrt(gn);
    std::cout << "[atom step] one-iteration Ne HF: " << n << " rotations, |g| " << gn << std::endl;
    ASSERT_GT(gn, 1e-1) << "the state must be well off the minimum (the line search's first trial t = 0.1 must already descend)";
    policy::MinimumCheckReading r; r.verdict=policy::MinimumCheckReading::Verdict::Saddle; r.lambda=-gn; r.lowest=vec_t<double>(n);
    for (size_t k=0;k<n;k++) r.lowest[k]=-g[k]/gn;
    {   // the reading names its dominant rotation, as a real one does (the step row prints it)
        const auto frame=calc->MakeResponseFrame(ref);
        const auto kernel=calc->MakeResponseKernel();
        r.soft=Response::OrbitalHessian<double>(ref, frame, *kernel).Dominant(r.lowest);
    }
    ASSERT_TRUE(ResponseFacadeTests::StepOffSaddle(*calc, r, tight)) << "E falls along the downhill direction, so the step is taken";
    const auto steps=policy::Rows(report::CurrentRunReport(), "MinimumCheckStep");
    ASSERT_EQ(steps.size(), 1u);
    EXPECT_EQ(steps[0]["verdict"], "choose");
    ASSERT_TRUE(ResponseFacadeTests::ConvergeStage(*calc, tight)) << "the stage the rotated density starts converges";
    const auto check=ResponseFacadeTests::CheckMinimum(*calc, tight);
    ASSERT_TRUE(check) << "the run states minimumCheck, so the re-converged stage is checked";
    EXPECT_EQ(check->verdict, policy::MinimumCheckReading::Verdict::Minimum);
    auto cold=AtomCalculation::Prepare(AtomSetup::Resolve(10, 0, atomOpts(tight))).TakeValue();
    ASSERT_TRUE(cold->Converge());
    std::cout << std::setprecision(12) << "[atom step] after the step " << calc->Energy() << "  cold tight " << cold->Energy() << std::endl;
    EXPECT_NEAR(calc->Energy(), cold->Energy(), 1e-9) << "the handed density converges to the same minimum";
}

//=====================================================================================================
//  ONE STATE, ONE FOCK (lane A 2026-12-27; doc/Records/MinimumCheckDesign.md §10).  A GDM step moves the orbitals and stores the energies of the
//  Fock it started from.  Ni HF (3d9 4s1, two very soft modes at 6.3e-5 Ha beside two exact zero modes) ended a step with those energies one
//  step old, and its Hessian read -1.57e-6 Ha outside the state's own margin: a false saddle.  Claims, at the converged D, on the DENSE Hessian:
//  (1) on the canonical orbitals the lowest eigenvalue is within the margin; (2) the frame diagonalises F[D] between equal occupations, checked
//  on the stored-orbital route's own numbers: a vector carried back by ToStoredOrbitals has the same E2 (an FD of E along the exact rotation).
//=====================================================================================================
TEST(MinimumCheck, Ni_HF_TheHessiansEnergiesBelongToTheStatesOwnFock)
{
    using Hamiltonian::Model;
    Molecule atom; atom.Insert(Site{28, rvec3_t(0,0,0)});
    SCFParams p; p.MinFD=5e-7;   // tight enough that the zero modes read the last step's lag (measured: a saddle before the fix)
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(atom, {.multiplicity=3, .model=Model::HF,
                 .accelerator=SCFAccelerators::Type::Ladder, .scf=p, .molecule={.basis="dzvp"}})).TakeValue();
    ASSERT_TRUE(calc->Converge());
    const auto& wf=ResponseFacadeTests::WF(*calc);
    const auto* bs=ResponseFacadeTests::Basis(*calc);
    auto& H=ResponseFacadeTests::Ham(*calc);
    const auto D=wf.MakeChargeDensity();
    const auto own=Response::MakeCanonicalOrbitals(wf, H, bs, D.get());
    const auto kernel=H.MakeResponseKernel(bs, D.get());
    auto spectrum=[&](const Response::Reference& ref, const Response::OrbitalFrame<double>& frame)
    {
        const Response::OrbitalHessian<double> h(ref, frame, *kernel);
        const size_t n=h.Dimension();
        hmat_t<double> A(n);
        for (size_t j=0;j<n;j++) { vec_t<double> e(n, 0.0); e[j]=1.0; const vec_t<double> c=h.Apply(e, 0.0); for (size_t i=0;i<=j;i++) A(i,j)=c[i]; }
        rvec_t w; rmat_t U;
        blazem::eigen(A, w, U);
        return std::make_pair(w, U);
    };
    const Response::Reservoirs all{.acrossK=true, .acrossSpin=false};
    const Response::Reference ref=Response::MakeReference(wf, OccupationConfig{}, all, own);
    const auto frame=Response::MakeOrbitalFrame(ref, wf, bs->GetOverlap(), own);
    const auto [w, U]=spectrum(ref, frame);
    const Response::Reference stale=Response::MakeReference(wf, OccupationConfig{}, all, std::numeric_limits<double>::quiet_NaN());
    const auto staleFrame=Response::MakeOrbitalFrame(stale, wf, bs->GetOverlap());
    const auto [ws, Us]=spectrum(stale, staleFrame);
    std::cout << std::scientific << std::setprecision(4) << "[own Fock] margin " << own.fdAllBlocks << "  lowest, own energies " << w[0] << " " << w[1] << " " << w[2]
              << "  stored energies " << ws[0] << " " << ws[1] << " " << ws[2] << std::endl;
    EXPECT_GT(own.fdAllBlocks, 0.0);
    EXPECT_LT(std::abs(w[0]), own.fdAllBlocks) << "the zero mode is within the margin of its own state";
    EXPECT_GT(w[2], 1e-5) << "two zero modes, then the soft pair";

    // (2) E along the FIFTH mode (stiff, 0.05 Ha), carried back to the stored orbitals, curves by its own eigenvalue.
    vec_t<double> y(w.size());
    for (size_t i=0;i<y.size();i++) y[i]=U(i,4);
    const vec_t<double> ys=Response::ToStoredOrbitals(ref, own, y);
    auto energyAt=[&](double t)
    {
        auto cd=Response::MakeRotatedDensity(stale, wf, bs->GetOverlap(), ChargeDensity::DensityMaker(ChargeDensity::RhoRoute::Direct), ys, t);
        H.RefreshForDensity(bs, cd.get());
        return H.GetTotalEnergy(cd.get()).GetTotalEnergy();
    };
    const double h=3e-2, curvature=(energyAt(h)+energyAt(-h)-2*energyAt(0.0))/(2*h*h);   // E = E0 + y^T H y t^2
    std::cout << "[own Fock] mode 5: eigenvalue " << w[4] << "  E's curvature along it " << curvature << std::endl;
    EXPECT_NEAR(curvature, w[4], 2e-2*w[4]) << "the vector carried back to the stored orbitals is the same rotation (FD truncation ~h^2)";
}

//=====================================================================================================
//  A CONVERGED STATE MEETS ITS OWN [F,D] GATE (user ruling 2026-12-27, option (b) of doc/Records/ReturnedStateGate.md: "Yes to all three").  A row's
//  [F,D] is read from the Fock its step STARTS with; the state the step makes was returned unread.  Ni HF with the Ladder at the default gate is
//  the worst case measured: the last row read 1.99e-6 and the state it returned had 7.75e-6, 5.6 uHa above the minimum.
//=====================================================================================================
namespace
{
//! Ni HF (triplet, one block per spin) on the Ladder at the default gate, its NMaxIter stated.
std::unique_ptr<MoleculeCalculation> NickelLadder(size_t cap)
{
    Molecule atom; atom.Insert(Site{28, rvec3_t(0,0,0)});
    SCFParams p; p.NMaxIter=cap;
    return MoleculeCalculation::Prepare(MoleculeSetup::Resolve(atom, {.multiplicity=3, .model=Hamiltonian::Model::HF,
                 .accelerator=SCFAccelerators::Type::Ladder, .scf=p, .molecule={.basis="dzvp"}})).TakeValue();
}
//! \brief The stop measure at the state the run RETURNED, by the response's own route (F[D] of the final orbitals, no accelerator): with integer
//! fills \f$\|[F,D]\|_F^2=2\sum|F_{vo}|^2\f$ and one electron per spin orbital, so \f$[F,D]_{occ}=\|[F,D]\|_F/\sqrt{2N}\f$.
double ReturnedFD(MoleculeCalculation& calc, double N)
{
    const auto& wf=ResponseFacadeTests::WF(calc);
    const auto D=wf.MakeChargeDensity();
    return Response::MakeCanonicalOrbitals(wf, ResponseFacadeTests::Ham(calc), ResponseFacadeTests::Basis(calc), D.get()).fdAllBlocks/std::sqrt(2.0*N);
}
} // namespace

TEST(ReturnedStateGate, Ni_HF_Ladder_AConvergedStateMeetsItsOwnGate)
{
    const auto calc=NickelLadder(100);
    const auto r=calc->Converge();
    ASSERT_TRUE(r) << r.Error().details;
    const double gate=SCFParams{}.MinFD.value(), fd=ReturnedFD(*calc, 28.0);
    std::cout << std::scientific << std::setprecision(4) << "[returned state] [F,D] " << fd << "  gate " << gate << "  iterations "
              << r.Value().IterationCount() << std::fixed << std::setprecision(10) << "  E " << r.Value().Energy() << std::endl;
    EXPECT_LT(fd, gate) << "the run says converged: the state it returns must meet the gate";
}

//! The same miss with no iteration left: the run is NOT converged and says why.  The row to stop on is read from the run report's own list of
//! misses, so the case follows the trajectory if it ever moves.
TEST(ReturnedStateGate, Ni_HF_Ladder_AMissOnTheLastIterationIsNotConverged)
{
    auto filed=[](const std::string& id)
    {
        qchem::report::json misses;
        std::function<void(const qchem::report::json&)> find=[&](const qchem::report::json& x)
        {
            if (!x.is_object()) return;
            for (auto it=x.begin(); it!=x.end(); ++it) { if (it.key()=="fdReturnedMisses") misses=it.value(); find(it.value()); }
        };
        for (auto it=qchem::report::GlobalReport().begin(); it!=qchem::report::GlobalReport().end(); ++it)
            if (it.key().starts_with(id)) find(it.value());
        return misses;
    };
    {
        qchem::report::Run run("Ni returned state");
        ASSERT_TRUE(NickelLadder(100)->Converge());
    }
    const auto misses=filed("Ni returned state@");
    ASSERT_FALSE(misses.empty()) << "the case needs a row that meets the gate and makes a state that does not";
    const auto& m=misses.front();
    EXPECT_LT(m.at("fdRow").get<double>(), m.at("gate").get<double>());
    EXPECT_GT(m.at("fdReturned").get<double>(), m.at("gate").get<double>());

    qchem::BoundedSCF bounded("the cap is the subject: the last iteration's row meets the gate and the state it makes does not");
    const auto calc=NickelLadder(m.at("iteration").get<size_t>());
    const auto r=calc->Converge();
    ASSERT_FALSE(r) << "a state that misses its gate is not converged";
    std::cout << r.Error().details << std::endl;
    EXPECT_NE(r.Error().details.find("(missed at the returned state; the last row read"), std::string::npos) << r.Error().details;
    EXPECT_GT(ReturnedFD(*calc, 28.0), SCFParams{}.MinFD.value());
}
