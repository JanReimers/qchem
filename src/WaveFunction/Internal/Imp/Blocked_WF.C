// File: Blocked_WF.H  Wave function as a list of Irrep wave functions.
module;
#include <cassert>
#include "tabulate/table.hpp"
module qchem.WaveFunction.Internal.Blocked_WF;
import std.compat;
import qchem.Diagnostics;                     // the ONE diagnostics registry (D-ENV)
import qchem.WaveFunction.Types;
import qchem.SCFAccelerator;
import qchem.SCFAccelerator.FDFloor;
import qchem.Blocked_CD;
import qchem.ElectronConfiguration;
import qchem.LASolver;
import qchem.Orbitals;          // Orbital (eigen-energy, degeneracy) for the aufbau
import qchem.Parallel;          // OuterFor (the Fock loop over basis blocks, KAxisPlan P2)
import qchem.Timing;      // report::Timed / TimingWindow (the timing ledger)
import qchem.Streamable;
import qchem.WaveFunction.EigenRows;   // the pure row builders behind the level tables (D10)
import qchem.Strings;           // MeasureDisplayWidth -- the level tables' display-width probe
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem::WaveFunction
{

using std::cerr;
using std::endl;
using SCFAccelerators::tSCFIrrepAccelerator;

// MOM (Maximum Overlap Method) occupation tracking is configured per-run from SCFParams (UseMOM/
// MOMStartIter) on the SCFIterator's OccupationPolicy slot, which every fill consults (V1.11 inc 3).  For the
// closed-shell molecular cases the empty-irrep DIIS discriminator already gives clean convergence with no
// occupation flip, so MOM is OFF by default; it is turned on for the periodic NaF Γ map, where a
// giant-response diffuse virtual periodically dives below the Fermi edge and plain aufbau captures it
// (an occupation swap → energy spike, doc/GPWPlan §0b″).  The ACTIVE, tested path is the crystal's
// WITHIN-irrep MOM in tIrrepWF::FillOrbitals; this file's cross-irrep aufbau MOM is the parked molecular one.


template <class T> tBlocked_WF<T>::tBlocked_WF(const tbs_t<T>* bs,const ElectronConfiguration* ec,SpinGroup g,
                                                 SCFAccelerator* acc, const ChargeDensity::DensityMaker& maker,
                                                 const Blocked_LASolver& frames)
    : itsBS(bs)
    , itsMaker(maker)
    , itsEC(ec)
    , itsSpinGroup(g)
    , itsFrames(frames)
    , itsPartition(ec->GetPartition())
    , itsAccelerator(acc)
{
    assert(itsBS);
    assert(itsEC);
    assert(itsAccelerator);
    assert(itsBS->GetNumFunctions()>0);
    // (The old aufbau-vs-globalFermi mutual exclusion is now UNREPRESENTABLE: ranked-vs-prescribed is one
    //  flag on one partition, not two competing modes.)
    assert(!(itsPartition.ranksIntegerFill && !itsPartition.spansSpatial)
           && "a ranked integer fill IS a cross-block aufbau -- it needs a spatial-spanning reservoir");
    assert(!(itsPartition.ranksIntegerFill && itsPartition.spansSpin)
           && "the ranked (aufbau) fill fills each spin channel to its own count -- it cannot pool the channels");
    // The imposed subgroup decides WHICH spin irreps get children -- and that is all it decides.
    for (Spin s:SpinIrreps(itsSpinGroup)) MakeIrrepWFs(s);
};


// ---- Child-slot access (Step 2b; same pattern as tBlocked_CD's 2a) --------------------------------
// Scalar-independent views, single-source generic lambdas over both alternatives:
static iwf_ref_t     RefOf     (const iwf_child_t& c) {return std::visit([](const auto& p){return iwf_ref_t(p.get());}, c);}
static const Irrep&  IrrepOf   (const iwf_ref_t&   w) {return std::visit([](auto p)->const Irrep&{return p->GetIrrep();}, w);}
static Orbitals*     OrbitalsOf(const iwf_ref_t&   w) {return std::visit([](auto p)->Orbitals*   {return p->GetOrbitals();}, w);}
// Same-scalar view for the T-TYPED calls (the Hamiltonian and the OccupationPolicy carry the composite
// FACE's T).  The cross arm is unreachable today (children are built same-T); it becomes reachable -- and
// gets the genuine narrowing -- when Step 2c/3 land.  A throw, not an assert: loud in Release too.
template <class T> static tIrrepWF<T>& SameT(const iwf_child_t& c)
{
    if (auto* p=std::get_if<std::unique_ptr<tIrrepWF<T>>>(&c)) return **p;
    throw std::logic_error("tBlocked_WF: a child block's scalar differs from the composite face -- "
                           "T-typed operations cannot cross scalars until RealComplexPlan Step 2c/3 land");
}
template <class T> static tIrrepWF<T>& SameT(const iwf_ref_t& c)
{
    if (auto* p=std::get_if<tIrrepWF<T>*>(&c)) return **p;
    throw std::logic_error("tBlocked_WF: a child block's scalar differs from the composite face -- "
                           "T-typed operations cannot cross scalars until RealComplexPlan Step 2c/3 land");
}
// The Fock-build dispatch over the child slot (Step 3c-2): a same-scalar child reads its native block from the value; a
// REAL child inside a complex run reads the value's real-block query.  (A complex child inside a real-faced run stays
// impossible.)
template <class T> static void CalcH(const iwf_child_t& w, const qchem::Hamiltonian::tHamiltonianAt<T>& H)
{
    std::visit([&](const auto& p)
    {
        using WT=std::decay_t<decltype(*p)>;
        if constexpr (std::is_same_v<WT,tIrrepWF<T>> || std::is_same_v<T,dcmplx>)
            p->CalculateH(H);
        else
            throw std::logic_error("tBlocked_WF: a complex child inside a real-faced run is impossible");
    }, w);
}

// The REAL child's FILL POLICY (Step 3c-3; simplified by R2.21).  A real TRIM block inside a
// complex-faced run fills under a genuine OccupationPolicy<double> built over the RUN'S OWN
// OccupationState -- so the run keeps ONE entropy ledger, ONE fill clock, ONE arming flag, and the real
// block's MOM reference lands in that same ledger under its own scalar.  Before the R2.21 state split
// this had to be a forwarding VIEW whose reference capture THREW ("run with forceComplex"), because the
// references were typed by the RUN; a mixed run with MOM on therefore failed mid-SCF.  Now there is
// nothing to special-case: the Factory rebuilds the run's OWN policy at the other scalar from the same
// OccupationConfig value, so this is literally the policy its complex siblings use, one scalar over.
// (A held direct-min leg carries a default config -- Integer x Bare -- which is exactly what it decides,
// so its real block holds the stored block too.)
static std::unique_ptr<OccupationPolicy<double>> RealBlockPolicy(OccupationPolicy<dcmplx>& run)
{
    return MakeOccupationPolicy<double>(run.Config(), run.State());
}

// The fill dispatch over the child slot (Step 3c-3, the CalcH pattern): a same-scalar child consults
// the run policy natively; a REAL child inside a complex run fills under RealBlockPolicy (R2.21: a real policy, shared state).  Returns
// BY VALUE (every caller merges into its own ledger anyway).
template <class T> static EnergyLevels FillChild(const iwf_ref_t& w, OccupationPolicy<T>& pol, double ne)
{
    return std::visit([&](auto p) -> EnergyLevels
    {
        using WT=std::decay_t<decltype(*p)>;
        if constexpr (std::is_same_v<WT,tIrrepWF<T>>) return p->FillOrbitals(pol,ne);
        else if constexpr (std::is_same_v<T,dcmplx>)
        {
            auto v=RealBlockPolicy(pol);
            return p->FillOrbitals(*v,ne);
        }
        else
            throw std::logic_error("tBlocked_WF: a complex child inside a real-faced run is impossible");
    }, w);
}
template <class T> static EnergyLevels FillChildAtMu(const iwf_ref_t& w, OccupationPolicy<T>& pol, double mu)
{
    return std::visit([&](auto p) -> EnergyLevels
    {
        using WT=std::decay_t<decltype(*p)>;
        if constexpr (std::is_same_v<WT,tIrrepWF<T>>) return p->FillOrbitalsAtMu(pol,mu);
        else if constexpr (std::is_same_v<T,dcmplx>)
        {
            auto v=RealBlockPolicy(pol);
            return p->FillOrbitalsAtMu(*v,mu);
        }
        else
            throw std::logic_error("tBlocked_WF: a complex child inside a real-faced run is impossible");
    }, w);
}

// The mixed walk (Step 3c-2): the cross-scalar view first (a real TRIM block inside a complex-faced
// set -- non-null only after the 3c-3 factory decision), the same-scalar face otherwise.  A homogeneous
// set takes the second branch for every block, bit-identical to the pre-3c behaviour.
template <class T> void tBlocked_WF<T>::MakeIrrepWFs(Spin s)
{
    itsBS->ForEachBlock([&]<class U>(size_t i, const BasisSet::Orbital_1E_IBS<U>* b)
    {
        this->template MakeOneIrrepWF<U>(b,s);
        itsBlockOf.push_back(i);   // MakeOneIrrepWF appends exactly one child
    });
}

template <class T> template <class U> void tBlocked_WF<T>::MakeOneIrrepWF(const tobs_t<U>* b, Spin s)
{
    {
        // The block's S: a share of the basis's ONE cached S (tBasisSet::GetOverlap, user ruling Q1 2026-12-13), which the block's wave
        // function and every density its orbitals make read.  Its solver is the RUN's, one per spatial block, both spins on it (stage c1).
        const SpatialIrrep g(b->GetSymt());
        const ReadOnly<hmat_t<U>> Sh = itsBS->GetOverlap().template Of<U>()[g];
        const LASolver<U>& las = itsFrames.template Of<U>(g);   // THROWS if the frames hold no such block (another basis's frames)
        if (itsFrames.Spectrum().template Of<U>(g).size()!=b->GetNumFunctions())
            throw std::logic_error("tBlocked_WF: the run's frames for block "+g.Label()+" are "+std::to_string(itsFrames.Spectrum().template Of<U>(g).size())
                                   +" square, the block has "+std::to_string(b->GetNumFunctions())+" functions: frames built on another basis");
        Irrep qns(b->GetIrrep(s));

        tSCFIrrepAccelerator<U>* acc=itsAccelerator->Create(&las,qns,itsEC->PrescribedBlockN(qns));   // §6 typed Create (the block's own count)

        std::unique_ptr<tIrrepWF<U>> wf(new tIrrepWF<U>(b,Sh,las,qns,acc,itsMaker));
        itsQNWFs[qns]=iwf_ref_t(wf.get());
        itsSpinWFs[s].push_back(iwf_ref_t(wf.get()));
        itsIWFs.push_back(iwf_child_t(std::move(wf))); //Do the move last. wf is invalid after the move.
    }
}

template <class T> tBlocked_WF<T>::~tBlocked_WF()
{
    // itsAccelerator is NOT ours: the composition root owns it (R2.22) -- we only borrowed it to Create()
    // one tSCFIrrepAccelerator per irrep at construction.
};

// The per-block Fock loop over the Hamiltonian AT this iteration's density: each block reads its F and feeds its own
// accelerator, touching nothing another block touches.
//
// THREADED OVER BASIS BLOCKS (doc/KAxisPlan.md P2, OOD V1.41 stage 1), and BIT-IDENTICAL to serial: each block writes only
// its own children (F, the accelerator's F' and [F',D']), every term's per-block slot is its own, and a memo hit is
// bit-identical to recomputing (the gather's B_ij(n), the XC field fits), so neither the thread count nor the order moves a
// digit.  Two rules make it safe:
//   * ONE TASK PER BASIS BLOCK, its spin children together: a spin-INDEPENDENT term (Hartree, the statics) keys ONE cache
//     slot per block (CacheSpin), which two children of that block must never fill concurrently.
//   * THE FIRST BLOCK RUNS ALONE, with the inner loops' threads (qchem::OuterFor's one-level rule): it builds the shared,
//     k-independent memos the later blocks only read -- above all the lattice gather's B_ij(n) per field, the expensive
//     half of the integrate-back.  Concurrent blocks would otherwise all miss it at once and each build it on one thread.
//   * THE FIRST ASSEMBLY OF THIS WAVE FUNCTION IS SERIAL.  It fills every block's GEOMETRY-fixed lazies -- the static terms'
//     matrices, the 3-centre tensors, the per-block projectors and Phi tables -- and those are built through the integral
//     cache database (Cache2/3/4), which is NOT thread-safe: its lattice keep-newest eviction frees entries another caller
//     may hold (measured 2026-10-28: concurrent MakeKinetic -> findΩ -> Cache2 segfaulted on every multi-k test at 2
//     threads).  Every later assembly does only density-derived work, which the refresh built or the locked memos serve.
//     ⚠ "LOCKED" IS LOAD-BEARING: an object born AFTER the cold pass is never warmed by it.  The XC sampler's delta fitter
//     is made per field value v, so its per-block integrator maps are first filled HERE, concurrently -- unlocked, bcc Li k8
//     at 8 threads spun 10 h in a corrupted std::map (2026-11-02; DeltaScalarFitter::Integrator now locks).  A per-block
//     lazy cache reachable from this loop takes a qchem::LazyLock; the warm-up is an optimisation, never the guard.
// The outer loop engages only when the remaining blocks are at least as many as the worker threads; otherwise the inner
// loops keep the threads, as before (QCHEM_OPENMP_THREADS; serial by default).
template <class T> void tBlocked_WF<T>::AssembleFock(const qchem::Hamiltonian::tHamiltonianAt<T>& H)
{
    assert(itsBlockOf.size()==itsIWFs.size());
    const size_t nb=itsBS->GetNumIBS();
    if (nb==0) return;
    std::vector<std::vector<size_t>> children(nb);
    for (size_t c=0;c<itsIWFs.size();c++) children[itsBlockOf[c]].push_back(c);
    auto block=[&](size_t b){for (size_t c : children[b]) CalcH<T>(itsIWFs[c],H);};
    if (!itsFockWarm)
    {
        for (size_t b=0;b<nb;b++) block(b);
        itsFockWarm=true;
        return;
    }
    block(0);
    qchem::OuterFor(nb-1, [&](size_t i){block(i+1);});
}

//----------------------------------------------------------------------------
//
//  This function will creat EMPTY orbtials.  One must use the FillOrbitals member function
//  to fill up the orbitals with electrons.
//
// THE THREE BUCKETS HERE ARE THE SCF STEP ITSELF (doc/ParallelAndOraclePlan.md 1.1, 2026-09-06).  The GPW
// side of a run has been bucketed for a year and the linear-algebra side never was, which is why a 12-thread
// MnO run had ~59 s of its 128 s in no bucket at all -- more than every known NON-scaling bucket combined.
// The term/box-walk buckets nest INSIDE the Fock one (report::Timed is exclusive), so "Fock assembly" reads
// as the assembly overhead around them, and "next orbitals" is the eigensolve that nothing was measuring.
template <class T> void tBlocked_WF<T>::DoSCFIteration(tHamiltonian<T>& ham,const ρ* cd)
{
    std::optional<qchem::Hamiltonian::tHamiltonianAt<T>> H;
    {
        // ★ THE EAGER REFRESH PHASE, BEFORE THE BLOCK LOOP (doc/OpenWork.md item KP, 2026-09-07).
        //
        // Every term's expensive density-derived state -- the Hartree V_H field, rho on the XC
        // quadrature's points -- is k-INDEPENDENT: ONE object, correct for every Bloch block below.  It
        // used to be filled LAZILY by whichever block asked first, which makes a read-only shared resource
        // into a WRITE-ON-FIRST-TOUCH and is the single thing standing between this loop and running its
        // blocks concurrently (the k-point/irrep axis: CP2K's PARALLEL_GROUP_SIZE, QE's pools, VASP's
        // KPAR).  Hoisting it here makes the phase structure EXPLICIT instead of implicit in call order --
        // which is the better design whether or not the loop is ever threaded.
        //
        // ⚠ IT IS A PRE-WARM, NOT A REPLACEMENT.  Every memo keeps its own density-serial guard and those
        // guards remain the correctness mechanism; this only means that in the ordinary path nothing is
        // written below.  See tDynamic_HT::RefreshForDensity for why a stronger claim would be false.
        qchem::report::Phase censusPhase("refresh"); qchem::report::Timed timed("scf: eager refresh (density-derived, k-independent)");
        H.emplace(ham.RefreshFor(itsBS, cd));   // THE HAMILTONIAN AT cd (OOD V1.41): the refresh runs here, the blocks below only read
    }
    {
        // itsBS (the whole/composite basis) IS the cross-irrep view a dynamic term may exploit: Iterate<tobs_t>()
        // over it yields every irrep block (doc/ERI4Rework.md §5.4).  Static terms and most dynamic terms ignore it.
        qchem::report::Phase censusPhase("fock"); qchem::report::Timed timed("scf: Fock assembly (its term buckets are children)");
        AssembleFock(*H); //Feed F,D' into all the irrep accelerators.
    }
    {
        // CalculateProjections() has the DIIS side effect (it accumulates the extrapolation history) so it
        // must run every iteration regardless of MOM -- keep the call.  MOM activation is NO LONGER gated on
        // the accelerator engaging (that was the parked molecular heuristic, and NaF's Null accelerator never
        // engages); it is armed by the ranked reservoir fill as soon as a reference occupied subspace exists.
        qchem::report::Timed timed("scf: accelerator projections (DIIS/MOM history)");
        itsAccelerator->CalculateProjections();
    }
    qchem::report::Phase censusPhase("orbitals"); qchem::report::Timed timed("scf: next orbitals (extrapolate + DIAGONALIZE)");
    // THE BLOCKED STEP (lane B stage c2; user rulings Q1-Q5 2026-12-14): every block's accelerator hands over the F' it wants diagonalised
    // (DIIS its extrapolation, Null its F', GDM a seed or forced step), ONE SolveOrtho on the run's frames diagonalises them all --
    // threaded over blocks, each into its own slot, so bit-identical at any thread count -- and each block adopts its own solution.  A
    // block that steps itself (GDM's geodesic) does so after.  Block by block this is exactly NextOrbitals: the children are independent.
    BlockedMatrix Fp;
    std::vector<bool> selfStep(itsIWFs.size(), false);
    for (size_t c=0;c<itsIWFs.size();c++)
        std::visit([&](const auto& p)
        {
            using U=typename std::decay_t<decltype(*p)>::scalar_t;
            if (auto F=p->DiagonalisingFock()) Fp.template Of<U>()[p->GetIrrep()]=std::move(*F);
            else selfStep[c]=true;
        }, itsIWFs[c]);
    const BlockedEigen E=itsFrames.SolveOrtho(Fp);
    // THE DIRECTION PHASE of a step every block takes itself (GDM, a fixed-point step outside the line search): each block built its
    // gradient in DiagonalisingFock above, so the accelerator chooses the directions now, once all exist, as the direct-min loop does
    // (tSCFIterator, before its line search).  A direction may span blocks (GDM's Joint partition), and so does its history: the step
    // then continues it instead of breaking it (OpenWork "GDM direction chosen by data", lane A 2026-12-22).  When any block
    // diagonalises, the others step alone, as before: the diagonalisation breaks a spanning history anyway.  A no-op for DIIS / Null.
    const bool everyBlockStepsItself=std::all_of(selfStep.begin(), selfStep.end(), [](bool b){return b;});
    if (everyBlockStepsItself) itsAccelerator->ComputeDirection();
    for (size_t c=0;c<itsIWFs.size();c++)
        std::visit([&](const auto& p)
        {
            using U=typename std::decay_t<decltype(*p)>::scalar_t;
            if (selfStep[c]) p->SelfStep();
            else             p->TakeDiagonalised(E.template Of<U>(p->GetIrrep()));
        }, itsIWFs[c]);
}

// Iteration-0 seed: build the Fock from \a seed, diagonalize, fill, and hand back the first real density.
template <class T> std::unique_ptr<tDM_CD<T>> tBlocked_WF<T>::Init(tHamiltonian<T>& ham,const ρ* seed,
                                                                    OccupationPolicy<T>& pol, double mergeTol)
{
    DoSCFIteration(ham, seed);
    FillOrbitals(pol, mergeTol);
    return MakeChargeDensity();
}

// Build the Fock and have each irrep accelerator compute its (un-taken) step.  Returns true
// only if every irrep produced a geodesic step; false means at least one wants to diagonalize
// (the seed step) -- the caller should fall back to DoSCFIteration().
// The caller hands in the Hamiltonian AT the orbitals' density, refreshed or read (tSCFWaveFunction::BuildFockAndComputeSteps).
template <class T> bool tBlocked_WF<T>::BuildFockAndComputeSteps(const qchem::Hamiltonian::tHamiltonianAt<T>& H)
{
    {
        qchem::report::Phase censusPhase("fock"); qchem::report::Timed timed("scf: Fock assembly (its term buckets are children)");
        AssembleFock(H);
    }
    qchem::report::Phase censusPhase("orbitals"); qchem::report::Timed timed("scf: direct-min step (gradient + geodesic)");
    bool allStepped=true;
    for (auto& w:itsIWFs) allStepped &= std::visit([](const auto& p){return p->ComputeStep();}, w);
    return allStepped;
}

// The line-search trial's [F,D]: at the Hamiltonian the caller refreshed AT the trial density, read every child's Fock and measure it against the
// child's current D' -- no accelerator is fed, nothing stored (tSCFWaveFunction::FDAt).  The children run in parallel
// like the Fock loop; the reductions run serially in block order (the worst block's MAX, and the stop measure's sum: OpenWork row 386).
template <class T> SCFAccelerators::FDReading tBlocked_WF<T>::FDAt(const qchem::Hamiltonian::tHamiltonianAt<T>& H)
{
    qchem::report::Timed timed("scf: line-search [F,D] trial (every block's Fock)");
    std::vector<double> g(itsIWFs.size(), 0.0);
    qchem::OuterFor(itsIWFs.size(), [&](size_t c)
    {
        g[c]=std::visit([&](const auto& p) -> double
        {
            using WT=std::decay_t<decltype(*p)>;
            if constexpr (std::is_same_v<WT,tIrrepWF<T>> || std::is_same_v<T,dcmplx>)
                return p->GradientNormAt(H);
            else
                throw std::logic_error("tBlocked_WF: a complex child inside a real-faced run is impossible");
        }, itsIWFs[c]);
    });
    SCFAccelerators::FDReading r;
    SCFAccelerators::OccupiedNorm occ;
    for (size_t c=0;c<g.size();c++)
    {
        r.worstBlock=SCFAccelerators::WorstIrrep(r.worstBlock, g[c]);
        occ+=std::visit([&](const auto& p){return SCFAccelerators::BlockShare(p->GetIrrep(), g[c], p->TraceDPrime());}, itsIWFs[c]);
    }
    r.perOccupied=occ.Value();
    return r;
}

// The [F,D] roundoff floor (tSCFWaveFunction::FDFloor): every child's, folded in the stop measure (SCFAccelerators::FoldedFloor, OpenWork
// row 386).  Children in parallel like the Fock loop; the fold runs serially in block order.
template <class T> SCFAccelerators::FDFloor tBlocked_WF<T>::FDFloor(const qchem::Hamiltonian::tHamiltonianAt<T>& H) const
{
    qchem::report::Timed timed("scf: [F,D] roundoff floor (every block's bound)");
    // The terms' roundoff bound, ONE sweep per spin channel the blocks carry (serial: each is a whole-system sweep), then every block.
    std::map<Spin,std::optional<tBlockedMatrix<double>>> termBound;
    for (const auto& w : itsIWFs)
    {
        const Spin s=std::visit([](const auto& p){return p->GetIrrep().ms;}, w);
        if (!termBound.contains(s)) termBound.emplace(s, H.MakeRoundoffBound(s));
    }
    std::vector<SCFAccelerators::FDFloor> f(itsIWFs.size());
    qchem::OuterFor(itsIWFs.size(), [&](size_t c)
    {
        f[c]=std::visit([&](const auto& p) -> SCFAccelerators::FDFloor {return p->FDFloorAt(termBound.at(p->GetIrrep().ms));}, itsIWFs[c]);
    });
    std::vector<SCFAccelerators::FloorBlock> blocks;
    for (size_t c=0;c<f.size();c++)
        blocks.push_back(std::visit([&](const auto& p)
        {
            const Irrep& irr=p->GetIrrep();
            return SCFAccelerators::FloorBlock{f[c], irr.sym->GetWeight(), double(irr.sym->GetDegeneracy()), double(irr.GetDegeneracy()), p->TraceDPrime()};
        }, itsIWFs[c]));
    return SCFAccelerators::FoldedFloor(blocks);
}

// Move every irrep's orbitals to geodesic fraction t (commit=false for a line-search trial)
// and refill, so MakeChargeDensity() reflects the trial/updated orbitals.
template <class T> void tBlocked_WF<T>::MoveOrbitals(OccupationPolicy<T>& pol, double t, bool commit,
                                                      double mergeTol)
{
    // The line search's per-TRIAL cost lands here (commit=false), which is what makes the direct-min
    // route's iteration a different animal from a fixed-point one (doc/Benchmark.md §5f lever C).
    qchem::report::Timed timed("scf: move orbitals (line-search trial or commit)");
    for (auto& w:itsIWFs) std::visit([&](const auto& p){p->MoveOrbitals(t,commit);}, w);
    FillOrbitals(pol,mergeTol);
}

// The composite density's star-average group: the imposition's, when the basis was built under one (null = trivial {E}).
template <class T> std::shared_ptr<const Symmetry::StarGroup> DensityGroup(const tbs_t<T>& bs)
{
    const auto* imp=bs.GetImposition();
    return imp ? imp->DensityGroup() : nullptr;
}

// THE density (V1.37): ONE composite over every child, spin irrep by spin irrep.  IBZ point group
// ctor-injected straight from the basis (null for molecules / unfolded crystals = a trivial no-op).  The
// basis does NOT own the crystal symmetry (the lattice detects it, ResolveImposition decides what is imposed); it
// carries the ops its k fold was built under, so no setter is threaded through the SCF (V-BS-SYMMETRY).  Each block BUILDS its own
// density, typed by ITS scalar; the composite's typed Insert overloads (Step 2a) take either alternative --
// this seam is already mixed-ready -- and the block's full Irrep is the label its channel views filter on.
// The \a s channel's block densities into \a cd.  On a polarized run each block is first PAIR-projected with its
// other-spin twin under the basis's imposition (Symmetry::ProjectSpinPair over the block's Representation; a no-op without a spin-pair group): a flip op
// relates the two channels, so only here -- where both are in hand -- can the full Shubnikov group be imposed.
// The twins are positional: both spin lists are built by one itsBS->Iterate, so block i of ↑ IS block i of ↓.
template <class T> void InsertDensities(qchem::ChargeDensity::tBlocked_CD<T>& cd, Spin s,
                                        const std::map<Spin,std::vector<iwf_ref_t>>& wfs,
                                        SpinGroup group, const tbs_t<T>& bs)
{
    auto i = wfs.find(s);
    assert(i!=wfs.end());
    if (group!=SpinGroup::Polarized)
    {
        for (auto& w:i->second) std::visit([&](auto p){cd.Insert(p->MakeChargeDensity(), p->GetIrrep());}, w);
        return;
    }
    const Spin other = s==Spin::Up ? Spin::Down : Spin::Up;
    auto j = wfs.find(other);
    assert(j!=wfs.end() && j->second.size()==i->second.size());
    for (size_t b=0;b<i->second.size();b++)
        std::visit([&]<class U>(tIrrepWF<U>* p)
        {
            auto* q = std::get<tIrrepWF<U>*>(j->second[b]);    // the twin has the block's scalar: realness is a property of the spatial irrep
            const auto* op = &RequireFace<TOrbitals<U>>(p->GetOrbitals(), "CompositeWF spin-pair projection", "the Up block's orbitals");
            const auto* oq = &RequireFace<TOrbitals<U>>(q->GetOrbitals(), "CompositeWF spin-pair projection", "the Down block's orbitals");
            if (op->GetBasisSet()!=oq->GetBasisSet())
                throw std::logic_error("CompositeWF spin-pair projection: the two spin blocks of one irrep sit on different bases");
            hmat_t<U> D=op->GetDensityMatrix(), Dq=oq->GetDensityMatrix();
            if (const auto* imp=bs.GetImposition()) Symmetry::ProjectSpinPair(*imp, *op->GetBasisSet(), D, Dq);
            cd.Insert(op->MakeChargeDensity(D), p->GetIrrep());
        }, i->second[b]);
}

template <class T> std::unique_ptr<tDM_CD<T>> tBlocked_WF<T>::MakeChargeDensity() const
{
    using qchem::ChargeDensity::tBlocked_CD;
    auto cd = std::make_unique<tBlocked_CD<T>>(DensityGroup(*itsBS));
    for (Spin s:SpinIrreps(itsSpinGroup)) InsertDensities(*cd, s, itsSpinWFs, itsSpinGroup, *itsBS);
    return cd;
}



// One spin irrep's density on its own -- the same shape as one CHANNEL of the whole-system composite.
template <class T> std::unique_ptr<tDM_CD<T>> tBlocked_WF<T>::MakeChargeDensity(Spin s) const
{
    using qchem::ChargeDensity::tBlocked_CD;
    auto i = itsSpinWFs.find(s);
    if (i==itsSpinWFs.end())
        throw std::logic_error("tBlocked_WF::MakeChargeDensity(Spin): this wave function was built under the "
                               "other imposed spin subgroup and has no such spin irrep");
    auto cd = std::make_unique<tBlocked_CD<T>>(DensityGroup(*itsBS));
    InsertDensities(*cd, s, itsSpinWFs, itsSpinGroup, *itsBS);
    return cd;
}

template <class T> std::unique_ptr<typename tBlocked_WF<T>::sf_t> tBlocked_WF<T>::GetSpinDensity() const
{
    if (itsSpinGroup!=SpinGroup::Polarized)
        throw std::logic_error("tBlocked_WF::GetSpinDensity: m(r) is identically zero under imposed SU(2) "
                               "(an unpolarized run) -- ask GetSpinGroup() before asking for it");
    return std::make_unique<qchem::ChargeDensity::tSpinDensity<T>>(MakeChargeDensity(Spin::Up),MakeChargeDensity(Spin::Down));
}

template <class T> EnergyLevels tBlocked_WF<T>::GetEnergyLevels (Spin s) const
{
    auto i = itsSpin_ELevels.find(s);
    assert(i!=itsSpin_ELevels.end());
    return i->second;
}

template <class T> const Orbitals* tBlocked_WF<T>::GetOrbitals(const Irrep& qns) const
{
    return const_cast<tBlocked_WF*>(this)->GetOrbitals(qns);
}
template <class T> Orbitals* tBlocked_WF<T>::GetOrbitals(const Irrep& qns)
{
    auto i=itsQNWFs.find(qns);
    if (i==itsQNWFs.end())
    {
        cerr << "Blocked_WF::GetOrbitals cannot find orbital: " << qns << endl;
        cerr << "  Known orbitals are:" << endl;
        for (auto i:itsQNWFs ) cerr << "    " << i.first << endl;
        assert(false);
    }
    // assert(i!=itsQNWFs.end());
    return OrbitalsOf(i->second);

}

template <class T> std::vector<OrbitalBlock> tBlocked_WF<T>::OrbitalBlocks() const
{
    std::vector<OrbitalBlock> out;
    out.reserve(itsQNWFs.size());
    for (const auto& [irr, w] : itsQNWFs) out.push_back({irr, *OrbitalsOf(w)});
    return out;
}

template <class T> void tBlocked_WF<T>::SaveBlock(const Irrep& irrep, StateSink& block) const
{
    const auto i=itsQNWFs.find(irrep);
    if (i==itsQNWFs.end()) throw std::logic_error("tBlocked_WF::SaveBlock: this wave function holds no block "+irrep.Label());
    OrbitalsOf(i->second)->Save(block);
}

template <class T> BlockedMatrix tBlocked_WF<T>::MakeEnergyWeightedDensity() const
{
    BlockedMatrix W;
    for (const auto& w : std::views::values(itsQNWFs))
        std::visit([&]<class U>(const tIrrepWF<U>* p){ W.template Of<U>()[p->GetIrrep()]=p->MakeEnergyWeightedDensity(); }, w);
    return W;
}

// The basis usage of this fill (the face's note says what and why).  Per block P_i = (DS)_ii; a crystal's k-blocks fold into ONE
// array per spin, Sum_k w_k P_k,i (a wedge block's D already carries its star), so the GUI's heat map has one row per spin the size of the cell's basis whatever the mesh
// (the spec: nothing per k).  The fold is keyed by (spin, block size): every k-block of one run holds the Bloch sums of the same
// atomic functions, so a size mismatch would be a second basis on the mesh, kept apart rather than added.  Was AnnounceBasisUsage,
// an EmitAt on every fill (line-search trials included); the SCF loop now asks once per iteration row (CleanCode D-EMITAT-LOOP).
// The labels of the blocks MakeBasisUsage reports, keyed by the SPATIAL label: the spin channels of one block share its functions, and a
// crystal's k-blocks share the cell's (each Bloch block is the Bloch sum of the same molecular functions, in the same order), so a k-sum
// is labelled once as "Σk".  A block that does not name its functions is filed with no labels (the report writes "none").
template <class T> BasisLabels tBlocked_WF<T>::MakeBasisLabels() const
{
    BasisLabels labels;
    std::set<std::string> seen;
    for (const auto& w : itsIWFs)
    {
        const Irrep& irr=IrrepOf(RefOf(w));
        std::ostringstream sp; sp << *irr.sym;
        const std::string key = irr.sym->MergeAcrossIrreps() ? std::string("Σk") : sp.str();
        if (!seen.insert(key).second) continue;
        labels.push_back({key, std::visit([](const auto& p){return p->MakeFunctionLabels();}, w)});
    }
    return labels;
}

template <class T> BasisUsage tBlocked_WF<T>::MakeBasisUsage() const
{
    BasisUsage usage;
    std::map<std::pair<Spin,size_t>,size_t> kSum;   // (spin, block size) -> its summed block in usage
    for (const auto& w : itsIWFs)
    {
        const rvec_t P = std::visit([](const auto& p){return p->GetBasisPopulations();}, w);
        const Irrep& irr=IrrepOf(RefOf(w));
        const std::string label=irr.Label();         // "s"/"p"/... (+ spin arrow when polarized): the REPORT form, never the console's padding
        if (!irr.sym->MergeAcrossIrreps()) { usage.push_back({label, P}); continue; }
        std::ostringstream sp; sp << *irr.sym;       // the spatial part alone: what follows it in the label is the spin
        const auto key=std::make_pair(irr.ms, P.size());
        auto at=kSum.find(key);
        if (at==kSum.end())
        {
            at=kSum.emplace(key, usage.size()).first;
            usage.push_back({"Σk"+label.substr(sp.str().size()), rvec_t(P.size(), 0.0)});
        }
        const double wk=irr.sym->GetWeight();   // the uniform 1/N_mesh: a wedge block's occupations already carry its star (BlochQN)
        rvec_t& sum=usage[at->second].pop;
        for (size_t i=0;i<P.size();++i) sum[i]+=wk*P[i];
    }
    return usage;
}



// (SetMOM/SetSmearing/GetEntropyTerm/AdoptMOMReference/ReleaseMOMReference bodies are GONE -- the
// SCFIterator's OccupationPolicy slot owns that configuration and state, V1.11 inc 3.  The iterator's
// AdoptMOMReference walks this WF's OrbitalBlocks() against the source's GetOrbitals(irrep), feeding the policy.)

void RequireReservoirCharge(double n, double N, const std::string& where)
{
    if (std::fabs(n-N)<=1e-10*std::max(N,1.0)) return;   // a NaN n falls through to the throw
    std::ostringstream os; os<<std::setprecision(12)<<"Σ w·n = "<<n<<" against N = "<<N<<" ("<<where<<")";
    throw std::logic_error("SCF R2.4: an occupation reservoir lost or gained charge -- "+os.str()+".  doc/SCFRobustnessPlan.md R2.4");
}

// ONE loop over the RESERVOIR PARTITION (V1.11 increment 2, SCFStrategyPlan §5b): group the blocks by the
// EC's partition, then fill each reservoir by the rule it supports.  This replaced a three-way decision
// tree over three mode bools + two hand-rolled strategy methods.  The partition DEGRADES to per-block
// singletons in two cases:
//  * a policy that HOLDS the stored blocks (the direct minimiser's HeldOccupationPolicy): any cross-block
//    re-decision -- ranked aufbau or a shared μ -- is exactly what a held fill exists to prevent;
//  * a μ-pooling (non-ranked) reservoir at kT=0.  At kT=0 the Fermi count is a STAIRCASE in μ: the
//    requested N generally falls between two steps, and the bisector then returns a μ whose count is
//    simply wrong -- silently, because the guarding assert inside is compiled out in Release.  Measured
//    2026-08-10: the SEED fill of every global-μ metal ran this way and lost charge (Al: Σw·n = 2.25
//    against Ntot=3; a shared-spin Mn sextet: 6 electrons in ↑, 0 in ↓, against Ntot=7 -- and the mixers
//    were then seeded with those).  The seed fill hits it because the occupation RULE is configured in
//    Iterate (SetSmearing) while the seed fill runs in the CONSTRUCTOR -- the two-phase hazard V1.11
//    increment 3 closes (the policy will exist before the WF does).  Filling the prescribed per-block
//    counts is also what a seed SHOULD do: there is no self-consistent spectrum yet to redistribute over.
template <class T> void tBlocked_WF<T>::FillOrbitals(OccupationPolicy<T>& pol, double mergeTol)
{
    qchem::report::Timed timed("scf: fill orbitals (occupations + smearing)");
    itsELevels.clear();
    itsSpin_ELevels.clear();
    pol.BeginFill();                      // reset the run's per-fill aggregates (the -TS accumulator)
    const ReservoirPartition p=itsPartition;
    const bool degrade = pol.HoldsStoredBlocks() || (!p.ranksIntegerFill && pol.SmearingkT()<=0.0);
    // Reservoir key: the spatial symmetry's SequenceIndex (0 when the spatial blocks pool) + the spin
    // (0 when the channels pool).  Not an Irrep, and not the sym POINTER: Irrep's ordering dereferences
    // sym, so the "no spatial identity" half of this key has no Irrep spelling.
    std::map<std::pair<size_t,int>,std::vector<iwf_ref_t>> reservoirs;
    for (auto& w : itsIWFs)
    {
        const iwf_ref_t r=RefOf(w);
        const Irrep& irr=IrrepOf(r);
        reservoirs[{ (p.spansSpatial && !degrade) ? 0 : irr.sym->SequenceIndex(),
                     (p.spansSpin    && !degrade) ? 0 : (int)irr.ms+1 }].push_back(r);
    }
    // Snapshot MOM state ONCE at entry: a ranked reservoir activating it below (after its reference
    // capture) must not leak into this same call's LATER reservoirs (each channel's reference is only
    // captured at its own end).
    const bool useMOM = pol.CrossIrrepMOMArmed();
    for (auto& [key,wfs] : reservoirs)
    {
        assert(!wfs.empty());
        if      (!degrade && p.ranksIntegerFill)                    FillReservoirRanked(pol, wfs, mergeTol, useMOM);
        else if (!degrade && (p.spansSpatial || p.spansSpin))       FillReservoirAtSharedMu(pol, wfs, mergeTol);
        else
            for (auto w : wfs)   // per-block prescribed count: atoms; μ-partitions at kT=0.  A HELD fill: the block's OWN count
            {
                // A held fill re-applies what the last (non-held) fill LEFT in this block (itsLastBlockN, recorded below).  NOT the
                // prescribed count: on a molecule that is the RESERVOIR's (the aufbau floats electrons across irreps), so every block
                // was refilled with the whole molecule's electrons -- CH4 C2v HF's first GDM trial read +55.8 Ha.  (Unreached until GDM
                // could engage on a multi-irrep molecule, OpenWork 2026-11-03; atoms and k-blocks hold their prescribed counts, so for
                // them the two agree.)
                double ne=(double)itsEC->PrescribedBlockN(IrrepOf(w));
                if (pol.HoldsStoredBlocks())
                {
                    auto i=itsLastBlockN.find(IrrepOf(w));
                    if (i==itsLastBlockN.end())
                        throw std::logic_error("Blocked_WF: a HELD fill before any fill -- the direct minimiser holds the occupations a previous fill left");
                    ne=i->second;
                }
                EnergyLevels els=FillChild<T>(w, pol, ne);
                itsELevels.merge(els,mergeTol);
                itsSpin_ELevels[IrrepOf(w).ms].merge(els,mergeTol);
            }
    }
    // Molecular CROSS-irrep MOM (the ranked fill's) is the PARKED path: no molecular test enables MOM, and
    // it has NOT been re-validated against the new delayed reference capture (tIrrepWF captures at
    // MOMStartIter, so useMOM would score against empty references for the first few fills).  The ACTIVE,
    // tested path is the crystal's WITHIN-irrep MOM in tIrrepWF::FillOrbitals.  Kept for the hard cases.
    // R2.4 (doc/SCFRobustnessPlan.md P2): every reservoir holds its electrons.  Σ_blocks w·Σ_orbitals n against the count
    // the reservoir was filled to -- the 2026-08-10 seed fill lost charge silently (Al Σw·n = 2.25 vs 3) because the only
    // guard was an assert compiled out in Release.  Same weights and counts as the fills above (per-block prescribed counts
    // when degraded; else each spin channel's GetN once, k-weights when the spatial blocks pool).  A HELD fill is skipped: it
    // re-applies the occupations the stage before it filled (and checked), which need not be the per-block prescribed counts.
    if (!pol.HoldsStoredBlocks())
    for (const auto& [key,wfs] : reservoirs)
    {
        double n=0.0, N=0.0;
        std::set<Spin> counted;
        for (auto w : wfs)
        {
            const double wk=(itsPartition.spansSpatial && !degrade) ? IrrepOf(w).sym->GetWeight() : 1.0;
            double nb=0.0; for (auto o : OrbitalsOf(w)->Iterate()) nb+=o->GetOccupation();
            n+=wk*nb;
            if (degrade) N+=(double)itsEC->PrescribedBlockN(IrrepOf(w));
            else if (counted.insert(IrrepOf(w).ms).second) N+=(double)itsEC->GetN(IrrepOf(w));
        }
        std::ostringstream where; where<<"block "<<IrrepOf(wfs.front())<<", "<<wfs.size()<<" block(s) in the reservoir";
        RequireReservoirCharge(n, N, where.str());
    }
    if (!pol.HoldsStoredBlocks())   // what a held fill will re-apply (see above): each block's count as THIS fill left it
        for (auto& w : itsIWFs)
        {
            const iwf_ref_t r=RefOf(w);
            double nb=0.0; for (auto o : OrbitalsOf(r)->Iterate()) nb+=o->GetOccupation();
            itsLastBlockN[IrrepOf(r)]=nb;
        }
    if (!degrade && p.ranksIntegerFill) pol.ArmCrossIrrepMOM();   // no-op unless the run enables MOM
}

// RANKED integer fill of one reservoir -- the molecular aufbau, one spin channel (a ranked reservoir never
// pools spins; asserted at construction).  Pick which orbitals across the reservoir's blocks are occupied,
// then fill each block with its resulting electron count.  The point-group irrep an occupied MO lands in
// is an OUTPUT of the SCF (unlike an atom's fixed l-occupation).  Two selection rules:
//   * plain aufbau (default): occupy the globally-lowest eigenvalues;
//   * MOM (once armed): occupy the orbitals with the largest overlap onto the previous iteration's
//     occupied subspace, so a near-degenerate cross-irrep pair on the (non-physical) extrapolated Fock
//     cannot flip the configuration.
// Either way the per-irrep references are re-captured at the end for the next iteration's MOM.
template <class T> void tBlocked_WF<T>::FillReservoirRanked(OccupationPolicy<T>& pol,
                                                             const std::vector<iwf_ref_t>& wfs, double mergeTol,
                                                             bool useMOM)
{
    assert(!wfs.empty());
    const Spin s = IrrepOf(wfs.front()).ms;
    double Nc = (double)itsEC->GetN(IrrepOf(wfs.front()));   // total electrons in this spin channel

    std::map<Irrep,rvec_t> mom;                              // per-irrep MOM scores (empty if no ref), keyed by irrep
    if (useMOM) for (auto w : wfs)
    {
        // Cross-cast the base Orbitals to the policy's OrbitalView (abstract->abstract, the sanctioned
        // direction; TOrbitals implements the view).  T-typed (the policy carries the face's T) -> SameT.
        auto* v=&RequireFace<qchem::OrbitalView<T>>(SameT<T>(w).GetOrbitals(), "ranked reservoir fill", "a block's orbitals");
        mom[IrrepOf(w)]=pol.Scores(IrrepOf(w),*v);
    }

    // Every orbital across the channel, and who owns it.  The kT = 0 kernel then decides each one's occupation: whole
    // levels in turn and a partly filled DEGENERATE level shared equally (D-DEGEN-FILL 2026-11-08) -- across blocks too,
    // since a level the point group splits over several irreps is still one level (a p NLManifold over D2h's three).
    size_t ntot=0;
    for (auto w : wfs) ntot += OrbitalsOf(w)->GetNumOrbitals();
    std::vector<iwf_ref_t> owner; owner.reserve(ntot);
    // The rank K: MOM's scores; or, for an orbital-by-orbital aufbau (no level width), -energy -- the orbitals arrive irrep by
    // irrep, and the kernel keeps a rankless caller's STORED order (2026-11-08: water C2v HF filled 5A1 over 1B1 without it).
    // A shared fill passes no rank: the kernel groups by energy itself.
    const bool aufbauRank = !useMOM && pol.LevelWidth()<=0.0;
    rvec_t E(ntot), G(ntot), K((useMOM || aufbauRank) ? ntot : 0);
    size_t at=0;
    for (auto w : wfs)
    {
        size_t idx=0;
        const rvec_t& sc = mom[IrrepOf(w)];               // empty unless MOM active & referenced
        for (auto o : OrbitalsOf(w)->Iterate())
        {
            owner.push_back(w);
            E[at]=o->GetEigenEnergy();
            G[at]=(double)o->GetDegeneracy();
            if (useMOM) K[at]=idx<sc.size() ? sc[idx] : 0.0;   // MOM: higher overlap first (unreferenced = 0)
            else if (aufbauRank) K[at]=-E[at];                 // aufbau: lower eigenvalue first
            ++idx; ++at;
        }
    }
    const rvec_t occ=qchem::Orbitals::ShareDegenerateLevels(E, G, K, Nc, pol.LevelWidth());

    std::map<Irrep,double>& ne = itsAufbauNe[s];
    for (auto w : wfs) ne[IrrepOf(w)]=0.0;
    assert(ne.size()==wfs.size() && "aufbau key collision: irreps must be unique within a spin channel");
    for (size_t i=0;i<occ.size();++i) ne[IrrepOf(owner[i])] += occ[i];

    for (auto w : wfs)                                        // occupy + collect energy levels
    {
        EnergyLevels els = SameT<T>(w).FillOrbitals(pol, ne[IrrepOf(w)]);
        itsELevels.merge(els, mergeTol);
        itsSpin_ELevels[s].merge(els, mergeTol);
    }
    // (The per-irrep MOM reference is captured inside tIrrepWF::FillOrbitals above, so no capture here.)
}

// SMEARED fill of one reservoir: ONE chemical potential over the blocks that share the electron reservoir.
//
// A μ is a property of a reservoir, not of a spin channel, and two things can widen the reservoir:
//   * spansSpatial (doc/GPWPlan1.md item 3) -- the Bloch k-blocks share it, so charge sloshes between
//     k-points (a partially-filled band, which per-block fixed occupation cannot represent);
//   * spansSpin -- the two SPIN channels share it, so the MOMENT is an output rather than a constraint.
//     Without it the fill conserves nUp and nDown separately, which means μ↑ ≠ μ↓ and an occupation is
//     monotone in ε only WITHIN a channel: MnO run 29 ended with a ↓ level 27 mHa BELOW an ↑ level and
//     LESS occupied (f↓=0.51 at ε=0.2644 against f↑=0.52 at ε=0.2914).  Nothing is wrong with the
//     arithmetic -- Δμ=27 mHa is simply an unrelieved driving force to move charge ↓→↑ that the constraint
//     holds open, so the converged state is not the free minimum (user, 2026-08-10; §7 step 7).
//
// The BZ weight rides in the level capacity g ONLY when the reservoir actually spans the mesh, because
// that is exactly when GetN is a whole-mesh total rather than a per-block count.  The SAME unweighted
// qchem::Orbitals::FermiLevel bisector serves every case, and one block with w=1 reduces to the per-block
// Fermi exactly.
template <class T> void tBlocked_WF<T>::FillReservoirAtSharedMu(OccupationPolicy<T>& pol,
                                                                 const std::vector<iwf_ref_t>& wfs, double mergeTol)
{
    const double kT=pol.SmearingkT();
    assert(kT>0.0 && "a shared-μ fill needs SmearingkT>0: integer fills have nothing to relax with");
    assert(!wfs.empty());
    const bool trace=qchem::Diagnostics::Enabled("metal_trace");
    // The reservoir's electron count: each spin CHANNEL present contributes its count once.  (With a
    // shared k-mesh GetN is already the whole-mesh total, so summing per block would over-count by n_k.)
    double Ntot=0.0;
    std::set<Spin> counted;
    for (auto w : wfs) if (counted.insert(IrrepOf(w).ms).second) Ntot+=(double)itsEC->GetN(IrrepOf(w));

    // Aggregate the reservoir's levels: bare energy ε and capacity g (BZ-weighted only across the mesh).
    size_t ntot=0;
    for (auto w : wfs) ntot += OrbitalsOf(w)->GetNumOrbitals();
    rvec_t e(ntot), g(ntot);
    size_t idx=0;
    for (auto w : wfs)
    {
        const double wk=itsPartition.spansSpatial ? IrrepOf(w).sym->GetWeight() : 1.0;  // the weight D carries too
        for (auto o : OrbitalsOf(w)->Iterate())
        {
            e[idx]=o->GetEigenEnergy();
            g[idx]=wk*(double)o->GetDegeneracy();
            ++idx;
        }
    }
    const double mu=qchem::Orbitals::FermiLevel(e,g,Ntot,pol.SmearingFunction());   // ONE μ for this reservoir

    // Instrument GPW_METALTRACE (cf. GPW_GDMTRACE): μ and the per-block electron count, so the charge
    // sloshing is visible -- between k-points, and between SPIN CHANNELS.  Off by default.
    if (trace) std::cout<<"[metal] μ="<<mu<<" kT="<<kT<<" Ntot="<<Ntot<<"  per-block n:\n";
    double wsum=0.0;
    for (auto w : wfs)                                               // set every block at the shared μ
    {
        EnergyLevels els=FillChildAtMu<T>(w, pol, mu);
        if (trace)
        {
            double nk=0.0; for (auto o:OrbitalsOf(w)->Iterate()) nk+=o->GetOccupation();
            const double wk=itsPartition.spansSpatial ? IrrepOf(w).sym->GetWeight() : 1.0;
            wsum+=wk*nk;
            std::cout<<"[metal]   block="<<IrrepOf(w)<<" w="<<wk<<" n="<<nk<<" (w·n="<<wk*nk<<")";
            size_t i=0;   // the block's lowest levels: μ measured from the band bottom is the code-vs-code comparison (absolute μ carries the G=0 convention)
            for (auto o:OrbitalsOf(w)->Iterate()) { if (i++>=3) break; std::cout<<" e"<<i-1<<"="<<o->GetEigenEnergy(); }
            std::cout<<"\n";
        }
        itsELevels.merge(els,mergeTol);
        itsSpin_ELevels[IrrepOf(w).ms].merge(els,mergeTol);
    }
    if (trace) std::cout<<"[metal] Σ w·n = "<<wsum<<"\n";
}

//---------------------------------------------------------------------------------------
//
//  The level tables -- the ONE place the imposed spin subgroup changes what a reader sees.
//
using namespace tabulate;

namespace
{
//! The level tables' row colour per l (s plain, p cyan, d magenta, f red; higher l plain).  Display only; it lived in qcCommon's
//! qchem.Strings as \c l_colors and moved here, its one library client, with the other labels' move (qcCommon review 2026-12-22).
Color LevelColour(size_t l)
{
    static constexpr Color kByL[]={Color::none,Color::cyan,Color::magenta,Color::red};
    return l<std::size(kByL) ? kByL[l] : Color::none;
}
}

template <class T> void tBlocked_WF<T>::DisplayEigen() const
{
    if (itsSpinGroup==SpinGroup::Polarized) DisplayEigenPolarized();
    else                                    DisplayEigenUnPolarized();
}

template <class T> void tBlocked_WF<T>::DisplayEigenPolarized() const
{
    Table eigen_table;
    eigen_table.add_row({"Occ/Degen ↑","ϵ↑ (au)","n,Symmetry","Occ/Degen ↓","ϵ↓ (au)","ϵ↑-ϵ↓ (au)"});
    // The ROWS are built by a pure function (EigenRows.C, D10) so every past table bug is a unit test; this only draws.
    for (const auto& r : PolarizedEigenRows(this->GetEnergyLevels(Spin::Up), this->GetEnergyLevels(Spin::Down)))
    {
        RowStream rs;
        rs << r.occUp << r.eUp << r.label << r.occDn << r.eDn << r.dE;
        eigen_table.add_row(rs);
        size_t n=eigen_table.size()-1;
        eigen_table[n].format().font_color(LevelColour(r.l));
        if (r.dnDim)
            for (size_t i:{3,4,5})
            {
                eigen_table[n][i].format().font_style({FontStyle::dark});
                if (n>1) eigen_table[n][i].format().hide_border_top();
            }
    }
    // Final table formating.
    size_t N=eigen_table.size();
    for (size_t i=1;i<N-1;i++) eigen_table[i].format().hide_border_bottom();
    for (size_t i=2;i<N;i++) eigen_table[i].format().hide_border_top();
    for (size_t i:{1,4,5}) eigen_table.column(i).format().font_align(FontAlign::right);
    for (size_t i:{0,2,3}) eigen_table.column(i).format().font_align(FontAlign::center);
    MeasureDisplayWidth(eigen_table);   // qchem.Strings: display width under a stated locale, probed only on the UTF-8 cells
    std::cout << eigen_table << std::endl;
}

template <class T> void tBlocked_WF<T>::DisplayEigenUnPolarized() const
{
    Table eigen_table;
    eigen_table.add_row({"Occ/Degen","ϵ (au)","Symmetry"});
    for (const auto& r : UnpolarizedEigenRows(this->GetEnergyLevels()))
    {
        RowStream rs;
        rs << r.occ << r.e;
        rs << r.label;
        eigen_table.add_row(rs);
        size_t n=eigen_table.size()-1;
        eigen_table[n].format().font_color(LevelColour(r.l));
    }
    // Final table formatting.
    size_t N=eigen_table.size();
    for (size_t i=1;i<N-1;i++) eigen_table[i].format().hide_border_bottom();
    for (size_t i=2;i<N;i++) eigen_table[i].format().hide_border_top();
    for (size_t i:{1}) eigen_table.column(i).format().font_align(FontAlign::right);
    for (size_t i:{0,2}) eigen_table.column(i).format().font_align(FontAlign::center);
    MeasureDisplayWidth(eigen_table);   // qchem.Strings: display width under a stated locale, probed only on the UTF-8 cells
    std::cout << eigen_table << std::endl;
}

template class tBlocked_WF<double>;
template class tBlocked_WF<dcmplx>;

} //namespace
