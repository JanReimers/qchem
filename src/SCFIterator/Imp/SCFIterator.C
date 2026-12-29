// File: SCFIterator/Imp/SCFIterator.C  Partial common implementation for an object that manages SCF convergence.
module;
#include <cassert>

module qchem.SCFIterator;
import std.compat;
import qchem.NanMax;   // NanMin: the GDM line search keeps a NaN trial, std::min dropped it (D-NAN-SWALLOW-PROD)
import qchem.SCFIterator.Internal.Occupations;   // OccupiedConfiguration, AnElectronMoved -- the cfg '*'
import qchem.Diagnostics;                     // the ONE diagnostics registry (D-ENV)
import qchem.SCFParams;
import qchem.SCFAccelerator;

import qchem.WaveFunction;
import qchem.WaveFunction.Factory;
import qchem.Orbitals;            // TOrbitals<U>: AdoptConvergedOrbitals installs a saved state's orbitals

import qchem.Hamiltonian;
import qchem.Reporting;             // report::Timed -- the SCF loop's own buckets (ParallelAndOraclePlan 1.1)
import qchem.Timing;      // the timing ledger
import qchem.FormatGuard;   // FormatGuard
import qchem.SCFCap;                // ReportSCFCapHit: an SCF that ends at its cap (the test mains fail on it)
import qchem.Energy;
import qchem.ChargeDensity;
import qchem.ChargeDensity.Seed;   // SeedStrategy / MakeSeedDensity
// The Kerker/Pulay G-space machinery (FourierDensity, FourierMixCD, Orbital_DFT_IBS<dcmplx>, ReciprocalLattice)
// is entirely the periodic mixer factory's business -- the iterator only holds a tDensityMixer, so
// those imports are gone.  What survives is one periodicity QUESTION for the cell snapshot handed to
// that factory (CleanupCandidates V1.10b retires even that, by building the mixer above the iterator).

import qchem.ElectronConfiguration;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

using std::cout;
using std::endl;
using std::setw;
using std::setprecision;
using std::ios;


namespace qchem::SCFIterator
{
namespace
{
//! An error/epsilon column's title (\c TraceColumns::errors).
const char* ErrorTitle(ErrorSource s)
{
    switch (s)
    {
        case ErrorSource::XCMesh:      return "XC∫ρ/ε";
        case ErrorSource::HartreeMesh: return "J∫ρ/ε";
        case ErrorSource::DensityBall: return "ball/ε";
        case ErrorSource::HartreeLMax: return "lMax/ε";
        case ErrorSource::CoulombFit:  return "fit/ε";
    }
    throw std::logic_error("SCF trace: an ErrorSource with no column title");
}
//! The title without its "/ε": which approximation, in the console's one cell.
std::string ErrorName(ErrorSource s)
{
    const std::string t=ErrorTitle(s);
    return t.substr(0, t.find("/ε"));
}
//! The largest of a row's error/epsilon ratios and whose it is; nothing when no term made an estimate.
std::optional<std::pair<ErrorSource,double>> WorstError(const TraceColumns::ErrorColumns& e, const EnergyBreakdown& eb)
{
    std::optional<std::pair<ErrorSource,double>> worst;
    for (ErrorSource s : e.sources)
        if (const auto Ha=eb.ErrorEstimate(s); Ha && (!worst || std::isnan(*Ha) || *Ha/e.target>worst->second)) worst.emplace(s, *Ha/e.target);
    return worst;
}
//! The run report's array of every iteration's ratios (a deck run copies it to a file as it grows, report::TableFile).
constexpr char kErrorRows[]="errorOverEpsTrace";
void FileErrorRow(const TraceColumns::ErrorColumns& e, const EnergyBreakdown& eb, size_t iteration)
{
    if (e.target<=0.0 || e.sources.empty()) return;
    const qchem::report::Row row(kErrorRows);
    qchem::report::Set("iteration", iteration);
    const auto w=WorstError(e, eb);
    qchem::report::Set("worst", w ? qchem::report::json(ErrorName(w->first)) : qchem::report::json());
    for (ErrorSource s : e.sources)
    {
        const auto Ha=eb.ErrorEstimate(s);
        qchem::report::Set(ErrorTitle(s), Ha ? qchem::report::json(*Ha/e.target) : qchem::report::json());
    }
}
} //anonymous namespace


namespace
{
//! Stamp the fill's Mermin -TS into \a eb, WITH the occupation rule's sigma->0 weight when the fill was smeared (an integer or held fill
//! has none: then A is E).  One helper for the three places the iterator stamps an energy, so none can forget the weight.
template <class P> void StampEntropy(EnergyBreakdown& eb, const P& pol)
{
    if (const auto est=pol.SigmaToZero()) eb.AddEntropy(pol.EntropyTerm(), est->weight, est->formula);
    else                                  eb.Add("MinusTS", pol.EntropyTerm(), EnergyRole::Entropy, 0.0);
}
} // namespace

//! THE ROUNDOFF OF A WITHIN-BLOCK UNITARY ON D, relative to ‖D‖_F (DirectMinStep's carried E(t=0)).  D = C_occ C_occ† after C_occ → C_occ R
//! (R unitary, the pseudo-canonical rotation) is the same D in exact arithmetic; in floating point each element picks up O(n ε) from the
//! two products, which over the matrix is a few ε‖D‖_F (MEASURED Si k222: ~1e-15 relative, ≈ 5 ε).  1e4 ε (2.2e-12) leaves a margin of
//! ~400 for larger blocks (the error grows like √n ε) and stays ~10 orders below a re-pick, whose ‖ΔD‖_F/‖D‖_F ≥ 1/√N_occ.
constexpr double kSameDensityRoundoff = 1e4*std::numeric_limits<double>::epsilon();

// Frontier spectrum of the current orbitals.  The energy levels are energy-ordered (multimap key), so
// ε_HOMO is the highest-energy level still carrying occupation and ε_LUMO the LOWEST empty level -- over
// ALL unoccupied levels, NOT just those above ε_HOMO (doc/GPWPlan 0h: the old above-the-HOMO-index scan
// printed gap=0.67 while a −0.36 Ha virtual sat BELOW the occupied set -- it MASKED the hole that is the
// whole diagnostic).  A NON-AUFBAU configuration (ε_LUMO < ε_HOMO) is flagged as \c hole and the gap goes
// honestly negative.  \c metallic flags a partially-occupied frontier level (occ not near its full degeneracy) --
// a genuine (near-)degenerate crossing where "the gap" is ill-defined; itself the finding for NaF at Γ.
struct GapInfo { double eHomo=0, eLumo=0, gap=0; bool haveHomo=false, haveLumo=false, metallic=false, hole=false; };

template <class T> static GapInfo HomoLumo(const qchem::WaveFunction::tWaveFunction<T>* wf)
{
    const double occTol=1e-6, holeTol=1e-6;
    GapInfo g;
    auto els=wf->GetEnergyLevels();
    // First pass: ε_HOMO = last (highest) level with occ>occTol; note any partial occupation on it.
    for (auto it=els.begin(); it!=els.end(); ++it)
    {
        const auto& lvl=it->second;
        if (lvl.occ>occTol) { g.eHomo=lvl.e; g.haveHomo=true;
                              g.metallic = lvl.occ < (double)lvl.degen - occTol; }   // level not full => crossing
    }
    // Second pass: ε_LUMO = the FIRST empty level in energy order, wherever it sits.
    for (auto it=els.begin(); it!=els.end(); ++it)
    {
        const auto& lvl=it->second;
        if (lvl.occ<=occTol) { g.eLumo=lvl.e; g.haveLumo=true; break; }
    }
    if (g.haveHomo && g.haveLumo)
    {
        g.gap =g.eLumo-g.eHomo;
        g.hole=g.eLumo < g.eHomo-holeTol;   // an empty level below an occupied one: non-aufbau
    }
    return g;
}

// THE nnW COLUMN (OpenWork §3 "An iteration column that says BASIS CONDITIONING vs GRIDS when an SCF fails", user 2026-12-18): the largest
// weight in the basis's near-null overlap directions (NearNullSubspace::Weight) of the frontier ORBITALS the gap column reads -- every
// orbital of the HOMO and LUMO levels and, on a non-aufbau iterate, every hole orbital (an occupied one above ε_LUMO, an empty one below
// ε_HOMO).  \c hole is set when a hole orbital's weight exceeds kNearNullHoleWeight: that hole lives in the near-null space, where a level
// is a near-cancellation of basis functions and any matrix error is amplified 1/λ (LiCoO2 TZV2P k222, the two days of probes).  A frontier
// whose weight stays small points the other way: at the grids or the optimizer.  Cost: one m×n_nn product per frontier orbital.
constexpr double kNearNullHoleWeight=0.5;   //!< DEFINITIONAL, not measured: "this hole lives in the near-null space" = most of its S-norm is there
struct NearNullFrontier { double weight=0.0; bool hole=false; };

template <class T> static NearNullFrontier FrontierNearNull(const qchem::WaveFunction::tWaveFunction<T>* wf, const NearNullSubspace& nn,
                                                            const GapInfo& g)
{
    const double occTol=1e-6, eTol=1e-6;   // HomoLumo's own tolerances: the same levels the gap column names
    NearNullFrontier r;
    auto visit=[&]<class U>(const Orbitals::TOrbitals<U>& os)
    {
        const SpatialIrrep g0(os.GetBasisSet()->GetSymt());
        for (const Orbitals::Orbital* o : os.Iterate())
        {
            const double e=o->GetEigenEnergy();
            const bool occ=o->GetOccupation()>occTol;
            const bool frontier = (occ && g.haveHomo && std::abs(e-g.eHomo)<=eTol) || (!occ && g.haveLumo && std::abs(e-g.eLumo)<=eTol);
            const bool hole = g.hole && ((occ && e>g.eLumo+eTol) || (!occ && e<g.eHomo-eTol));
            if (!(frontier || hole)) continue;
            const auto* t=dynamic_cast<const Orbitals::TOrbital<U>*>(o);   // abstract -> abstract: the orbital's coefficients face
            if (!t) throw std::logic_error("SCFIterator nnW: an orbital of block "+g0.Label()+" has no coefficient face (TOrbital)");
            const double w=nn.Weight<U>(g0, t->GetCoeff());
            r.weight=std::max(r.weight, w);
            if (hole && w>kNearNullHoleWeight) r.hole=true;
        }
    };
    for (const auto& [irr, os] : wf->OrbitalBlocks())
    {
        if      (const auto* rb=dynamic_cast<const Orbitals::TOrbitals<double>*>(&os)) visit(*rb);   // a real block (a TRIM k, a molecule)
        else if (const auto* cb=dynamic_cast<const Orbitals::TOrbitals<dcmplx>*>(&os)) visit(*cb);
        else throw std::logic_error("SCFIterator nnW: block "+irr.Label()+" is neither a real nor a complex orbital block");
    }
    return r;
}

// Frontier-window spectrum: the \a nOcc highest occupied and \a nVirt lowest virtual levels around the
// Fermi edge, "ε(occ)" each, with a "|" marking the gap.  Discriminates the NaF Γ mechanism (doc/GPWPlan
// §0b″): a CLUSTER of near-degenerate low virtuals is the wide-diffuse-band signature (a diffuse Gaussian
// has large inter-cell overlap → a wide band whose Γ minimum sits low and responds giantly to the slosh),
// whereas an ISOLATED LUMO well above the pack is a clean conduction state.  Watching the window per
// iteration shows the diving virtual pull DOWN out of (or through) the pack one step before each spike.
template <class T> static std::string FrontierWindow(const qchem::WaveFunction::tWaveFunction<T>* wf,
                                                      int nOcc, int nVirt)
{
    const double occTol=1e-6;
    // {energy, occupation, DEGENERACY}.  The degeneracy is shown because it is half of the `metallic`
    // predicate (occ < degen => the level did not fill), so a frontier flagged 'm' is unreadable without
    // it: "0.4794(2.0)" is a full doublet or a half-filled quartet depending on a number that was not
    // printed.  Cheap, and it is the first thing wanted whenever the 'm' flag fires.
    struct Lvl { double e, occ; double degen; };
    std::vector<Lvl> occ, virt;                        // energy-ordered
    auto els=wf->GetEnergyLevels();
    for (auto it=els.begin(); it!=els.end(); ++it)
        (it->second.occ>occTol ? occ : virt).push_back({it->second.e, it->second.occ, (double)it->second.degen});
    std::ostringstream os;
    os.setf(std::ios::fixed,std::ios::floatfield);
    auto one=[&os](const Lvl& l)
        { os << setw(9) << setprecision(4) << l.e << "(" << setprecision(1) << l.occ
             << "/" << setprecision(0) << l.degen << ") "; };
    int oFrom=std::max(0,(int)occ.size()-nOcc);
    for (int i=oFrom; i<(int)occ.size(); ++i) one(occ[i]);
    os << "| ";
    for (int i=0; i<std::min(nVirt,(int)virt.size()); ++i) one(virt[i]);
    return os.str();
}

// The cfg '*''s configuration (OccupiedConfiguration, qchem.SCFIterator.Internal.Occupations): every block's occupations as the
// aufbau set them.
template <class T> static OccupiedConfiguration OccupationsByBlock(const qchem::WaveFunction::tWaveFunction<T>* wf)
{
    OccupiedConfiguration cfg;
    for (const auto& [irr, os] : wf->OrbitalBlocks())
    {
        std::vector<double> occ;
        for (const auto* o : os.Iterate()) occ.push_back(o->GetOccupation());
        cfg.emplace_back(irr.SequenceIndex(), std::move(occ));
    }
    return cfg;
}

// THE DEGENERATE INTEGER FILL (DegenerateFillRecord): per block, a level of orbitals within tol of its lowest eigenvalue holding some electrons
// but not all and not evenly -- an orientation the fill chose inside a shell the Hamiltonian holds degenerate.
template <class T> static DegenerateFillRecord DegenerateIntegerFillsOf(const qchem::WaveFunction::tWaveFunction<T>* wf, double tol)
{
    DegenerateFillRecord r;
    for (const auto& [irr, os] : wf->OrbitalBlocks())
    {
        std::vector<std::pair<double,double>> lv;   // (energy, occupation), in energy order
        for (const auto* o : os.Iterate()) lv.push_back({o->GetEigenEnergy(), o->GetOccupation()});
        std::sort(lv.begin(), lv.end());
        for (size_t i=0;i<lv.size();)
        {
            size_t j=i+1;
            while (j<lv.size() && lv[j].first-lv[i].first<=tol) j++;
            if (j-i>=2)
            {
                double n=0, fmin=lv[i].second, fmax=lv[i].second;
                for (size_t k=i;k<j;k++) { n+=lv[k].second; fmin=std::min(fmin,lv[k].second); fmax=std::max(fmax,lv[k].second); }
                if (n>1e-8 && fmax-fmin>1e-8) r.levels.push_back({irr.Label(), lv[i].first, j-i, n});   // partly and unevenly filled
            }
            i=j;
        }
    }
    return r;
}

// The SeedStrategy ctor's maker, demanded (CLAUDE.md, constructors pass concrete objects): a null is a wiring defect no caller can act on.
static const qcMesh::MeshMaker& DemandMaker(const std::shared_ptr<const qcMesh::MeshMaker>& m)
{
    if (!m) throw std::logic_error("tSCFIterator: the SeedStrategy constructor was handed a null mesh maker (the run point's StructureMeshMaker)");
    return *m;
}

// The SeedStrategy ctor resolves the strategy into a concrete (heap, owned) density -- nullptr for
// CoreGuess -- then DELEGATES to the shared construction body below.  \a st (the structure) is consumed only by
// the SAD seed, which integrates itself on \a seedMesh (a Coulomb fit has no grid, doc/Pins.md); \a seedSibling is
// forwarded for the HF/DHF bootstrap.
template <class T> tSCFIterator<T>::tSCFIterator(const tbs_t<T>* bs, const ElectronConfiguration* ec,ham_t* H,acc_t* acc,std::unique_ptr<scfwf_t> wf,const ChargeDensity::DensityMaker& seedMaker,ChargeDensity::SeedStrategy seed,const Structure* st,const qcMesh::MeshParams& seedMesh,std::shared_ptr<const qcMesh::MeshMaker> seedMeshMaker,const ChargeDensity::SeedKey& seedKey,seed_sibling_t seedSibling) requires std::is_same_v<T,double>
    : tSCFIterator(bs,ec,H,acc, std::move(wf), [&]{ qchem::report::Scope here("seed"); return ChargeDensity::MakeSeedDensity(seed,bs,st,ec,seedMesh,DemandMaker(seedMeshMaker),seedKey, seedMaker, H&&H->GetSpinGroup()==SpinGroup::Polarized); }(), st, std::move(seedSibling), SeedRole::Guess)
{}

// The explicit-seed ctor (grid-continuation): \a seedDensity is a pre-built density (owned; consumed in
// Init) instead of a strategy enum.  It states no seed sibling: its seeds are matrix-backed (a carried D, a coarse-grid density).
template <class T> tSCFIterator<T>::tSCFIterator(const tbs_t<T>* bs, const ElectronConfiguration* ec,ham_t* H,acc_t* acc,std::unique_ptr<scfwf_t> wf,ρ* seedDensity,const Structure* st,SeedRole role)
    : tSCFIterator(bs,ec,H,acc, std::move(wf), seedDensity, st, seed_sibling_t{}, role)
{}

template <class T> tSCFIterator<T>::tSCFIterator(const tbs_t<T>* bs, const ElectronConfiguration* ec,ham_t* H,acc_t* acc,std::unique_ptr<scfwf_t> wf,ρ* seedDensity,const Structure* st,seed_sibling_t seedSibling,SeedRole role)
    : itsHamiltonian (H )
    , itsAccelerator (acc)
    , itsWaveFunction(std::move(wf))   // built by the caller with the run's density maker (group E)
    , itsCD          (nullptr)
    , itsOldCD       (nullptr)
    , itsIterationCount(0)
    , itsConverged(false)
{
    assert(itsHamiltonian);
    assert(itsWaveFunction);
    itsBS=bs;   // kept for the optional Kerker G-space fit basis (bs outlives the iterator; safe to hold raw)
    itsSeedSibling=std::move(seedSibling);   // before Initialize: the HF/DHF SAD bootstrap calls it
    Initialize(seedDensity, bs, st, role);   // Init owns the seed transiently (see Initialize)
}


template <class T> void tSCFIterator<T>::Initialize(ρ* seed, const tbs_t<T>* bs, const Structure* st, SeedRole role)
{
    // The seed is only needed to build the iteration-0 Fock; it is NOT a working density (it may be a fit
    // with no density matrix), so own it transiently here rather than storing it as itsOldCD.
    std::unique_ptr<ρ> seedOwner(seed);
    itsOldCD=nullptr;    //set in the SCF loop; the seed is not a working density
    itsIterationCount=0;
    itsConverged=false;
    itsLineage=std::make_shared<qchem::ChargeDensity::Lineage>();   // one lineage per SCF run (see SetWorkingCD)
    // AN ADOPTED STATE (SeedRole::Adopted): the converged D is the working density as it stands, and nothing is built from it -- its
    // orbitals arrive through AdoptConvergedOrbitals, and the caller's one Fock build is the check.
    if (role==SeedRole::Adopted)
    {
        auto* dm=dynamic_cast<tDM_CD<T>*>(seed);   // abstract -> abstract
        if (!dm) throw std::logic_error("SCFIterator: an Adopted seed must be matrix-backed (a converged state of this graph)");
        seedOwner.release();
        SetWorkingCD(cd_t(dm));
        itsAdopting=true;
        return;
    }

    // HF/DHF can't build a Fock from a matrix-FREE seed: their exact-exchange K needs the density MATRIX
    // (Vxc::MakeMatrix asserts the density is a rDM_CD), and so does a density model's exact four-centre J.  So if the seed has no matrix (a SAD fit) and this
    // Hamiltonian RequiresDensityMatrix(), bootstrap: run the seed through the caller's density-model SIBLING (itsSeedSibling: a
    // Dirac-exchange LDA on the run's mesh, all-electron or under the run's pseudopotential) for one iteration-0 step to manufacture
    // a real D0, then let the SCF loop continue with the real HF/DHF Hamiltonian seeded by D0.  HF/DHF thus get a SAD-quality start
    // (better than the core guess) for free.  Molecular (double) only: no dcmplx Hamiltonian requires a density matrix today.
    // Mirrors the core guess (whose seed step also builds the first orbitals from a non-Fock operator).
    if constexpr (std::is_same_v<T,double>)
    {
        if (seed && itsHamiltonian->RequiresDensityMatrix() && !dynamic_cast<const tDM_CD<T>*>(seed))
        {
            // The sibling is a NON-relativistic LDA Hamiltonian, so D0 is meaningful only for non-rel HF.  A
            // relativistic DHF basis (large+small components) has no such sibling -> a matrix-free seed is a
            // user error there (use CoreGuess).  This is exactly why Ham_DHF_* report RequiresDensityMatrix().
            // The setups REFUSE it (policy DiracSeed, RefuseMatrixFreeSeedUnderDirac); a door that skipped them is a broken invariant,
            // so it throws -- an assert here was dead in Release and became a silent substitution (D-DHF-SAD-ASSERT).
            if (itsHamiltonian->IsRelativistic())
                throw std::logic_error("tSCFIterator: a DHF run cannot seed from a matrix-free (SAD) density: its bootstrap's LDA sibling is "
                                       "non-relativistic, and a setup refuses the pair (policy DiracSeed) -- use CoreGuess");
            if (!itsSeedSibling)
                throw std::logic_error("tSCFIterator: an HF/DHF run handed a matrix-free seed needs the caller's LDA seed sibling "
                                       "(the SeedStrategy constructor's seedSibling); the explicit-seed constructor takes a matrix-backed seed");
            // Not the run's Hamiltonian, and its meshes and term scopes say so one level into this context.
            std::unique_ptr<ham_t> dftSibling=[&]{ qchem::report::Scope here("seedHamiltonian"); return itsSeedSibling(itsHamiltonian->GetSpinGroup()); }();
            SetWorkingCD(cd_t(itsWaveFunction->Init(*dftSibling, seed, *itsOccPolicy, 0.0001)));  // D0: a real (matrix-backed) density
            RecordFockInput(nullptr);   // the sibling's Fock: not this run's F, so no D_in of this run
            assert(itsCD);
            // The sibling filled ITS orbitals under the default (integer) rule; a stated Shared rule refills them at the first
            // Iterate, like any fresh seed, so an HF run that states Shared starts from a symmetric D0 (OpenWork §3, lane A 2026-11-09).
            itsFreshSeedFill = true;
            return;
        }
    }
    // Iteration-0: the WaveFunction builds the Fock from the seed (or core operator if null), diagonalizes,
    // fills, and returns the first real (matrix-backed) density.
    // The seed fill runs on the policy's DEFAULT state (prescribed integer fill, kT=0, no MOM) -- explicit
    // now, where it used to be an accident of SetSmearing arriving only at Iterate (the D11 charge loss).
    SetWorkingCD(cd_t(itsWaveFunction->Init(*itsHamiltonian, seed, *itsOccPolicy, 0.0001))); //first real (matrix-backed) density
    assert(itsCD);
    // The seed's Fock is in the accelerator's history (once [F,D] is below its engage gate: a carried state, a good seed), so its input
    // is too.  A matrix-backed seed is KEPT for that (shared, so a carried one is the same object as itsCarried below).
    std::shared_ptr<tDM_CD<T>> seedDM;
    if (auto* dm=dynamic_cast<tDM_CD<T>*>(seed)) { seedOwner.release(); seedDM.reset(dm); }
    RecordFockInput(seedDM);
    itsFreshSeedFill = role!=SeedRole::WorkingDensity && role!=SeedRole::AtSavedState;   // see itsFreshSeedFill
    // A CARRIED seed -- a restored state (Restart), an anneal / +-alpha / U-loop stage; the CALLER says so (SeedRole).  The
    // fill above runs on the policy's DEFAULT (integer aufbau, kT = 0, no MOM: this run's own policy is only set in Iterate),
    // and iteration 1 used to start from that kT = 0 RE-FILL (OpenWork §3 "A carried density is re-filled at kT = 0",
    // 2026-10-21): invisible on a gapped insulator; FeS2 (kT 0.136 eV) first iterate 0.93 Ha off, SrVO3 (metal) 14 Ha off,
    // landing on different fixed points.  So the carried density is KEPT, and when the run's policy is not the default the
    // first Iterate redoes this fill under it -- a restored fixed point then refills to ITSELF, and a perturbed stage
    // (+-alpha, a new U) still takes its full first step.  At kT = 0 without MOM, filling orbital by orbital, the fill above
    // already IS the run's, and the path stays bit-identical.  (Making the carried density the working density outright was tried first: the +-alpha stages
    // lost that first step and limit-cycled once the linear mixer grew relax 0.2 -> 1.0.)
    if (role==SeedRole::WorkingDensity || role==SeedRole::AtSavedState)
    {
        if (!seedDM) throw std::logic_error("SCFIterator: a WorkingDensity seed must be matrix-backed (a converged state of this graph)");
        itsCarried=seedDM;
        itsCarriedIsWorking = role==SeedRole::AtSavedState;
    }
}
// The history behind ExtrapolatedInput (see itsFockInputs).  Bounded: no DIIS depth is near it, and ExtrapolatedInput trims it to the
// oldest Fock still weighted, so the densities it keeps alive are the ones the accelerator itself still holds.
template <class T> void tSCFIterator<T>::RecordFockInput(std::shared_ptr<const qchem::ChargeDensity::tMixableDensity<T>> in)
{
    constexpr size_t kMaxFockInputs=32;
    itsFockInputs.push_back(std::move(in));
    while (itsFockInputs.size()>kMaxFockInputs) itsFockInputs.pop_front();
}
template <class T> void tSCFIterator<T>::RecordNextFockInput()
{
    const ρ* fock=itsMixer->FockDensity(*itsCD);
    if (fock==static_cast<const ρ*>(itsCD.get())) return RecordFockInput(itsCD);
    if (!itsAdaptive) return RecordFockInput(nullptr);   // a field mixer never takes an extrapolated step: no copy to pay for
    const auto* dm=dynamic_cast<const qchem::ChargeDensity::tMixableDensity<T>*>(fock);
    RecordFockInput(dm ? std::shared_ptr<const qchem::ChargeDensity::tMixableDensity<T>>(dm->MakeCopy()) : nullptr);
}
template <class T> std::unique_ptr<qchem::ChargeDensity::tMixableDensity<T>>
    tSCFIterator<T>::ExtrapolatedInput(const std::vector<std::pair<size_t,double>>& weights, std::string& why)
{
    if (weights.empty())
        throw std::logic_error("tSCFIterator::ExtrapolatedInput: the accelerator extrapolated but published no weights");
    size_t oldest=0;
    for (const auto& w : weights) oldest=std::max(oldest, w.first);
    if (oldest>=itsFockInputs.size())
    {
        why="the accelerator weights a Fock "+std::to_string(oldest)+" builds back, before this run's "+std::to_string(itsFockInputs.size())
           +" (an accelerator shared with an earlier stage, or a history deeper than kept)";
        return nullptr;
    }
    while (itsFockInputs.size()>oldest+1) itsFockInputs.pop_front();   // the accelerator only ever drops its oldest
    std::unique_ptr<qchem::ChargeDensity::tMixableDensity<T>> base;
    for (const auto& [ago, c] : weights)
    {
        const auto& Dk=itsFockInputs[itsFockInputs.size()-1-ago];
        if (!Dk)
        {
            why="the accelerator weights a Fock "+std::to_string(ago)+" builds back whose input is no density matrix of this run "
                "(a matrix-free or core-guess seed, or the HF bootstrap's LDA sibling)";
            return nullptr;
        }
        if (!base) { base=Dk->MakeCopy(); base->ReScale(c); }
        else       base->Axpy(c, *Dk);
    }
    return base;
}

// R2.22: there is nothing left to free by hand.  The Hamiltonian and the accelerator are the CALLER's
// (this class never made them, so it never deletes them -- the composition root owns both and outlives
// this); the wave function is a unique_ptr because the ctor's init list DID make it; the densities are
// shared_ptr.  The previous body deleted all three, which is what forced every anneal stage to rebuild
// a Hamiltonian its owner still held.  (The old comment here claimed the wave function was NOT owned --
// it was the one of the three that was.)
// PIN 28 IS ENFORCED, NOT AUDITED (user 2026-10-26: "simply crash the run if cusp* or fitted! appears in that column").
// V_xc must see rho[D] (doc/Pins.md pin 28).  Two states break it, and both used to be only MARKS in the trace's XC ρ column:
//   fitted after iteration 1 -- a fitted / projected field fed XC (iteration 1 is the seed's, which has no D: legal);
//   cusp without a G filter  -- N4's cusp deficit is pin 28's excused form ONLY beside a G-dependent (Kerker) filter; with
//                               none the history belongs on D (a D-space mixer), and the excuse does not apply.
// A broken invariant no caller can act on -> throw (CLAUDE.md), with the recipe named so the fix is obvious.
static void RequirePin28(const EnergyBreakdown& eb, size_t iteration, bool gFilter, bool lineSearch)
{
    const auto& c=eb.charge;
    // FAIL CLOSED (user 2026-11-15): an XC energy without a POSITIVE certificate is treated as fitted -- a term or sampler that forgets to
    // certify throws here, it does not pass (EnergyBreakdown::AddXC, ChargeDensity::CertifiesRhoD).
    if (c.xcBuilt && !c.xcRhoCertified && iteration>1)
        throw std::logic_error("SCF pin 28: iteration "+std::to_string(iteration)+" built V_xc from a density NOT certified as rho[D] (XC ρ '"
                               +(c.xcRho.empty() ? std::string("uncertified") : c.xcRho)
                               +"') -- XC must see rho[D]; only the seed (iteration 1) may be fitted.  doc/Pins.md pin 28");
    if (c.xcRho=="cusp" && !gFilter && !lineSearch)
        throw std::logic_error("SCF pin 28: iteration "+std::to_string(iteration)+" built V_xc from the CUSP DEFICIT beside a mixer with "
                               "NO G filter -- that form is excused only beside Kerker; with KerkerG0 = 0 mix D (the D-space Pulay).  "
                               "doc/Pins.md pin 28");
}

// R2.1 (doc/SCFRobustnessPlan.md P2): how far the density XC was handed this iteration sat from the imposed group, before
// XC's own projector (ChargeBreakdown::xcGroupResidual), printed under QCHEM_DIAGNOSTICS=group.  REPORT ONLY, not a throw: on a
// REDUCED evaluation (the T3 stream fold scatters orbit representatives; an IBZ k-sum) the pre-projector field is incomplete BY
// CONSTRUCTION and the projector completes it (NaF Γ 0.51, Si k222 0.21 on correct runs, 2026-10-30) -- the throw needs a
// measure that holds there too (OpenWork row "R2.1 as a throw").
static void ReportImposedGroup(std::optional<double> r, std::optional<double> adjoint, size_t iteration)
{
    if (!qchem::Diagnostics::Enabled("group")) return;
    std::ostringstream os;
    if (r) os << std::scientific << std::setprecision(2) << *r;
    else   os << "(not measured: this XC route does not project)";
    std::cout << "[R2.1] iteration " << iteration << ": the density XC was handed sits " << os.str()
              << " from the imposed group (max|f-Pf|/max|rho|, before XC's projector)";
    // The imposed GGA's health: the gather assumes the adjoint w is covariant (Q w = w); roundoff on a healthy fold.
    if (adjoint) std::cout << "; the GGA adjoint w sits " << std::scientific << std::setprecision(2) << *adjoint << std::defaultfloat
                           << " from its vector star average (max|Qw-w|/max|w|)";
    std::cout << std::endl;
}

// The vertex of the parabola through (0,E0), (t,Et), (2t,E2t) (see the declaration).  In the scaled variable s = t'/t the
// parabola is E0 + b s + a s^2 with a = (E2t - 2Et + E0)/2 and b = (4Et - E2t - 3E0)/2; its vertex is s* = -b/(2a).
LineMinimum ParabolicLineMinimum(double E0, double t, double Et, double E2t)
{
    const double a=0.5*(E2t-2.0*Et+E0), b=0.5*(4.0*Et-E2t-3.0*E0);
    if (!(a>0.0) || !(t>0.0)) return {t,false};          // not convex (or a degenerate bracket): no minimum to name
    const double s=-b/(2.0*a);
    if (!(s>0.0 && s<2.0)) return {s*t,false};           // outside the bracket (0, 2t)
    return {s*t,true};
}

// The rigorous half of GDM's energy floor: dE_max = G^2/(2 g Delta) meets sigmaE at G = sqrt(2 g Delta sigmaE) (the declaration derives it).
double GDMEnergyFloorFD(double capacity, double gap, double sigmaE)
{
    if (!(gap>0.0) || !(capacity>0.0) || !(sigmaE>0.0)) return 0.0;
    return std::sqrt(2.0*capacity*gap*sigmaE);
}

// R2.7: a live [F,D] gate that reads exactly 0.0 at convergence passed because nothing computed it (see the declaration).
void RequireLiveGates(double FD, const Gate& minFD, size_t iteration)
{
    if (!(minFD && FD==0.0)) return;
    throw std::logic_error("SCF R2.7: iteration "+std::to_string(iteration)+" declared convergence on a DEAD gate -- [F,D] (MinFD) "
                           "read exactly 0, i.e. the accelerator never computed it, so it passed by absence.  doc/SCFRobustnessPlan.md R2.7");
}

template <class T> tSCFIterator<T>::~tSCFIterator() = default;

// The signed site moment of largest magnitude: the order-parameter scalar (the m_site cell).
static double SignedMaxSiteMoment(const rvec_t& mu)
{
    double m=0.0;
    for (size_t a=0;a<mu.size();a++) if (std::fabs(mu[a])>std::fabs(m)) m=mu[a];
    return m;
}

// R1.3 (doc/SCFRobustnessPlan.md P1): THE in-loop hand-off.  ONE line in the shared format (qchem.HandOff); with \a reseat the field
// mixer re-seats on the CURRENT working D and drops its history -- the only Reseat call in the tree.  The rung changes of a ladder
// and Pulay's priming -> history are decided where this cannot be acted on, so their objects report and the loop calls this.
template <class T> bool tSCFIterator<T>::HandOff(const HandOffRequest& h, bool reseat)
{
    const bool reseated = reseat && itsMixer->Reseat(*itsCD);
    // The re-seated field is a NEW presentation, built from the current D but not yet told so: without the provenance a Fock built
    // from it before the next Mix samples XC on the FITTED rho (pin 28; the NaF exact resume's GDM fallback read "fitted", 2026-10-30).
    if (reseated) SeatDMSource(*itsMixer, itsCD);
    PrintHandOff(itsIterationCount, h, reseated ? " [field mixer re-seated on the current D, history dropped]" : "");
    return reseated;
}

// THE ITERATOR'S DEMAND (broken invariants, never a user's choice: the policy layer refuses each of these before anything is built).
template <class T> void tSCFIterator<T>::RequireResolvedMixer(const SCFParams& p) const
{
    using M=SCFParams::Mixing;
    if (p.Mixer==M::Auto)
        throw std::logic_error("SCFIterator::Iterate: Mixing::Auto reached the iterator -- the policy layer resolves the mixer (qchem.SCFRecipe "
                               "ResolveStageMixer); a direct driver states Linear, Kerker or Pulay");
    const bool gMixer = p.Mixer==M::Kerker || (p.Mixer==M::Pulay && p.KerkerG0>0.0);
    if (gMixer && !MixesInGSpace(itsBS, itsCD.get()))
        throw std::logic_error("SCFIterator::Iterate: a G-space mixer (Kerker, or Pulay with KerkerG0 > 0) on a run that cannot mix in G space");
    if ((p.Mixer==M::Kerker && p.KerkerG0<=0.0) || (p.Mixer==M::Pulay && p.PulayDepth<=0))
        throw std::logic_error("SCFIterator::Iterate: a mixer with its knob unfilled (Kerker with KerkerG0 <= 0, or Pulay with PulayDepth <= 0)");
    if (p.Mixer==M::Pulay && itsAccelerator->ExtrapolatesFock())
        throw std::logic_error("SCFIterator::Iterate: a Pulay density history beside an accelerator that keeps a Fock history (R1.1, "
                               "doc/SCFRobustnessPlan.md A1, A2)");
}

template <class T> bool tSCFIterator<T>::Iterate(const SCFParams& callerParams)
{
    if (itsAdopting)
        throw std::logic_error("SCFIterator::Iterate: an iterator built to ADOPT a converged state (SeedRole::Adopted) never iterates -- "
                               "a state that fails its check is restarted on a fresh iterator");
    itsIterationCount=0;
    // THE MIXER IS RESOLVED ABOVE (policy StageMixer, qchem.SCFRecipe ResolveStageMixer; OOD-SOLID G5, 2026-12-16): CreateMixer builds it
    // as given.  A restart's mixing policy (the exact resume's pulayStart -> 0) is the facade's too (tCalculation::RestoredStartMixing).
    RequireResolvedMixer(callerParams);
    const SCFParams& ipar=callerParams;
    itsStageParams=ipar;
    // ★ THE RESIDUE BUCKET (doc/ParallelAndOraclePlan.md 1.1(a)).  report::Timed is EXCLUSIVE, so an outer
    // scope around the whole loop charges itself precisely what its children do NOT -- i.e. this bucket IS
    // the answer to "how much of the unbucketed time is inside Iterate", with no guessing about where to
    // put the next probe.  With the facade's ctor and Converge bracketed the same way, the ledger becomes a
    // PARTITION of the run: "everything not in a bucket" can no longer be the largest block in the table.
    qchem::report::Timed residue("scf: iterate (residue -- loop body outside the named buckets)");
    assert(itsWaveFunction);
    assert(itsHamiltonian);
    assert(itsCD);
    // Configure the occupation SLOT for this run (SCFParams -> the policy; V1.11 inc 3).  State the policy
    // already carries -- adopted/captured MOM references, fill counts -- survives, which is what both the
    // grid-continuation Adopt-before-Iterate flow and staged/annealed multi-Iterate runs rely on.
    // R2.21: ASSEMBLE the run's occupation policy from what the caller asked for -- the two axes are
    // chosen here, once, instead of being re-branched inside every fill.  Rebuilt per Iterate (a staged /
    // annealed run legitimately changes kT between stages) against the SAME state, so every reference,
    // clock and aggregate survives the reconfiguration.
    itsOccPolicy = qchem::MakeOccupationPolicy<T>(
        {.useMOM=ipar.UseMOM, .momStartIter=(int)ipar.MOMStartIter,
         .smearing=ipar.SmearingFunction(), .momPenalty=ipar.MOMSmearPenalty,
         .degenerate=ipar.DegenerateLevels==SCFParams::DegenerateLevelFill::Shared ? qchem::OccupationConfig::DegenerateLevels::Shared
                                                                                   : qchem::OccupationConfig::DegenerateLevels::OrbitalByOrbital,
         .levelTol=ipar.MergeTol}, itsOccState);
    // A CARRIED seed's iteration-0 fill, redone under THIS run's policy when that is not the default (see SeedRole and
    // Initialize).  Once per construction.
    // A FRESH seed's iteration-0 orbitals, REFILLED under a Shared degenerate-level rule (D-DEGEN-FILL): the constructor filled them
    // orbital by orbital (the policy's default), which on a symmetric seed already picks orbitals inside a degenerate level.  Only the
    // fill is redone -- the orbitals are already the seed Fock's, and rebuilding that Fock would push it into the DIIS history twice
    // (iteration 1 then extrapolated back onto the seed: PW_NaF read dρ 1e-15 and "converged", 2026-11-08).  Only for Shared at kT = 0:
    // every other recipe's iteration 0 IS the default fill, so it stays bit-identical.  Once per construction.
    // THE DEGENERATE INTEGER FILL is read on a FRESH seed's iteration-0 orbitals (the seed Fock's: a symmetric seed holds a shell's levels
    // degenerate up to the raster's own anisotropy), not iteration 1's, whose levels already carry the first fill's self-consistent split and
    // the thread count's roundoff in it (GPW_SiBox triplet, lane A 2026-12-17: the p pair 3.4e-5 apart at 4 threads, 2.0e-4 at 8, so a 1e-4
    // merge saw it only at 1-4 threads).  A carried or restored seed is read at iteration 1, as before.
    itsDegenerateFills={};          // recorded at the first fill (DegenerateIntegerFills): here on a fresh seed, else at iteration 1
    itsDegenerateFillsRead=false;
    if (itsFreshSeedFill && ipar.SmearingkT<=0.0)
    {
        itsDegenerateFills=DegenerateIntegerFillsOf(itsWaveFunction.get(), std::max(ipar.MergeTol, 1e-8));
        itsDegenerateFillsRead=true;
    }
    if (itsFreshSeedFill)
    {
        if (ipar.SmearingkT<=0.0 && !ipar.UseMOM && ipar.DegenerateLevels==SCFParams::DegenerateLevelFill::Shared)
        {
            itsWaveFunction->FillOrbitals(*itsOccPolicy, ipar.MergeTol);
            SetWorkingCD(cd_t(itsWaveFunction->MakeChargeDensity()));
        }
        itsFreshSeedFill=false;
    }
    // The first row of an EXACT RESUME owes an honest [F,D] (see below, after GetError): a local of this call, so no early exit can
    // carry it into the next Iterate (lane B review).
    bool exactResumeRow=false;
    itsStageCarried=bool(itsCarried);   // read before the carried seed is consumed below
    if (itsCarried)
    {
        if (ipar.SmearingkT>0.0)
        {
            SetWorkingCD(cd_t(itsWaveFunction->Init(*itsHamiltonian, itsCarried.get(), *itsOccPolicy, 0.0001)));
            RecordFockInput(itsCarried);
        }
        // A stated Shared fill at kT = 0 is not the default either: a carried shared D' (boron's 2p at 1/3 each) refilled orbital by
        // orbital came back idempotent, GDM engaged, and the re-convergence after a mesh-pilot raise left the shared state for the
        // integer one, 2.3 mHa lower (DZVP_B.LDA_M2_Shared_GDM_DeclinesAndMatchesTheLadder, lane S 2026-12-03).  Only the FILL is redone, as for a
        // fresh seed above: the orbitals are already the carried Fock's, and an Init here would rebuild that Fock into the accelerator's
        // history a second time (SolidSession's pilot re-convergence 5 -> 12 iterations on a closed shell, where the fill is unchanged).
        // MOM at kT = 0 is the same case (lane A 2026-12-26): a second Init handed GDM the carried Fock in its own eigenbasis, a gradient of
        // zero by construction; it stepped on the roundoff, and L-BFGS stored that step (2e-14) with the next point's whole gradient (8e-4)
        // as a curvature pair, so the next direction had length zero (a Si Γ grid restore: 11 iterations against 2).
        else if (ipar.UseMOM || ipar.DegenerateLevels==SCFParams::DegenerateLevelFill::Shared)
        {
            itsWaveFunction->FillOrbitals(*itsOccPolicy, ipar.MergeTol);
            SetWorkingCD(cd_t(itsWaveFunction->MakeChargeDensity()));
        }
        if (itsCarriedIsWorking) { SetWorkingCD(itsCarried); exactResumeRow=true; }   // EXACT RESUME: the saved state itself drives the first Fock
        itsCarried.reset();
        itsCarriedIsWorking=false;
    }
    size_t idealVirial=itsHamiltonian->IsRelativistic() ? 1 : 2;
    // V1.27: is the virial theorem meaningful for THIS Hamiltonian at all?  It needs a Coulombic (degree -1
    // homogeneous) potential, which a pseudopotential is not.  Asked ONCE, of the object that knows -- the
    // Hamiltonian is fixed at construction (R2.16), and the flag is the AND of its terms' own answers.
    // Before this, every PP caller had to remember `MinVirial = std::nullopt` by hand (nine sites in the tree), and
    // forgetting it silently gated the SCF on a quantity with no meaning for the run.
    const bool virialValid=itsHamiltonian->IsVirialValid();
    if (ipar.Verbose) DisplayColumnHeaders(cout, ipar, idealVirial);   // per-system (item 2): base=molecular, Solid overrides

    double ChargeDensityChange=1;
    double  E=0, Eold=0, dE=1e10;
    // TWO [F,D] MEASURES (OpenWork row 386, user 2026-12-21: "OK got it, we can do both steps now."): FD is THE STOP MEASURE, [F,D]_occ
    // (the RMS orbital gradient per occupied orbital over every block, SCFAccelerators::OccupiedNorm), which MinFD, the floor and the
    // trace's gated "[F,D]" column read; FDmax is the worst block's, the accelerators' own measure, which the adaptive mixer reads (as the
    // accelerators' engage gates do inside them), the trace prints beside it ("[F,D]max"), and the stagnation gate MinDeltaFD reads as
    // |Delta FDmax| (retired as a default gate; the ruling restated MinFD only, so a stated MinDeltaFD keeps its meaning).
    double FD=0,dFD=1e10;
    double FDmax=0,FDmaxOld=1e10;
    // double Eoldold=0;
    EnergyBreakdown eb;
    bool energyIsTaylor=false;   //!< the last iteration's E is the first-order E_T, not E_KS[D_out] (see the energy pass)
    itsConverged=false;
    // Density-face mixer for this run (the density-mixing policy + state; doc/SCFStrategyPlan.md): the RESOLVED
    // ipar.Mixer -- Kerker/Pulay ρ̃-mixing on a periodic run, else linear D-mixing at α=StartingRelaxRo (1.0 = passthrough).
    itsMixer = CreateMixer(ipar, itsBS, itsCD.get());
    itsAdaptive = dynamic_cast<qchem::DensityMixing::tAdaptiveMixer<T>*>(itsMixer.get());   // null = fixed step
    itsDeclinedRelaxApplied=false;   // a new mixer, at this Iterate's own recipe
    // THE FIRST FIELD'S PROVENANCE (OpenWork §3 "A CARRIED density's first iteration feeds XC the FITTED rho", 2026-10-28): a
    // field mixer PRESENTS the working D as its first field, but the D it came from was only ever seated after a Mix -- so
    // iteration 1's XC found no DM source and took the FITTED rho (the trace's `fitted`), on every Kerker/Pulay run.  On a
    // restart that cost the most: the saved fixed point re-opened at drho 6e-4 (TiO2 k222) and took 15 iterations back.
    // The working D IS this field's source -- seat it, so iteration 1 samples rho[D] (pin 28) like every later one.
    SeatDMSource(*itsMixer, itsCD);

    // The order parameter at the STARTING point (the seed's diagonalized density, "iteration 0") -- the
    // reference every later value is judged against.  A probe that already reads ~0 here means the SEED never
    // carried the order, which is a DIFFERENT bug from the loop losing it.

    int holeRun=0, momReleases=0;   // 0h MOM-guard state (per run): consecutive hole iterations + releases
    bool exhaustedStop=false;       // the opt-in ladder-exhaustion stage end (a deliberate early stop, not a cap)
    itsUnphysicalStop.clear();      // set when iteration 1's energy is physically impossible (UnphysicalStop)
    itsNoDescentStop.clear();       // set when a line search finds E not following its own first-order slope (NoDescentStop)
    itsEnergyFloor={};              // set when a direct-min line search reaches GDM's energy floor (EnergyFloor)
    itsReturnedFD.reset(); itsFDFloorAtStop.reset(); itsLastFDFloor.reset(); itsContractionFloorSaid=false;   // FDFloorAtStop: set only by a stop the roundoff floor governed
    itsLineMemoryT=1.0; itsFloorMemoryT=0.0; itsStepCurvature=1.0; itsENoiseLimited=false;
    itsHeldE0.reset(); itsCDRefreshed=false; itsCDRefreshedWithBasis=false;   // a stage's first E(t=0) is measured, never carried (DirectMinStep)   // the line search's step memory and measured curvature are per stage (DirectMinStep)
    itsStoppedByControl=false;      // set when the run-control boundary hook ends the loop (SetBoundaryHook)
    OccupiedConfiguration prevConfig;   // previous occupied configuration (the cfg '*' change flag; item 2)
    bool extrapolatedSaid=false;
    bool baseFallbackSaid=false;        // ... and the one when the extrapolated input cannot be formed (ExtrapolatedInput)        // the one-time hand-off line when DIIS extrapolation takes over the D mixer's step
    for (itsIterationCount=1;
        itsIterationCount   <= ipar.NMaxIter && !itsConverged;
        itsIterationCount++)
    {
        // LOOP-FACE (doc/SCFStrategyPlan.md): the accelerator's mode selects the driver -- direct-min
        // (GDM/OT: geodesic line search, no mixing) or fixed-point (diagonalize + density-mix).  Queried
        // every iteration so a ladder tail hand-off flips the loop the moment it switches rungs.  The step
        // BODY is virtual (was a mode `if`); the density LIFECYCLE stays here behind the context callbacks.
        // A direct minimiser that is not stepping takes MIXED fixed-point steps, and a linear (adaptive) mixer then runs under
        // DeclinedDirectMinRelax, not the passthrough a molecular GDM recipe carries (CLAUDE.md: 0.2-0.3, never 1.0).  Two cases:
        //  - DECLINED (D-DEGEN-FILL): GDM has seen a D' outside its integer-occupation manifold (a kT = 0 fill sharing a degenerate
        //    level), so its every step from here is a mixed one.
        //  - WAITING (OpenWork row "Standalone GDM cycles at its handoff on F-", lane B 2026-11-17): seeded (iteration > 1) but not
        //    ready, i.e. [F,D] above its engage threshold.  Uncapped, the adaptive step grew to 0.97 on F-'s unbound 2p and
        //    limit-cycled [F,D] in 0.13-0.85 around the 0.20 gate for 100 iterations; every dip under it bought one more mixed
        //    step at 0.97 from the direct driver.  Capped, [F,D] settles, GDM engages at iteration 11 and converges at 19.
        //    A Ladder's GDM rung engages at any [F,D], so it never waits; iteration 1 is the seed, not a wait.
        //    WHERE MEASURED (a scoped best practice, not a law): one failing case, F- q7 on the atom's Z-scaled engage gate
        //    (Z^2*0.08/32 = 0.20); the landing sweep met only the standalone molecular GDM recipes (M_Calculation WaterPureGDM
        //    34 -> 33, BoronUHFPureGDM 11 -> 12 iterations, energies unmoved) and no solid, field mixer or Ladder run.  A run
        //    whose mixer limit-cycles under a looser gate, or a stiff system where 0.25 crawls, may want its own ceiling.
        const bool declined = itsAccelerator->WantsLineSearch() && !itsAccelerator->Engageable();
        const bool waiting  = itsAccelerator->WantsLineSearch() && itsIterationCount>1 && !itsAccelerator->CanLineSearch();
        if (!itsDeclinedRelaxApplied && itsAdaptive && (declined || waiting) && itsMixer->GetRelax()>ipar.DeclinedDirectMinRelax)
        {
            const double cap=std::min(ipar.MaxRelaxRo, ipar.DeclinedDirectMinRelax);
            std::ostringstream why;
            if (declined)
                why<<"the direct minimiser DECLINED this density (fractional occupations, outside its integer manifold): linear mixing "
                     "capped at relax "<<cap;
            else
                why<<"the direct minimiser is WAITING to engage ([F,D] above its engage threshold): linear mixing capped at relax "
                   <<cap<<" until it steps";
            CapLinearStepForDirectMin(ipar, why.str());
        }
        LoopContext<T> lc{ itsHamiltonian, itsWaveFunction.get(), itsOccPolicy.get(), itsMixer.get(), &itsCD, &itsOldCD, ipar.MergeTol, Eold,
                           [this](cd_t x){ itsOldCD=itsCD; SetWorkingCD(std::move(x)); },
                           [this, noise=ipar.GDMEnergyNoise](double e,double tol){ return DirectMinStep(e,tol,noise); },
                           [this](const ρ& a, const ρ& b){ return itsHamiltonian->DeltaRho(&a,&b); },
                           &itsResidual };
        // THE FIRST-ORDER ENERGY'S INPUT (TaylorEnergy), formed while D_in and D_out are both live and active -- and only when the
        // mixer will NOT hand D_out straight to the next Fock (then E_KS[D_out] is that Fock's refresh, i.e. free).
        std::optional<EnergyBreakdown> taylor;
        // ONE EXTRAPOLATOR ON A FIXED-POINT STEP (lane A 2026-11-11, user ruling): while the Fock accelerator extrapolates, an adaptive
        // (linear) D mixer makes no DOWNWARD move -- no late cap, no retraction, no shrink; its step may still grow toward the stated
        // ceiling (unmixed at the default 1.0): DIIS assumes D_next = diag(F_extrapolated), and a damping that capped and retracted
        // fought it (tAdaptiveMixer::ExtrapolatedStep has the measurement).  A field mixer (Kerker, Pulay) is not adaptive and mixes as before.  Asked after the diagonalisation, so
        // Extrapolated() is THIS step's.
        const auto extrapolated=[this]{ return itsAdaptive && itsAccelerator->Extrapolated(); };
        lc.beforeMix=[&](const ρ& in, const tDM_CD<T>& out)
        { if (!itsMixer->PassesOutputThrough()) taylor=TaylorEnergy(in, out); };   // null for a field mixer's ρ̃
        lc.mix=[&](const tDM_CD<T>& working, const tDM_CD<T>& old)
        {
            // A RESTORED STAGE'S FIRST STEP, DECIDED FROM ITS OWN FIRST READING (lane S 2026-12-16, controller; CLAUDE.md restart rule: on a
            // restart, a declined or WAITING GDM runs linear steps at 0.2-0.3, never 1.0).  The top-of-loop WAITING test skips iteration 1,
            // a cold stage's seed; a restored stage's is not one.  Its reading: [F,D] at this first DIAGONALISED output, [F[D_out],D_out] on
            // the stage's own H, measured before the mix decides the step (one refresh per restored stage, as the exact-resume row pays).
            // It is the reading row 1 prints after a full step.  WHY THIS MEASURE AND NOT [F[D_in],D_in] (controller 2026-12-16, accepted):
            // the accelerator's own reading here is F[D_in] against the orbitals F[D_in] just gave -- roundoff by construction -- and
            // [F[D_in],D_in] needs the commutator of F with a density matrix that is NOT the wave function's own (the WaveFunction hub's
            // FDAt reads only its orbitals' D): a new face on a protected hub (CLAUDE.md tier-1).  D_out is read BEFORE the mix,
            // so it still decides the step in time, and it is the trace's own quantity.
            // MEASURED: LiCoO2 PBE+U 3.32 k222 TZV2P, the raster pilot's restored stage, read 122 against the rung's gate 1.0 and stepped
            // 1.0: E -185.02 -> -173.6 -> -227.6 (voltage box 20261216-222306).
            if (itsStageCarried && itsIterationCount==1 && !exactResumeRow && !itsDeclinedRelaxApplied && itsAdaptive
                && itsAccelerator->WantsLineSearch() && itsMixer->GetRelax()>ipar.DeclinedDirectMinRelax)
            {
                const double gate=itsAccelerator->DirectMinEngageGate();
                const double fd=FDRefreshedAt(&working).worstBlock;   // the engage gate's own measure, the worst block's
                qchem::report::Set("restoredFirstOutputFD", fd);
                qchem::FormatGuard keep(cout);
                cout << "[restored stage] iteration 1 [F,D] measured at its first output D_out: " << std::scientific << std::setprecision(3) << fd
                     << " against the direct minimiser's engage gate " << gate;
                if (fd>=gate)
                {
                    cout << ": it WAITS, so this first step is capped" << endl;
                    std::ostringstream why;
                    why<<"a RESTORED stage's first output reads [F,D] "<<std::scientific<<std::setprecision(3)<<fd<<" above the direct minimiser's "
                         "engage gate "<<gate<<", so it WAITS: linear mixing capped at relax "<<std::defaultfloat
                       <<std::min(ipar.MaxRelaxRo, ipar.DeclinedDirectMinRelax)<<" from this first step (not "<<itsMixer->GetRelax()<<")";
                    CapLinearStepForDirectMin(ipar, why.str());
                    lc.mixer=itsMixer.get();   // the driver seats the DM source through lc after this Mix
                }
                else cout << ": under it, the step stands" << endl;
            }
            if (!extrapolated()) return itsMixer->Mix(working, old);
            if (!extrapolatedSaid)   // the switch is visible, once: the adaptive step resumes on a step DIIS does not extrapolate
            {
                std::ostringstream why;
                why<<"the Fock accelerator extrapolates: the D mixer's step "<<itsMixer->GetRelax()
                   <<" makes no downward move (no late cap, no retraction), damped from the extrapolated input; it may grow toward the ceiling "<<ipar.MaxRelaxRo;
                HandOff({std::string(itsMixer->Tag())+" adaptive step", std::string(itsAccelerator->Tag())+" extrapolation", why.str()}, false);
            }
            extrapolatedSaid=true;
            std::string why;
            const auto base=ExtrapolatedInput(itsAccelerator->ExtrapolationWeights(), why);
            if (!base && !baseFallbackSaid)
            {
                HandOff({"damping from the extrapolated input", "damping from this step's input", why}, false);
                baseFallbackSaid=true;
            }
            return itsAdaptive->ExtrapolatedStep(working, old, base.get());
        };
        // Direct-min (GDM/OT) OWNS the density update via its geodesic line search, so it must DISABLE the
        // density mixer entirely -- both the per-step Mix() (already: DirectMinDriver never calls it) AND the
        // post-step adaptive re-mix below (an adaptive mixer would otherwise re-mix
        // AFTER a geodesic step, corrupting it).  One query drives the driver choice, the mixer bypass, and
        // the honest ρ_mix="----" display.  CanLineSearch() gates the ACTUALITY: a minimizer that WantsLineSearch
        // but is not yet READY (still seeding, or [F,D] above its EngageBelowFD engage threshold) takes a MIXED
        // fixed-point step this iteration instead of the unmixed diagonalize that runs away when ill-conditioned.
        const bool lineSearch = itsAccelerator->WantsLineSearch() && itsAccelerator->CanLineSearch();
        const tLoopDriver<T>& driver = lineSearch
                                     ? static_cast<const tLoopDriver<T>&>(itsDirectDriver)
                                     : static_cast<const tLoopDriver<T>&>(itsFixedDriver);
        // The fixed-point step builds ONE Fock, from the mixer's presentation of itsCD (itsCD itself for a D mixer); the direct-min
        // driver records its own (only its mixed fallback feeds the accelerator).
        if (!lineSearch)
            RecordNextFockInput();
        if (exactResumeRow && !lineSearch) itsAccelerator->SeedRow();   // its [F,D] is roundoff by construction (see below, after GetError)
        ChargeDensityChange = driver.Step(lc);
        // R1.3: the deciders that cannot act (the accelerator cannot see the mixer) REPORT; the iterator, which owns both, prints.
        if (auto h=itsAccelerator->TakeHandOff()) HandOff(*h, false);
        if (auto h=itsMixer->TakeHandOff())       HandOff(*h, false);
        // CP2K's criterion on request (SCFParams::Measure): the largest element change between successive
        // OUTPUT density matrices, whatever the mixer reported -- cur/old are the D_out lineage in both drivers.
        // THE GATE (D-MINDRHO): the driver measured the L1 residual per electron (itsResidual); the mixer's own number is
        // no longer read.  CP2K's criterion on request: the largest element change between successive OUTPUT density
        // matrices -- cur/old are the D_out lineage in both drivers.
        ChargeDensityChange = ipar.Δρmeasure==SCFParams::Measure::MaxΔD ? itsCD->GetMaxChangeFrom(*itsOldCD) : itsResidual;
        // cout << "Total charge=" << itsCD->GetTotalCharge() << endl;

        // THE ENERGY OF THE IDEMPOTENT D_out (2026-11-09): itsCD is the diagonalisation's output on every driver -- a D-mixer keeps
        // its mixed D_in to itself (OwnedDIn), as a field mixer always kept its field.  Evaluated on the mixed D, E was first order
        // in the mixing error (OpenWork §3: the ±1e-8..1e-7 Ha floor; Deck.ASavedState read 2.5e-8 above its own restart).
        // TWO ROUTES TO IT, chosen by what is FREE (controller ruling 2026-11-09, option B):
        //   * EXACT E_KS[D_out] when the next Fock is built from D_out itself (a field mixer, a passthrough, direct-min): that
        //     refresh is the next Fock's, so the energy costs nothing extra.
        //   * E_T, the first-order Taylor estimate (TaylorEnergy), when a D-mixer's NEXT Fock is a different D: E_KS[D_out] would
        //     be a second collocation per iteration.  Second order in D_out - D_in; exact again at the end of the loop (below).
        // E_T STEERS, E_KS JUDGES (controller ruling 2026-11-09).  STEER (read whichever this is): the MinΔE gate (dE), the Ladder's
        // |ΔE/E| hand-off (SetEnergy), the virial gate, the trace row and the observer, and through the rows the run's TREND checks
        // (charge slosh: Eee against its run minimum; order collapse: the site moment below 1 % of its peak, sustained) -- factor-scale
        // trends of a mixed D_in that follows the D_out's.  The site moment itself is D_out's on every route (see the E_T branch).  JUDGE (exact E_KS[D_out], refreshed where they judge): the iteration-1
        // refusal (below), the final E, the saved state's summary and the RelChecked assert (after the loop).  The GDM line search is
        // neither: it measures its own E(t=0).
        const bool useTaylor = !lineSearch && taylor && itsMixer->FockDensity(*itsCD)!=static_cast<const ρ*>(itsCD.get());
        if (useTaylor)
        {
            eb=*taylor;
            StampEntropy(eb, *itsOccPolicy);   // as TotalEnergy: -TS of THIS fill
            // THE SITE MOMENTS ARE THE ITERATE'S (D_out), on every driver.  E_T's breakdown is E[D_in]'s, so its moments were the
            // MIXED D_in's while a field mixer's row carried D_out's: the same NiO iteration 1 read m_site 2.48 under D-Pulay and
            // 0.076 under Kerker, with the identical D_out (0.0761) on both -- a reporting split misread as "Kerker erases the
            // magnetization" (OpenWork §3, 2026-11-12).  FREE: the residual just sampled D_out on the XC mesh, so SiteMoments'
            // own refresh of the mesh finds it done.  An observable, so it is not E_T's to approximate.
            eb.charge.siteMoments=itsHamiltonian->SiteMoments(itsCD.get());
            if (!energyIsTaylor)
            {
                qchem::report::Scope scf("scf");   // the SCF's own fact, one level in (D-REPORT-TREE-REVIEW, controller 2026-12-03)
                qchem::report::Set("energyPerIteration", "E_T = E[D_in] + Re Tr(F[D_in](D_out-D_in)): second order in D_out-D_in "
                                   "(a D-mixer's next Fock is not D_out); the final E is the exact E_KS[D_out]");
            }
        }
        else if (lineSearch && itsCDRefreshed)
        {   // the committed point was the line search's last evaluation: its refresh is this density's (DirectMinStep, itsCDRefreshed)
            eb=TotalEnergyRead(itsCD.get());
            itsCDRefreshed=false;
            assert(EnergyDensityIsTheOutput() && "SCF: the committed line-search energy is on a density that is not this iteration's C f C† output");
        }
        else
        {
            eb=TotalEnergy(itsCD.get());        // includes the Mermin −TS => E is the free energy A when smearing on
            assert(EnergyDensityIsTheOutput() && "SCF: the energy is evaluated on a density that is not this iteration's C f C† output");
        }
        energyIsTaylor=useTaylor;
        // THE SECOND-ORDER CLAIM, MEASURED (diagnostic energy_taylor): the exact E_KS[D_out] beside E_T.  The extra refresh at D_out
        // changes no number -- the next Fock refreshes at D_in again, and every memo underneath replays exactly.
        if (useTaylor && qchem::Diagnostics::Enabled("energy_taylor"))
        {
            const double EKS=TotalEnergy(itsCD.get()).GetTotalEnergy(), ET=eb.GetTotalEnergy();
            qchem::FormatGuard keep(cout);
            cout << "[energy_taylor] it " << itsIterationCount << std::setprecision(15) << " E_T " << ET << " E_KS " << EKS
                 << std::scientific << std::setprecision(6) << " gap " << std::fabs(ET-EKS) << " step " << eb.Diagnostic("TaylorStep")
                 << std::defaultfloat << endl;
        }
        RequirePin28(eb, itsIterationCount, itsMixer->HasGFilter(), lineSearch);
        ReportImposedGroup(eb.charge.xcGroupResidual, eb.charge.xcAdjointResidual, itsIterationCount);
        E=eb.GetTotalEnergy();
        dE=(E-Eold)/fabs(E);
        if (lineSearch && itsGeodesicTaken) itsHeldE0=HeldE0{E,itsCD,itsCDRefreshedWithBasis}; else itsHeldE0.reset();
        itsCDRefreshedWithBasis=false;   // the next geodesic's E(t=0) (DirectMinStep)
        itsAccelerator->SetEnergy(E); //the ladder gates its hand-off on the energy change
        FDmax=itsAccelerator->GetError();          // the worst block's [F,D]
        FD   =itsAccelerator->GetErrorPerOccupied(); // the stop measure [F,D]_occ (0 exactly when FDmax is)
        // AN EXACT 0 IS "NOT MEASURED" (R2.7's reading; controller 2026-12-20): a rung that computed no error of its own -- the fresh
        // DIIS rung a Ladder retreats onto, the row it retreats in -- reports 0.0, a dead value that looks like a perfect one.  From here
        // on the row carries NaN: the trace prints "unmeas.", the observer row and the run report read NaN (no verdict, never "met"),
        // Meets() fails it, the adaptive mixer gets no signal, and FDold keeps the last MEASURED value.  (An empty irrep's exact 0 is
        // not this: WorstIrrep takes the occupied blocks' max, so the whole reading is 0 only when no block was computed.)
        if (FDmax==0.0) FD=FDmax=std::numeric_limits<double>::quiet_NaN();
        // THE FIRST ROW OF AN EXACT RESUME MEASURES ITS OWN [F,D] (OpenWork [G7], lane S's r007 finding, lane A 2026-12-06).  The saved
        // D_in drove this Fock, and the restored orbitals diagonalise F[D_in] itself, so the accelerator's [F',D'] above is F read in its
        // own eigenbasis: roundoff by construction (r007: 3.4e-14, then 7.1e-6 at iteration 2 against a saved 8.1e-6).  MEASURED as a
        // false convergence: an Si state saved at [F,D] 4.3e-8, resumed with minFD 1e-11 and the Delta-rho gate off, printed "CONVERGED
        // iters=1" at 9.1e-15 without moving.  So the row's [F,D] is measured at the output it reports, [F[D_out],D_out] (one Fock build,
        // on this row only): the stationarity of the state the run would return.  The direct-min driver needs none of this: its step
        // builds the Fock from the orbitals' own density (DirectMinStep), so its accelerator error is already that measure.
        // NOTE the two measures differ by one Fock: this row reads [F[D_out],D_out], a later row (a mixed step) reads [F[D_in],D_in'] with
        // D_in' the orbitals F[D_in] gave -- both are the stationarity of a state the run holds, and at convergence they agree.  The
        // accelerator was told before the step that this row's error is roundoff (SeedRow): DIIS appends no entry, the Ladder tracks no
        // best and makes no hand-off on it.  It is never handed D_out's commutator beside F[D_in] (an inconsistent pair, lane B review).
        itsReturnedFD.reset();
        bool rowReadItsOutput=false;   // this row's [F,D] is already the returned state's (the two measurements below)
        if (exactResumeRow && !lineSearch)
        {
            rowReadItsOutput=true;
            const double roundoff=FD;
            const SCFAccelerators::FDReading r=FDRefreshedAt(itsCD.get());
            FD=r.perOccupied; FDmax=r.worstBlock;
            qchem::FormatGuard keep(cout);
            cout << "[restored state] iteration 1 [F,D] measured at D_out: " << std::scientific << std::setprecision(3) << FD;
            if (roundoff!=0.0) cout << " (the accelerator read " << roundoff << ": F[D_in] against the restored orbitals, roundoff when they are F[D_in]'s own)";
            else               cout << " (the accelerator took this row as a seed row: no error read)";
            cout << endl;
        }
        exactResumeRow=false;
        // A ROW WHOSE ACCELERATOR COMPUTED NO [F,D], AT THE POINT OF CONVERGING (lane B 2026-12-20, OOD-SOLID row 290): a Ladder that
        // RETREATS in this row (GDM declined a non-idempotent D', the fresh DIIS rung has no error yet) reports exactly 0.  On a warm
        // restore every other gate can already pass at iteration 1 (O2 Shared, mesh 50/17 -> 70/23), and R2.7 then THREW: convergence
        // declared on a dead gate.  So where the row would otherwise converge, the live [F,D] gate is MEASURED at the output the row
        // reports, [F[D_out],D_out] (one Fock build, this row only, as the exact-resume row above), before the mixer adapts the next
        // input.  Any other unmeasured row stays "unmeas." (NaN, above): it converges nothing, and costs no Fock build.
        const bool metBesideFD = Meets(ipar.MinΔρPerElectron, ChargeDensityChange) && Meets(ipar.MinΔE, fabs(dE))
                              && (!virialValid || Meets(ipar.MinVirial, fabs(eb.GetVirial()+idealVirial)));
        if (std::isnan(FD) && ipar.MinFD && !lineSearch && metBesideFD)
        {
            rowReadItsOutput=true;
            const SCFAccelerators::FDReading r=FDRefreshedAt(itsCD.get());
            FD=r.perOccupied; FDmax=r.worstBlock;
            qchem::FormatGuard keep(cout);
            cout << "[F,D] iteration " << itsIterationCount << ": the accelerator (" << itsAccelerator->Tag() << ") computed none on this "
                 << "row, which meets every other gate: measured at D_out " << std::scientific << std::setprecision(3) << FD << endl;
        }
        dFD=(FDmax-FDmaxOld);
        // THE ORDER PARAMETER (§9 diagnostic metric): the signed max-|μ| INTEGRATED site moment, read off the
        // breakdown the energy pass just filled (R1.0h) -- no probe, no second sampling.
        const bool   hasOrder = eb.charge.siteMoments.size()>0;
        const double order    = SignedMaxSiteMoment(eb.charge.siteMoments);
        // THE ROW (2026-10-31): built when the run prints a trace OR has an observer -- the console formats it, the observer
        // receives it, both from the ONE column list (RowColumns).  The cfg '*' needs the previous configuration in either case.
        std::optional<IterationTrace> tr;
        if (ipar.Verbose || itsObserver)
        {
            // "all fields, all cheap" is a CLAIM -- HomoLumo and OccupationsByBlock both walk every irrep's
            // spectrum and occupations, once per iteration, and nothing was measuring them.
            qchem::report::Phase censusPhase("trace"); qchem::report::Timed timed("scf: iteration trace + display (HomoLumo, cfg, columns)");
            // Build the full per-iteration trace (all fields, all cheap) and let the per-system display
            // virtual render its honest columns (item 2).  The cfg '*' flags an occupation change vs the
            // previous iteration (blank on iteration 1 -- there is no prior config to differ from).
            OccupiedConfiguration config = OccupationsByBlock(itsWaveFunction.get());
            // THE accel AND ρ_mix CELLS NAME WHAT PRODUCED THIS ITERATE (OpenWork §3, user 2026-11-03/04).  A direct-min iteration
            // whose geodesic was not taken fell back to a MIXED fixed-point step (ρ_mix is real, accel is not); a fixed-point step
            // diagonalised the accelerator's Fock only when it Extrapolated() -- otherwise the plain F'.  Either way the accel cell
            // reads "----"; it read DIIS on every pre-engage row and GDM on every fallback.
            const bool geodesic    = lineSearch && itsGeodesicTaken;
            const bool accelerated = lineSearch ? geodesic : itsAccelerator->Extrapolated();
            const GapInfo g=HomoLumo(itsWaveFunction.get());   // frontier spectrum for the gap column
            const double N=itsCD->GetTotalCharge();      // Tr(DS); normalise the grid-charge leak per electron
            tr=IterationTrace{ itsIterationCount, eb, itsMixer->GetRelax(),
                               itsMixer->Tag(), accelerated ? itsAccelerator->Tag() : "----", accelerated ? itsAccelerator->Count() : 0,
                               itsAccelerator->MinSV(),
                               FD, dFD, ChargeDensityChange, dE, idealVirial,
                               itsIterationCount>1 && AnElectronMoved(config,prevConfig),
                               geodesic ? itsLineT : std::numeric_limits<double>::quiet_NaN(), geodesic && itsLineFallback, geodesic,
                               (N!=0.0 ? eb.charge.lost/N : 0.0), itsMixer->HasGFilter(),
                               g.eHomo, g.eLumo, g.gap, g.haveHomo, g.haveLumo, g.metallic, g.hole,
                               hasOrder, order };
            tr->energyIsTaylor=energyIsTaylor;
            tr->lineOnFloor=geodesic && itsLineOnFloor;
            tr->FDmax=FDmax;
            if (NearNullColumn())
            {
                const NearNullFrontier nf=FrontierNearNull(itsWaveFunction.get(), *itsTraceColumns.nearNull, g);
                tr->nnW=nf.weight; tr->nnHole=nf.hole;
            }
            if (LambdaMinColumn())   // M3b: the iterate's own orbital Hessian, AFTER its fill (the facade's probe; display only)
            {
                const TraceColumns::LambdaMinCell c=itsTraceColumns.lambdaMin();
                tr->lambdaMin=c.value; tr->lambdaMinLoose=!c.converged;
            }
            FileErrorRow(itsTraceColumns.errors, tr->eb, tr->iteration);
            if (ipar.Verbose) DisplayColumns(cout, ipar, *tr);
            prevConfig=std::move(config);
        }
        if (itsObserver) itsObserver(MakeRow(ipar, *tr));
        // THE FIRST ENERGY MUST BE PHYSICAL (UnphysicalStop; the bound is the layout's, FirstEnergyRefusal).  Refused AFTER the row is
        // out, so the trace shows the number it was refused on; iteration 1 only -- a later excursion is the mixer's to recover.
        // E_T STEERS, E_KS JUDGES (controller ruling 2026-11-09): a refusal is a judgement on THIS iterate, so it reads the exact
        // E_KS[D_out] even where the row carries the first-order E_T -- at iteration 1 E_T is a few Ha off by construction (O2 HF:
        // 3.4 Ha), and a bound that happens to sit far from it would be luck, not design.  One extra refresh per run.
        if (itsIterationCount==1 && ipar.SmearingkT<=0.0 && !itsDegenerateFillsRead)   // a carried seed: the first fill's levels (a fact for the facade's policy)
            itsDegenerateFills=DegenerateIntegerFillsOf(itsWaveFunction.get(), std::max(ipar.MergeTol, 1e-8));
        const std::optional<EnergyBreakdown> judged = itsIterationCount==1 && energyIsTaylor
                                                    ? std::optional<EnergyBreakdown>(TotalEnergy(itsCD.get())) : std::nullopt;
        const EnergyBreakdown& ebJ = judged ? *judged : eb;
        if (std::string why; itsIterationCount==1 && !(why=FirstEnergyRefusal(ebJ, itsCD->GetTotalCharge())).empty())
        {
            std::ostringstream os;
            os << why << " (Etot " << std::setprecision(6) << ebJ.GetTotalEnergy() << ", Ekin " << ebJ["Kinetic"] << ", Eee " << ebJ["Eee"];
            if (judged) os << "; Etot is the exact E_KS[D_out], the row printed the first-order E_T " << eb.GetTotalEnergy();   // user 2026-12-18
            os << "), so the Hamiltonian "
               << "it was built from is broken: on a GPW run, an aliased raster that an ill-conditioned overlap amplifies, or a basis "
               << "the orthogonalization should have trimmed -- To fix this, please trim the basis (basis.autoTrim true with "
               << "an orthoTol > 0), or raise the rasters (state the accuracy target and let the conditioning size them)";
            itsUnphysicalStop=os.str();
            cout << "  *** SCF REFUSED at iteration 1: " << itsUnphysicalStop << " ***" << endl;
            itsIterationCount++;   // match the for-increment the break skips (the -- below assumes it ran)
            break;
        }
        // E DOES NOT DESCEND ALONG [F,D] (NoDescentStop): this iterate's line search said so; stopped AFTER the row is out, as the refusal above.
        if (!itsNoDescentStop.empty())
        {
            cout << "  *** SCF STOPPED at iteration " << itsIterationCount << ": " << itsNoDescentStop << " ***" << endl;
            itsIterationCount++;   // match the for-increment the break skips (the -- below assumes it ran)
            break;
        }
        // A mixer that ADAPTS its step (the linear D-mixer's [F,D]-keyed α) is told this step's signals and may re-mix the NEXT
        // Fock's D_in from this step's D_out.  The energy is not recomputed: it is E[D_out], which a re-damp does not touch
        // (2026-11-09; it used to be E of the re-mixed, non-idempotent D).  SKIPPED under direct-min: GDM/OT own the update.
        if (!lineSearch && itsAdaptive && std::isfinite(FDmax)) itsAdaptive->Adapt({E,FDmax,FDmaxOld}, *itsCD);   // an unmeasured row: no signal

        // Eoldold=Eold;
        Eold=E;
        if (std::isfinite(FDmax)) FDmaxOld=FDmax;   // Δ[F,D] and the next Adapt compare against the last MEASURED worst block
        // cout << "ChargeDensityChange    < ipar.MinΔρPerElectron " << (ChargeDensityChange < ipar.MinΔρPerElectron) << endl;
        // cout << "fabs(dFD)              < ipar.MinΔFD    " << (fabs(dFD)           < ipar.MinΔFD) << endl;
        // cout << "FD                     < ipar.MinFD   " << (FD                 < ipar.MinFD) << endl;
        // cout << "fabs(eb.GetVirial()+2) < ipar.MinVirial  " << (fabs(eb.GetVirial()+2) < ipar.MinVirial) << endl;
        // THE [F,D] ROUNDOFF FLOOR (OpenWork row 381, RULED 2026-12-20 option A): an all-electron state on an uncontracted core cannot
        // deliver an [F,D] below ~1e4 eps |E| (Xe ~1e-8), so a MinFD under that floor ran to the cap.  The gate is max(MinFD, floor), the
        // floor = calibrated rigorous roundoff bounds (SCFAccelerators::FDFloor).  MEASURED only where it can change the verdict: a
        // finite [F,D] above MinFD on a row that meets every other gate (iterate-keyed: no history).  Elsewhere MinFD is the gate as before.
        Gate fdGate=ipar.MinFD;
        std::optional<SCFAccelerators::FDFloor> rowFloor;
        if (ipar.MinFD && std::isfinite(FD) && FD>=*ipar.MinFD && metBesideFD && Meets(ipar.MinΔFD, fabs(dFD)))
        {
            rowFloor=FDFloorAt(itsCD.get());
            itsLastFDFloor=rowFloor;
            if (rowFloor->FloorGoverns(*ipar.MinFD)) fdGate=rowFloor->Gate(*ipar.MinFD);
        }
        itsConverged=  Meets(ipar.MinΔρPerElectron, ChargeDensityChange)
                 && Meets(ipar.MinΔFD,           fabs(dFD))
                 && Meets(ipar.MinΔE,            fabs(dE))      // relative total-energy change (default off)
                 && Meets(fdGate,                FD)
                 && (!virialValid ||                                       // V1.27: no gate when the theorem
                     Meets(ipar.MinVirial, fabs(eb.GetVirial()+idealVirial)))  //   does not hold (PP runs)
                  ;
        if (itsConverged) RequireLiveGates(FD, ipar.MinFD, itsIterationCount);
        // THE STATE THIS STOP WOULD RETURN MEETS THE GATE TOO, OR THE RUN GOES ON (ReturnedFD; user ruling 2026-12-27, option (b) of
        // doc/Records/ReturnedStateGate.md).  The row's FD belongs to the state its step started from.  The roundoff floor judges the
        // returned value as well: a state roundoff holds above MinFD would otherwise run to the cap.
        if (itsConverged && ipar.MinFD)
        {
            const SCFAccelerators::FDReading out = rowReadItsOutput ? SCFAccelerators::FDReading{FD,FDmax} : FDAtTheOutput();
            if (!(out.perOccupied<*fdGate) && !rowFloor)
            {
                rowFloor=FDFloorAt(itsCD.get());
                itsLastFDFloor=rowFloor;
                fdGate=rowFloor->Gate(*ipar.MinFD);
            }
            itsReturnedFD=ReturnedFD{out.perOccupied, out.worstBlock, *fdGate, rowReadItsOutput ? std::nullopt : std::optional<double>(FD)};
            itsConverged=itsReturnedFD->Met();
            if (!itsConverged)
            {
                qchem::FormatGuard keep(cout);
                cout << "[F,D] iteration " << itsIterationCount << ": the row reads " << std::scientific << std::setprecision(2) << FD
                     << ", but the state it made has " << itsReturnedFD->fd << ", over the gate " << itsReturnedFD->gate
                     << (itsIterationCount<ipar.NMaxIter ? ": going on" : ": NOT converged, no iteration left") << endl;
                qchem::report::Row miss("fdReturnedMisses");
                qchem::report::Set("iteration", itsIterationCount);
                qchem::report::Set("fdRow", FD);
                qchem::report::Set("fdReturned", itsReturnedFD->fd);
                qchem::report::Set("gate", itsReturnedFD->gate);
            }
        }
        if (itsConverged && rowFloor && rowFloor->FloorGoverns(*ipar.MinFD))
        {
            itsFDFloorAtStop=rowFloor;
            qchem::FormatGuard keep(cout);
            cout << "  converged at floor: [F,D] " << std::scientific << std::setprecision(3) << itsReturnedFD->fd << ", floor " << rowFloor->Floor()
                 << ", MinFD " << *ipar.MinFD << "  (floor = transform " << rowFloor->rigorousT << " x " << std::defaultfloat << rowFloor->etaT
                 << ")" << endl;
        }
        // THE J/K CONTRACTION'S SHARE, REPORTED NOT GATED (user ruling 2026-12-20, "(c) reported and warned, not deciding the stop."): said
        // once per Iterate, at the first row whose indicative J/K floor lies above the gate max(MinFD, transform floor); the facade files
        // the warning (policy FDFloorContraction).
        if (rowFloor && !itsContractionFloorSaid && rowFloor->ContractionMayFloorAbove(*ipar.MinFD))
        {
            itsContractionFloorSaid=true;
            qchem::FormatGuard keep(cout);
            cout << "  [F,D] J/K roundoff may hold [F,D] near " << std::scientific << std::setprecision(3) << rowFloor->IndicativeContractionFloor()
                 << " (bound " << rowFloor->rigorousJK << " x indicative " << std::defaultfloat << rowFloor->etaJKIndicative << std::scientific
                 << "), above the gate " << rowFloor->Gate(*ipar.MinFD) << ": reported, not gating" << endl;
        }
        // 0h MOM GUARD (doc/GPWPlan 0h): a MOM reference is TRUSTED, never verified -- a stale/wrong one
        // (the grid-continuation transfer; a reference captured mid-transient) pins an EXCITED state whose
        // signature is a PERSISTENT HOLE: an unoccupied ε sitting below an occupied ε, iteration after
        // iteration (measured: +0.754 Ha on NaF, the hole 0.36 Ha deep).  On 3 consecutive hole iterations,
        // RELEASE the reference (drop + re-arm the delayed-IMOM capture: aufbau fills for the settling
        // window, then a fresh reference from the now-physical occupied set) and VETO this iteration's
        // convergence so the run gets to relax into the recovered state.  Capped at 2 releases per run --
        // a hole that survives them is reported loudly below, never silently.
        if (ipar.UseMOM)
        {
            GapInfo g=HomoLumo(itsWaveFunction.get());
            holeRun = g.hole ? holeRun+1 : 0;
            if (holeRun>=ipar.Guard.HolePersistence && momReleases<ipar.Guard.MaxReleases)
            {
                std::cerr << "[MOM guard] PERSISTENT HOLE: unoccupied ε=" << g.eLumo << " sits "
                          << (g.eHomo-g.eLumo) << " Ha below occupied ε=" << g.eHomo
                          << " for " << ipar.Guard.HolePersistence
                          << " iterations -- the MOM reference pins a non-aufbau state. "
                          << "Releasing the reference (aufbau + delayed re-capture)." << std::endl;
                itsOccState.ReleaseReferences();   // R2.21: the references are the STATE's
                ++momReleases; holeRun=0;
                itsConverged=false;                          // the recovery needs further iterations
            }
        }
        if (!itsConverged) itsFDFloorAtStop.reset();   // a veto above (the MOM guard) takes the floor's stop back with it
        // LADDER EXHAUSTION STAGE-END (doc/SCFStrategyPlan.md "Ladder exhaustion bail-out";
        // SCFParams::StopOnAccelExhausted): the accelerator's hand-off trigger fired but no further rung
        // can engage (e.g. DIIS out of steam, GDM vetoed by smeared occupations).  Under the opt-in policy
        // (the annealed driver's non-final stages) every further iteration is the measured run-49 grind to
        // nowhere -- end the stage loudly; the next (colder) stage re-arms the ladder.
        if (!itsConverged && ipar.StopOnAccelExhausted && itsAccelerator->Exhausted())
        {
            cout << "  *** SCF stage END: accelerator ladder EXHAUSTED (hand-off fired, no engageable rung)"
                    " -- stopping this stage (StopOnAccelExhausted) ***" << endl;
            itsIterationCount++;   // match the for-increment the break skips (the -- below assumes it ran)
            exhaustedStop=true;
            break;
        }
        // RUN CONTROL (qchem.RunControl; OpenWork "Run control", user 2026-11-25): the END of the iteration is the one safe point --
        // the facade's hook applies the commands (threads, checkpoint) and answers whether to stop here.  Not on the converged one.
        if (!itsConverged && itsBoundaryHook && itsBoundaryHook(itsIterationCount))
        {
            itsIterationCount++;   // match the for-increment the break skips (the -- below assumes it ran)
            itsStoppedByControl=true;
            break;
        }
        // DisplayEigen();
    }
    // THE EXACT ENERGY AT THE END (controller ruling 2026-11-09): when the last iteration reported the first-order E_T, refresh
    // once at the converged D_out -- the final E, the saved state's summary, the cap message and every post-SCF consumer (the
    // grid audit, forces) read E_KS[D_out] and a Hamiltonian refreshed there, as before.  The gap is printed: it is the
    // second-order remainder, the one number that shows E_T was what it claims.
    std::optional<double> lastRowET;   // the last row's first-order E_T, for the stop messages (StopEnergyText)
    if (energyIsTaylor)
    {
        const double ET=E;
        lastRowET=ET;
        // A converged row was just judged at this density over the whole basis (FDAtTheOutput): its energy is a READ of that refresh.
        const bool refreshedAtOutput = itsConverged && itsReturnedFD && itsReturnedFD->rowFD;
        eb = refreshedAtOutput ? TotalEnergyRead(itsCD.get()) : TotalEnergy(itsCD.get());
        assert(EnergyDensityIsTheOutput() && "SCF: the final energy is evaluated on a density that is not the C f C† output");
        E=eb.GetTotalEnergy();
        energyIsTaylor=false;
        {
            qchem::report::Scope scf("scf");   // the SCF's own fact, one level in (D-REPORT-TREE-REVIEW, controller 2026-12-03)
            qchem::report::Set("energyTaylorGap", std::fabs(ET-E));
        }
        if (ipar.Verbose)
        {
            qchem::FormatGuard keep(cout);
            cout << "[energy] final E_KS[D_out] = " << std::defaultfloat << std::setprecision(13) << E << "  (the trace's first-order E_T: |E_T - E_KS| = "
                 << std::scientific << std::setprecision(2) << std::fabs(ET-E) << " Ha, second order)" << endl;
        }
    }
    // NEVER SILENT: whatever the recipe, a run that ENDS non-aufbau is reported (the honest instrument --
    // the old εH/εL line masked exactly this; doc/GPWPlan 0h).
    if (GapInfo g=HomoLumo(itsWaveFunction.get()); g.hole)
        std::cerr << "[MOM guard] WARNING: run ended NON-AUFBAU (unoccupied ε=" << g.eLumo << " below occupied ε="
                  << g.eHomo << ") -- excited-state energy; check the occupation recipe (MOM reference/smearing)."
                  << std::endl;
//             Etotal       2+V/K    Del(E)  Del(Ro) [F,D]   Nproj    SVMin   Bail      relax
// │ │                      (1e+05)  (1e-02) (2e-05) (2e-06) 
    itsIterationCount--;
    qchem::ReportSCFIterations(itsIterationCount);   // the convergence panel's IterationBudget counts every Iterate
    // THE STOP IN BOTH MEASURES (OpenWork row 386): the gate's [F,D]_occ and the worst block's [F,D], once per Iterate, while both are
    // in use (a reader compares an old stop with a new one; anchordiff and the conversion of stated MinFDs read this line).
    // At the state the run RETURNS when its last row met every gate (ReturnedFD), else the last row's own, read before its step.
    const double fdStop=itsReturnedFD ? itsReturnedFD->fd : FD, fdMaxStop=itsReturnedFD ? itsReturnedFD->fdMax : FDmax;
    qchem::report::Set("fdAtStop", fdStop);
    qchem::report::Set("fdMaxAtStop", fdMaxStop);
    qchem::report::Set("fdAtStopReadAt", itsReturnedFD ? "the returned state" : "the last row, before its step");
    if (itsReturnedFD && itsReturnedFD->rowFD) qchem::report::Set("fdLastRow", *itsReturnedFD->rowFD);
    {
        qchem::FormatGuard keep(cout);
        cout << "[F,D] at stop: " << std::scientific << std::setprecision(3) << fdStop << " per occupied orbital ";
        if (itsReturnedFD) cout << "at the returned state (gate " << std::setprecision(1) << itsReturnedFD->gate << std::setprecision(3) << "), ";
        else               cout << "on the last row, before its step, ";
        cout << fdMaxStop << " worst block";
        if (itsReturnedFD && itsReturnedFD->rowFD) cout << "; the last row read " << *itsReturnedFD->rowFD << " before its step";
        cout << endl;
    }
    // The error/epsilon estimates at the final energy, all of them: one block on the console, and in the record.
    if (const auto& e=itsTraceColumns.errors; e.target>0.0 && !e.sources.empty())
    {
        const qchem::report::Section final("errorOverEps");
        qchem::report::Set("target", e.target, {.unit="Ha", .precision=3});
        for (ErrorSource s : e.sources)
            if (const auto Ha=eb.ErrorEstimate(s))
                qchem::report::UpsertRow("final", "approximation", {{"approximation",ErrorName(s)},{"estimate (Ha)",*Ha},{"ratio",*Ha/e.target},{"over",!(*Ha<=e.target)}});
    }
    // AN SCF THAT ENDS AT ITS CAP IS REPORTED (qchem.SCFCap; user 2026-10-29: "All SCF tests should fail if they hit max
    // iterations") -- the test mains make it a failure of the running test; a production driver installs no hook.
    if (!itsConverged && !exhaustedStop && !itsStoppedByControl && itsUnphysicalStop.empty() && itsNoDescentStop.empty())
    {
        std::ostringstream os;
        auto gate=[](const Gate& g){std::ostringstream o; if (g) o << std::scientific << std::setprecision(2) << *g; else o << "off"; return o.str();};
        os << "the SCF ended at its iteration cap (NMaxIter " << ipar.NMaxIter << ") UNCONVERGED: last drho/N "
           << std::scientific << std::setprecision(2) << ChargeDensityChange << " (gate " << gate(ipar.MinΔρPerElectron) << "), [F,D] "
           << fdStop << (itsReturnedFD ? " at the returned state" : "") << " (gate " << gate(ipar.MinFD);
        if (itsLastFDFloor) os << ", roundoff floor " << itsLastFDFloor->Floor();
        os << "), " << StopEnergyText(E, lastRowET)
           << " -- assert convergence with gates the run can meet, or wrap a deliberately bounded loop in qchem::BoundedSCF";
        qchem::ReportSCFCapHit({ipar.NMaxIter, ChargeDensityChange, fdStop, E, os.str()});
    }
    // The print width from the LARGEST energy term's integer digits.  |Een|, floored at 1: a GPW Een can be POSITIVE (Al, Na: the local
    // PP's repulsive part), and log10 of a negative is a NaN whose size_t is UB (the NaN trap, doc/Records/FPTrap.md site 5).
    size_t nprec=12,ndigits=size_t(std::log10(std::max(std::abs(eb["Een"]),1.0)))+1,w=1+ndigits+1+nprec;
    nprec-=ndigits;
    if (ipar.Verbose)
    {
        qchem::FormatGuard keep(cout);
        cout << "----------------------------------------------------------------------------------------------------------" << endl;
        // cout << "ndigits=" << ndigits << " nprec=" << nprec << endl;
        cout << "Energy    Breakdown  "
        << "Total: " << std::fixed << setw(w) << setprecision(nprec) << eb.GetTotalEnergy() << "  "
        << "Kinetic: " << std::fixed << setw(w) << setprecision(nprec) << eb["Kinetic"] << "  "
        << "Potential: " << std::fixed << setw(w) << setprecision(nprec) << eb.GetPotentialEnergy() << endl;
        cout << "Potential Breakdown  "
        << "Een  : " << std::fixed << setw(w) << setprecision(nprec) << eb["Een"] << "  "
        << "Eee    : " << std::fixed << setw(w) << setprecision(nprec) << eb["Eee"] << "  "
        << "Eex      : " << std::fixed << setw(w) << setprecision(nprec) << eb["Exc"] << endl;
        if (eb.Diagnostic("EenNL")!=0.0)   // PP runs only: the diagnostic V_loc/V_NL split of Een (Een is the total)
            cout << "Een       Breakdown  "
            << "Eloc : " << std::fixed << setw(w) << setprecision(nprec) << eb["Een"]-eb.Diagnostic("EenNL") << "  "
            << "EenNL  : " << std::fixed << setw(w) << setprecision(nprec) << eb.Diagnostic("EenNL") << endl;
        cout << "Virial               V/K  : " << std::fixed << setw(w) << setprecision(11) << eb.GetVirial() << "  ";
        if (eb["Exc"]!=0.0)
            cout << "Eee/Exc: " << std::fixed << setw(w) << setprecision(nprec) << eb["Eee"]/eb["Exc"] << "  " ;
        if (eb["RestMass"]!=0.0)
            cout << "RestMass : " << std::fixed << setw(w) << setprecision(nprec) << eb["RestMass"] ;
        cout << endl;
        DisplayEigen();
    }

    // (The basis-usage heat map is NOT requested from here any more -- V1.14: the WF announces it from its own
    //  FillOrbitals, so the record's scf.basisUsage.usage is the last fill's, and the iterator tells nobody to report.)

    // The previous working density is read only INSIDE the loop, after each step's install has refreshed it, so it is dead
    // here.  Released, because the caller's next act is usually to take the converged density OUT (a third generation of
    // n×n density matrices): with this one held, the end of a stage was the plane-wave run's memory peak (2026-10-25).
    itsOldCD.reset();
    return !ipar.MinΔρPerElectron || ChargeDensityChange <= *ipar.MinΔρPerElectron;
}

template <class T> void tSCFIterator<T>::CapLinearStepForDirectMin(const SCFParams& ipar, const std::string& why)
{
    SCFParams capped=ipar;
    capped.StartingRelaxRo=std::min(ipar.StartingRelaxRo, ipar.DeclinedDirectMinRelax);
    capped.MaxRelaxRo     =std::min(ipar.MaxRelaxRo,      ipar.DeclinedDirectMinRelax);
    capped.MinRelaxRo     =std::min(ipar.MinRelaxRo,      capped.MaxRelaxRo);
    itsMixer   =CreateMixer(capped, itsBS, itsCD.get());
    itsAdaptive=dynamic_cast<qchem::DensityMixing::tAdaptiveMixer<T>*>(itsMixer.get());
    SeatDMSource(*itsMixer, itsCD);
    HandOff({itsAccelerator->Tag(), "mixed fixed-point steps", why}, false);
    itsDeclinedRelaxApplied=true;
}

// One direct-minimization step: build the Fock, compute each accelerator's geodesic step,
// then a backtracking line search along the geodesic (the first fraction from 1 that lowers
// the total energy is accepted) -- no density mixing.  Falls back to a diagonalizing
// iteration in the seed step (before the accelerators have orbitals).
template <class T> typename tSCFIterator<T>::cd_t tSCFIterator<T>::DirectMinStep(double Ecur, double mergeTol, double energyNoise)
{
    // The STABLE degradation, shared by every non-geodesic exit: drive the Fock from the MIXED density and
    // fold the result back, so a step the geodesic cannot take becomes an ordinary mixed fixed-point step
    // rather than an unmixed diagonalize (which runs away when ill-conditioned).  α=1 (LinearMixer
    // passthrough) => molecular direct-min unchanged.
    // SAFE ONLY WHEN THE ACCELERATOR HOLDS NO LIVE STEP: DoSCFIteration calls NextOrbitals(), and a minimizer
    // with a computed step TAKES it there (GDM: OrbitalsAt(1.0,true)).  Both call sites below satisfy that --
    // one because ComputeStep FAILED, the other because an exhausted RejectStep armed a forced diagonalize.
    itsGeodesicTaken=false;   // set only where a geodesic step is committed: every other exit is a mixed fixed-point step
    itsLineT=std::numeric_limits<double>::quiet_NaN(); itsLineFallback=false; itsLineOnFloor=false;
    auto mixedStep=[&](const char* why)
    {
        // The FALLBACK is a whole fixed-point step taken inside a direct-min iteration, so it must be
        // visible as one: without this bucket a stalled geodesic silently doubles the iteration's cost.
        qchem::report::Timed timed("scf: direct-min MIXED fallback step (whole fixed-point step)");
        // RE-SEAT FIRST (OpenWork §3, 2026-10-27): the geodesic steps moved D without passing through Mix, so a FIELD mixer's
        // running field is still its LAST mix's -- at a restart the restored state -- and a Fock driven from it jumped the run
        // back there (NaF SR2 Γ, GDM from a loose state: +2.6 mHa at [F,D] 3e-7, three times in 60 iterations, silently).
        HandOff({"GDM", "one MIXED fixed-point step from the current D", why}, /*reseat*/true);
        RecordNextFockInput();
        itsWaveFunction->DoSCFIteration(*itsHamiltonian, itsMixer->FockDensity(*itsCD));
        itsWaveFunction->FillOrbitals(*itsOccPolicy, mergeTol);
        cd_t fresh(itsWaveFunction->MakeChargeDensity());
        itsMixer->Mix(*fresh, *itsCD);                   // fold ρ_out into ρ_in (itsCD drove this Fock)
        SeatDMSource(*itsMixer, fresh);                  // the exact rho_out, for XC (see LoopDriver)
        return fresh;
    };
    // THE GRADIENT IS F AT THE GEODESIC'S OWN START (OpenWork [G7] "An EXACT RESUME of an unconverged state onto the GDM rung starts
    // with a zero gradient", lane A 2026-12-05).  The line search below moves the ORBITALS from t = 0, whose own density D(0) is the
    // wave function's; the step direction must be F[D(0)] read in those orbitals.  The working density is that D(0) after a geodesic
    // commit or a mixed fallback (both install MakeChargeDensity()), but NOT after an exact resume (the saved D_in, while the orbitals
    // diagonalise F[D_in]: F[D_in] in its own eigenbasis is a gradient of ZERO by construction -- LiCoO2 ball 4: [F,D] 3.7e-14 against
    // a true 1.44e-4, the energy floor switched on, 24 rejected trials, a STALLED mixed step) nor after a fixed-point step (the mixed /
    // extrapolated density, the Ladder's hand-off).  So the Fock is built from D(0) itself, which becomes the working density: on the
    // plain GDM path that is the same density, rebuilt once (a D product, cheap beside the Fock it feeds).
    cd_t mixedIn=itsCD;   // the working density this iteration was entered with (a fixed-point step's MIXED D_in), kept for a bail
    // THE STEP'S FOCK READS THE LAST [F,D] TRIAL'S REFRESH when this step starts where that trial was committed (OpenWork [G7] "GDM below
    // the energy floor"; user ruling 2026-12-07 on the face): the trial refreshed the Hamiltonian over the whole basis AT the committed
    // density, and D(0) is that density bit for bit (the same orbitals, before ComputeStep rotates them), so the committed object stays
    // the working density and the Fock is a Read -- one collocation and one integrate-back saved.  Anything else refreshes.
    cd_t d0(itsWaveFunction->MakeChargeDensity());
    const bool readFock = itsHeldE0 && itsHeldE0->fockRefreshed && d0->GetChangeFrom(*itsHeldE0->cd)==0.0;
    SetWorkingCD(readFock ? itsHeldE0->cd : std::move(d0));
    bool stepped=false;
    {
        std::optional<qchem::Hamiltonian::tHamiltonianAt<T>> H;
        if (readFock)
            H.emplace(itsHamiltonian->Read(itsBS, itsCD.get()));
        else
        {   // the same eager refresh the fixed-point path runs -- see tBlocked_WF::DoSCFIteration for why
            qchem::report::Phase censusPhase("refresh"); qchem::report::Timed timed("scf: eager refresh (density-derived, k-independent)");
            H.emplace(itsHamiltonian->RefreshFor(itsBS, itsCD.get()));
        }
        stepped=itsWaveFunction->BuildFockAndComputeSteps(*H);
    }
    // Seed / bail: no geodesic this step (normally pre-empted by CanLineSearch() -> FixedPointDriver, but
    // reachable if [F,D] jumps above EngageBelowFD between that check and the fresh Fock).
    // A BAIL RETURNS TO THE MIXED D_in (OpenWork §3D "Standalone GDM: two atom findings", Rn LDA cold start, lane A 2026-12-06).  The
    // engage gate is read at the fixed-point row's D_in, but the geodesic starts at D(0) = D_out, the UNMIXED diagonalisation: on a
    // heavy atom far from the answer [F,D] there is many times larger (Rn SAD: 7.3 at D_in, 105 at D_out).  The mixed fallback from
    // D_out then threw away the damping the waiting steps had built (relax 0.25): an undamped jump each time the gate opened, a
    // 2-cycle of [F,D] 13 <-> 30 for 60 iterations, and no geodesic step ever taken.  So a bail mixes from the density the iteration
    // was entered with, as the fixed-point step it replaces would have.
    if (!stepped)
    {
        SetWorkingCD(std::move(mixedIn));
        // A RESTORED STAGE'S BAIL IS A WAIT (lane S 2026-12-16, controller; CLAUDE.md restart rule: on a restart a declined or waiting GDM
        // runs linear steps at 0.2-0.3): the fallback's step is the capped one, set before it mixes.  A COLD stage keeps today's step.
        // MEASURED: LiCoO2 PBE+U k222 DZVP's restored stage bailed at iteration 2 ([F,D] 3.57, gate 1.0) and mixed at relax 1.0 into a
        // sign-flipped gap (voltage box 20261216-222306).
        if (itsStageCarried && !itsDeclinedRelaxApplied && itsAdaptive && itsMixer->GetRelax()>itsStageParams.DeclinedDirectMinRelax)
        {
            std::ostringstream why;
            why<<"a RESTORED stage's direct minimiser bailed ([F,D] above its engage gate): its fallback step is linear mixing capped at relax "
               <<std::min(itsStageParams.MaxRelaxRo, itsStageParams.DeclinedDirectMinRelax)<<" (not "<<itsMixer->GetRelax()<<")";
            CapLinearStepForDirectMin(itsStageParams, why.str());
        }
        return mixedStep("no geodesic step (seed, or [F,D] above the engage threshold)");
    }
    // The DIRECTION phase: every block built its gradient above; a direction may span blocks (GDM's Joint partition), so the
    // accelerator chooses it now, once all of them exist, and hands each block its part (qchem.SCFAccelerator.Internal.GDMDirection).
    itsAccelerator->ComputeDirection();

    // THE LINE-SEARCH REFERENCE MUST BE MEASURED IN THE TRIALS' OWN OCCUPATION CONVENTION.
    // \a Ecur is the PREVIOUS iteration's energy, and that iteration may have filled by a different rule --
    // a mixed/diagonalizing step fills by Fermi μ or MOM overlap, whereas the held trials below fill the
    // geodesic BLOCK.  Those are different states at the same orbitals, so E(0) != Ecur and the whole E(t)
    // curve sits at an offset that has nothing to do with the step: comparing `Et < Ecur` across that
    // boundary compares two conventions and rejects every t.  MEASURED on MnO -- the offset is +14.5 Ha, and
    // it survived holding the occupation precisely BECAUSE holding it is what changes the convention.
    // So: take E(t=0) under the SAME held fill as the reference.  One extra energy evaluation per direct-min
    // step, against 12 per line search.  The iterator's REPORTED energy may still step up once when a leg
    // changes convention (fractional -> integer occupation); that jump is honest and belongs to the hand-off,
    // not to the minimizer, which from here on descends monotonically in its own convention.
    // The trials fill under the HELD policy (keep the geodesic's own occupied block -- V1.11 inc 5): a
    // POLICY object wrapping the run's (shared IMOM clocks + the -TS aggregate), not a bool.
    qchem::HeldOccupationPolicy<T> held(*itsOccPolicy);
    itsWaveFunction->MoveOrbitals(held,0.0,false,mergeTol);
    // THE LAST DENSITY THE HAMILTONIAN WAS REFRESHED AT by this search (an E(t) or an [F,D] trial).  When the committed t is that trial, the
    // row's energy READS that refresh instead of building the same density again (itsCDRefreshed; OpenWork [G7] "GDM below the energy
    // floor", lane A 2026-12-07: a floor iteration built 6 densities, two of them repeats).
    cd_t lastRefreshed;
    bool lastWithBasis=false;   // ...over the whole basis (an [F,D] trial): the next step's Fock may then Read it
    itsCDRefreshed=false;
    // E(t = 0) IS ALREADY KNOWN after a committed geodesic step: this search starts AT the committed point, under the same held fill, and
    // the row just evaluated its energy (itsHeldE0).  The carried E is used only when the t = 0 density just built IS the committed one
    // (one D product, no collocation): the GDM aufbau re-pick, run inside BuildFockAndComputeSteps above, swaps columns into the occupied
    // block, so t = 0 can sit on another manifold (lane B review 2026-12-07).  Measured after any other step (a mixed fallback, a
    // fixed-point hand-off, a stage's first step), where the convention may differ (above), and whenever t = 0 moved.
    // "IS" is equality up to ROUNDOFF, not bit equality: ComputeStep rotates each block's occupied columns to pseudo-canonical form, a
    // unitary within the block that leaves D unchanged in exact arithmetic and moves it by a few ε‖D‖ in floating point (MEASURED, Si
    // k222 resume: ‖ΔD‖_F 2.1-3.1e-15 on every carried step, so an exact == never carries).  A re-pick moves a whole orbital: ‖ΔD‖_F
    // ≥ √2 × its occupation, O(1).  The gate sits between the two, sized to the roundoff of the rotation (kSameDensityRoundoff).
    cd_t cd0(itsWaveFunction->MakeChargeDensity());
    const double dD0 = itsHeldE0 ? cd0->GetChangeFrom(*itsHeldE0->cd) : 0.0;
    const bool carryE0 = itsHeldE0 && dD0 <= kSameDensityRoundoff*std::sqrt(cd0->Dot(*cd0));
    if (qchem::Diagnostics::Enabled("gdm_trace") && itsHeldE0)
        std::cout << "[gdm] t=0 vs committed D: |dD|_F " << dD0 << " of |D|_F " << std::sqrt(cd0->Dot(*cd0))
                  << (carryE0 ? " -- E(0) carried" : " -- E(0) measured") << std::endl;
    const double E0 = carryE0 ? itsHeldE0->E
                    : [&]{ qchem::report::Phase censusPhase("linesearch"); qchem::report::Timed timed("scf: line-search energy E(t) (density build + all terms)");
                           lastRefreshed=cd0; lastWithBasis=false;
                           return itsHamiltonian->RefreshFor(nullptr, cd0.get()).GetTotalEnergy().GetTotalEnergy()
                                + itsOccPolicy->EntropyTerm(); }();
    const bool trace=qchem::Diagnostics::Enabled("gdm_trace");
    if (trace && std::fabs(E0-Ecur)>1e-6)
        std::cout << "[gdm] convention shift: E(t=0) held = " << E0 << " vs previous-iteration E = " << Ecur
                  << " (offset " << (E0-Ecur) << " Ha) -- descending against the HELD reference" << std::endl;
    // One energy on the geodesic at the trial orbitals just moved to.
    // ★ THE LINE SEARCH'S OWN PRICE, and it went unmeasured because it does NOT go through the iterator's TotalEnergy() helper --
    // it calls the Hamiltonian directly, so the "scf: total energy" bucket never saw it.  Up to 12 of these per direct-min
    // iteration (plus one for the line minimum), each one a full composite-density BUILD plus every energy term
    // (doc/ParallelAndOraclePlan.md 1.1(a)).  Minimize the FREE energy A=E−TS under smearing (MoveOrbitals refilled, so
    // GetEntropyTerm is current); GetEntropyTerm()=0 with no smearing => molecular direct-min unchanged.  GPWPlan1 4b.
    auto lineEnergy=[&]
    {
        qchem::report::Phase censusPhase("linesearch"); qchem::report::Timed timed("scf: line-search energy E(t) (density build + all terms)");
        cd_t cdt(itsWaveFunction->MakeChargeDensity());                //std-managed (no freed-address reuse)
        lastRefreshed=cdt; lastWithBasis=false;
        return itsHamiltonian->RefreshFor(nullptr, cdt.get()).GetTotalEnergy().GetTotalEnergy()+itsOccPolicy->EntropyTerm();
    };
    // RESOLVED DESCENT (a named calibration, lane B's review 2026-12-06).  A line search LEARNS (step memory, kappa) only from an accept
    // that lowered E by at least ResolvedDescentSigmas x sigmaE: the parabola's curvature error scales like sigmaE / (drop), so a drop
    // of a few sigmaE "measures" a noise kappa (LiCoO2 ball 4: a 4.6e-13 Ha drop, 0.14 sigmaE, read kappa 8.6e3 against 7.5 one step
    // before), and a branch on a noise-sized number flips with the thread count.  A margin of 10 puts the kappa error under ~10%;
    // the last LEARNING accept there dropped 1.1e-9 Ha = 340 sigmaE.  Anything below is UNRESOLVED (see below).
    constexpr double ResolvedDescentSigmas=10.0;
    // THE ENERGY FLOOR (OpenWork 3D, lane B 2026-12-02; controller ruling: switch the CRITERION, never add a slack to E).  Measured on
    // NaF Gamma: the line-search energy carries ~1e-13 Ha of evaluation noise, and below [F,D] ~2e-7 no step can lower E by more than
    // that, so `E(t) < E0` was decided by noise -- it accepted full steps that GREW [F,D] x1.47 along a stiff mode, backtracked on noise
    // and stalled, and the stage left its plateau (2e-7..2e-6, gate 1e-7) by chance after up to 81 iterations.  So: the rigorous bound
    // (GDMEnergyFloorFD) evaluated with the calibrated sigmaE (SCFParams::GDMEnergyNoise x eps_mach x |E|), combined HERE and only here;
    // at or below it a trial is accepted on the DECREASE of the gate's own measure, [F,D] (a Fock build per trial, side-effect free:
    // FDAt), and E has NO vote.  A first build kept an E veto (refuse Et > E0 + sigmaE); MEASURED on Si k222's uniform-XC
    // restored stage (GPW_Si.k222_Imp_EnergyRunSwitchesToBeckeWhenUniformStalls_Long, 2026-12-02) E(t)-E0 rose LINEARLY in t, +50 sigmaE
    // at t = 1, while [F,D](1) = 0.20 [F,D](0): there E's slope disagrees with F at the 1e-12 level (the uniform feed samples E and
    // Vxc differently), so the veto forced t = 1/64 and an 18-step crawl (8 -> 24 iterations).  The SCF's answer is the stationary
    // point of F, which [F,D] measures; E's drift over the floor steps is recorded (EnergyFloorRecord::eDrift) and reported.
    // Above the floor, nothing changes.
    const double G0=itsAccelerator->GetError();   // [F,D] at the current D: this iteration's BuildFockAndComputeSteps fed it
    double floorFD=0.0, sigmaE=0.0, gapUsed=0.0, capacity=0.0;
    // E's evaluation noise, the calibrated half of the floor below, defined at ANY gap: the no-descent stop (after the search) margins on it
    // too, where a hole or a closed gap gives the floor no bound to evaluate.
    const double sigmaENoise = energyNoise>0.0 ? energyNoise*std::numeric_limits<double>::epsilon()*std::fabs(E0) : 0.0;
    if (energyNoise>0.0)
    {
        const GapInfo gi=HomoLumo(itsWaveFunction.get());
        if (gi.haveHomo && gi.haveLumo && !gi.metallic && !gi.hole && gi.gap>0.0)
        {
            capacity = itsWaveFunction->GetSpinGroup()==SpinGroup::Polarized ? 1.0 : 2.0;
            sigmaE   = sigmaENoise;   // the calibrated half
            gapUsed  = gi.gap;
            // THE CURVATURE IS MEASURED, NOT ASSUMED (OpenWork [G7] LiCoO2, lane A 2026-12-05).  The bound's Hessian model is the
            // gap, g*Delta; the line search MEASURES the real curvature along the step it takes: the model step is t = 1, so a line
            // minimum at t* says the curvature is 1/t* times the model's.  MEASURED on LiCoO2 PBE+U Gamma ball 4 (restored, gdm_trace):
            // t* = 0.133, then a descent only at t = 2e-3 (kappa ~ 7.5 .. 500: the Hartree / +U response the gap model omits), then
            // 24 trials with E flat to 0 at [F,D] 5.9e-6 -- above the gap-model floor 1.25e-6, so E kept a vote it could not use.
            // kappa = max(1, 1/t*) of the last LINE MINIMUM taken (itsStepCurvature) scales Delta: it is an INPUT to the rigorous bound
            // (the curvature it assumes), not a correction of it; the hand-off line and the EnergyFloor record print it.
            floorFD  = GDMEnergyFloorFD(capacity, itsStepCurvature*gapUsed, sigmaE);       // the rigorous half, evaluated
        }
    }
    // ...or MEASURED: an E-path accept that lowered E by less than ResolvedDescentSigmas x sigmaE (below) shows E cannot judge here, whatever the bound
    // predicts (LiCoO2 ball 4: at [F,D] 5.9e-6, above the kappa-scaled bound 3.4e-6, the search halved to t 1.3e-4 for a 4.6e-13 drop).
    const bool onFD = G0>0.0 && (G0<=floorFD || (itsENoiseLimited && sigmaE>0.0));
    auto trialFD=[&]
    {
        cd_t cdt(itsWaveFunction->MakeChargeDensity());
        lastRefreshed=cdt;
        lastWithBasis=true;
        return FDRefreshedAt(cdt.get()).worstBlock;   // G0's measure: GDM's energy floor is a per-block bound
    };
    // DIAGNOSTIC gdm_fdscan (OpenWork [G7] "GDM below the energy floor converges LINEARLY", lane A 2026-12-06): on a floor step, print
    // [F,D](t)/[F,D](0) and (E(t)-E0)/sigmaE along this step's direction at fixed t, before the search.  Trial moves only (the search
    // below moves the orbitals again), so it changes no number; it costs a Fock build and an energy per point.
    if (onFD && qchem::Diagnostics::Enabled("gdm_fdscan"))
    {
        qchem::FormatGuard keep(std::cout);
        std::cout << "[gdm scan] [F,D](0)=" << std::scientific << setprecision(3) << G0 << "  kappa=" << itsStepCurvature
                  << "  floorMemory=" << itsFloorMemoryT << std::endl;
        for (double ts : {2.0, 1.5, 1.0, 0.75, 0.5, 0.375, 0.25, 0.125, 0.0625})
        {
            itsWaveFunction->MoveOrbitals(held,ts,false,mergeTol);
            const double Es=lineEnergy(), Gs=trialFD();
            std::cout << "[gdm scan] t=" << std::fixed << setprecision(4) << ts << "  [F,D](t)/[F,D](0)=" << std::scientific
                      << setprecision(4) << Gs/G0 << "  (E(t)-E0)/sigmaE=" << setprecision(2) << (Es-E0)/sigmaE << std::endl;
        }
    }
    double prevBest=1e300;   // best(E_t) of the PREVIOUS rejected attempt -- the scale-invariance probe
    for (;;)
    {
        // STEP MEMORY (OpenWork [G7], lane A 2026-12-05): start the halving at the t the last search accepted, not at the model's 1.
        // On a cell whose curvature is far above the gap model's every search used to walk down from t = 1 again (LiCoO2: 3, 9, 12
        // halvings, each a full density build + every energy term); the floor path's t = 0.5 row paid its t = 1 trial every iteration.
        // The floor path keeps its own memory: a tiny E-judged t says nothing about an [F,D]-judged step, and would trap it.
        // The floor path starts no further than 1/kappa: [F,D] is the GRADIENT, and along the line its linear model g(t) = g0 (1 - kappa t)
        // vanishes there.  MEASURED (Si k222 pilot re-convergence, SolidSession.SessionSizesItsRastersOnMatrixElements): kappa 3.48, the
        // E path's last line minimum at t* 0.29; the floor path then took t = 0.5 every step, |1 - 1.74| = 0.74, and [F,D] fell only
        // 20% per iteration (10 iterations against 8).
        // Once the floor path has taken a step it starts at the t its [F,D] line minimum committed (below): the minimum moves from step
        // to step along the CG directions (Si: t ~0.35-0.5, then ~1), so the 1/kappa start only seeds the FIRST floor step.
        const double t0 = !onFD ? itsLineMemoryT : itsFloorMemoryT>0.0 ? itsFloorMemoryT : std::min(1.0, 1.0/itsStepCurvature);
        double t=t0, Et=0, best=1e300; int k=0; bool found=false;
        double E2t=0.0;   // E at the previous, REJECTED trial (= 2t once k > 0): the third point of the parabola below
        double Gt=0.0, G2t=0.0;   // the floor path's [F,D] at the trial t and at the previous, rejected one (2t once k > 0)
        for (;k<12;k++)
        {
            if (k>0) { E2t=Et; G2t=Gt; }
            itsWaveFunction->MoveOrbitals(held,t,false,mergeTol);   //trial, ON the geodesic
            if (!onFD)
            {
                Et=lineEnergy();
                best=NanMin(best,Et);
                if (Et<E0) { found=true; break; }
            }
            else
            {   // at the floor: [F,D] decides alone, and E, which has no vote, is not evaluated (see above)
                Gt=trialFD();
                best=NanMin(best,Gt);   // on the floor path best is the lowest [F,D] tried: the STALLED test below reads it
                if (trace)
                {
                    qchem::FormatGuard keep(std::cout);
                    std::cout << "[gdm] floor trial t=" << std::scientific << setprecision(2) << t << "  [F,D](t)/[F,D](0)=" << Gt/G0 << std::endl;
                }
                if (Gt<G0) { found=true; break; }
            }
            t*=0.5;
        }
        // DIAGNOSTIC (env GPW_GDMTRACE): did the geodesic line search find a DESCENT (some t lowers Ecur) or
        // fall through all 12 backtracks?  A variational E with a correct geodesic MUST descend for small
        // enough t; a FALLBACK whose best(Et−Ecur) is at the E noise floor is that floor, while one that is
        // ORDERS above it means E(t) does not even tend to E(0) -- a discontinuity, i.e. the occupation
        // jumped branch between trial points (MnO: +1.45e+01 Ha at t=2.4e-4).  The two are worth telling
        // apart by eye, which is why the number is printed and not just the verdict.
        if (trace)
        {
            qchem::FormatGuard keep(std::cout);
            std::cout << "[gdm] " << (found ? "DESCENT " : "FALLBACK") << " t=" << std::scientific << setprecision(2)
                      << t << " k=" << k << (onFD ? "  best [F,D]/[F,D](0)=" : "  best(Et-E0)=") << (onFD ? best/G0 : best-E0) << "  (from t0=" << t0 << ", kappa=" << itsStepCurvature
                      << ", floor " << floorFD << ")" << std::endl;
        }
        // E DOES NOT DESCEND ALONG [F,D]: STOP (OpenWork "Under an inconsistent H, GDM has no exit", lane A 2026-12-21; user 2026-12-21: "It
        // should stop and say \"E does not descend along [F,D]: suspect H ≠ dE/dD\"").  Every trial failed to lower E.  At the SMALLEST
        // trial (12 halvings below the start) the step is deep in its linear regime, and the accelerator states its first-order change
        // exactly (LinearΔE: 2 g w Re<g_ov, H> times the fraction moved, derived at its declaration).  The measured curvature kappa (the
        // model's quadratic term, kappa t / 2 of the linear one along a model step) is kept in the prediction, so the model drop is
        //   drop(t) = -LinearΔE(t) (1 - kappa t / 2).
        // A consistent H descends there by drop(t) up to E's noise.  When the model promises at least ResolvedDescentSigmas x sigmaE (the
        // named calibration above: the margin a descent must clear to be RESOLVED) and E did not go down at all, F is not the derivative of
        // the energy the search measures (doc/Pins.md pin 32a).  MEASURED (LiCoO2 PBE+U k222 TZV2P trim at a coarse pairRoutingEps
        // 1.47e-4, cloud 20261217-122109): without this the search bailed STALLED onto a mixed step, [F,D] rose 2.3e-4 -> 8.4e-2, and the
        // [F,D]-acceptance mode then took t = 0 to the cap.  Keyed on this iterate only: its trials, its slope, its sigmaE.  The floor path
        // (onFD) is exempt by design: there E has no vote.
        // THE PREDICTION NEEDS F AT THE SEARCH'S OWN START: F was built at the working density (itsCD), and the GDM aufbau re-pick (inside
        // BuildFockAndComputeSteps, after that build) can swap a whole orbital into the occupied block, so t = 0 then sits on another
        // manifold and F is not dE/dD there -- the slope is a stale one, not a broken H.  MEASURED (DZVP_Si.LDA_M3_GDM_ARepickedStepMeasuresItsE0,
        // the Si LDA triplet's re-picks): a predicted 2.1e-8 Ha drop against +4.8e-10 at t 1.6e-4, right after a re-pick.  So the stop
        // judges only a search whose start IS the Fock's density, to the roundoff of the pseudo-canonical rotation (kSameDensityRoundoff,
        // the carried E(0)'s gate above).
        const bool fockIsTheStarts = cd0->GetChangeFrom(*itsCD) <= kSameDensityRoundoff*std::sqrt(cd0->Dot(*cd0));
        if (!found && !onFD && fockIsTheStarts && sigmaENoise>0.0 && std::isfinite(Et))
        {
            const double tMin=2.0*t;   // the last trial: the loop halved once more after it
            if (const std::optional<double> lin=itsAccelerator->LinearΔE(tMin))
            {
                const double firstOrder=-*lin;
                const double drop=firstOrder*(1.0-0.5*itsStepCurvature*tMin);
                if (drop>=ResolvedDescentSigmas*sigmaENoise)
                {
                    std::ostringstream os;
                    os << "E does not descend along [F,D]: suspect H ≠ dE/dD -- at the line search's smallest trial t " << std::scientific
                       << std::setprecision(3) << tMin << " the step predicts a drop of " << drop << " Ha (first order " << firstOrder
                       << " Ha, measured curvature kappa " << std::defaultfloat << itsStepCurvature << std::scientific << "), E moved "
                       << std::showpos << (Et-E0) << std::noshowpos << " Ha, sigmaE " << sigmaENoise << " Ha (a resolved drop clears "
                       << std::defaultfloat << ResolvedDescentSigmas << " sigmaE), at [F,D] " << std::scientific << G0
                       << ": the Fock matrix is not the derivative of the energy it reports (doc/Pins.md pin 32a) -- To fix this, please run "
                       << "the per-term finite-difference gate (H against dE/dD, HamiltonianForces.EachTermsHAgainstItsEnergysDGradient_*) "
                       << "to find the term whose F and energy disagree";
                    itsNoDescentStop=os.str();
                    if (trace) std::cout << "[gdm] NO DESCENT: " << itsNoDescentStop << std::endl;
                    itsWaveFunction->MoveOrbitals(held,0.0,false,mergeTol);   // rewind the trials: the iterate is the search's start
                    return cd0;
                }
            }
        }
        // THE LINE MINIMUM (lane A 2026-11-13, controller ruling (a); doc/SCFRobustnessPlan.md B6(a)).  Halving alone lands on a
        // FIXED FRACTION of the model step, never on the line minimum, and Polak-Ribiere CG needs a near-exact line minimum to stay
        // conjugate: without it CG degrades towards steepest descent and crawls.  MEASURED on the Mn-O dimer (panel #15): 48 of 58
        // steps rejected t = 1 and took t = 0.5, while the line minimum sat at t* ~ 0.37; the parabola cut the descent onto the
        // first plateau from ~100 iterations to 16.  When halving had to reject at least once (k > 0), the three energies
        // E(0) > E(t) < E(2t) BRACKET a minimum, and the parabola through them names t*: one more energy evaluation.
        // SAFEGUARD: the halving step t is kept (the FALLBACK, reported) when the parabola is not convex, its t* falls outside the
        // bracket (0, 2t), or E(t*) is not below E(t).  k == 0 (the model step already descends) takes t = 1 as before: an
        // extension that doubles t while E falls was measured INERT on the dimer's plateau (the direction, not the step, limits it).
        itsLineT=std::numeric_limits<double>::quiet_NaN(); itsLineFallback=false; itsLineOnFloor=false;
        if (found && onFD)
        {   // THE SWITCH, recorded for the facade's policy row and announced once per stage, with the bound, the calibration and the result.
            if (!itsEnergyFloor.fired)
            {
                itsFloorStartE=E0;
                itsEnergyFloor={.fired=true, .iteration=itsIterationCount, .fd=G0, .bound=floorFD, .sigmaE=sigmaE,
                                .calibration=energyNoise, .gap=gapUsed, .capacity=capacity, .onFD=0, .eDrift=0.0,
                                .curvature=itsStepCurvature, .unresolved=itsENoiseLimited ? itsUnresolvedDrop : -1.0};
                std::ostringstream why;
                if (G0>floorFD)
                    why<<std::scientific<<std::setprecision(3)<<"MEASURED: the last E-path accept lowered E by only "<<itsUnresolvedDrop
                       <<" Ha < "<<std::defaultfloat<<ResolvedDescentSigmas<<std::scientific<<" sigmaE "<<sigmaE<<" Ha, at [F,D] "<<G0<<" (above the predicted floor "<<floorFD<<"): E cannot judge a step here.  ";
                why<<std::scientific<<std::setprecision(3)<<"[F,D] "<<G0<<(G0<=floorFD ? " <= " : " vs ")<<"the energy floor sqrt(2 g kappa Delta sigmaE) = "<<floorFD
                   <<" (g "<<std::defaultfloat<<capacity<<std::scientific<<", Delta "<<gapUsed<<" Ha, kappa "<<std::defaultfloat<<itsStepCurvature
                   <<" the measured step curvature over the gap model's"<<std::scientific<<", sigmaE = "<<std::defaultfloat<<energyNoise
                   <<std::scientific<<" eps|E| = "<<sigmaE<<" Ha): no step can lower E by more than its noise";
                HandOff({"GDM energy line search", "acceptance on the [F,D] decrease (E has no vote)", why.str()}, false);
            }
            ++itsEnergyFloor.onFD;
            itsEnergyFloor.eDrift=E0-itsFloorStartE;   // what E did over the floor steps before this one (reported, never gated)
            // THE [F,D] LINE MINIMUM (OpenWork [G7] "GDM below the energy floor converges LINEARLY", lane A 2026-12-06).  Accepting the
            // first trial that lowers [F,D] took a FIXED step, so the stage contracted at whatever that step gave: MEASURED (gdm_fdscan,
            // the Si Dispersion deck's pilot re-convergence) 0.59, 0.40, 0.73, 0.74, 0.74, 0.75 per step at t = 1/kappa = 0.30, while along
            // the same directions [F,D] bottomed out at 0.39 (t ~0.35) and then 0.18-0.28 (t ~1).  The gradient is linear in t near the
            // minimum, so ||[F,D]||^2 is a PARABOLA in t (there: the fit through t = 0, 0.30, 0.50 named t* 0.34 and ratio 0.38, read 0.39 at
            // 0.375); the NORM is a V, which is why a secant on the norm alone failed.  Three points name it: t = 0 and this trial, plus the
            // rejected 2t when the search halved, else one more trial at the secant zero of the norm, t/(1 - r), kept inside [1.5t, 4t]
            // (a model step, not a measured curvature: the parabola below decides).  Its vertex is tried only when the model promises
            // at least 20% below the better of the two, and the step commits at the lowest [F,D] MEASURED, so a poor model costs one
            // Fock and never a worse step.  CG is kept: plain steepest descent measured slower (16 vs 12 iterations there, 8 vs 5 on the
            // gradient re-stage).
            // [F,D] here is the WORST irrep's max over blocks, so ||[F,D]||^2 is the max of several parabolas: the model is exact only
            // while one block leads, and the commit at the lowest MEASURED value is what keeps a block change harmless.
            {
                constexpr double MinModelGain=0.8;   // the vertex's predicted ||[F,D]||^2 must be below 0.8 of the best measured to be tried
                constexpr double MaxFloorT=GDMMaxFloorT;   // the scan's range: no floor step past twice the model's
                // TIES (lane B review): two trials whose [F,D] differ by roundoff only (another thread count re-orders the sums) must
                // commit the same t, so a larger t wins only when it is lower by more than this relative margin.
                constexpr double TieMargin=1e-8;
                auto lowerAtLargerT=[](double rLarge, double rSmall) { return rLarge<rSmall*(1.0-TieMargin); };
                const double rA=Gt/G0;
                double tB, rB;
                if (k>0) { tB=2.0*t; rB=G2t/G0; }   // the rejected trial: rB >= 1 > rA
                else
                {   // the secant zero of the norm, kept inside [1.5t, 4t] and the scan's range.  Near the top of that range the clamp
                    // collapses it onto t (t = 2 gave tB = t, a 0/0 model, lane B review): probe BELOW instead, at t/2.
                    tB=std::min(MaxFloorT, std::clamp(t/(1.0-rA), 1.5*t, 4.0*t));
                    if (tB<1.25*t) tB=0.5*t;
                    itsWaveFunction->MoveOrbitals(held,tB,false,mergeTol);
                    rB=trialFD()/G0;
                    best=NanMin(best,rB*G0);
                }
                const bool aIsLo = t<tB;
                const double rLo=aIsLo ? rA : rB, rHi=aIsLo ? rB : rA;
                double tBest=lowerAtLargerT(rHi,rLo) ? std::max(t,tB) : std::min(t,tB), rBest=std::min(rA,rB);
                // q(s) = 1 + b s + a s^2 through (t, rA^2) and (tB, rB^2).  Two trials that read the SAME [F,D] (the trust radius caps
                // both steps at one geometry, lane B review) carry no curvature: no model then.
                const bool distinct = std::fabs(rA-rB) > TieMargin*std::max(rA,rB);
                const double qa=(rA*rA-1.0)/t, qb=(rB*rB-1.0)/tB;   // = b + a s at s = t, tB
                const double a=distinct ? (qb-qa)/(tB-t) : 0.0, b=qa-a*t;
                double tS=std::numeric_limits<double>::quiet_NaN(), rS=std::numeric_limits<double>::quiet_NaN();
                if (a>0.0)
                {
                    const double s=-b/(2.0*a), qs=1.0+b*s+a*s*s;
                    if (s>0.0 && s<=MaxFloorT && qs<MinModelGain*rBest*rBest)
                    {
                        tS=s;
                        itsWaveFunction->MoveOrbitals(held,tS,false,mergeTol);
                        rS=trialFD()/G0;
                        best=NanMin(best,rS*G0);
                        const bool sWins = tS>tBest ? lowerAtLargerT(rS,rBest) : !lowerAtLargerT(rBest,rS);
                        if (sWins) { tBest=tS; rBest=std::min(rS,rBest); }
                    }
                }
                if (trace)
                {
                    qchem::FormatGuard g(std::cout);
                    std::cout << "[gdm] [F,D] LINE MINIMUM  t " << std::scientific << setprecision(2) << t << " -> " << rA << ",  t " << tB
                              << " -> " << rB;
                    if (std::isfinite(tS)) std::cout << ",  vertex t " << tS << " -> " << rS;
                    else std::cout << ",  vertex not tried" << (!distinct ? " (the two trials tie)" : a>0.0 ? " (no 20% gain predicted, or out of range)" : " (not convex)");
                    std::cout << ":  committed t " << tBest << " ([F,D] x " << rBest << ")" << std::endl;
                }
                t=tBest;
            }
        }
        // A REMEMBERED start that descends at once has no bracket: probe 2t (while 2t <= the model's 1).  Still lower, take it -- the
        // memory grows back toward the model step; higher, it brackets the minimum for the parabola below, as a rejected 2t does.
        bool bracketed = k>0;
        bool lineMinimum=false;   // t is the parabola's vertex: the only accept whose 1/t MEASURES the curvature (see below)
        if (found && k==0 && !onFD && 2.0*t<=1.0)
        {
            itsWaveFunction->MoveOrbitals(held,2.0*t,false,mergeTol);
            const double E2=lineEnergy();
            if (trace)
            {
                qchem::FormatGuard g(std::cout);
                std::cout << "[gdm] MEMORY probe 2t=" << std::scientific << setprecision(2) << 2.0*t << "  E(2t)-E(t)=" << (E2-Et)
                          << (E2<Et ? "  lower: taken (the memory grows)" : "  higher: brackets the line minimum") << std::endl;
            }
            if (E2<Et) { t*=2.0; Et=E2; best=NanMin(best,E2); }
            else       { E2t=E2; bracketed=true; }
        }
        if (found && bracketed && !onFD)
        {
            const LineMinimum m=ParabolicLineMinimum(E0, t, Et, E2t);
            bool keep=m.ok;
            double Es=0.0;
            if (keep)
            {
                itsWaveFunction->MoveOrbitals(held,m.t,false,mergeTol);
                Es=lineEnergy();
                keep = Es<Et;
            }
            if (trace)
            {
                qchem::FormatGuard g(std::cout);
                std::cout << "[gdm] LINE MINIMUM t*=" << std::scientific << setprecision(3) << m.t << (m.ok ? "" : " (parabola refused)")
                          << (keep ? "  taken, E(t*)-E(t)=" : "  FALLBACK to the halving t, E(t*)-E(t)=") << (m.ok ? Es-Et : 0.0) << std::endl;
            }
            if (keep) { t=m.t; lineMinimum=true; } else itsLineFallback=true;
        }
        if (found) { itsLineT=t; itsLineOnFloor=onFD; }
        if (found)
        {   // the memory and the measured curvature for the NEXT search (a floor step measures no curvature: E had no vote)
            if (onFD) itsFloorMemoryT = t;   // the line minimum's t: the next floor step starts there
            else if (E0-Et<ResolvedDescentSigmas*sigmaE && sigmaE>0.0)
            {   // NOT RESOLVED (LiCoO2 ball 4, 2026-12-06): a descent no larger than E's noise teaches nothing.  Its parabola there read
                // t* 1.2e-4, kappa 8.6e3, and the raised floor then held every later step at t 1.2e-4 (10 iterations at [F,D] 5.9e-6).
                // So the memory and kappa are KEPT.  The stage hands the vote to [F,D] (itsENoiseLimited, onFD above) only when this
                // search HALVED (k > 0): E refused the start on noise and paid trials for it (LiCoO2: 10 halvings).  An unresolved drop
                // accepted at the first trial costs nothing, and the E path kept CG's pace there (Deck gradient test, Si: latching on a
                // t = 1 accept put the stage on a fixed t = 0.5 [F,D] path at 0.68 per step, 22 -> 32 iterations).
                const bool halvedOnNoise = k>0;
                if (halvedOnNoise) { itsENoiseLimited=true; itsUnresolvedDrop=E0-Et; }
                if (trace)
                {
                    qchem::FormatGuard g(std::cout);
                    std::cout << "[gdm] UNRESOLVED descent E0-E(t)=" << std::scientific << setprecision(2) << E0-Et << " < "
                              << ResolvedDescentSigmas << " sigmaE " << sigmaE
                              << ": memory and kappa kept" << (halvedOnNoise ? ", [F,D] judges from the next step (it halved on noise)" : "") << std::endl;
                }
            }
            else
            {   // a start in (1/2, 1) that descends at once cannot probe 2t (past the model step): return to the model step next time
                itsLineMemoryT = (k==0 && 2.0*t0>1.0) ? 1.0 : t;
                // kappa only from a LINE MINIMUM (lane B's review, 2026-12-05): a halving accept stops at the first t that lowers E,
                // so its 1/t only BOUNDS the curvature from above -- a noise-limited search halved to 2e-3 would read kappa 500 by
                // construction and raise the floor where E could still judge.  Any other accept keeps the last measured kappa.
                if (lineMinimum) itsStepCurvature=std::max(1.0, 1.0/t);
                if (trace)
                {
                    qchem::FormatGuard g(std::cout);
                    std::cout << "[gdm] memory t0 -> " << std::scientific << setprecision(2) << itsLineMemoryT << ", kappa "
                              << (lineMinimum ? "MEASURED (line minimum) = " : "kept (a halving accept only bounds it) = ")
                              << std::defaultfloat << itsStepCurvature << std::endl;
                }
            }
        }
        if (found)
        {
            itsWaveFunction->MoveOrbitals(held,t,true,mergeTol);    //commit at t
            itsGeodesicTaken=true;
            qchem::report::Timed timed("scf: line-search commit density");
            cd_t committed(itsWaveFunction->MakeChargeDensity());
            // The committed t was the last trial: hand back THAT density object, whose refresh the row's energy then reads.  Exact
            // equality of the two D's is the condition, so a commit that moved the orbitals differently never reads a stale refresh.
            if (lastRefreshed && committed->GetChangeFrom(*lastRefreshed)==0.0)
            {
                itsCDRefreshed=true;
                itsCDRefreshedWithBasis=lastWithBasis;
                return lastRefreshed;
            }
            return committed;
        }
        // NO DESCENT AT ANY BACKTRACK -- do NOT take the step.  Committing here (the behaviour through
        // 2026-08-09) made the method non-monotone BY CONSTRUCTION: `found` fed only the trace above, so a
        // failed search still moved the orbitals, and on MnO that committed a +14.5 Ha step whose blast
        // radius was five further iterations.  Instead, hand the rejection back to the accelerator (the
        // bail-out contract, tSCFAccelerator::RejectStep) and let IT decide whether a degraded direction is
        // worth another look.  Note the trials have already MOVED the orbitals -- MoveOrbitals mutates even
        // when commit=false, only the accelerator's history is gated on commit -- so a rewind to t=0 is
        // required before either exit; the geodesic at θ=0 is exactly the pre-step point.
        itsWaveFunction->MoveOrbitals(held,0.0,false,mergeTol); //rewind the trials
        // SCALE-INVARIANCE SHORT-CIRCUIT.  A step that merely overshoots gets BETTER as the trust radius
        // shrinks; a failure whose best(E_t) does not move is not about step LENGTH at all, and no further
        // backoff can help (measured on MnO before the held fill: seven rejections, best(E_t−E_cur) = +1.45e+01
        // every time, identical to three figures across six shrinks).  Each retry costs a full 12-point
        // backtrack -- ~12 Fock builds -- so stop asking as soon as the answer stops changing.
        // A NaN TRIAL (an E(t) or [F,D](t) that came out NaN: NanMin keeps it in best, where std::min dropped it, D-NAN-SWALLOW-PROD) is not
        // a step-length failure either: no backoff makes the energy finite, so it is said and the geodesic abandoned, as a stall is.
        if (std::isnan(best))
        {
            if (trace) std::cout << "[gdm] a NaN trial (E or [F,D] along the geodesic); abandoning the geodesic" << std::endl;
            itsAccelerator->RejectStep();
            while (itsAccelerator->RejectStep()) {}
            return mixedStep("line search met a NaN trial (E or [F,D] along the geodesic)");
        }
        const bool improved = best < prevBest - 1e-10*std::fabs(prevBest);
        const bool stalled  = (prevBest<1e299) && !improved;
        prevBest = std::min(prevBest,best);
        if (stalled)
        {
            if (trace) std::cout << "[gdm] STALLED (best unchanged under trust backoff -- not a step-length "
                                    "failure); abandoning the geodesic" << std::endl;
            itsAccelerator->RejectStep();   // still tell the accelerator, so it arms its forced diagonalize
            while (itsAccelerator->RejectStep()) {}   // ...and drive it to exhaustion, cheaply (no line search)
            return mixedStep("line search STALLED");
        }
        if (!itsAccelerator->RejectStep())
        {
            // EXHAUSTED.  By contract the accelerator has armed a diagonalizing step, so NextOrbitals()
            // will NOT re-take the rejected geodesic and the mixed fallback is now safe.
            return mixedStep("line search EXHAUSTED (trust radius below its floor)");
        }
        if (trace) std::cout << "[gdm] RETRY (direction rebuilt, trust shrunk)" << std::endl;
    }
}


template <class T> void tSCFIterator<T>::DisplayEigen() const
{
    itsWaveFunction->DisplayEigen();
}

// (KerkerSetup/KerkerUpdate/FockDensity moved into qchem.DensityMixing.DensityMixer -- the density-face
//  seam.  The iterator now builds a tDensityMixer at the top of Iterate and delegates via Mix/FockDensity.)

template <class T> bool tSCFIterator<T>::EnergyDensityIsTheOutput() const
{
    const auto out=itsWaveFunction->MakeChargeDensity();
    const double N=std::max(1.0, std::fabs(itsCD->GetTotalCharge()));
    return itsCD->GetChangeFrom(*out) <= 1e-10*N;
}

template <class T> EnergyBreakdown tSCFIterator<T>::GetEnergy() const
{
    return TotalEnergy(itsCD.get());
}

// The Hamiltonian's total energy for cd, plus the wavefunction's Mermin −TS stamped in (0 with no
// smearing) so GetTotalEnergy() reads the free energy A=E−TS.  doc/GPWPlan1.md 4b.
template <class T> EnergyBreakdown tSCFIterator<T>::TotalEnergyRead(const tDM_CD<T>* cd) const
{
    // TotalEnergy at a density the Hamiltonian was JUST refreshed at (tHamiltonian::Read: no refresh; a stale density THROWS).
    qchem::report::Phase censusPhase("energy"); qchem::report::Timed timed("scf: total energy, read at the last refresh (all terms)");
    EnergyBreakdown eb=itsHamiltonian->Read(nullptr, cd).GetTotalEnergy();
    StampEntropy(eb, *itsOccPolicy);
    return eb;
}

template <class T> EnergyBreakdown tSCFIterator<T>::TotalEnergy(const tDM_CD<T>* cd) const
{
    // Bucketed because a term's GetEnergy is real per-iteration work, not bookkeeping: the Hartree pairing
    // and the XC energies both live under here (doc/ParallelAndOraclePlan.md 1.1).
    qchem::report::Phase censusPhase("energy"); qchem::report::Timed timed("scf: total energy (all terms)");
    EnergyBreakdown eb=itsHamiltonian->RefreshFor(nullptr, cd).GetTotalEnergy();   // the Hamiltonian AT cd (OOD V1.41)
    StampEntropy(eb, *itsOccPolicy);   // the Mermin -TS: an energy, not in any eigenvalue
    return eb;
}

namespace
{
//! \brief F[D_in] AS A FIXED MATRIX: at a fixed density the Fock is a static operator, so the density's own static contraction
//! (\c tDM_CD::DM_Contract(tStatic_CC*)) computes \f$\mathrm{Tr}(D\,F[D_{in}])\f$ over every spin/k/irrep block, the real TRIM blocks
//! of a complex run included (their face is the \c tStatic_CC<double> base).  The blocks are assembled from the Hamiltonian AT D_in
//! (OOD V1.41: tHamiltonian::Read, a READ of the blocks this step's Fock refresh built, none rebuilt).  Each assembled block is handed
//! out as an owning \c ReadOnly (V-CACHED-TABLE-RETURN batch 3), so nothing is kept here.
template <class T> class FockAtDensity;
template <> class FockAtDensity<double> : public virtual qchem::ChargeDensity::tStatic_CC<double>
{
public:
    explicit FockAtDensity(const qchem::Hamiltonian::tHamiltonianAt<double>& H) : itsH(H) {}
    ReadOnly<hmat_t<double>> GetMatrix(const qchem::ChargeDensity::tobs_t<double>* bs, const Spin& s) const override
    { return ReadOnly<hmat_t<double>>(itsH.MakeMatrix(bs,s)); }
private:
    const qchem::Hamiltonian::tHamiltonianAt<double>& itsH;
};
template <> class FockAtDensity<dcmplx> : public virtual qchem::ChargeDensity::tStatic_CC<dcmplx>, public virtual qchem::ChargeDensity::tStatic_CC<double>
{
public:
    explicit FockAtDensity(const qchem::Hamiltonian::tHamiltonianAt<dcmplx>& H) : itsH(H) {}
    ReadOnly<hmat_t<dcmplx>> GetMatrix(const qchem::ChargeDensity::tobs_t<dcmplx>* bs, const Spin& s) const override
    { return ReadOnly<hmat_t<dcmplx>>(itsH.MakeMatrix(bs,s)); }
    ReadOnly<hmat_t<double>> GetMatrix(const qchem::ChargeDensity::tobs_t<double>* bs, const Spin& s) const override   // a real TRIM block (Step 3c-2)
    { return ReadOnly<hmat_t<double>>(itsH.MakeMatrix(bs,s)); }
private:
    const qchem::Hamiltonian::tHamiltonianAt<dcmplx>& itsH;
};
} // anon

// The [F,D] at cd with a fresh refresh over the whole basis (tSCFWaveFunction::FDAt takes the Hamiltonian AT cd; the iterator
// owns the refresh, user ruling 2026-12-07).
template <class T> SCFAccelerators::FDReading tSCFIterator<T>::FDRefreshedAt(const ρ* cd, const std::string& bucket)
{
    std::optional<qchem::Hamiltonian::tHamiltonianAt<T>> H;
    {
        qchem::report::Timed timed(bucket);
        H.emplace(itsHamiltonian->RefreshFor(itsBS, cd));
    }
    return itsWaveFunction->FDAt(*H);
}

template <class T> SCFAccelerators::FDReading tSCFIterator<T>::FDAtTheOutput()
{
    const bool committedHere = itsHeldE0 && itsHeldE0->cd==itsCD;   // this row committed a geodesic step
    const bool standsHere    = committedHere && itsHeldE0->fockRefreshed && !LambdaMinColumn();   // (that column's probe refreshes on its own)
    const SCFAccelerators::FDReading r = standsHere ? itsWaveFunction->FDAt(itsHamiltonian->Read(itsBS, itsCD.get())) 
                                                     : FDRefreshedAt(itsCD.get(), "scf: returned state's [F,D], its refresh (density-derived, k-independent)");
    if (committedHere) itsHeldE0->fockRefreshed=true;
    return r;
}

// NO REFRESH (controller 2026-12-20): the transform's bound reads the Fock this row's own measurement built (each block's itsF), and the
// terms' roundoff bound is a contraction of cd's own blocks (|ERI| x |D|), not a read of refreshed term state -- so a READ view of the
// Hamiltonian at cd carries everything, and no term rebuilds.
template <class T> SCFAccelerators::FDFloor tSCFIterator<T>::FDFloorAt(const ρ* cd)
{
    return itsWaveFunction->FDFloor(itsHamiltonian->Read(itsBS, cd));
}

template <class T> std::optional<EnergyBreakdown> tSCFIterator<T>::TaylorEnergy(const ρ& in, const tDM_CD<T>& out) const
{
    const auto* din=dynamic_cast<const tDM_CD<T>*>(&in);   // abstract -> abstract: a field mixer's ρ̃ has no D
    if (!din) return std::nullopt;
    qchem::report::Phase censusPhase("energyT"); qchem::report::Timed timed("scf: first-order energy E_T (E[D_in] + Tr F[D_in](D_out-D_in))");
    // E[D_in]: the Hamiltonian is ALREADY refreshed at D_in (this step's Fock), so this is a READ, no refresh: RefreshFor(itsBS, D_in)
    // rebuilt every Fock block at the density they were just built for (BuildBlocks always rebuilds) -- a whole second GPW
    // integrate-back per step, hidden by the gather memo (lane G census 2026-12-05: Si Γ, 20 of that memo's 22 hits).  Read()
    // (user ruling 2026-12-05) keeps the blocks this step's Fock built, stamped with D_in; the stamp check throws if they were
    // built for another density.
    const auto H=itsHamiltonian->Read(itsBS, din);
    EnergyBreakdown eb=H.GetTotalEnergy();
    // Re Tr(F[D_in] ΔD), ΔD = D_out - D_in formed by the density's own arithmetic (one contraction, one block assembly).
    auto dD=out.MakeCopy();
    dD->Axpy(-1.0, *din);
    const FockAtDensity<T> F(H);
    const double first=RequireFace<tDM_CD<T>>(*dD, "SCFIterator (the first-order energy)", "the density step").DM_Contract(static_cast<const qchem::ChargeDensity::tStatic_CC<T>*>(&F));
    eb.Add("FirstOrder", first, EnergyRole::Potential);   // NAMED: the Taylor step from E[D_in] to E_T, never a term of E_KS
    eb.AddDiagnostic("TaylorStep", std::sqrt(dD->Dot(*dD)));   // ‖D_out - D_in‖_F: the expansion step the remainder is second order in
    return eb;
}



//====================================================================================================
//  PER-SYSTEM ITERATION DISPLAY (doc/GPWPlan1.md item 2)
//
//  The base layout is MOLECULAR ({#, Etotal, [F,D], Δ[F,D], Δρ, 2+V/K, ρ_mix, accel, cfg} + the optional
//  QCHEM_DIAGNOSTICS=frontier block); SolidSCFIterator overrides both virtuals for the solid/PP layout.  The
//  shared column WRITERS below (WriteRowPrefix / WriteMixAccelCfg / WriteGapColumn) are reused by both, so
//  the two layouts differ only in the physics columns they insert (virial vs ΔE+gap).
//====================================================================================================

// --- Column-width constants: the header labels and the value rows share these, so they line up exactly
//     regardless of the UTF-8 label glyphs (Δ, ρ, ε are multi-byte but one display column). --------------
namespace { enum : int { W_ITER=3, W_E=20, W_FD=10, W_DELTA=10, W_RHO=9, W_VIR=10, W_LOST=10, W_MIX=13, W_ACC=7, W_SV=8, W_LS=6, W_CFG=3, W_GAP=9, W_ORD=12, W_XCR=7, W_SAMP=9, W_ERR=8, W_WORST=14, W_NNW=8, W_LMIN=10 }; }

// Display width of a UTF-8 string (counts leading bytes only, so Δ/ρ/ε each count as one column).
static size_t VisWidth(const std::string& s)
{ size_t n=0; for (unsigned char c : s) if ((c&0xC0)!=0x80) ++n; return n; }
// Right-/left-justify a label to a given DISPLAY width (setw counts bytes, which mis-pads UTF-8 labels).
static std::string PadR(const std::string& s, int w){ int v=(int)VisWidth(s); return v>=w ? s : std::string(w-v,' ')+s; }
static std::string PadL(const std::string& s, int w){ int v=(int)VisWidth(s); return v>=w ? s : s+std::string(w-v,' '); }

// One convergence threshold as it appears in the header sub-line, e.g. "(1e-07)".
static std::string Thresh(double t)
{ std::ostringstream os; os << "(" << std::scientific << setprecision(0) << t << ")"; return os.str(); }

// Header cells matching the row layouts (same widths + separators as WriteRowPrefix / WriteMixAccelCfg).
// THE ENERGY COLUMN SAYS WHAT EACH ROW HOLDS (user 2026-12-18: "Its header should say E_T plainly"): under a D-mixer a row is the
// first-order Taylor E_T = E[D_in] + Re Tr(F[D_in](D_out-D_in)), elsewhere (a pass-through step, a field mixer, the GDM line search)
// the exact E_KS[D_out], and one table can hold both (a Ladder's DIIS rows, then its GDM rows).  So the header names both, the legend
// under it says which letter is which, and every row ends its energy cell with its kind: T or K.  Read as "1 Ha below the answer"
// on LiCoO2 TZV2P (OpenWork §3 "An iteration column that says BASIS CONDITIONING vs GRIDS": row -185.49, E_KS -183.476).
static const char* const kEnergyHead  ="E_T | E_KS";
static const char* const kEnergyLegend="T: E_T  K: E_KS";
static void WriteHeadPrefix(std::ostream& os)          // " #   E_T | E_KS   [F,D]   [F,D]max"
{ os << PadR("#",W_ITER) << " " << PadR(kEnergyHead,W_E) << " " << PadR("[F,D]",W_FD) << " " << PadR("[F,D]max",W_FD) << " "; }
static void WriteHeadMixAccelCfg(std::ostream& os, bool lineSearch)     // "ρ_mix  accel  svMin  [t_ls]  cfg"
{ os << " " << PadL("ρ_mix",W_MIX) << " " << PadL("accel",W_ACC) << " " << PadL("svMin",W_SV);
  if (lineSearch) os << " " << PadL("t_ls",W_LS);
  os << " " << PadR("cfg",W_CFG); }
// The threshold sub-line's lead: blank under #, the energy column's T/K legend under its header, so each (thresh) sits under its column.
static void WriteThreshLead(std::ostream& os)
{ os << PadR("",W_ITER) << " " << PadR(kEnergyLegend,W_E) << " "; }

// The frontier gap column: ε_LUMO−ε_HOMO (honestly negative for a hole), with a compact flag -- 'h' a
// non-aufbau HOLE, 'm' a partial-occupancy (near-degenerate/metallic) frontier -- else blank.
template <class T> void tSCFIterator<T>::WriteGapColumn(std::ostream& os, const IterationTrace& tr) const
{
    os << " ";
    if (tr.haveHomo && tr.haveLumo) os << std::scientific << setw(W_GAP) << setprecision(2) << tr.gap;
    else                            os << PadR("----",W_GAP);
    os << ' ' << (tr.hole ? 'h' : tr.metallic ? 'm' : ' ');
}

template <class T> void tSCFIterator<T>::WriteHeadOrder(std::ostream& os) const
{
    if (itsHamiltonian->GetSpinGroup()!=SpinGroup::Polarized) return;
    os << " " << PadR("m_site",W_ORD);
}

// --- THE COLUMN LIST (V1.27) -----------------------------------------------------------------------
// The molecular and solid traces used to be two hand-written layouts duplicating a shared skeleton and
// differing in four places.  Now each VARIABLE column is one ColumnData carrying its three cells together
// (label, tolerance, per-iteration value), a layout is the LIST it accumulates, and the base emits all
// three lines from that one list -- so a column can no longer exist in the header and be missing from the
// tolerance line.  A subclass picks the ORDER by when it delegates to its base.
namespace {

using Scale=IterationCell::Scale;
constexpr double kNoValue=std::numeric_limits<double>::quiet_NaN();

// --- THE INVARIANT FRAME (2026-10-31: these were the fixed writers WriteRowPrefix / WriteMixAccelCfg / WriteGapColumn /
//     WriteOrderColumn; each is now one cell of the same list, its text writer the old writer's exact output, so the console
//     is unchanged -- SCFTrace.*ConsoleIsTheGoldenTrace) ----------------------------------------------------------------------
//! The row's energy (fixed, 12 dp) and its KIND, T (the first-order E_T) or K (the exact E_KS[D_out]): the number and the letter
//! share the old cell's width, so the columns after it do not move.  Sets the fixed float field itself, as the old row prefix did
//! before "#".  The key stays "Etotal" (the observer's \c IterationRow::energyIsTaylor carries the kind).
ColumnData EtotalCol()
{
    return {"Etotal", W_E, std::nullopt,
            [](std::ostream& os, const IterationTrace& tr)
            {os.setf(ios::fixed,ios::floatfield);
             os << setw(W_E-2) << setprecision(12) << tr.eb.GetTotalEnergy() << ' ' << (tr.energyIsTaylor ? 'T' : 'K') << ' ';},
            [](const IterationTrace& tr){return tr.eb.GetTotalEnergy();}};
}
//! [F,D]: THE STOP MEASURE [F,D]_occ, the RMS orbital gradient per occupied orbital over every block (SCFAccelerators::OccupiedNorm,
//! OpenWork row 386) -- every accelerator, Null included, measures each block (OrbitalGradient).  The gated column: MinFD reads it.
ColumnData FDCol(const SCFParams& p)
{
    return {"[F,D]", W_FD, p.MinFD,
            [](std::ostream& os, const IterationTrace& tr)
            {if (std::isnan(tr.FD)) os << PadR("unmeas.",W_FD) << " ";   // the accelerator computed none on this row (never a bare 0)
             else os << std::scientific << setw(W_FD) << setprecision(2) << tr.FD << " ";},
            [](const IterationTrace& tr){return tr.FD;}, Scale::Log, true};
}
//! [F,D]max: the WORST block's \f$\|[F',D']\|_F\f$, the accelerators' own measure (their engage gates, the ladder, the adaptive mixer);
//! no gate.  Printed beside the stop measure while both are in use (OpenWork row 386: the old stop measure, so a reader can compare).
ColumnData FDMaxCol()
{
    return {"[F,D]max", W_FD, std::nullopt,
            [](std::ostream& os, const IterationTrace& tr)
            {if (std::isnan(tr.FDmax)) os << PadR("unmeas.",W_FD) << " ";
             else os << std::scientific << setw(W_FD) << setprecision(2) << tr.FDmax << " ";},
            [](const IterationTrace& tr){return tr.FDmax;}, Scale::Log, false};
}
//! ρ_mix: "Lin 1.00" (Lin/Ker/Pul + α) -- or "----" under direct-min (GDM/OT own the density update; NO mixing).
ColumnData MixCol()
{
    return {"ρ_mix", W_MIX, std::nullopt,
            [](std::ostream& os, const IterationTrace& tr)
            {
                std::ostringstream mix;
                if (tr.lineSearch) mix << "----";
                else mix << tr.mixTag << " " << std::fixed << setprecision(2) << tr.relax;   // "Ker 0.45"
                os << " " << PadL(mix.str(),W_MIX);
            },
            [](const IterationTrace& tr){return tr.lineSearch ? kNoValue : tr.relax;}};
}
//! accel: tag[:count], e.g. "DIIS:3" -- the number is the count (DIIS projection depth), absent when not meaningful.
ColumnData AccelCol()
{
    return {"accel", W_ACC, std::nullopt,
            [](std::ostream& os, const IterationTrace& tr)
            {std::ostringstream acc; acc << tr.accelTag; if (tr.accelCount>0) acc << ":" << tr.accelCount; os << " " << PadL(acc.str(),W_ACC);},
            [](const IterationTrace& tr){return tr.accelCount>0 ? double(tr.accelCount) : kNoValue;}};
}
//! svMin: the DIIS history's conditioning -- what SVTol is compared against.  Judge it against the [F,D] column: B scales as
//! [F,D]², so svMin ≪ [F,D]² is a DEPENDENT history that the absolute SVTol did not prune (see tSCFAccelerator::MinSV).
//! "----" when the live accelerator keeps no history.
ColumnData SvCol()
{
    return {"svMin", W_SV, std::nullopt,
            [](std::ostream& os, const IterationTrace& tr)
            {
                std::ostringstream sv;
                if (std::isnan(tr.accelMinSV)) sv << "----";
                else                           sv << std::scientific << setprecision(1) << tr.accelMinSV;
                os << " " << PadL(sv.str(),W_SV);
            },
            [](const IterationTrace& tr){return tr.accelMinSV;}, Scale::Log};
}
//! cfg: '*' when the occupied configuration changed since the previous iteration (1, else 0).
//! t_ls: the committed geodesic step's t, as a fraction of the model (diagonal-Hessian) step -- 1.00 when the model step
//! descended, the parabola's t* when halving bracketed a line minimum, and the halving t flagged 'h' when the line minimum's
//! safeguard fired (not convex, outside the bracket, or not lower); all in (0, 1].  A step [F,D] judged (GDM's floor path, below the
//! energy floor) is flagged 'f' and lies in (0, GDMMaxFloorT].  "----" on a row that took no geodesic.  Shown only on a
//! run whose accelerator may line-search (GDM, a ladder with a GDM rung).
ColumnData LineCol()
{
    return {"t_ls", W_LS, std::nullopt,
            [](std::ostream& os, const IterationTrace& tr)
            {
                std::ostringstream c;
                if (std::isnan(tr.lineT)) c << "----";
                else                      c << std::fixed << setprecision(2) << tr.lineT << (tr.lineFallback ? "h" : tr.lineOnFloor ? "f" : "");
                os << " " << PadL(c.str(),W_LS);
            },
            [](const IterationTrace& tr){return tr.lineT;}};
}
ColumnData CfgCol()
{
    return {"cfg", W_CFG, std::nullopt,
            [](std::ostream& os, const IterationTrace& tr){os << " " << PadR(std::string(1, tr.configChanged ? '*' : ' '), W_CFG);},
            [](const IterationTrace& tr){return tr.configChanged ? 1.0 : 0.0;}};
}
//! gap: ε_LUMO−ε_HOMO (honestly negative for a hole) + a flag, 'h' a non-aufbau HOLE, 'm' a partial-occupancy frontier.
ColumnData GapCol()
{
    return {"gap", W_GAP, std::nullopt,
            [](std::ostream& os, const IterationTrace& tr)
            {
                os << " ";
                if (tr.haveHomo && tr.haveLumo) os << std::scientific << setw(W_GAP) << setprecision(2) << tr.gap;
                else                            os << PadR("----",W_GAP);
                os << ' ' << (tr.hole ? 'h' : tr.metallic ? 'm' : ' ');
            },
            [](const IterationTrace& tr){return tr.haveHomo && tr.haveLumo ? tr.gap : kNoValue;}};
}
//! nnW: the largest near-null overlap weight of a frontier orbital (\c FrontierNearNull) + a flag, 'n' when a HOLE orbital's weight is over
//! kNearNullHoleWeight: "this hole lives in the near-null space: suspect the basis (trim by contraction, OpenWork §3J), not the grids".
//! "----" on an iterate with no frontier.  A probe: no tolerance cell.
ColumnData NnWCol()
{
    return {"nnW", W_NNW, std::nullopt,
            [](std::ostream& os, const IterationTrace& tr)
            {
                os << " ";
                if (std::isnan(tr.nnW)) os << PadR("----",W_NNW);
                else                    os << std::scientific << setw(W_NNW) << setprecision(1) << tr.nnW;
                os << ' ' << (tr.nnHole ? 'n' : ' ');
            },
            [](const IterationTrace& tr){return tr.nnW;}};
}
//! λmin (M3b): the lowest eigenvalue of the iterate's orbital Hessian (Hartree, scaled rotations), signed, + a flag '~' when Davidson stopped
//! at its application cap before its residual (the value is then an upper bound).  "----" when the probe could not answer.  A probe: no
//! tolerance cell, and nothing reads it.
ColumnData LambdaMinCol()
{
    return {"λmin", W_LMIN, std::nullopt,
            [](std::ostream& os, const IterationTrace& tr)
            {
                os << " ";
                if (std::isnan(tr.lambdaMin)) os << PadR("----",W_LMIN);
                else                          os << std::scientific << std::showpos << setw(W_LMIN) << setprecision(2) << tr.lambdaMin << std::noshowpos;
                os << ' ' << (tr.lambdaMinLoose && !std::isnan(tr.lambdaMin) ? '~' : ' ');
            },
            [](const IterationTrace& tr){return tr.lambdaMin;}};
}
//! m_site (§9): the signed max-|μ| integrated site moment, in FIXED notation -- the point of the column is to watch a value DECAY
//! toward zero (or flip sign), which scientific notation hides behind a shrinking exponent.  "----" with no basins.
ColumnData OrderCol()
{
    return {"m_site", W_ORD, std::nullopt,
            [](std::ostream& os, const IterationTrace& tr)
            {
                std::ostringstream v;
                if (tr.hasOrder) v << std::fixed << setprecision(6) << std::showpos << tr.order;
                else             v << "----";
                os << " " << PadR(v.str(),W_ORD);
            },
            [](const IterationTrace& tr){return tr.hasOrder ? tr.order : kNoValue;}};
}

//! Δ[F,D], the STAGNATION measure -- shown only when a run gates on it (MinΔFD set; retired as a default 2026-10-29).
ColumnData GateFD(const SCFParams& p)
{
    return {"Δ[F,D]", W_DELTA, p.MinΔFD,
            [](std::ostream& os, const IterationTrace& tr)
            {if (std::isnan(tr.dFD)) os << PadR("unmeas.",W_DELTA) << " ";
             else os << std::scientific << setw(W_DELTA) << setprecision(2) << tr.dFD << " ";},
            [](const IterationTrace& tr){return tr.dFD;}, Scale::Log, true};
}
//! The relative energy change, in EVERY layout (2026-11-02; molecular was Δ[F,D]): what a reader watches settle, and the gate of
//! a NON-variational SCF (density-fit / GPW), whose [F,D]/Δρ limit-cycle above the fit floor while the energy is settled.
ColumnData GateDE(const SCFParams& p)
{
    return {"ΔE/E", W_DELTA, p.MinΔE,
            [](std::ostream& os, const IterationTrace& tr)
            {os << std::scientific << setw(W_DELTA) << setprecision(2) << tr.dE << " ";},
            [](const IterationTrace& tr){return tr.dE;}, Scale::Log, true};
}
//! Density change -- in every layout, hence no axis of its own.
ColumnData RhoCol(const SCFParams& p, const std::string& label)
{
    return {label, W_RHO, p.MinΔρPerElectron,
            [](std::ostream& os, const IterationTrace& tr)
            {os << std::scientific << setw(W_RHO) << setprecision(2) << tr.dRho << " ";},
            [](const IterationTrace& tr){return tr.dRho;}, Scale::Log, true};
}
//! The virial.  Present iff the theorem is MEANINGFUL for this Hamiltonian -- a derived bool, not a class
//! axis (user 2026-08-12): PP-ness is not the discriminator, IsVirialValid() is, and it already answers it.
ColumnData VirialCol(const SCFParams& p, size_t ideal)
{
    return {std::to_string(ideal)+"+V/K", W_VIR, p.MinVirial,
            [](std::ostream& os, const IterationTrace& tr)
            {os << std::scientific << setw(W_VIR) << setprecision(2)
                << (tr.eb.GetVirial()+(double)tr.idealVirial) << " ";},
            [](const IterationTrace& tr){return tr.eb.GetVirial()+(double)tr.idealVirial;}, Scale::Linear, true};
}
//! The collocation charge leak per electron.  A GRID column, NOT a PP one (user 2026-08-12): only the
//! grid-based XC terms set GridChargeLost, and it is ∫ρ̃−Tr(DS), i.e. what a finite grid loses.  Today every
//! gridded run happens to be a PP run, which is exactly the accidental correlation this worklist keeps
//! warning about.  Health diagnostic => no tolerance cell.
ColumnData GridLossCol()
{
    return {"ρ_lost/N", W_LOST, std::nullopt,
            [](std::ostream& os, const IterationTrace& tr)
            {os << std::scientific << setw(W_LOST) << setprecision(2) << tr.gridLostRel << " ";},
            [](const IterationTrace& tr){return tr.gridLostRel;}, Scale::Log};
}

//! THE PIN-28 AUDIT (doc/Pins.md pin 28): which rho this iteration's V_xc was built from -- DM, cusp (N4), DMsrc,
//! shadow (the raster route's mixed RAW shadow) or fitted.  The two ILLEGAL states it used to mark ("fitted!", "cusp*")
//! now THROW in the loop (RequirePin28), so the column only names the source.  A GRID column like ρ_lost/N, and a probe:
//! no tolerance cell.  The row carries the label (\c eb.charge.xcRho), and a facade files the last iterate's as \c result.xcRho.
ColumnData XCRhoCol()
{
    return {"XC ρ", W_XCR, std::nullopt,
            [](std::ostream& os, const IterationTrace& tr)
            {
                const auto& c=tr.eb.charge;
                os << PadR(c.xcRho.empty() ? std::string("----") : c.xcRho, W_XCR) << " ";
            },
            [](const IterationTrace&){return kNoValue;}};   // a NAME (which rho), not a number: the text carries it
}

//! THE rho-tilde SAMPLER'S AUDIT (step 2, user 2026-11-04): this iteration's worst delivered/tau of the sized NUFFT samplings, against
//! the direct series on a point subsample.  '!' when over target (> 1): the sampler never changes its settings inside an SCF, so this
//! column is how an over-target is SEEN; the run's one tightening of tau happens at the next SCF boundary.  "----" when the run sized
//! no sampling.  A probe like XC ρ: no tolerance cell.
ColumnData SamplingCol()
{
    return {"samp/τ", W_SAMP, std::nullopt,
            [](std::ostream& os, const IterationTrace& tr)
            {
                const auto& r=tr.eb.charge.samplingOverTau;
                if (!r) {os << PadR("----", W_SAMP) << " "; return;}
                std::ostringstream c; c << std::scientific << setprecision(1) << *r << (*r>1.0 ? "!" : "");
                os << PadR(c.str(), W_SAMP) << " ";
            },
            [](const IterationTrace& tr){return tr.eb.charge.samplingOverTau ? *tr.eb.charge.samplingOverTau : kNoValue;}, Scale::Log};
}

//! THE ERROR/EPSILON COLUMNS (user 2026-12-29), samp/τ's siblings: one approximation's estimated energy error over the run's target.
ColumnData ErrorCol(ErrorSource s, double target)
{
    auto ratio=[s,target](const IterationTrace& tr)
    {
        const std::optional<double> e=tr.eb.ErrorEstimate(s);
        return e ? std::optional<double>(*e/target) : std::nullopt;
    };
    return {ErrorTitle(s), W_ERR, std::nullopt,
            [ratio](std::ostream& os, const IterationTrace& tr)
            {
                const auto r=ratio(tr);
                if (!r) {os << PadR("----", W_ERR) << " "; return;}
                std::ostringstream c; c << std::scientific << setprecision(1) << *r << (*r<=1.0 ? "" : "!");   // a NaN is over
                os << PadR(c.str(), W_ERR) << " ";
            },
            [ratio](const IterationTrace& tr){return ratio(tr).value_or(kNoValue);}, Scale::Log, /*gate*/false, /*onConsole*/false};
}

//! err/ε: the console's one cell for all of them, "4.8e-01 J∫ρ" ('!' above 1).
ColumnData WorstErrorCol(const TraceColumns::ErrorColumns& e)
{
    return {"err/ε", W_WORST, std::nullopt,
            [e](std::ostream& os, const IterationTrace& tr)
            {
                const auto w=WorstError(e, tr.eb);
                if (!w) {os << PadR("----", W_WORST) << " "; return;}
                std::ostringstream c; c << std::scientific << setprecision(1) << w->second << (w->second<=1.0 ? "" : "!") << " " << ErrorName(w->first);
                os << PadR(c.str(), W_WORST) << " ";
            },
            [e](const IterationTrace& tr){const auto w=WorstError(e, tr.eb); return w ? w->second : kNoValue;}, Scale::Log};
}

} //anon namespace

// --- Base: the MOLECULAR column list -----------------------------------------------------------------
template <class T>
void tSCFIterator<T>::AccumulateColumns(std::vector<ColumnData>& cols, const SCFParams& ipar,
                                        size_t idealVirial) const
{
    cols.push_back(GateDE(ipar));
    if (ipar.MinΔFD) cols.push_back(GateFD(ipar));                    // a stated stagnation gate is shown; off, it is not
    cols.push_back(RhoCol(ipar, itsHamiltonian->DeltaRhoLabel()));
    if (itsTraceColumns.rasterColumns)   // a run that collocates on a raster: the grid-charge leak, which rho its XC saw (pin 28), what its sampler delivered
    {
        cols.push_back(GridLossCol());
        cols.push_back(XCRhoCol());
        cols.push_back(SamplingCol());
    }
    if (const auto& e=itsTraceColumns.errors; e.target>0.0)
    {
        if (!e.sources.empty()) cols.push_back(WorstErrorCol(e));
        for (ErrorSource s : e.sources) cols.push_back(ErrorCol(s, e.target));
    }
    if (itsHamiltonian->IsVirialValid()) cols.push_back(VirialCol(ipar,idealVirial));
}

// --- The three lines, all emitted from the ONE list --------------------------------------------------
template <class T>
void tSCFIterator<T>::DisplayColumnHeaders(std::ostream& os, const SCFParams& ipar, size_t idealVirial) const
{
    std::vector<ColumnData> cols; AccumulateColumns(cols,ipar,idealVirial);
    if (const auto path=qchem::report::TableFilePath(kErrorRows); path && itsTraceColumns.errors.target>0.0 && !itsTraceColumns.errors.sources.empty())
        os << endl << "err/ε is the largest estimated error over its target; every one, each iteration: " << path->string();
    os << endl << endl;
    WriteHeadPrefix(os);
    std::erase_if(cols, [](const ColumnData& c){return !c.onConsole;});
    for (const auto& c:cols) os << PadR(c.title,c.width) << " ";
    WriteHeadMixAccelCfg(os, itsAccelerator->MayLineSearch());
    if (GapIsPermanent()) os << " " << PadR("gap",W_GAP) << "  ";  // 2 trailing: the row cell carries h/m
    if (NearNullColumn()) os << " " << PadR("nnW",W_NNW) << "  ";  // 2 trailing: the row cell carries n
    if (LambdaMinColumn()) os << " " << PadR("λmin",W_LMIN) << "  ";  // 2 trailing: the row cell carries ~
    WriteHeadOrder(os);
    os << endl;
    // The tolerance line: a gate's threshold under its label; a column that gates nothing (an OFF gate included) gets a
    // blank cell, so every later threshold stays under ITS label; trailing blanks are trimmed.
    std::ostringstream th;
    WriteThreshLead(th);
    th << PadR(ipar.MinFD ? Thresh(*ipar.MinFD) : std::string(),W_FD) << " " << PadR("",W_FD);   // [F,D]max gates nothing
    for (const auto& c:cols) th << " " << PadR(c.tolerance ? Thresh(*c.tolerance) : std::string(),c.width);
    std::string thresh=th.str(); thresh.erase(thresh.find_last_not_of(' ')+1);
    os << thresh << endl;
    os << std::string(100,'-') << endl;
}

// --- THE ROW: one list, two consumers (2026-10-31) --------------------------------------------------------------------------
std::string StopEnergyText(double eKS, std::optional<double> rowET)
{
    std::ostringstream os;
    os << "E_KS[D_out] " << std::fixed << std::setprecision(10) << eKS;
    if (rowET)
        os << " (the last row's first-order E_T " << *rowET << ", |E_T - E_KS| " << std::scientific << std::setprecision(2)
           << std::fabs(*rowET-eKS) << " Ha)";
    return os.str();
}

double IterationRow::ValueOf(std::string_view title) const
{
    for (const auto& c : cells) if (c.title==title) return c.value;
    return std::numeric_limits<double>::quiet_NaN();
}

void IterationRow::TakeReturnedFD(const ReturnedFD& r)
{
    returned=r;
    auto take=[&](std::string_view title, double v)
    {
        std::ostringstream os; os<<std::scientific<<std::setprecision(2)<<v;
        for (auto& c : cells) if (c.title==title) {c.value=v; c.text=os.str();}
    };
    take("[F,D]", r.fd); take("[F,D]max", r.fdMax);
}

std::vector<GateReading> IterationRow::Gates() const
{
    std::vector<GateReading> g;
    for (const auto& c : cells)
    {
        if (!c.gate) continue;
        const double v=std::abs(c.value);   // NaN stays NaN
        std::optional<bool> met;
        if (c.tolerance && std::isfinite(v)) met = v<*c.tolerance;
        g.push_back({c.title, c.tolerance, v, met});
    }
    return g;
}

std::string IterationRow::GatesText() const
{
    std::ostringstream os;
    os<<std::scientific<<std::setprecision(2);
    bool first=true;
    for (const auto& r : Gates())
    {
        if (!r.threshold) continue;   // an OFF gate
        if (!r.met) { os<<(first ? "" : ", ")<<r.title<<" not measured (gate "<<*r.threshold<<")"; first=false; continue; }   // a live gate with no number
        os<<(first ? "" : ", ")<<r.title<<" "<<r.last<<(*r.met ? " < " : " > ")<<*r.threshold<<(*r.met ? " (met" : " (missed");
        if (returned && r.title=="[F,D]")   // the row now speaks for the returned state (TakeReturnedFD): keep its own reading beside it
        {
            os<<" at the returned state";
            if (returned->rowFD) os<<"; the last row read "<<*returned->rowFD<<" before its step";
        }
        os<<")";
        first=false;
    }
    return first ? std::string("no gated column") : os.str();
}

template <class T> std::vector<ColumnData> tSCFIterator<T>::RowColumns(const SCFParams& ipar, size_t idealVirial) const
{
    std::vector<ColumnData> var; AccumulateColumns(var, ipar, idealVirial);   // this layout's VARIABLE columns (a subclass edits
    std::vector<ColumnData> cols{EtotalCol(), FDCol(ipar), FDMaxCol()};       //  them by POSITION, so they are built on their own)
    cols.insert(cols.end(), var.begin(), var.end());
    cols.push_back(MixCol()); cols.push_back(AccelCol()); cols.push_back(SvCol());
    if (itsAccelerator->MayLineSearch()) cols.push_back(LineCol());
    cols.push_back(CfgCol());
    if (GapIsPermanent()) cols.push_back(GapCol());       // solids show it always (folds the old ReportBandGap)
    if (NearNullColumn()) cols.push_back(NnWCol());       // the frontier's near-null weight, every kind (TraceColumns::nearNull)
    if (LambdaMinColumn()) cols.push_back(LambdaMinCol());  // the iterate's orbital-Hessian λ_min (TraceColumns::lambdaMin, M3b)
    if (itsHamiltonian->GetSpinGroup()==SpinGroup::Polarized) cols.push_back(OrderCol());
    return cols;
}

template <class T> IterationRow tSCFIterator<T>::MakeRow(const SCFParams& ipar, const IterationTrace& tr) const
{
    IterationRow row{tr.iteration, {}, tr.eb, itsWaveFunction->MakeBasisUsage()};   // the usage of THIS iterate's fill
    for (const auto& c : RowColumns(ipar, tr.idealVirial))
    {
        std::ostringstream os; c.value(os,tr);            // the console's own cell text, on a fresh stream
        std::string t=os.str();
        const size_t b=t.find_first_not_of(' '), e=t.find_last_not_of(' ');
        t = b==std::string::npos ? std::string() : t.substr(b, e-b+1);
        row.cells.push_back({c.title, c.tolerance, c.number ? c.number(tr) : kNoValue, std::move(t), c.scale, c.gate});
    }
    row.energyIsTaylor=tr.energyIsTaylor;
    return row;
}

template <class T> void tSCFIterator<T>::DisplayColumns(std::ostream& os, const SCFParams& ipar,
                                                       const IterationTrace& tr) const
{
    qchem::FormatGuard keep(os);   // every cell sets its own format; the row leaves the stream as it found it
    os.setf(ios::fixed,ios::floatfield);
    os << setw(W_ITER) << tr.iteration << " ";            // "#" -- the row's key, not a cell
    for (const auto& c : RowColumns(ipar, tr.idealVirial)) if (c.onConsole) c.value(os,tr);   // the ONE list the observer's row is built from
    // The frontier block is an OPTIONAL diagnostic (QCHEM_DIAGNOSTICS=frontier) -- for SOLIDS TOO.  It used to be
    // molecular-only (the condition was !GapIsPermanent() && ReportBandGap()), which left a solid printing a
    // gap NUMBER with no way to see the levels behind it: when that number is wrong -- the k=1/4 defect,
    // where the frontier reads 'm' with a gap of 0.06 against a static spectrum whose gap is a smooth 0.13
    // (doc/Benchmark.md footnote 1) -- the one thing you need is the level list, and it was unreachable on
    // exactly the system class that had the bug.  A solid already shows the gap column, so it gets the
    // window WITHOUT the extra WriteGapColumn the molecular branch adds.
    // QCHEM_DIAGNOSTICS=frontier[=N]: a deck run can ask too; N levels each side (default 4 -- a polarized run lists
    // each spatial level once per spin, so 4 is only two distinct levels; 16 reaches ~8 bands either side).
    static const int frontierN=[]{ auto v=qchem::Diagnostics::Value("frontier");
                                   if (!v) return 0; const int n=std::atoi(v->c_str()); return n>1 ? n : 4; }();
    if (frontierN>0)
    {
        if (!GapIsPermanent()) WriteGapColumn(os, tr);
        const int nw = frontierN>0 ? frontierN : 4;
        os << endl << "        frontier ε(occ): " << FrontierWindow(itsWaveFunction.get(), nw, nw);
    }
    os << endl;
}

//-------------------------------------------------------------------------------------------------------------------------

// --- Density mixing, per system type (doc/CleanupCandidates.md V1.10b) ---
// The base answer is the structure-neutral LINEAR D-mixer.  It ignores the basis/cell/seed: a molecular
// run has no G-space rho to mix.  SolidSCFIterator overrides this with the periodic mixer.
template <class T> std::unique_ptr<qchem::DensityMixing::tDensityMixer<T>>
tSCFIterator<T>::CreateMixer(const SCFParams& ipar, const tbs_t<T>*, const tDM_CD<T>*) const
{
    if (ipar.Mixer==SCFParams::Mixing::Pulay)   // the policy (ResolveStageMixer) lets it through only at KerkerG0 = 0: Pulay on D
        return qchem::DensityMixing::PulayDMixerFactory<T>(ipar.StartingRelaxRo, ipar.PulayDepth, ipar.PulayStart);
    return qchem::DensityMixing::LinearMixerFactory<T>(ipar.StartingRelaxRo, ipar.MaxRelaxRo, ipar.MinRelaxRo);
}

template <class T> std::string tSCFIterator<T>::FirstEnergyRefusal(const EnergyBreakdown& eb, double) const
{
    const double Eel=eb.GetTotalEnergy()-eb.GetConstantEnergy();
    if (Eel<=0.0) return {};
    std::ostringstream os;
    os << "the FIRST iterate's energy above the structure constants is " << std::setprecision(6) << Eel << " Ha: above the "
          "electrons-at-infinity limit 0 that any ground state of a finite system lies below";
    return os.str();
}
// THE INSTALL STEP OF PROMOTE-AND-VERIFY (see the declaration).  Each block's orbitals take the saved coefficients, energies and
// occupations directly: UpdateOrbitals is the same call a diagonalisation ends in, and the occupations are set one by one (the saved
// f IS the converged fill, so no policy re-decides it).
template <class T> double tSCFIterator<T>::AdoptConvergedOrbitals(const std::vector<AdoptedBlock>& blocks, const SCFParams& params)
{
    if (!itsAdopting) throw std::logic_error("SCFIterator::AdoptConvergedOrbitals: this iterator was not built to adopt a state (SeedRole::Adopted)");
    if (params.UseMOM) throw std::invalid_argument("SCFIterator::AdoptConvergedOrbitals: a MOM run's fill depends on a reference the saved state does not carry");
    const auto qns=itsWaveFunction->OrbitalBlocks();
    if (blocks.size()!=qns.size())
        throw std::invalid_argument("SCFIterator::AdoptConvergedOrbitals: "+std::to_string(blocks.size())+" blocks for a wave function of "
                                    +std::to_string(qns.size()));
    auto install=[](auto& os, const auto& C, const auto& Cp, const rvec_t& e, const rvec_t& f)
    {
        const size_t m=e.size();
        if (C.columns()!=m || Cp.rows()!=m || Cp.columns()!=m || f.size()!=m)
            throw std::invalid_argument("SCFIterator::AdoptConvergedOrbitals: a block's C, C', e and f do not agree on its orbital count");
        os.UpdateOrbitals(C, Cp, e);
        if (os.GetNumOrbitals()!=m) throw std::logic_error("SCFIterator::AdoptConvergedOrbitals: the block did not take the orbitals it was given");
    };
    for (const auto& blk : qns)
    {
        const Irrep& ir=blk.irrep;
        const AdoptedBlock* b=nullptr;
        for (const auto& x : blocks)
            if (x.irrep.SequenceIndex()==ir.SequenceIndex())
            {
                if (b) throw std::invalid_argument("SCFIterator::AdoptConvergedOrbitals: a block named twice");
                b=&x;
            }
        if (!b) throw std::invalid_argument("SCFIterator::AdoptConvergedOrbitals: a block of the wave function has no adopted orbitals");
        Orbitals::Orbitals* os=itsWaveFunction->GetOrbitals(ir);
        if (auto* t=dynamic_cast<Orbitals::TOrbitals<T>*>(os))   // abstract -> abstract
            install(*t, b->C, b->Cprime, b->e, b->f);
        else if constexpr (std::is_same_v<T,dcmplx>)
        {
            auto* r=dynamic_cast<Orbitals::TOrbitals<double>*>(os);   // a real TRIM block of a complex run
            if (!r) throw std::logic_error("SCFIterator::AdoptConvergedOrbitals: an orbital block that is neither real nor complex");
            auto real=[](const mat_t<dcmplx>& M)
            {
                mat_t<double> R(M.rows(), M.columns());
                for (size_t i=0;i<M.rows();i++) for (size_t j=0;j<M.columns();j++)
                {
                    if (M(i,j).imag()!=0.0)
                        throw std::invalid_argument("SCFIterator::AdoptConvergedOrbitals: a REAL block handed a complex state (Im C != 0)");
                    R(i,j)=M(i,j).real();
                }
                return R;
            };
            install(*r, real(b->C), real(b->Cprime), b->e, b->f);
        }
        else throw std::logic_error("SCFIterator::AdoptConvergedOrbitals: an orbital block of a different scalar");
    }
    // THE FILL, under the run's own rule (as Iterate assembles it), at the saved energies: the SCF's last fill again.
    itsOccPolicy = qchem::MakeOccupationPolicy<T>(
        {.useMOM=false, .momStartIter=(int)params.MOMStartIter, .smearing=params.SmearingFunction(), .momPenalty=params.MOMSmearPenalty,
         .degenerate=params.DegenerateLevels==SCFParams::DegenerateLevelFill::Shared ? qchem::OccupationConfig::DegenerateLevels::Shared
                                                                                    : qchem::OccupationConfig::DegenerateLevels::OrbitalByOrbital,
         .levelTol=params.MergeTol}, itsOccState);
    itsWaveFunction->FillOrbitals(*itsOccPolicy, params.MergeTol);
    double worst=0.0;
    for (const auto& [ir, blockOrbitals] : qns)
    {
        const AdoptedBlock* b=nullptr;
        for (const auto& x : blocks) if (x.irrep.SequenceIndex()==ir.SequenceIndex()) b=&x;
        size_t i=0;
        for (const auto* o : static_cast<const scfwf_t&>(*itsWaveFunction).GetOrbitals(ir)->Iterate()) worst=qchem::NanMax(worst, std::fabs(o->GetOccupation()-b->f[i++]));   // a NaN occupation never reads as a match
    }
    SetWorkingCD(cd_t(itsWaveFunction->MakeChargeDensity().release()));   // the adopted orbitals' own D: what GetEnergy and the response read
    return worst;
}

template class tSCFIterator<double>;
template class tSCFIterator<dcmplx>;

std::string SolidSCFIterator::FirstEnergyRefusal(const EnergyBreakdown& eb, double nElectrons) const
{
    constexpr double kMaxPerElectron=1.0;   // Ha: the stated scale (see the declaration); healthy cells sit below +0.05
    const double E=eb.GetTotalEnergy();
    if (itsFloor.energy && E<*itsFloor.energy)
    {
        std::ostringstream os;
        os << "the FIRST iterate's TOTAL energy is " << std::setprecision(6) << E << " Ha, " << *itsFloor.energy-E << " Ha BELOW the "
              "lowest physical first iterate " << *itsFloor.energy << " Ha (" << itsFloor.basis << "): a variational COLLAPSE, the "
              "signature of a near-singular overlap whose small eigenvalues amplify every matrix-element error";
        return os.str();
    }
    if (!(nElectrons>0.0) || E<=kMaxPerElectron*nElectrons) return {};
    std::ostringstream os;
    os << "the FIRST iterate's TOTAL energy is " << std::setprecision(6) << E << " Ha, " << E/nElectrons << " Ha per electron: above the "
          "+" << kMaxPerElectron << " Ha per electron no healthy periodic cell reaches (a periodic cell has no electrons-at-infinity bound)";
    return os.str();
}


SolidSCFIterator::SolidSCFIterator(const tbs_t<dcmplx>* bs, const ElectronConfiguration* ec, qchem::Hamiltonian::tHamiltonian<dcmplx>* H,
                                   qchem::SCFAccelerators::SCFAccelerator* acc, std::unique_ptr<qchem::WaveFunction::tSCFWaveFunction<dcmplx>> wf,
                                   const ChargeDensity::DensityMaker& seedMaker,
                                   const UnitCell& cell, bool mixRhoM, FirstIterateFloor floor, ChargeDensity::SeedStrategy seed)
    : SolidSCFIterator(bs,ec,H,acc, std::move(wf), cell, mixRhoM, std::move(floor),
                       [&]{ qchem::report::Scope here("seed"); return ChargeDensity::MakeSeedDensity(seed,bs,cell,ec, seedMaker, H&&H->GetSpinGroup()==SpinGroup::Polarized); }(),
                       SeedRole::Guess)   // the seed files what it builds one level into `seed`
{}

SolidSCFIterator::SolidSCFIterator(const tbs_t<dcmplx>* bs, const ElectronConfiguration* ec, qchem::Hamiltonian::tHamiltonian<dcmplx>* H,
                                   qchem::SCFAccelerators::SCFAccelerator* acc, std::unique_ptr<qchem::WaveFunction::tSCFWaveFunction<dcmplx>> wf,
                                   const UnitCell& cell, bool mixRhoM, FirstIterateFloor floor, ρ* seedDensity,
                                   SeedRole role)
    : tSCFIterator<dcmplx>(bs,ec,H,acc,std::move(wf),seedDensity,&cell,role)
    , itsCell(cell)
    , itsMixRhoM(mixRhoM)
    , itsFloor(std::move(floor))
{}

// The solid mixer.  The branch here is on the KNOBS -- which RECIPE did the caller ask for? -- not on the
// geometry: being periodic is what this class IS, so the G-space factories take the Orbital_DFT_IBS<dcmplx>
// basis, the UnitCell and the seed as preconditions rather than probing for them.  This caller KNOWS what it
// wants, so it names the factory and supplies that recipe's knobs and nothing else (V1.18).
bool SolidSCFIterator::MixesInGSpace(const tbs_t<dcmplx>* bs, const tDM_CD<dcmplx>* seed) const
{
    return qchem::DensityMixing::CanMixInGSpace(bs, seed);
}

std::unique_ptr<qchem::DensityMixing::tDensityMixer<dcmplx>>
SolidSCFIterator::CreateMixer(const SCFParams& ipar, const tbs_t<dcmplx>* bs, const tDM_CD<dcmplx>* seed) const
{
    namespace Mix = qchem::DensityMixing;
    using M = SCFParams::Mixing;
    assert(ipar.Mixer!=M::Auto && "CreateMixer: Iterate demands a resolved SCFParams::Mixer (RequireResolvedMixer)");
    switch (ipar.Mixer)
    {
    case M::Pulay:
    {
        // "Pulay without Kerker" mixes D, never a fitted ρ̃ (OpenWork §3, pin 28): the history lives on density matrices.
        if (ipar.KerkerG0<=0.0) return Mix::PulayDMixerFactory<dcmplx>(ipar.StartingRelaxRo, ipar.PulayDepth, ipar.PulayStart);
        Mix::PulayParams p;
        p.relax=ipar.StartingRelaxRo; p.G0=ipar.KerkerG0; p.cuspDeficit=ipar.XCCuspDeficit;
        p.depth=ipar.PulayDepth;      p.start=ipar.PulayStart;    p.mixRhoM=itsMixRhoM;
        return Mix::PulayMixerFactory(p, bs, itsCell, seed);
    }
    case M::Kerker:
        return Mix::KerkerMixerFactory({.relax=ipar.StartingRelaxRo, .G0=ipar.KerkerG0, .cuspDeficit=ipar.XCCuspDeficit, .mixRhoM=itsMixRhoM},
                                      bs, itsCell, seed);
    case M::Linear:
    case M::Auto:
        break;
    }
    return Mix::LinearMixerFactory<dcmplx>(ipar.StartingRelaxRo, ipar.MaxRelaxRo, ipar.MinRelaxRo);
}

} //namespace