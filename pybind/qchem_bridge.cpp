// File: pybind/qchem_bridge.cpp
//
// Module unit: the global-module-fragment (#includes) de-dups against the imported qchem modules' GMFs, so
// textually including STL alongside `import qchem.*` does not trigger std-header ODR errors.  The public
// surface is the flat extern "C" API in qcb_api.h (C linkage -> links from nanobind).
//
// The bridge holds NO recipe of its own.  A molecule: it fills RunOptions / AcceleratorOptions / SCFParams, calls
// MoleculeSetup::Admit, and owns one qchem::MoleculeCalculation.  A radial atom: it reads the caller's options in the DECK's
// spelling (deck::FromJson -> RunOptions, the `atom` block included), calls AtomSetup::Admit on the lone atom (Z, net charge),
// and owns one qchem::AtomCalculation -- the same qcb_calc handle, through Driven.  A crystal: it parses the caller's INPUT
// DECK and calls deck::PrepareAs<SolidCalculation>, owning the SolidCalculation that returns.  Everything it answers comes from the facade.
module;
#include <algorithm>
#include <clocale>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <exception>
#include <cassert>
#include <functional>
#include <limits>
#include <set>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>
#include <nlohmann/json.hpp>
#include "qcb_api.h"

export module qchem.bridge;

import qchem.Types;          // rvec3_t, vec3_t
import qchem.Structure;      // Molecule, Site
import qchem.SCFParams;      // SCFParams
import qchem.Parallel;       // ScopedWorkerThreads: a run's thread counts (a deck's `threads`, the Python Threads scope)
import qchem.SCFIterator;    // IterationRow, IterationCell
import qchem.Hamiltonian.Factory;                // ModelFromName, ModelToXC, PPFunctionalChecks (the PP / functional check)
import qchem.ChargeDensity.Seed;                 // SeedStrategy (the molecule door's seed, by the deck's names)
import qchem.BasisSet.Gaussian.Point.Factory;    // BasisSet::Gaussian::Angular (its angular form)
import qchem.Calculation;    // Calculation::MakeLevels (the structure-neutral levels, either door)
import qchem.StateView;      // StateView: a saved state, drawn (qcb_view)
import qchem.ScalarFunction; // the one field face every sampler reads
import qchem.ChargeDensity;  // ChargeDensity::ρ: what Driven::Density() answers (Calculation::LastAttemptDensity)
import qchem.MoleculeCalculation;    // MoleculeCalculation, MoleculeSetup, RunOptions, AcceleratorOptions
import qchem.AtomCalculation;        // AtomCalculation, AtomSetup: the radial atom (qcb_start_atom, qcb_view_atom)
import qchem.SolidCalculation;  // SolidCalculation (what deck::PrepareAs answers for a cell)
import qchem.Deck;           // deck::RunSpec, FromJson, PrepareAs, ScheduleToRun
import qchem.Symmetry.StructureSymmetry;         // StructureSymmetry::Detect: a molecule's or a crystal's symmetry
import qchem.Symmetry.Molecule.AbelianGroup;     // BuildAbelianGroup: the group whose irreps block the SCF
import qchem.FPTrap;                             // FPTrapRecording: a run's first invalid operation ends the run, not the session
import qchem.Reporting;                          // report::GlobalReport (the run record the library keeps)
import qchem.CrystalFiles;                       // CIF / POSCAR / extended xyz <-> one materials.json entry
import qchem.StructureData;                      // the materials layers (shipped, user, workspace) and CellFromEntry
import qchem.Pseudopotential.Set;                // PseudopotentialSet: the q each element resolves to (the one reader of the choice)
import qchem.BasisMenu;                           // OrbitalBasisOffers: which orbital bases a structure admits (the Basis menu)
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94Import;   // a downloaded basis -> the BasisSetData layout

//! \brief WHAT THE qcb_calc CALLS ASK OF A FINITE SYSTEM'S FACADE, a molecule's or a radial atom's, so one handle drives either.
//! The base's answers (Converge, Result, SaveState, JudgeState, RestartedFrom, MakeLevels, the last attempt's rho and m) come through
//! \c Base(); the rest are each facade's own members under one name here (the facades do not share them on a base: their spellings and
//! their gaps differ).
extern "C++" struct Driven
{
    using sf_t     = qchem::ScalarFunction<double>;
    using df_t     = qchem::DifferentiableFunction<double>;
    using rho_t    = qchem::ChargeDensity::ρ;                  //!< rho(r), its gradient (qcb_gradient) and its charge: no T
    using Observer = qchem::SCFIterator::SCFIterator::Observer;
    virtual ~Driven() = default;
    virtual qchem::tCalculation<double>&       Base()       = 0;
    virtual const qchem::tCalculation<double>& Base() const = 0;
    virtual void                    OnIteration(Observer obs) = 0;
    virtual double                  Energy()         const = 0;
    virtual bool                    IsConverged()    const = 0;
    virtual size_t                  IterationCount() const = 0;
    virtual const qchem::Structure& GetStructure()   const = 0;
    //! rho(r) and m(r) of the LAST SCF attempt, converged or not: a failed or stopped run still draws (user 2026-12-10: "Users will
    //! expect to see something").  m is the zero field for an unpolarized run.  THROW before the first attempt (nothing to draw).
    const rho_t&                    Density()        const {return Base().LastAttemptDensity();}
    const df_t&                     SpinDensity()    const {return Base().LastAttemptSpinDensity();}
    //! The CURRENT ITERATE's rho (spin: m): this iteration's output density, built fresh, from the row callback only; THROWS before
    //! the first iteration.  One library definition per kind (\c Calculation::MakeIterateDensity, a pure virtual), so no kind lacks it.
    std::unique_ptr<sf_t> MakeIterateDensity(bool spin) const
    {
        if (spin) return Base().MakeIterateSpinDensity();
        return Base().MakeIterateDensity();
    }
    //! Level \a i's orbital as a 3-D field, in \c MakeLevels' order; null when the facade draws none (out of range included).
    virtual const sf_t*             Orbital(size_t i) const = 0;
    //! A radial atom's level \a i as its \a m partner in 3-D (AtomCalculation::MakeOrbitalField), OWNED; null with \a why otherwise.
    virtual std::unique_ptr<sf_t>   MakeAtomicOrbital(size_t, int, std::string& why) const
        {why="only a radial atom draws a level per m partner (a molecule's orbital() is the level's own field)"; return nullptr;}
    //! A radial atom's level \a i: its l and the m partners its block holds; l = -1 (no partners) for any other kind.
    virtual std::vector<int>        LevelPartners(size_t, int& l) const {l=-1; return {};}
};

//! A molecule: every answer is the facade's own.
extern "C++" struct DrivenMolecule final : Driven
{
    explicit DrivenMolecule(std::unique_ptr<qchem::MoleculeCalculation> c) : calc(std::move(c)) {}
    qchem::tCalculation<double>&       Base()       override {return *calc;}
    const qchem::tCalculation<double>& Base() const override {return *calc;}
    void                    OnIteration(Observer obs)     override {calc->OnIteration(std::move(obs));}
    double                  Energy()         const override {return calc->Energy();}
    bool                    IsConverged()    const override {return calc->IsConverged();}
    size_t                  IterationCount() const override {return calc->IterationCount();}
    const qchem::Structure& GetStructure()   const override {return calc->GetStructure();}
    const sf_t*             Orbital(size_t i) const override
    {
        const auto& levels = calc->GetLevels();
        return i < levels.size() ? levels[i].phi : nullptr;
    }
    std::unique_ptr<qchem::MoleculeCalculation> calc;
};

//! A radial atom.  Its Orbital(i) is a RADIAL function (the irrep carries the angle), so qcb_orbital draws none; its 3-D orbitals are
//! per (level, m) partner, owned (AtomCalculation::MakeOrbitalField: phi(|r|) Y_lm, display only; OpenWork "an honest atomic op(r)").
extern "C++" struct DrivenAtom final : Driven
{
    explicit DrivenAtom(std::unique_ptr<qchem::AtomCalculation> c) : calc(std::move(c)) {}
    qchem::tCalculation<double>&       Base()       override {return *calc;}
    const qchem::tCalculation<double>& Base() const override {return *calc;}
    void                    OnIteration(Observer obs)     override {calc->OnIteration(std::move(obs));}
    double                  Energy()         const override {return calc->Energy();}
    bool                    IsConverged()    const override {return calc->IsConverged();}
    size_t                  IterationCount() const override {return calc->IterationCount();}
    const qchem::Structure& GetStructure()   const override {return calc->GetStructure();}
    const sf_t*             Orbital(size_t) const override {return nullptr;}
    std::unique_ptr<sf_t>   MakeAtomicOrbital(size_t i, int m, std::string& why) const override
    {
        auto f=calc->MakeOrbitalField(i, m);
        if (!f) {why=f.Error().details; return nullptr;}
        return f.TakeValue();
    }
    std::vector<int>        LevelPartners(size_t i, int& l) const override {l=calc->LevelL(i); return calc->LevelPartners(i);}
    std::unique_ptr<qchem::AtomCalculation> calc;
};

// The opaque handle: the facade plus the request's geometry (for the sampling box).  extern "C++" attaches it to the
// GLOBAL module, where qcb_api.h (in the GMF) forward-declares it -- a purview definition would be a different entity.
extern "C++" struct qcb_calc
{
    std::unique_ptr<Driven>             calc;
    //! The run control a GUI thread posts to (qcb_post) while qcb_converge runs: handed to the facade at every converge.
    std::shared_ptr<qchem::QueuedRunControl> control = std::make_shared<qchem::QueuedRunControl>();
    std::vector<double>                 positions;   // flat 3N bohr, as asked
    std::string                         id;          // the structure's ID: the name of the report runs the bridge opens
};

//! A basis what-if: the deck's setup and its untrimmed basis's shell table (deck::MakeBasisContractions).
extern "C++" struct qcb_contractions
{
    qchem::deck::BasisContractions contractions;
};

//! A crystal: the deck as read, and the calculation deck::PrepareAs made of it (the cell's facade: bands, band paths, level fields).
extern "C++" struct qcb_solid
{
    qchem::deck::RunSpec                       spec;
    std::unique_ptr<qchem::SolidCalculation>   calc;
    bool                                       attempted = false;   // Result() before any Converge has nothing to say
    //! The run control a GUI thread posts to (qcb_solid_post) while qcb_solid_converge runs: handed to the facade at every converge.
    std::shared_ptr<qchem::QueuedRunControl>   control = std::make_shared<qchem::QueuedRunControl>();
};

//! A saved state, DRAWN (qchem::StateView): no live calculation -- the run's basis and its saved D, C, eps, f.
extern "C++" struct qcb_view
{
    std::unique_ptr<qchem::StateView> view;
    std::vector<double>               positions;   // flat 3N bohr, the molecular box's atoms (empty for a crystal: its box is the caller's)
};

namespace {

using qchem::MoleculeCalculation;
using qchem::SolidCalculation;

//! The HOST's C locale, put back when an entry point returns.  The lib's console tables (submodules/tabulate) bracket each
//! border with std::locale::global(en_US.UTF-8) ... std::locale::global(<the saved C++ global>), and the C++ global of a
//! process that never set one is "C": so every SCF left Python's process in LC_ALL=C (measured 2026-10-31 -- a subprocess
//! read with text=True then decoded as ASCII).  Every extern "C" entry that can print holds one.
class HostLocale
{
public:
    HostLocale() : itsSaved(std::setlocale(LC_ALL, nullptr)) {}
    ~HostLocale() { std::setlocale(LC_ALL, itsSaved.c_str()); }
    HostLocale(const HostLocale&)            = delete;
    HostLocale& operator=(const HostLocale&) = delete;
private:
    std::string itsSaved;
};

void write_error(const char* what, char* err, int errlen)
{
    if (!err || errlen <= 0) return;
    std::strncpy(err, what, size_t(errlen) - 1);
    err[errlen - 1] = '\0';
}

//! The model by the library's own name (Hamiltonian::ModelFromName: HF, LDA, PADE, Xalpha, ...), never a binding table.
qchem::Model parse_model(const std::string& m)
{
    if (const auto model = qchem::Hamiltonian::ModelFromName(m)) return *model;
    throw std::invalid_argument("qchem_py: unknown model '" + m + "' (HF | LDA | PADE | Xalpha)");
}

//! The deck's names for the structure-neutral options (Deck.C kSeed / kAngularForm), so one name means one thing on either door.
qchem::ChargeDensity::SeedStrategy parse_seed(const char* s)
{
    using S = qchem::ChargeDensity::SeedStrategy;
    const std::string n = s ? s : "";
    if (n.empty() || n == "Default") return S::Default;
    if (n == "CoreGuess") return S::CoreGuess;
    if (n == "Uniform")   return S::Uniform;
    if (n == "SAD")       return S::SAD;
    if (n == "IonicSAD")  return S::IonicSAD;
    throw std::invalid_argument("qchem_py: unknown seed '" + n + "' (Default | CoreGuess | Uniform | SAD | IonicSAD)");
}

qchem::BasisSet::Gaussian::Angular parse_angular(const char* a)
{
    using A = qchem::BasisSet::Gaussian::Angular;
    const std::string n = a ? a : "";
    if (n.empty() || n == "cartesian") return A::Cartesian;
    if (n == "spherical") return A::Spherical;
    throw std::invalid_argument("qchem_py: unknown angular form '" + n + "' (cartesian | spherical)");
}

qchem::SCFParams scf_params(const qcb_request& req)
{
    qchem::SCFParams p;
    p.NMaxIter = size_t(req.maxIter);
    if (req.relaxStart > 0.0) p.StartingRelaxRo = req.relaxStart;
    if (req.relaxMax   > 0.0) p.MaxRelaxRo      = req.relaxMax;
    if (req.relaxMin   > 0.0) p.MinRelaxRo      = req.relaxMin;
    const auto gate = [](qchem::Gate& g, double v) { if (v > 0.0) g = v; else if (v == 0.0) g = std::nullopt; };   // < 0: the default
    gate(p.MinFD, req.gateFD); gate(p.MinΔρPerElectron, req.gateDrho); gate(p.MinΔE, req.gateDE); gate(p.MinΔFD, req.gateDFD);
    p.UseMOM = req.useMOM != 0;
    if (req.momStart   > 0)   p.MOMStartIter    = req.momStart;
    using M = qchem::SCFParams::Mixing;
    const std::string mixer = req.mixer ? req.mixer : "";
    p.Mixer = mixer.empty() || mixer == "Auto" ? M::Auto : mixer == "Linear" ? M::Linear : mixer == "Kerker" ? M::Kerker
            : mixer == "Pulay" ? M::Pulay
            : throw std::invalid_argument("qchem_py: unknown mixer \"" + mixer + "\" (Auto | Linear | Kerker | Pulay)");
    p.SmearingkT = req.smearingkT;
    return p;
}

//! Thrown through the SCF loop when the sink asks to stop (qcb_row_fn's nonzero return); caught at the C boundary.
struct StoppedByUser : std::runtime_error { StoppedByUser() : std::runtime_error("stopped by the user") {} };

//! Thrown through the SCF loop at the end of the iteration that trapped an invalid operation; recorded() reports what it was.
struct InvalidOperation : std::runtime_error { InvalidOperation() : std::runtime_error("an invalid floating-point operation was trapped") {} };

//! \a body, a build or an SCF, with the NaN trap RECORDING.  When it trapped, whatever body answered is dropped (the numbers behind it are
//! not to be trusted) and the call fails with *trap filled: null for a handle, -1 for a code.
void drop(qcb_calc*&  h) {delete h; h = nullptr;}
void drop(qcb_solid*& h) {delete h; h = nullptr;}
void drop(int&       rc) {rc = -1;}
template <class Body> auto recorded(qcb_trap* trap, char* err, int errlen, Body&& body)
{
    decltype(body()) answer{};
    if (trap) trap->hit = 0;
    // This process has the FATAL trap (libqcFPTrapPreload.so, the GUI's process per calculation): recording would replace it.
    const bool aTrapEndsTheProcess = qchem::FPTrapArmed();
    if (aTrapEndsTheProcess) return body();
    try
    {
        const qchem::FPTrapRecording recording;
        answer = body();
        if (const auto hit = recording.Hit())
        {
            drop(answer);
            write_error(("an invalid floating-point operation was trapped: " + hit->what).c_str(), err, errlen);
            if (trap)
            {
                trap->hit = 1;
                write_error(hit->what.c_str(), trap->what, int(sizeof trap->what));
                write_error(hit->run .c_str(), trap->run,  int(sizeof trap->run));
                write_error(hit->log .c_str(), trap->log,  int(sizeof trap->log));
            }
        }
    }
    catch (const std::exception& e) { drop(answer); write_error(e.what(), err, errlen); }   // another run of this process is recording
    return answer;
}

//! The facade's observer, forwarding each iteration's row to the C sink: every cell, generically.  One row type serves
//! both facades (MoleculeCalculation::Observer and SolidCalculation::Observer take the same IterationRow).
std::function<void(const qchem::SCFIterator::IterationRow&)> forward_to(qcb_row_fn step, qcb_sink* sink)
{
    return [step, sink](const qchem::SCFIterator::IterationRow& r)
    {
        if (qchem::FPTrapRecorded()) throw InvalidOperation{};      // the row's numbers are not to be trusted: it is not shown
        const qchem::FPTrapSuspended callersCode("the row callback is the caller's Python: its NaNs are its own");
        using Scale = qchem::SCFIterator::IterationCell::Scale;
        std::vector<qcb_cell> cells;
        cells.reserve(r.cells.size());
        for (const auto& c : r.cells)
            cells.push_back({c.title.c_str(), c.value ? 1 : 0, c.value.value_or(0.0), c.text.c_str(), c.tolerance ? 1 : 0, c.tolerance.value_or(0.0),
                             c.scale == Scale::Log ? 1 : 0});
        const qcb_row row{int(r.iteration), r.eb.GetTotalEnergy(), int(cells.size()), cells.data()};
        if (step(sink, &row)) throw StoppedByUser{};
    };
}

std::string why_name(qchem::SCFFailure::Why w)
{
    using Why = qchem::SCFFailure::Why;
    switch (w)
    {
        case Why::NotConverged: return "not converged";
        case Why::ChargeSlosh:  return "charge slosh (the Hartree term ran away)";
        case Why::OrderLost:    return "magnetic order lost";
        case Why::UnphysicalEnergy: return "unphysical first iterate (electronic energy > 0)";
        case Why::NoDescent:        return "E does not descend along [F,D]: suspect H != dE/dD";
        case Why::ResourceRefused:  return "refused on resources (the run would not fit)";
        case Why::StageRefused:     return "schedule stage refused (the kind cannot run it as stated)";
        case Why::StateNotSaved:    return "converged, but the requested state was NOT saved";
        case Why::StoppedByUser:    return "stopped by run control (resumable)";
    }
    return "unknown SCF failure";
}

//! The SCFFailure as one line for Python: why, after how many iterations, and the facade's details (which gates missed, and by
//! how much, are the run's own last row: the GUI shows it).
std::string describe(const qchem::SCFFailure& f)
{
    std::string s = why_name(f.why) + " after " + std::to_string(f.iterations) + " iterations";
    if (!f.details.empty()) s += ": " + f.details;
    return s;
}

void bbox(const std::vector<double>& pos, double pad, rvec3_t& lo, rvec3_t& hi)
{
    double mn[3] = { 1e30,  1e30,  1e30}, mx[3] = {-1e30, -1e30, -1e30};
    for (size_t a = 0; a < pos.size()/3; ++a)
        for (int d = 0; d < 3; ++d)
        {
            mn[d] = std::min(mn[d], pos[3*a+d]);
            mx[d] = std::max(mx[d], pos[3*a+d]);
        }
    lo = rvec3_t(mn[0]-pad, mn[1]-pad, mn[2]-pad);
    hi = rvec3_t(mx[0]+pad, mx[1]+pad, mx[2]+pad);
}

//! Visit the n^3 grid points of the padded box (C-order, k fastest); write origin/spacing.
template <class F> void for_grid(const std::vector<double>& positions, int n, double pad, double* origin, double* spacing, F&& f)
{
    rvec3_t lo, hi; bbox(positions, pad, lo, hi);
    const rvec3_t sp((hi.x-lo.x)/(n-1), (hi.y-lo.y)/(n-1), (hi.z-lo.z)/(n-1));
    origin[0]=lo.x;  origin[1]=lo.y;  origin[2]=lo.z;
    spacing[0]=sp.x; spacing[1]=sp.y; spacing[2]=sp.z;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k)
                f(rvec3_t(lo.x+sp.x*i, lo.y+sp.y*j, lo.z+sp.z*k));
}

//! THE ONE MOLECULAR SAMPLER, for a live run and a view alike: \a f on the n^3 box padded \a pad past \a positions.
void sample(const std::vector<double>& positions, const qchem::ScalarFunction<double>& f, int n, double pad, double* out, double* origin,
            double* spacing)
{
    size_t idx = 0;
    for_grid(positions, n, pad, origin, spacing, [&](const rvec3_t& r){ out[idx++] = f(r); });
}
//! THE ONE STATED-BOX SAMPLER, for a live crystal and a view alike: n3 points at origin + (i,j,k) * spacing, C-order (the last fastest).
//! The box goes to the field's BATCH evaluation, op(rvec3vec_t), which a charge or spin density threads over its points
//! (qchem::InnerThreads(), so the GUI's Threads(openmp=N) applies).  In slabs of whole i-planes of at least kSlabPoints, so
//! the point list stays bounded on a big box while each call still has enough points to share among the threads.
void sample_box(const qchem::ScalarFunction<double>* f, const int* n3, const double* origin, const double* spacing, double* out)
{
    const size_t plane = size_t(n3[1])*size_t(n3[2]);
    if (!f)                                                    // a null field is the zero field (an unpolarized run's converged m)
    {
        std::fill(out, out + plane*size_t(n3[0]), 0.0);
        return;
    }
    constexpr size_t kSlabPoints = 1u << 16;
    const int planesPerSlab = int(std::max<size_t>(1, (kSlabPoints + plane - 1)/std::max<size_t>(plane, 1)));
    size_t idx = 0;
    for (int i0 = 0; i0 < n3[0]; i0 += planesPerSlab)
    {
        const int i1 = std::min(n3[0], i0 + planesPerSlab);
        rvec3vec_t rs(size_t(i1 - i0)*plane);
        size_t q = 0;
        for (int i = i0; i < i1; ++i)
            for (int j = 0; j < n3[1]; ++j)
                for (int k = 0; k < n3[2]; ++k)
                    rs[q++] = rvec3_t(origin[0]+spacing[0]*i, origin[1]+spacing[1]*j, origin[2]+spacing[2]*k);
        const auto v = (*f)(rs);
        for (size_t p = 0; p < q; ++p) out[idx++] = v[p];
    }
}

//! What a molecular request resolves to: the molecule and the facade's options, as qcb_make and qcb_restart both build them.
struct MoleculeRequest
{
    qchem::Molecule           mol;
    qchem::RunOptions         opts;
    qchem::AcceleratorOptions acc;
    nlohmann::json            scf;   //!< the deck-spelled `scf` block of req->options, applied over scf_params(req) by the caller
};

//! The request's molecule alone: its ID names the run the bridge opens BEFORE the options are read (molecule_request), so a refusal
//! while reading them files its Deck row in that run.
qchem::Molecule molecule_of(const qcb_request* req)
{
    qchem::Molecule mol;
    for (int a = 0; a < req->nat; ++a)
        mol.Insert(qchem::Site{req->Z[a], rvec3_t(req->pos3[3*a], req->pos3[3*a+1], req->pos3[3*a+2]),
                               req->netCharge ? req->netCharge[a] : 0.0});
    return mol;
}

//! The request's options for `mol` (molecule_of's): call it inside the open run, since reading the deck-spelled options can refuse.
MoleculeRequest molecule_request(const qcb_request* req, qchem::Molecule mol)
{
    MoleculeRequest r;
    r.mol = std::move(mol);
    if (req->options && *req->options)   // the deck-spelled options first, so the request's own fields below override nothing of theirs
    {
        nlohmann::json j = nlohmann::json::parse(req->options);
        if (!j.contains("schema")) j["schema"] = 2;
        if (j.contains("scf")) { r.scf = j["scf"]; j.erase("scf"); }
        qchem::deck::FromJson(j, r.opts);
    }
    r.opts.molecule.basis     = req->basis;
    r.opts.model        = parse_model(req->model);
    r.opts.pp           = req->pp ? req->pp : "";
    r.opts.molecule.basisFile = req->basisFile ? req->basisFile : "";
    r.opts.seed         = parse_seed(req->seed);
    r.opts.molecule.angular   = parse_angular(req->angular);
    r.opts.imposeSymmetry  = req->symmetry != 0;
    r.opts.spin         = req->polarized ? qchem::SpinGroup::Polarized : qchem::SpinGroup::UnPolarized;
    r.opts.multiplicity = req->multiplicity;
    if (req->meshRadial  > 0) qchem::MoleculeQuadratureMesh(r.opts).nRadial       = req->meshRadial;
    if (req->meshAngular > 0) qchem::MoleculeQuadratureMesh(r.opts).angularDegree = req->meshAngular;
    r.opts.accelerator = qchem::AcceleratorTypeByName(req->accelerator && *req->accelerator ? req->accelerator : "DIIS", "the GUI's accelerator");
    if (req->diisDepth    > 0)   r.acc.diis.nProj         = req->diisDepth;
    if (req->diisSVTol    > 0.0) r.acc.diis.svTol         = req->diisSVTol;
    if (req->diisEngageFD > 0.0) r.acc.diis.engageBelowFD = req->diisEngageFD;   // an unstated gdm gate follows it (the resolver)
    if (req->ladderSwitchAt >= 0.0) r.acc.ladder.switchAt = req->ladderSwitchAt;   // 0 = no tail trigger (stall only)
    return r;
}

//! What an atom request resolves to: the lone atom (Z, net charge) and its options, read in the DECK's spelling by the deck's own
//! readers -- the top-level keys and the `atom` block into RunOptions (deck::FromJson: schema 2, strict), the deck's
//! `acceleratorOptions` into AcceleratorOptions, and its one-stage `scf` block into the run's SCFParams (a stated smearing kT, the
//! gates: what a deck states for an atom, the GUI can; lane G 2026-12-04) -- so the GUI states an atom exactly as a deck does.
struct AtomRequest
{
    qchem::Atom               atom;
    qchem::RunOptions         opts;
    qchem::AcceleratorOptions acc;
};

AtomRequest atom_request(int Z, int charge, const char* optionsJson)
{
    AtomRequest r{qchem::Atom(Z, double(charge)), {}, {}};
    nlohmann::json j = optionsJson && *optionsJson ? nlohmann::json::parse(optionsJson) : nlohmann::json{{"schema", 2}};
    if (j.contains("acceleratorOptions"))
    {
        qchem::deck::FromJson(j["acceleratorOptions"], r.acc);
        j.erase("acceleratorOptions");
    }
    const nlohmann::json scf = j.contains("scf") ? j["scf"] : nlohmann::json{};   // the deck's one-stage `scf` block (smearingkT, gates, ...)
    j.erase("scf");
    qchem::deck::FromJson(j, r.opts);
    if (!scf.is_null()) qchem::deck::FromJson(scf, r.opts.scf);   // the deck's own reader, after the options so nothing of theirs overrides it
    return r;
}

const char* why_name(qchem::RestartRefusal::Why w)
{
    using W = qchem::RestartRefusal::Why;
    switch (w)
    {
        case W::Unreadable: return "unreadable";
        case W::Format:     return "format";
        case W::Kind:       return "kind";
        case W::Mismatch:   return "mismatch";
        case W::Realness:   return "realness";
        case W::RunRefused: return "runRefused";   // the state is usable; a policy refused to build the run (r.policy names the row)
    }
    return "unknown";
}

nlohmann::ordered_json refusal_json(const qchem::RestartRefusal& r)
{
    nlohmann::ordered_json refused={{"why", why_name(r.why)}, {"details", r.details}};
    if (!r.policy.empty()) refused["policy"]=r.policy;   // RunRefused: the refusing policy row's name
    return {{"refused", refused}};
}

//! A facade's RestartedFrom as JSON: null for a fresh run.
nlohmann::ordered_json restarted_json(const std::optional<qchem::RestartSummary>& R)
{
    if (!R) return nullptr;
    return {{"path", R->path}, {"exact", R->exact}, {"warm", R->warm}, {"maxDisplacement", R->maxDisplacement},
            {"electrons", R->electrons}};
}

//! JudgeState as JSON: {"exact": B, "warm": [...]} or {"refused": {why, details}}.
nlohmann::ordered_json judged_json(const qchem::Outcome<std::vector<std::string>, qchem::RestartRefusal>& j)
{
    if (!j) return refusal_json(j.Error());
    return {{"exact", j.Value().empty()}, {"warm", j.Value()}};
}

int write_json(const nlohmann::ordered_json& j, char* out, int outlen)
{
    const std::string s = j.dump(-1, ' ', false, nlohmann::ordered_json::error_handler_t::replace);
    write_error(s.c_str(), out, outlen);
    return int(s.size());
}

//! THE LEVELS, for either door (Calculation::MakeLevels): one list, any structure; {"error": why} before the first converge.
nlohmann::ordered_json levels_json(const std::vector<qchem::Calculation::Level>& levels)
{
    nlohmann::ordered_json a = nlohmann::ordered_json::array();
    for (const auto& L : levels)
        a.push_back({{"e", L.e}, {"occ", L.occupation},
                     {"spin", L.spin == qchem::Spin::Up ? 1 : L.spin == qchem::Spin::Down ? -1 : 0},
                     {"k", {L.k.x, L.k.y, L.k.z}}, {"weight", L.weight}, {"label", L.label}});
    return a;
}
nlohmann::ordered_json levels_json(const qchem::Calculation& c)
{
    const HostLocale host;
    try { return levels_json(c.MakeLevels()); }
    catch (const std::exception& e) { return {{"error", e.what()}}; }
}

//! A refused view: *refused = 1 and "view refused (<why>): <details>" -- told apart from a failure, as a refused restart is.
void view_refused(const qchem::RestartRefusal& r, int* refused, char* err, int errlen)
{
    if (refused) *refused = 1;
    write_error(("view refused (" + std::string(why_name(r.why)) + "): " + r.details).c_str(), err, errlen);
}

//! A refused SETUP (MoleculeSetup::Admit's SetupRefusal: an unstated basis, one that does not cover an element, a route the code
//! does not realize): *refused = 2 and "setup refused (policy <name>): <reason>" -- user input the caller fixes, told apart from a
//! refused state (1) and from a failure (0).
void setup_refused(const qchem::SetupRefusal& r, int* refused, char* err, int errlen)
{
    if (refused) *refused = 2;
    write_error(("setup refused (policy " + r.policy + "): " + r.reason).c_str(), err, errlen);
}

//! A refused BUILD (a facade's Prepare: its BuildRefusal): "build refused (<policy>): <reason>", a failure of the call (its policy row
//! is already in the run's record).
void build_refused(const qchem::BuildRefusal& r, char* err, int errlen)
{
    write_error(("build refused (" + r.policy + "): " + r.reason).c_str(), err, errlen);
}

//! The view's field: 0 = rho, 1 = m, 2 = level \a index's orbital (refused with the reason: no orbitals saved, a complex one).
const qchem::ScalarFunction<double>& view_field(const qcb_view* h, int field, int index)
{
    if (field == 0) return h->view->Density();
    if (field == 1) return h->view->SpinDensity();
    if (field != 2) throw std::invalid_argument("qcb_view: field is 0 (density), 1 (spin density) or 2 (an orbital)");
    if (index < 0) throw std::out_of_range("orbital index " + std::to_string(index) + " is not a level");
    auto o = h->view->Orbital(size_t(index));
    if (!o) throw std::runtime_error(o.Error().details);
    return **o;
}

} // anon namespace

namespace
{
//! A crystal-orbital field (qchem.BandFields), made and sampled on the caller's box inside a report run of its own (the facade's
//! policy rows land there).  0 with the reason in `err` on a refusal or a failure.
template <class Make> int sample_made_field(const std::string& run, Make make, const int* n3, const double* origin, const double* spacing,
                                            double* out, char* err, int errlen)
{
    const HostLocale host;
    try
    {
        const qchem::report::Run r(run);
        auto f=make();
        if (!f) {write_error(f.Error().details.c_str(), err, errlen); return 0;}
        sample_box(f->get(), n3, origin, spacing, out);
        return 1;
    }
    catch (const std::exception& e) { write_error(e.what(), err, errlen); }
    catch (...)                     { write_error("qchem_py: unknown failure", err, errlen); }
    return 0;
}
//! The C API's band window and spin channel, checked: false with the reason in `err` for a code out of range.
bool band_codes(int kind, double lo, double hi, int spin, qchem::BandFields::BandWindow& w, qchem::BandFields::SpinChannel& ch, char* err, int errlen)
{
    using BW=qchem::BandFields::BandWindow;
    using SC=qchem::BandFields::SpinChannel;
    if (kind<0 || kind>3 || spin<0 || spin>3)
    {
        write_error("band density: kind 0 bands, 1 energies, 2 VBM, 3 CBM; spin 0 total, 1 up, 2 down, 3 up - down", err, errlen);
        return false;
    }
    constexpr BW::Kind kinds[]={BW::Kind::Bands, BW::Kind::Energies, BW::Kind::VBM, BW::Kind::CBM};
    constexpr SC       spins[]={SC::Total, SC::Up, SC::Down, SC::Moment};
    w=BW{.kind=kinds[kind], .lo=lo, .hi=hi};
    ch=spins[spin];
    return true;
}
//! qcb_post's kind as a RunCommand (THROWS on an unknown kind: the caller passed a wrong integer).
qchem::RunCommand posted(int kind, const char* path)
{
    using K = qchem::RunCommand::Kind;
    const K k = kind == 0 ? K::Stop : kind == 1 ? K::SaveAndStop : kind == 2 ? K::Checkpoint
              : throw std::invalid_argument("qchem_py: unknown run-control kind " + std::to_string(kind) + " (0 stop, 1 save-and-stop, 2 checkpoint)");
    return qchem::RunCommand{.kind = k, .path = path ? path : ""};
}
} // namespace

extern "C" {

qcb_calc* qcb_make(const qcb_request* req, qcb_row_fn step, qcb_sink* sink, char* err, int errlen)
{
    return qcb_start(req, nullptr, 0, step, sink, nullptr, nullptr, err, errlen);
}

int qcb_trap_canary(qcb_trap* trap, char* err, int errlen)
{
    qcb_trap mine{};
    qcb_trap& seen = trap ? *trap : mine;
    (void)recorded(&seen, err, errlen, []
    {
        volatile double zero = 0.0;            // volatile: neither folded nor dropped
        volatile double nan = zero / zero;
        (void)nan;
        return 0;
    });
    return seen.hit;
}

static qcb_calc* start_body(const qcb_request* req, const char* path, int buildOnly, qcb_row_fn step, qcb_sink* sink, int* refused,
                    char* err, int errlen)
{
    const HostLocale host;
    if (refused) *refused = 0;
    try
    {
        auto h = std::make_unique<qcb_calc>();
        h->positions.assign(req->pos3, req->pos3 + 3*req->nat);
        auto mol = molecule_of(req);

        // The bridge is the DRIVER (user ruling D): it opens the run the facade writes into -- "<ID>", as for a Converge --
        // BEFORE the options are read and the setup checks them, so a refusal at either files its record (its Deck / policy rows) too.
        // A BUILD (no SCF) files "<ID> build", as a crystal's deck build does; its first qcb_converge reuses the graph.
        h->id     = mol.ID();
        const qchem::report::Run run(buildOnly ? h->id + " build" : h->id);
        auto r = molecule_request(req, std::move(mol));
        r.opts.scf = scf_params(*req);   // the run's SCF settings live in the setup (R10); a re-run edits only NMaxIter
        if (!r.scf.is_null()) qchem::deck::FromJson(r.scf, r.opts.scf);   // the deck-spelled scf block (a smearing flavour), the deck's reader
        auto admitted = qchem::MoleculeSetup::Admit(r.mol, r.opts, r.acc);       // deep-copies mol
        if (!admitted) { setup_refused(admitted.Error(), refused, err, errlen); return nullptr; }
        const auto setup = admitted.TakeValue();
        // The observer rides Prepare, so the trace of the first SCF streams from its first iteration.
        auto observer = step ? forward_to(step, sink) : MoleculeCalculation::Observer{};
        if (path && *path)
        {
            // A refusal is a VALUE (the facade's RestartRefusal): the caller decides on a fresh run, so it is told apart from a failure.
            auto R = buildOnly ? MoleculeCalculation::PrepareRestart(path, setup, r.opts.scf, std::move(observer))
                               : MoleculeCalculation::Restart(path, setup, r.opts.scf, std::move(observer));
            if (!R)
            {
                if (refused) *refused = 1;
                write_error(("restart refused (" + std::string(why_name(R.Error().why)) + "): " + R.Error().details).c_str(), err, errlen);
                return nullptr;
            }
            h->calc = std::make_unique<DrivenMolecule>(R.TakeValue());
        }
        else
        {
            // A build refusal is the call's error (its policy row is already in the run's record).
            auto P = MoleculeCalculation::Prepare(setup, std::move(observer));
            if (!P) { build_refused(P.Error(), err, errlen); return nullptr; }
            h->calc = std::make_unique<DrivenMolecule>(P.TakeValue());
            // A non-converged SCF is not a failure of this call: the caller reads it through qcb_failure / the result.
            if (!buildOnly) (void)h->calc->Base().Converge();
        }
        // The sink lives only for this call: detach it before returning (qcb_converge attaches its own).
        h->calc->OnIteration(MoleculeCalculation::Observer{});
        return h.release();
    }
    catch (const std::exception& e) { write_error(e.what(), err, errlen); }
    catch (...)                     { write_error("qchem_py: unknown failure", err, errlen); }
    return nullptr;
}
qcb_calc* qcb_start(const qcb_request* req, const char* path, int buildOnly, qcb_row_fn step, qcb_sink* sink, int* refused,
                    qcb_trap* trap, char* err, int errlen)
{
    return recorded(trap, err, errlen, [&]{ return start_body(req, path, buildOnly, step, sink, refused, err, errlen); });
}

static qcb_calc* start_atom_body(int Z, int charge, const char* optionsJson, const char* path, int buildOnly, qcb_row_fn step, qcb_sink* sink,
                         int* refused, char* err, int errlen)
{
    const HostLocale host;
    if (refused) *refused = 0;
    try
    {
        auto h = std::make_unique<qcb_calc>();
        h->positions = {0.0, 0.0, 0.0};                 // the radial atom sits at the origin
        // The bridge is the DRIVER: it opens the run (its build run, as a molecule's) before the options are read and the setup checks
        // them, so a refusal at either files its record.  The run is named by the atom alone.
        h->id = qchem::Atom(Z, double(charge)).ID();
        const qchem::report::Run run(buildOnly ? h->id + " build" : h->id);
        auto r = atom_request(Z, charge, optionsJson);
        auto admitted = qchem::AtomSetup::Admit(r.atom, r.opts, r.acc);
        if (!admitted) { setup_refused(admitted.Error(), refused, err, errlen); return nullptr; }
        const auto setup = admitted.TakeValue();
        auto observer = step ? forward_to(step, sink) : Driven::Observer{};
        if (path && *path)
        {
            auto R = buildOnly ? qchem::AtomCalculation::PrepareRestart(path, setup, setup->opts.scf, std::move(observer))
                               : qchem::AtomCalculation::Restart(path, setup, setup->opts.scf, std::move(observer));
            if (!R)
            {
                if (refused) *refused = 1;
                write_error(("restart refused (" + std::string(why_name(R.Error().why)) + "): " + R.Error().details).c_str(), err, errlen);
                return nullptr;
            }
            h->calc = std::make_unique<DrivenAtom>(R.TakeValue());
        }
        else
        {
            auto P = qchem::AtomCalculation::Prepare(setup, std::move(observer));
            if (!P) { build_refused(P.Error(), err, errlen); return nullptr; }
            h->calc = std::make_unique<DrivenAtom>(P.TakeValue());
            if (!buildOnly) (void)h->calc->Base().Converge();
        }
        h->calc->OnIteration(Driven::Observer{});       // the sink lives only for this call
        return h.release();
    }
    catch (const std::exception& e) { write_error(e.what(), err, errlen); }
    catch (...)                     { write_error("qchem_py: unknown failure", err, errlen); }
    return nullptr;
}
qcb_calc* qcb_start_atom(int Z, int charge, const char* optionsJson, const char* path, int buildOnly, qcb_row_fn step, qcb_sink* sink,
                         int* refused, qcb_trap* trap, char* err, int errlen)
{
    return recorded(trap, err, errlen, [&]{ return start_atom_body(Z, charge, optionsJson, path, buildOnly, step, sink, refused, err, errlen); });
}

int qcb_judge_state(const qcb_calc* h, const char* path, char* out, int outlen)
{
    const HostLocale host;
    return write_json(judged_json(h->calc->Base().JudgeState(path)), out, outlen);
}

int qcb_restarted_from(const qcb_calc* h, char* out, int outlen)
{
    return write_json(restarted_json(h->calc->Base().RestartedFrom()), out, outlen);
}

void qcb_free(qcb_calc* h) { delete h; }

static int converge_body(qcb_calc* h, int maxIter, const char* saveTo, qcb_row_fn step, qcb_sink* sink, char* err, int errlen)
{
    const HostLocale host;
    try
    {
        h->calc->OnIteration(step ? forward_to(step, sink) : MoleculeCalculation::Observer{});
        h->control->SetDefaultSavePath(saveTo ? saveTo : "");   // a save-and-stop with no path saves where this converge saves
        h->calc->Base().Control(h->control);                    // qcb_post's commands, polled at each iteration's end
        const auto out = [&]{ const qchem::report::Run run(h->id);
                              auto r=h->calc->Base().Converge([&](qchem::SCFParams& q){ q.NMaxIter = size_t(maxIter); });
                              if (saveTo && *saveTo) h->calc->Base().SaveState(saveTo);   // inside the run, as rundeck's save files
                              return r; }();
        h->calc->OnIteration(MoleculeCalculation::Observer{});      // the sink lives only for this call
        if (out) return 1;
        write_error(describe(out.Error()).c_str(), err, errlen);
        return 0;
    }
    catch (const StoppedByUser& e) { h->calc->OnIteration(MoleculeCalculation::Observer{}); write_error(e.what(), err, errlen); return 0; }
    catch (const std::exception& e) { write_error(e.what(), err, errlen); }
    catch (...)                     { write_error("qchem_py: unknown failure", err, errlen); }
    return -1;
}
int qcb_converge(qcb_calc* h, int maxIter, const char* saveTo, qcb_row_fn step, qcb_sink* sink, qcb_trap* trap, char* err, int errlen)
{
    return recorded(trap, err, errlen, [&]{ return converge_body(h, maxIter, saveTo, step, sink, err, errlen); });
}

int qcb_post(qcb_calc* h, int kind, const char* path, char* err, int errlen)
{
    try { h->control->Post(posted(kind, path)); return 1; }
    catch (const std::exception& e) { write_error(e.what(), err, errlen); }
    return -1;
}

int qcb_solid_post(qcb_solid* h, int kind, const char* path, char* err, int errlen)
{
    try { h->control->Post(posted(kind, path)); return 1; }
    catch (const std::exception& e) { write_error(e.what(), err, errlen); }
    return -1;
}

int qcb_failure(const qcb_calc* h, char* out, int outlen)
{
    const auto r = h->calc->Base().Result();
    write_error(r ? "" : describe(r.Error()).c_str(), out, outlen);
    return r ? 0 : 1;
}

double qcb_energy    (const qcb_calc* h) { return h->calc->Energy(); }
int    qcb_converged (const qcb_calc* h) { return h->calc->IsConverged() ? 1 : 0; }
int    qcb_iterations(const qcb_calc* h) { return int(h->calc->IterationCount()); }
int    qcb_natoms    (const qcb_calc* h) { return int(h->positions.size()/3); }

void qcb_atoms(const qcb_calc* h, int* Z_out, double* xyz_out)
{
    const qchem::Structure& st = h->calc->GetStructure();
    size_t a = 0;
    for (const qchem::Site& site : st.Sites()) Z_out[a++] = site.Z;
    std::memcpy(xyz_out, h->positions.data(), h->positions.size()*sizeof(double));
}

int qcb_levels(const qcb_calc* h, char* out, int outlen) { return write_json(levels_json(h->calc->Base()), out, outlen); }

void qcb_density(const qcb_calc* h, int n, double pad, double* out, double* origin, double* spacing)
{
    sample(h->positions, h->calc->Density(), n, pad, out, origin, spacing);
}

int qcb_iterate_density(const qcb_calc* h, int spin, int n, double pad, double* out, double* origin, double* spacing,
                        char* err, int errlen)
{
    const HostLocale host;
    try
    {
        const auto f = h->calc->MakeIterateDensity(spin != 0);
        sample(h->positions, *f, n, pad, out, origin, spacing);
        return 1;
    }
    catch (const std::exception& e) { write_error(e.what(), err, errlen); }
    catch (...)                     { write_error("qchem_py: unknown failure", err, errlen); }
    return 0;
}

void qcb_spin_density(const qcb_calc* h, int n, double pad, double* out, double* origin, double* spacing)
{
    sample(h->positions, h->calc->SpinDensity(), n, pad, out, origin, spacing);
}

int qcb_orbital(const qcb_calc* h, int index, int n, double pad, double* out, double* origin, double* spacing)
{
    const auto* phi = index < 0 ? nullptr : h->calc->Orbital(size_t(index));
    if (!phi) return 0;
    sample(h->positions, *phi, n, pad, out, origin, spacing);
    return 1;
}

int qcb_atom_orbital(const qcb_calc* h, int index, int m, int n, double pad, double* out, double* origin, double* spacing, char* err, int errlen)
{
    const HostLocale host;
    try
    {
        if (index<0) {write_error("qcb_atom_orbital: a level index is >= 0", err, errlen); return 0;}
        std::string why;
        const auto f=h->calc->MakeAtomicOrbital(size_t(index), m, why);
        if (!f) {write_error(why.c_str(), err, errlen); return 0;}
        sample(h->positions, *f, n, pad, out, origin, spacing);
        return 1;
    }
    catch (const std::exception& e) { write_error(e.what(), err, errlen); }
    catch (...)                     { write_error("qchem_py: unknown failure", err, errlen); }
    return 0;
}

int qcb_level_partners(const qcb_calc* h, int index, int* l, int* ms, int maxms)
{
    try
    {
        if (index<0) return -1;
        const std::vector<int> P=h->calc->LevelPartners(size_t(index), *l);
        if (*l<0) return -1;
        const int n=std::min(int(P.size()), maxms);
        for (int i=0;i<n;i++) ms[i]=P[size_t(i)];
        return n;
    }
    catch (...) { return -1; }
}

void qcb_gradient(const qcb_calc* h, int n, double pad, double* out, double* origin, double* spacing)
{
    const auto& rho = h->calc->Density();
    size_t idx = 0;
    for_grid(h->positions, n, pad, origin, spacing, [&](const rvec3_t& r)
    {
        const vec3_t<double> g = rho.Gradient(r);
        out[idx++] = g.x; out[idx++] = g.y; out[idx++] = g.z;
    });
}

// -- periodic runs ---------------------------------------------------------------------------------------------------

static qcb_solid* solid_make_body(const char* deckJson, char* err, int errlen)
{
    const HostLocale host;
    try
    {
        auto h = std::make_unique<qcb_solid>();
        const auto deck = nlohmann::json::parse(deckJson);
        // The bridge is the driver: it opens the runs -- this one BEFORE the deck is read, so a refusal while reading it files
        // its record too.  Its name is RunSpec::StructureName's, read off the raw deck (the spec does not exist yet).
        const auto& st = deck.contains("structure") ? deck["structure"] : nlohmann::json();
        const std::string name = st.is_string() ? st.get<std::string>() : st.is_object() ? st.value("name", std::string("inline")) : "deck";
        const qchem::report::Run run(name + " build");
        qchem::deck::FromJson(deck, h->spec);                               // strict: an unknown key throws, naming it
        const qchem::ScopedWorkerThreads threads(h->spec.threads);          // the deck's threads, per call (absent = the process's)
        h->calc = qchem::deck::PrepareAs<qchem::SolidCalculation>(h->spec); // the observer is attached per Converge (OnIteration)
        return h.release();
    }
    catch (const std::exception& e) { write_error(e.what(), err, errlen); }
    catch (...)                     { write_error("qchem_py: unknown failure", err, errlen); }
    return nullptr;
}
qcb_solid* qcb_solid_make(const char* deckJson, qcb_trap* trap, char* err, int errlen)
{
    return recorded(trap, err, errlen, [&]{ return solid_make_body(deckJson, err, errlen); });
}

void qcb_solid_free(qcb_solid* h) { delete h; }

static int solid_converge_body(qcb_solid* h, qcb_row_fn step, qcb_sink* sink, char* err, int errlen)
{
    const HostLocale host;
    try
    {
        h->calc->OnIteration(step ? forward_to(step, sink) : SolidCalculation::Observer{});
        h->calc->Control(h->control);                           // qcb_solid_post's commands, polled at each iteration's end
        h->attempted = true;
        const qchem::report::Run run(h->spec.StructureName());
        const qchem::ScopedWorkerThreads threads(h->spec.threads);
        const auto out = h->calc->Converge(qchem::deck::ScheduleToRun(h->spec));
        h->calc->OnIteration(SolidCalculation::Observer{});      // the sink lives only for this call
        if (out) return 1;
        write_error(describe(out.Error()).c_str(), err, errlen);
        return 0;
    }
    catch (const StoppedByUser& e)  { h->calc->OnIteration(SolidCalculation::Observer{}); write_error(e.what(), err, errlen); return 0; }
    catch (const std::exception& e) { write_error(e.what(), err, errlen); }
    catch (...)                     { write_error("qchem_py: unknown failure", err, errlen); }
    h->calc->OnIteration(SolidCalculation::Observer{});
    return -1;
}
int qcb_solid_converge(qcb_solid* h, qcb_row_fn step, qcb_sink* sink, qcb_trap* trap, char* err, int errlen)
{
    return recorded(trap, err, errlen, [&]{ return solid_converge_body(h, step, sink, err, errlen); });
}

int qcb_solid_failure(const qcb_solid* h, char* out, int outlen)
{
    if (!h->attempted) { write_error("not converged yet", out, outlen); return 1; }
    const auto r = h->calc->Result();
    write_error(r ? "" : describe(r.Error()).c_str(), out, outlen);
    return r ? 0 : 1;
}

int qcb_solid_energy(const qcb_solid* h, double* energy)
{
    if (!h->attempted) return 0;
    const auto r = h->calc->Result();
    if (!r) return 0;
    *energy = r.Value().Energy();
    return 1;
}

int qcb_solid_iterations(const qcb_solid* h) { return int(h->calc->IterationCount()); }

int qcb_solid_resolved(const qcb_solid* h, char* out, int outlen)
{
    qchem::deck::RunSpec spec = h->spec;
    (void)qchem::deck::Resolve(spec);                     // fills the derived Nelec / species, as Run's record does
    const std::string s = qchem::deck::ToJson(spec).dump(2);
    write_error(s.c_str(), out, outlen);
    return int(s.size());
}

int qcb_solid_field(const qcb_solid* h, int spin, int iterate, const int* n3, const double* origin, const double* spacing,
                    double* out, char* err, int errlen)
{
    const HostLocale host;
    try
    {
        const qchem::ScopedWorkerThreads threads(h->spec.threads);
        std::unique_ptr<SolidCalculation::sf_t> owned;
        const SolidCalculation::sf_t* f = nullptr;
        if (iterate)
        {
            if (spin) owned = h->calc->MakeIterateSpinDensity();
            else      owned = h->calc->MakeIterateDensity();
            f = owned.get();
        }
        else   // the LAST ATTEMPT's rho / m, converged or not, as a molecule's and an atom's (user 2026-12-10: "there should be no good
        {      // reason why solids are different from atoms and molecules when it comes to simply asking for the density"); it THROWS
               // the library's reason before the first attempt
            if (spin) f = &h->calc->LastAttemptSpinDensity();
            else      f = &h->calc->LastAttemptDensity();
        }
        sample_box(f, n3, origin, spacing, out);
        return 1;
    }
    catch (const std::exception& e) { write_error(e.what(), err, errlen); }
    catch (...)                     { write_error("qchem_py: unknown failure", err, errlen); }
    return 0;
}

int qcb_solid_judge_state(const qcb_solid* h, const char* path, char* out, int outlen)
{
    const HostLocale host;
    return write_json(judged_json(h->calc->JudgeState(path)), out, outlen);
}

int qcb_solid_restarted_from(const qcb_solid* h, char* out, int outlen)
{
    return write_json(restarted_json(h->calc->RestartedFrom()), out, outlen);
}

int qcb_solid_levels(const qcb_solid* h, char* out, int outlen) { return write_json(levels_json(*h->calc), out, outlen); }


int qcb_solid_level_field(const qcb_solid* h, int index, int field, const int* n3, const double* origin, const double* spacing,
                          double* out, char* err, int errlen)
{
    using LF=qchem::BandFields::LevelField;
    if (index<0 || field<0 || field>1) {write_error("qcb_solid_level_field: index >= 0 and field 0 (|psi|^2) or 1 (signed) only", err, errlen); return 0;}
    const qchem::ScopedWorkerThreads threads(h->spec.threads);
    return sample_made_field(h->spec.StructureName()+" crystal orbital", [&]
    {
        if (!h->attempted) throw std::runtime_error("no SCF has run: there are no crystal orbitals yet");
        return h->calc->MakeLevelField(size_t(index), field==1 ? LF::Signed : LF::Modulus2);
    }, n3, origin, spacing, out, err, errlen);
}

int qcb_solid_band_density(const qcb_solid* h, int kind, double lo, double hi, int spin, const int* n3, const double* origin,
                           const double* spacing, double* out, char* err, int errlen)
{
    qchem::BandFields::BandWindow w;
    qchem::BandFields::SpinChannel ch;
    if (!band_codes(kind, lo, hi, spin, w, ch, err, errlen)) return 0;
    const qchem::ScopedWorkerThreads threads(h->spec.threads);
    return sample_made_field(h->spec.StructureName()+" band density", [&]
    {
        if (!h->attempted) throw std::runtime_error("no SCF has run: there is no band density yet");
        return h->calc->MakeBandDensity(w, ch);
    }, n3, origin, spacing, out, err, errlen);
}

int qcb_solid_bands(const qcb_solid* h, int ncorners, const double* corners, int pointsPerSegment, int nbreaks, const int* breaks,
                    int numBands, double* k, double* distance, double* up, double* down, double* edges, int* nBands, int* polarized,
                    char* err, int errlen)
{
    const HostLocale host;
    if (ncorners<2 || pointsPerSegment<1 || numBands<1)
    {
        write_error("qcb_solid_bands: at least 2 corners, pointsPerSegment >= 1 and numBands >= 1", err, errlen);
        return 0;
    }
    try
    {
        const qchem::ScopedWorkerThreads threads(h->spec.threads);
        const qchem::report::Run r(h->spec.StructureName()+" bands");
        if (!h->attempted) throw std::runtime_error("no SCF has run: there are no bands yet");
        SolidCalculation::BandPath path;
        for (int c=0;c<ncorners;c++) path.corners.push_back(rvec3_t(corners[3*c], corners[3*c+1], corners[3*c+2]));
        path.pointsPerSegment=size_t(pointsPerSegment);
        for (int i=0;i<nbreaks;i++) {if (breaks[i]<0) throw std::runtime_error("qcb_solid_bands: a negative break"); path.breaks.push_back(size_t(breaks[i]));}
        auto B=h->calc->MakeBands(path, size_t(numBands));
        if (!B) {write_error(B.Error().details.c_str(), err, errlen); return 0;}
        const std::set<size_t> distinct(path.breaks.begin(), path.breaks.end());
        const size_t np=1+(size_t(ncorners-1)-distinct.size())*size_t(pointsPerSegment)+distinct.size();
        if (B->k.size()!=np) throw std::logic_error("qcb_solid_bands: the facade's path has "+std::to_string(B->k.size())+" points, not "+std::to_string(np));
        const size_t nb=B->up.columns();
        for (size_t p=0;p<np;p++)
        {
            k[3*p]=B->k[p].x; k[3*p+1]=B->k[p].y; k[3*p+2]=B->k[p].z;
            distance[p]=B->distance[p];
            for (size_t j=0;j<nb;j++)
            {
                up[p*size_t(numBands)+j]=B->up(p,j);
                if (B->down.rows()==np) down[p*size_t(numBands)+j]=B->down(p,j);
            }
        }
        const SolidCalculation::BandEdges* E[2]={&B->edgesUp, &B->edgesDown};
        for (int c=0;c<2;c++)
        {
            edges[6*c]  =E[c]->gapped ? 1.0 : 0.0;
            edges[6*c+1]=E[c]->vbm ? 1.0 : 0.0;
            edges[6*c+2]=E[c]->vbm.value_or(0.0);
            edges[6*c+3]=E[c]->cbm ? 1.0 : 0.0;
            edges[6*c+4]=E[c]->cbm.value_or(0.0);
            edges[6*c+5]=E[c]->eFermi;
        }
        *nBands=int(nb);
        *polarized=B->down.rows()==np ? 1 : 0;
        return 1;
    }
    catch (const std::exception& e) { write_error(e.what(), err, errlen); }
    catch (...)                     { write_error("qchem_py: unknown failure", err, errlen); }
    return 0;
}

int qcb_solid_standard_path(const qcb_solid* h, char* out, int outlen)
{
    const HostLocale host;
    nlohmann::ordered_json answer;
    try
    {
        const qchem::report::Run r(h->spec.StructureName()+" band path");
        auto p=h->calc->MakeStandardBandPath(1);
        if (!p) answer={{"error", p.Error().details}};
        else
        {
            nlohmann::ordered_json c=nlohmann::ordered_json::array();
            for (const auto& k : p->corners) c.push_back({k.x, k.y, k.z});
            answer={{"corners", c}, {"labels", p->labels}, {"breaks", p->breaks}, {"source", p->source}};
        }
    }
    catch (const std::exception& e) { answer={{"error", e.what()}}; }
    return write_json(answer, out, outlen);
}

// -- a saved state, DRAWN (qchem::StateView): the GUI's door for a reopened run -----------------------------------------------

qcb_view* qcb_view_molecule(const qcb_request* req, const char* path, int* refused, char* err, int errlen)
{
    const HostLocale host;
    if (refused) *refused = 0;
    try
    {
        auto h = std::make_unique<qcb_view>();
        h->positions.assign(req->pos3, req->pos3 + 3*req->nat);
        auto mol = molecule_of(req);
        // The bridge is the DRIVER: it opens the run before the options are read, and the "view" section the view reports into (one level in).
        const qchem::report::Run     run(mol.ID() + " view");
        auto r = molecule_request(req, std::move(mol));
        const qchem::report::Section section("view");
        auto admitted = qchem::MoleculeSetup::Admit(r.mol, r.opts, r.acc);
        if (!admitted) { setup_refused(admitted.Error(), refused, err, errlen); return nullptr; }
        auto V = MoleculeCalculation::ViewState(path ? path : "", admitted.TakeValue());
        if (!V) { view_refused(V.Error(), refused, err, errlen); return nullptr; }
        h->view = V.TakeValue();
        return h.release();
    }
    catch (const std::exception& e) { write_error(e.what(), err, errlen); }
    catch (...)                     { write_error("qchem_py: unknown failure", err, errlen); }
    return nullptr;
}

qcb_view* qcb_view_atom(int Z, int charge, const char* optionsJson, const char* path, int* refused, char* err, int errlen)
{
    const HostLocale host;
    if (refused) *refused = 0;
    try
    {
        auto h = std::make_unique<qcb_view>();
        h->positions = {0.0, 0.0, 0.0};
        const qchem::report::Run     run(qchem::Atom(Z, double(charge)).ID() + " view");   // open before the options are read
        auto r = atom_request(Z, charge, optionsJson);
        const qchem::report::Section section("view");
        auto admitted = qchem::AtomSetup::Admit(r.atom, r.opts, r.acc);
        if (!admitted) { setup_refused(admitted.Error(), refused, err, errlen); return nullptr; }
        auto V = qchem::AtomCalculation::ViewState(path ? path : "", admitted.TakeValue());
        if (!V) { view_refused(V.Error(), refused, err, errlen); return nullptr; }
        h->view = V.TakeValue();
        return h.release();
    }
    catch (const std::exception& e) { write_error(e.what(), err, errlen); }
    catch (...)                     { write_error("qchem_py: unknown failure", err, errlen); }
    return nullptr;
}

qcb_view* qcb_view_solid(const char* deckJson, const char* path, int* refused, char* err, int errlen)
{
    const HostLocale host;
    if (refused) *refused = 0;
    try
    {
        auto h = std::make_unique<qcb_view>();
        const auto deck = nlohmann::json::parse(deckJson);
        const auto& st = deck.contains("structure") ? deck["structure"] : nlohmann::json();
        const std::string name = st.is_string() ? st.get<std::string>() : st.is_object() ? st.value("name", std::string("inline")) : "deck";
        const qchem::report::Run     run(name + " view");
        const qchem::report::Section section("view");
        qchem::deck::RunSpec spec;
        qchem::deck::FromJson(deck, spec);
        const qchem::ScopedWorkerThreads threads(spec.threads);
        auto V = qchem::deck::View(spec, path ? path : "");
        if (!V) { view_refused(V.Error(), refused, err, errlen); return nullptr; }
        h->view = V.TakeValue();
        return h.release();
    }
    catch (const std::exception& e) { write_error(e.what(), err, errlen); }
    catch (...)                     { write_error("qchem_py: unknown failure", err, errlen); }
    return nullptr;
}

void qcb_view_free(qcb_view* h) { delete h; }

int qcb_view_levels(const qcb_view* h, char* out, int outlen)
{
    const HostLocale host;
    return write_json(levels_json(h->view->GetLevels()), out, outlen);
}

int qcb_view_summary(const qcb_view* h, char* out, int outlen)
{
    const HostLocale host;
    const qchem::StateSummary&   s = h->view->Summary();
    const qchem::RestartSummary& j = h->view->Judgement();
    return write_json({{"path", j.path}, {"label", s.label}, {"converged", s.converged}, {"iterations", s.iterations},
                       {"energy", s.energy}, {"exact", j.exact}, {"warm", j.warm}, {"electrons", j.electrons}}, out, outlen);
}


int qcb_view_padded(const qcb_view* h, int field, int index, int n, double pad, double* out, double* origin, double* spacing,
                    char* err, int errlen)
{
    const HostLocale host;
    try
    {
        if (h->positions.empty()) throw std::logic_error("a crystal's view has no padded box: state the box (qcb_view_field)");
        sample(h->positions, view_field(h, field, index), n, pad, out, origin, spacing);
        return 1;
    }
    catch (const std::exception& e) { write_error(e.what(), err, errlen); }
    catch (...)                     { write_error("qchem_py: unknown failure", err, errlen); }
    return 0;
}

int qcb_view_field(const qcb_view* h, int field, int index, const int* n3, const double* origin, const double* spacing, double* out,
                   char* err, int errlen)
{
    const HostLocale host;
    try
    {
        sample_box(&view_field(h, field, index), n3, origin, spacing, out);
        return 1;
    }
    catch (const std::exception& e) { write_error(e.what(), err, errlen); }
    catch (...)                     { write_error("qchem_py: unknown failure", err, errlen); }
    return 0;
}

int qcb_view_level_field(const qcb_view* h, int index, int field, const int* n3, const double* origin, const double* spacing,
                         double* out, char* err, int errlen)
{
    using LF=qchem::BandFields::LevelField;
    if (index<0 || field<0 || field>1) {write_error("qcb_view_level_field: index >= 0 and field 0 (|psi|^2) or 1 (signed) only", err, errlen); return 0;}
    return sample_made_field(h->view->Summary().label+" view crystal orbital",
                             [&]{ return h->view->MakeLevelField(size_t(index), field==1 ? LF::Signed : LF::Modulus2); },
                             n3, origin, spacing, out, err, errlen);
}

int qcb_view_band_density(const qcb_view* h, int kind, double lo, double hi, int spin, const int* n3, const double* origin,
                          const double* spacing, double* out, char* err, int errlen)
{
    qchem::BandFields::BandWindow w;
    qchem::BandFields::SpinChannel ch;
    if (!band_codes(kind, lo, hi, spin, w, ch, err, errlen)) return 0;
    return sample_made_field(h->view->Summary().label+" view band density", [&]{ return h->view->MakeBandDensity(w, ch); },
                             n3, origin, spacing, out, err, errlen);
}

// -- the run record ---------------------------------------------------------------------------------------------------

int qcb_report(char* out, int outlen)
{
    const std::string s = qchem::report::GlobalReport().dump(-1, ' ', false, nlohmann::ordered_json::error_handler_t::replace);
    write_error(s.c_str(), out, outlen);
    return int(s.size());
}

int qcb_current_report(char* out, int outlen)
{
    const std::string s = qchem::report::Depth()>0
        ? qchem::report::CurrentRunReport().dump(-1, ' ', false, nlohmann::ordered_json::error_handler_t::replace) : std::string();
    write_error(s.c_str(), out, outlen);
    return int(s.size());
}

void qcb_clear_report() { if (qchem::report::Depth()==0) qchem::report::ClearGlobal(); }

// -- detected symmetry -----------------------------------------------------------------------------------------------

double qcb_default_symmetry_tol() { return qchem::RunOptions{}.symmetryTol; }

int qcb_point_group(const int* species, int nat, const double* pos3, double tol,
                    char* symbol, int symlen, char* abelian, int ablen)
{
    try
    {
        std::vector<int> kinds(species, species+nat);
        std::vector<rvec3_t> places;
        std::vector<qchem::Symmetry::Molecule::SymPoint> pts;
        for (int a = 0; a < nat; ++a)
        {
            places.emplace_back(pos3[3*a], pos3[3*a+1], pos3[3*a+2]);
            pts.push_back({species[a], places.back()});
        }
        const auto whole = qchem::Symmetry::StructureSymmetry::Detect(kinds, places, tol);
        const std::string name = whole->PointGroupName();
        write_error(name.c_str(), symbol, symlen);
        write_error(qchem::Symmetry::Molecule::BuildAbelianGroup(pts, tol).table.symbol.c_str(), abelian, ablen);
        const bool everyTurnAboutTheAxis = name.find("∞") != std::string::npos;   // NumOps() counts the half turn alone there
        return everyTurnAboutTheAxis ? 0 : int(whole->NumOps());
    }
    catch (const std::exception& e) { write_error(e.what(), symbol, symlen); }
    catch (...)                     { write_error("qchem_py: unknown failure", symbol, symlen); }
    return -1;
}

int qcb_space_group(const double* L, const int* species, int nat, const double* frac3, const int* moments, double tol,
                    char* symbol, int symlen, int* symmorphic, char* err, int errlen)
{
    try
    {
        // the cell matrix's COLUMNS are the lattice vectors; the caller's rows are
        const qchem::Matrix3D<double> A(L[0], L[3], L[6], L[1], L[4], L[7], L[2], L[5], L[8]);
        const std::vector<int> kinds(species, species+nat);
        std::vector<rvec3_t> places;
        for (int a = 0; a < nat; ++a) places.emplace_back(frac3[3*a], frac3[3*a+1], frac3[3*a+2]);
        const std::vector<int> signs = moments ? std::vector<int>(moments, moments+nat) : std::vector<int>();
        const auto g = qchem::Symmetry::StructureSymmetry::Detect(A, kinds, places, tol, signs)->SpinPreserving();   // no moments: all of it
        write_error(g->PointGroupName().c_str(), symbol, symlen);
        *symmorphic = g->WithoutTranslation()->NumOps() == g->NumOps() ? 1 : 0;
        return int(g->NumOps());
    }
    catch (const std::exception& e) { write_error(e.what(), err, errlen); }
    catch (...)                     { write_error("qchem_py: unknown failure", err, errlen); }
    return -1;
}

} // extern "C"

// -- crystal files and the materials layers -------------------------------------------------------------------------------------

namespace
{
nlohmann::ordered_json LatticeRows(const std::string& entryJson)
{
    const auto A=qchem::StructureData::CellFromEntry(entryJson, "entry").GetCellMatrix();   // columns are the lattice vectors
    nlohmann::ordered_json rows=nlohmann::ordered_json::array();
    for (size_t i=0;i<3;i++) rows.push_back({A(0,i), A(1,i), A(2,i)});
    return rows;
}

nlohmann::ordered_json MaterialsAnswer(const std::string& req)
{
    namespace SD=qchem::StructureData;
    namespace CF=qchem::CrystalFiles;
    using json=nlohmann::ordered_json;
    const json r=json::parse(req);
    const std::string op=r.at("op").get<std::string>();
    auto layerOf=[](const json& l)
    {
        const std::string k=l.at("layer").get<std::string>();
        if (k!="user" && k!="workspace") throw std::invalid_argument("a library layer is user or workspace, not '"+k+"'");
        return SD::LibraryFile{k=="user" ? SD::Layer::User : SD::Layer::Workspace, l.at("path").get<std::string>()};
    };
    std::vector<SD::LibraryFile> libraries;
    for (const auto& l : r.value("libraries", json::array())) libraries.push_back(layerOf(l));
    if (op=="list")
    {
        json all=json::array();
        for (const auto& e : SD::CellEntries(libraries))
            all.push_back({{"name", e.name}, {"layer", e.layer==SD::Layer::Shipped ? "shipped" : e.layer==SD::Layer::User ? "user" : "workspace"},
                           {"file", e.file}, {"shadowed", e.shadowed}, {"entry", json::parse(e.entryJson)}, {"lattice_bohr", LatticeRows(e.entryJson)}});
        return {{"materials", all}};
    }
    if (op=="import")
    {
        CF::ImportOptions options;
        options.symmetryToleranceAngstrom=r.value("symmetryToleranceAngstrom", options.symmetryToleranceAngstrom);
        const auto imp=CF::ReadFile(r.at("path").get<std::string>(), "", options);
        return {{"entry", json::parse(imp.entry)}, {"name", imp.name}, {"warnings", imp.warnings}, {"lattice_bohr", LatticeRows(imp.entry)}};
    }
    if (op=="importOptions") return {{"symmetryToleranceAngstrom", CF::ImportOptions{}.symmetryToleranceAngstrom}};
    if (op=="export")
    {
        const std::string f=r.at("format").get<std::string>();
        const CF::Format fmt = f=="cif" ? CF::Format::CIF : f=="poscar" ? CF::Format::POSCAR : f=="xyz" ? CF::Format::ExtendedXYZ
                             : throw std::invalid_argument("export format '"+f+"' (known: cif, poscar, xyz)");
        return {{"text", CF::Write(r.at("entry").dump(), fmt, r.at("name").get<std::string>())}};
    }
    if (op=="save")
    {
        const SD::LibraryFile into=layerOf(r.at("into"));
        SD::SaveMaterial(into, r.at("name").get<std::string>(), r.at("entry").dump(), r.value("replace", false));
        return {{"path", into.path}};
    }
    if (op=="cell") return {{"lattice_bohr", LatticeRows(r.at("entry").dump())}};
    throw std::invalid_argument("materials op '"+op+"' (known: list, import, importOptions, export, save, cell)");
}
} // namespace

extern "C" int qcb_materials(const char* req, char* out, int outlen)
{
    static thread_local std::string answer;
    if (!out)
    {
        try { answer=MaterialsAnswer(req ? req : "").dump(); }
        catch (const std::exception& e) { answer=nlohmann::ordered_json{{"error", e.what()}}.dump(); }
        return int(answer.size());
    }
    write_error(answer.c_str(), out, outlen);
    return int(answer.size());
}

extern "C" int qcb_basis_offers(const char* req, char* out, int outlen)
{
    static thread_local std::string answer;
    if (!out)
    {
        try
        {
            const auto r=nlohmann::json::parse(req ? req : "");
            std::vector<qchem::BasisOffer> offers;
            if (r.contains("cell"))   // a materials.json entry (by value): the one parser every crystal goes through
                offers=qchem::OrbitalBasisOffers(qchem::StructureData::CellFromEntry(r.at("cell").dump(), "the basis menu"));
            else
            {
                const auto Z=r.at("numbers").get<std::vector<int>>();
                const auto R=r.at("positions").get<std::vector<double>>();
                if (R.size()!=3*Z.size()) throw std::invalid_argument("positions must be flat 3N (bohr)");
                qchem::Molecule m;
                for (size_t a=0;a<Z.size();a++) m.Insert(qchem::Site{Z[a], rvec3_t(R[3*a], R[3*a+1], R[3*a+2])});
                const double tol=r.contains("symmetryTol") ? r["symmetryTol"].get<double>() : qchem::RunOptions{}.symmetryTol;
                const std::string route=r.value("route", std::string());
                if (!route.empty() && route!="molecule")
                    throw std::invalid_argument("basis offers: 'route' may only name \"molecule\" (the one-atom molecule's menu)");
                offers=route=="molecule" ? qchem::MoleculeBasisOffers(m, tol) : qchem::OrbitalBasisOffers(m, tol);
            }
            nlohmann::ordered_json a=nlohmann::ordered_json::array();
            for (const auto& o : offers)
                a.push_back({{"route",o.route},{"key",o.key},{"name",o.name},{"admitted",o.admitted},{"reason",o.reason},
                             {"blockGroup",o.blockGroup},{"note",o.note},{"optIn",o.optIn},
                             {"kind",o.kind},{"ppSet",o.ppSet}});
            answer=nlohmann::ordered_json{{"offers",a}}.dump();
        }
        catch (const std::exception& e) { answer=nlohmann::ordered_json{{"error", e.what()}}.dump(); }
        return int(answer.size());
    }
    write_error(answer.c_str(), out, outlen);
    return int(answer.size());
}

extern "C" int qcb_pseudopotentials(const char* req, char* out, int outlen)
{
    static thread_local std::string answer;
    if (!out)
    {
        try
        {
            const auto r=nlohmann::json::parse(req ? req : "");
            const auto set=qchem::Pseudopotential::PseudopotentialSet::Get(r.at("set").get<std::string>());
            nlohmann::ordered_json valence=nlohmann::ordered_json::object(), fitted=nlohmann::ordered_json::object();
            for (const auto& [el, q] : set.Species(r.at("elements").get<std::vector<std::string>>()))
            {
                valence[el]=q;
                fitted[el]=set.FittedFunctional(el);   // the functional the resolved potential was FITTED with (a label, e.g. "PADE")
            }
            nlohmann::ordered_json a{{"set", set.Name()}, {"functional", set.Functional()}, {"valence", valence}, {"fitted", fitted}};
            if (r.contains("model"))   // THE PRE-RUN PP / FUNCTIONAL CHECK against the run's model (Hamiltonian::PPFunctionalChecks)
            {
                const std::string name=r.at("model").get<std::string>();
                const auto model=qchem::Hamiltonian::ModelFromName(name);
                if (!model) throw std::invalid_argument("qchem_py: unknown model '"+name+"'");
                std::vector<std::pair<std::string,std::string>> elementFitted;
                for (const auto& [el, f] : fitted.items()) elementFitted.emplace_back(el, f.get<std::string>());
                nlohmann::ordered_json checks=nlohmann::ordered_json::array();
                for (const auto& c : qchem::Hamiltonian::PPFunctionalChecks(elementFitted, qchem::Hamiltonian::ModelToXC(*model)))
                    checks.push_back({{"element", c.element}, {"fitted", c.fittedLabel}, {"fittedLibxcIDs", c.fittedIDs},
                                      {"run", c.runLabel}, {"runLibxcIDs", c.runIDs}, {"match", c.match},
                                      {"matchingModel", c.matchingModel}});
                a["checks"]=checks;
            }
            answer=a.dump();
        }
        catch (const std::exception& e) { answer=nlohmann::ordered_json{{"error", e.what()}}.dump(); }
        return int(answer.size());
    }
    write_error(answer.c_str(), out, outlen);
    return int(answer.size());
}

//! A RUN's thread counts as a scope (qchem::ScopedWorkerThreads): opened by the caller around any run, molecule or crystal.
extern "C++" struct qcb_threads { qchem::ScopedWorkerThreads scope; };
extern "C" qcb_threads* qcb_threads_open(int openmp, int blas) { return new qcb_threads{qchem::ScopedWorkerThreads(openmp, blas)}; }
extern "C" void         qcb_threads_close(qcb_threads* h)      { delete h; }

extern "C" int qcb_basis_import(const char* req, char* out, int outlen)
{
    static thread_local std::string answer;
    if (!out)
    {
        try
        {
            const auto r=nlohmann::json::parse(req ? req : "");
            const auto got=qchem::BasisSet::Gaussian::ImportGaussian94(r.at("text").get<std::string>(), r.at("title").get<std::string>(),
                                                                     r.value("provenance", std::vector<std::string>{}));
            answer=(got ? nlohmann::ordered_json{{"bsd", got->bsd}, {"elements", got->elements}, {"maxL", got->maxL}, {"notes", got->notes}, {"ecpOmitted", got->ecpOmitted}}
                        : nlohmann::ordered_json{{"error", got.Error()}}).dump(-1, ' ', false, nlohmann::ordered_json::error_handler_t::replace);
        }
        catch (const std::exception& e) { answer=nlohmann::ordered_json{{"error", e.what()}}.dump(); }
        return int(answer.size());
    }
    write_error(answer.c_str(), out, outlen);
    return int(answer.size());
}

extern "C" qcb_contractions* qcb_contractions_make(const char* deckJson, char* err, int errlen)
{
    const HostLocale host;
    try
    {
        auto h = std::make_unique<qcb_contractions>();
        qchem::deck::RunSpec spec;
        qchem::deck::FromJson(nlohmann::json::parse(deckJson), spec);        // strict: an unknown key throws, naming it
        h->contractions = qchem::deck::MakeBasisContractions(std::move(spec));
        return h.release();
    }
    catch (const std::exception& e) { write_error(e.what(), err, errlen); }
    catch (...)                     { write_error("qchem_py: unknown failure", err, errlen); }
    return nullptr;
}

extern "C" void qcb_contractions_free(qcb_contractions* h) { delete h; }

extern "C" int qcb_contractions_query(qcb_contractions* h, const char* req, char* out, int outlen)
{
    static thread_local std::string answer;
    if (!out)
    {
        using json = nlohmann::ordered_json;
        try
        {
            const json r = json::parse(req && *req ? req : "{}");
            std::vector<bool> kept;
            if (r.contains("kept")) for (const auto& b : r.at("kept")) kept.push_back(b.get<bool>());
            const std::string name = "basisTrimAnalysis";
            {
                const qchem::report::Run run(name);           // the driver's bracket; the analysis writes into it
                h->contractions.Analyze(std::move(kept));
            }
            // THE RECORD the library filed: the newest "basisTrimAnalysis@<stamp>#<seq>" key.  String order is filing order: the stamp
            // first, then the run counter, zero-padded and never reset (OpenWork 3G, lane B's G5), so every run files its own key.
            const json* rec = nullptr;
            std::string key;
            for (const auto& [k, v] : qchem::report::GlobalReport().items())
                if (k.rfind(name + "@", 0) == 0 && k >= key) { key = k; rec = &v; }
            if (!rec) throw std::logic_error("qcb_contractions_query: the analysis filed no " + name + " record");
            answer = rec->dump(-1, ' ', false, json::error_handler_t::replace);
        }
        catch (const std::exception& e) { answer = json{{"error", e.what()}}.dump(); }
        return int(answer.size());
    }
    write_error(answer.c_str(), out, outlen);
    return int(answer.size());
}
