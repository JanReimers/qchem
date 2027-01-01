// File: pybind/qcb_api.h
//
// Flat C ABI between the two worlds:
//   qchem_bridge.cpp -- a C++20 *module unit* that `import`s qchem (its #includes live in a
//                       global-module-fragment, so they de-dup against the imported modules' GMFs --
//                       no <ranges> ODR clash).  It runs MoleculeSetup::Admit + qchem::MoleculeCalculation, AtomSetup::Admit +
//                       qchem::AtomCalculation (the radial atom), and deck::Prepare (a crystal).
//   qchem_py.cpp     -- pure nanobind; includes ONLY this header, never a module.
//
// HANDLES ARE OPAQUE STRUCT POINTERS, never void*.  `qcb_calc` is defined only inside the bridge (it owns the
// MoleculeCalculation); `qcb_sink` is defined only inside the nanobind TU (it holds the Python callable the SCF trace
// streams to).  Each side sees the other's type as incomplete, so the compiler still checks every pointer.
//
// extern "C" gives every function C language linkage, so the symbols are plain (unmangled, not attached to the
// module) and link cleanly from the nanobind TU.  Buffers are caller-allocated and fixed-size (the caller knows
// n), so no STL or ownership crosses.  Nothing here throws: a failure returns null / -1 and writes a message
// into the caller's `err` buffer.
#pragma once
#ifdef __cplusplus
extern "C" {
#endif

typedef struct qcb_calc qcb_calc;   //!< a finite system's calculation, a molecule's or a radial atom's (bridge-owned)
typedef struct qcb_sink qcb_sink;   //!< the caller's per-iteration sink (nanobind-owned)
typedef struct qcb_solid qcb_solid; //!< a periodic calculation built from a deck (bridge-owned)
typedef struct qcb_view  qcb_view;  //!< a saved state, drawn: a reopened run's fields with no live calculation (bridge-owned)

//! One cell of an SCF iteration row: one column of the console trace (qchem::SCFIterator::IterationCell), GENERIC -- a
//! column the lib adds to a layout reaches Python with no ABI change.  The strings are UTF-8 ("Δρ") and, like the
//! cells array, valid ONLY for the duration of the callback.
typedef struct qcb_cell
{
    const char* title;      //!< the console header ("Etotal", "[F,D]", "Δρ", "m_site", ...)
    int         hasValue;   //!< 0: the cell has no number (a "----", a text-only column), and `value` says nothing
    double      value;      //!< the number a plot draws
    const char* text;       //!< the cell exactly as the console prints it, padding stripped
    int         hasTolerance;   //!< 0: the column gates nothing, and `tolerance` says nothing
    double      tolerance;  //!< the gate under the header
    int         logScale;   //!< 1: a convergence measure (plot |value| on a log axis); 0: linear
} qcb_cell;

//! One SCF iteration: its cells in display order ("#" excluded) and the total energy (the row's EnergyBreakdown total).
typedef struct qcb_row
{
    int             iteration;
    double          energy;   //!< total energy (hartree)
    int             ncells;
    const qcb_cell* cells;
} qcb_row;
//! Returns 0 to go on, nonzero to STOP the SCF (the user's Stop button): the bridge then abandons the solve and reports
//! "stopped by the user" (qcb_make: null; the converge calls: 0).
typedef int (*qcb_row_fn)(qcb_sink*, const qcb_row*);

//! What the caller asks for: a molecule (Z + flat 3N bohr positions) and the CalcOptions the GUI exposes.
typedef struct qcb_request
{
    const int*    Z;
    int           nat;
    const double* pos3;
    const char*   basis;          //!< "sto-3g" | "dzvp" | ...
    const char*   model;          //!< "HF" | "LDA" | "Xalpha"
    const char*   pp;             //!< pseudopotential set name, "" = all-electron
    const char*   accelerator;    //!< "DIIS" | "GDM" | "Ladder"
    int           symmetry;       //!< point-group SALC blocking
    int           polarized;      //!< spin-native two-channel run (SpinGroup::Polarized) even for a closed shell
    int           multiplicity;   //!< 2S+1, 0 = minimal spin; > 1 promotes to polarized anyway
    int           maxIter;
    int           meshRadial;     //!< XC mesh radial points per atom, 0 = the facade's default (CalcOptions::mesh)
    int           meshAngular;    //!< XC mesh Lebedev degree, 0 = the facade's default
    double        relaxStart;     //!< linear D-mixing's starting step (SCFParams::StartingRelaxRo), 0 = the lib's default
    double        relaxMax;       //!< its adaptive ceiling (SCFParams::MaxRelaxRo), 0 = the lib's default
    int           diisDepth;      //!< DIIS history (AcceleratorOptions::nProj), 0 = the lib's default
    double        diisSVTol;      //!< DIIS singular-value floor (AcceleratorOptions::svTol), 0 = the lib's default
    double        diisEngageFD;   //!< DIIS engages below this [F,D] (AcceleratorOptions::diis.engageBelowFD), 0 = the lib's Z-scaled default
    int           useMOM;         //!< Maximum Overlap Method (SCFParams::UseMOM)
    int           momStart;       //!< its delayed reference capture (SCFParams::MOMStartIter), 0 = the lib's default
    double        relaxMin;       //!< the adaptive step's floor (SCFParams::MinRelaxRo), 0 = the lib's default
    double        ladderSwitchAt; //!< the Ladder's DIIS -> GDM hand-off at |ΔE/E| below this (AcceleratorOptions::ladderSwitchAt),
                                  //!< 0 = stall only, < 0 = the lib's default (1e-6)
    //! The SCF's convergence gates (SCFParams' std::optional Gates): > 0 the gate, 0 = OFF, < 0 = the lib's default.
    double        gateFD;         //!< [F,D], the worst irrep's orbital gradient (MinFD; default 1e-5)
    double        gateDrho;       //!< Δρ per electron (MinΔρPerElectron; default 1e-4)
    double        gateDE;         //!< |ΔE/E| (MinΔE; default off)
    double        gateDFD;        //!< |Δ[F,D]| (MinΔFD; default off)
    const char*   mixer;          //!< SCFParams::Mixing by name: "Auto" | "Linear" | "Kerker" | "Pulay" ("" = Auto); the facade refuses
                                  //!< what a molecule cannot mix (Kerker needs G space)
    double        smearingkT;     //!< Fermi-Dirac smearing kT, Ha (SCFParams::SmearingkT), 0 = off
    const char*   basisFile;      //!< a .bsd path used instead of the shipped file `basis` names (CalcOptions::basisFile); null/"" = none
    //! THE STRUCTURE-NEUTRAL options, by the deck's names (a crystal's deck states them as solid.seed / basis.angular):
    const char*   seed;           //!< SeedStrategy: "Default" (the Auto rule, qchem.SeedPolicy) | "CoreGuess" | "Uniform" | "SAD" | "IonicSAD";
                                  //!< null/"" = Default
    const char*   angular;        //!< BasisSet::Gaussian::Angular: "cartesian" | "spherical"; null/"" = cartesian
    //! Each site's NET CHARGE, `nat` values (qchem::Site::netCharge: Z minus the electrons the site carries; OH- puts -1 on the O),
    //! null = every site neutral.  A molecule's charge is its STRUCTURE's (MoleculeSetup refuses a run-level charge); the total
    //! sets the electron count, the split shapes only the SAD seed.
    const double* netCharge;
    //! MORE OPTIONS in the DECK's spelling (a JSON object, schema 2, as an atom's are): read by the deck's own readers into
    //! RunOptions BEFORE the fields above are applied, and its one-stage `scf` block into SCFParams AFTER them (a smearing flavour).
    //! So the GUI states a molecule's option the way a deck does, and the setup refuses what a molecule cannot run (solid.hubbard,
    //! a G-space mixer) in its own words.  null/"" = none.
    const char*   options;
} qcb_request;

//! AN INVALID FLOATING-POINT OPERATION TRAPPED IN A CALL (qchem::FPTrapRecording): the first one a build or an SCF met.  The library's
//! programs die there; a Python session survives, so the run ends at its next iteration, saves no state, and the call FAILS with
//! hit = 1.  Not proof that a printed number was wrong: the operation may be one the optimizer computed and discarded.
typedef struct qcb_trap
{
    int  hit;            //!< 1 when the call failed for this reason; the fields below are then set
    char what[256];      //!< in words: a NaN was made, a number did not fit an integer, or a comparison met a NaN
    char run[1024];      //!< the report run in progress ("" = none)
    char log[32768];     //!< the trap's `[FP trap]` lines, backtrace included: scripts/fptrap-symbolize names the function, file and line
} qcb_trap;
//! Make a NaN inside a recording, on this thread: 1 when it was trapped, else 0.  The check that a session's runs are covered.
int qcb_trap_canary(qcb_trap* trap, char* err, int errlen);

//! Admit + converge.  `step`/`sink` may be null; when given, the trace streams live.  Null on failure (`err`).
qcb_calc* qcb_make(const qcb_request* req, qcb_row_fn step, qcb_sink* sink, char* err, int errlen);
//! qcb_make's general form.  `path` (null or "" = a fresh start): the SCF starts from that saved state
//! (MoleculeCalculation::Restart; "qchem-state 2.0"): an EXACT RESUME when nothing differs, else a WARM START naming each
//! difference (qcb_restarted_from).  `buildOnly` != 0: BUILD the whole graph and stop before iteration 1
//! (MoleculeCalculation::Prepare / PrepareRestart), filed as the report run "<ID> build" (basis.perIrrep with the overlap's
//! conditioning, every mesh); the first qcb_converge then runs the SCF on that graph.  Null on failure; a REFUSAL of the state
//! (its kind, basis, electrons or blocks differ, or the file is unreadable) also sets *refused = 1, so the caller can tell it
//! from a failure (`trap`, which may be null, says when that was a trapped invalid operation) and decide on a fresh run; a refusal of the SETUP (MoleculeSetup::Admit: the options themselves) sets 2.
qcb_calc* qcb_start(const qcb_request* req, const char* path, int buildOnly, qcb_row_fn step, qcb_sink* sink, int* refused,
                    qcb_trap* trap, char* err, int errlen);
//! THE RADIAL ATOM (qchem::AtomCalculation: spherical, radial bases), as qcb_start in every other respect: the lone atom of nuclear
//! charge `Z` and net charge `charge` (electrons Z - charge) at the origin, and its options as JSON in the INPUT DECK's spelling
//! (doc/InputDeck.md, schema 2: "schema": 2 and the top-level keys -- model, spin, accelerator, scf, xc, seed, saveStateTo, ... --
//! with the `atom` block: type, basisPool / N / emin / emax / exponents, configuration, pseudopotential, valence, xc; and the deck's
//! `acceleratorOptions`).  Null / "" = every default.  What an atom does not consume (a molecule or solid block, multiplicity, charge
//! as an option) is the setup's refusal, *refused = 2.  The handle answers every qcb_calc call; qcb_iterate_density refuses (the atom
//! has no iterate field) and qcb_orbital returns 0 (its orbital is radial: qcb_atom_orbital draws it per m partner).
qcb_calc* qcb_start_atom(int Z, int charge, const char* optionsJson, const char* path, int buildOnly, qcb_row_fn step, qcb_sink* sink,
                         int* refused, qcb_trap* trap, char* err, int errlen);
void      qcb_free(qcb_calc* h);
//! WHAT A RESTART OF THIS RUN FROM `path` WOULD DO, without doing it (Calculation::JudgeState), as JSON text:
//! {"exact": B, "warm": [line, ...]} or {"refused": {"why": unreadable|format|kind|mismatch|realness, "details": S}}.
//! Returns the length; call with outlen 0 to size it.
int       qcb_judge_state(const qcb_calc* h, const char* path, char* out, int outlen);
//! What this run's restart did (Calculation::RestartedFrom), as JSON text: {path, exact, warm: [...], maxDisplacement (bohr),
//! electrons (the restored density's Tr DS on this basis)}, or "null" for a fresh run.  Returns the length.
int       qcb_restarted_from(const qcb_calc* h, char* out, int outlen);
//! Run the SCF (after a buildOnly qcb_start: on its graph; else again from the seed), streaming each iteration to `step`.  Returns converged (1) / not (0) / failed (-1).
//! On 0 the SCFFailure's reason is written to `err` (as qcb_failure does).  `saveTo` (null or "" = no save): then SAVE the run's state
//! there (HDF5 "qchem-state 2.0", converged or not: a restart says which), INSIDE the SCF's own report run, as rundeck's save files
//! (its `stateSave` one level in); a failed save is a failure (-1, `err` says why).
int       qcb_converge(qcb_calc* h, int maxIter, const char* saveTo, qcb_row_fn step, qcb_sink* sink, qcb_trap* trap, char* err, int errlen);
//! Why the last SCF did not converge (SCFFailure: why, iterations, details) written to `out`; returns 0 and
//! leaves `out` empty when it converged.
int       qcb_failure(const qcb_calc* h, char* out, int outlen);
//! RUN CONTROL FROM ANOTHER THREAD (lane G 2026-12-12; OpenWork "Run control" remainder 1, the GUI's Stop and Save-and-stop): post a
//! command the RUNNING qcb_converge applies at its next SCF iteration's end (qchem.RunControl through the facade's Control, the same
//! face rundeck's runctl reaches).  kind 0 = Stop, 1 = SaveAndStop, 2 = Checkpoint; `path` (null or "") = qcb_converge's saveTo.  A stop
//! ends that converge with not-converged (0) and the reason "stopped by run control (resumable)"; the state is saved when asked.  Safe
//! while qcb_converge runs on another thread (it touches only the handle's queue).  Returns 1, or -1 with the reason in `err`.
int       qcb_post(qcb_calc* h, int kind, const char* path, char* err, int errlen);

double qcb_energy    (const qcb_calc* h);
int    qcb_converged (const qcb_calc* h);
int    qcb_iterations(const qcb_calc* h);
int    qcb_natoms    (const qcb_calc* h);
void   qcb_atoms     (const qcb_calc* h, int* Z_out, double* xyz_out);   // Z_out[nat], xyz_out[3*nat]

//! EVERY LEVEL, virtuals included, ascending in energy (Calculation::MakeLevels, the structure-neutral face; qcb_solid_levels is
//! the crystal's door to the SAME call): JSON [{"e","occ","spin" (-1/0/+1),"k" (fractional),"weight","label"}], or
//! {"error": why} before the first converge.  Returns the JSON's length (call with outlen 0 to size it).
int    qcb_levels(const qcb_calc* h, char* out, int outlen);

// Sample fields on an n^3 grid padded `pad` bohr past the atoms. The caller preallocates `out` (n*n*n for
// scalars, n*n*n*3 for the vector field, C-order) plus origin[3] and spacing[3].  `index` is a LEVEL index
// (qcb_levels' order, 0 = lowest).  qcb_orbital returns 0 for an index out of range.  The spin density of an
// unpolarized run is the zero field.
void qcb_density     (const qcb_calc* h, int n, double pad, double* out, double* origin, double* spacing);
void qcb_spin_density(const qcb_calc* h, int n, double pad, double* out, double* origin, double* spacing);
int  qcb_orbital     (const qcb_calc* h, int index, int n, double pad, double* out, double* origin, double* spacing);
//! A RADIAL ATOM's level `index` as its m partner in 3-D (AtomCalculation::MakeOrbitalField: sqrt(4 pi) phi(|r|) Y_lm, real Y_lm,
//! display only), sampled as qcb_orbital.  1, or 0 with the reason in `err` (another kind, an index or m out of range, an m the
//! level's block does not hold, a relativistic atom, no SCF yet).  qcb_level_partners: the level's l and the m partners it draws
//! (up to maxms, 7 covers l <= 3) -- returns their count, or -1 (not a radial atom, or the index out of range).
int  qcb_atom_orbital  (const qcb_calc* h, int index, int m, int n, double pad, double* out, double* origin, double* spacing, char* err, int errlen);
int  qcb_level_partners(const qcb_calc* h, int index, int* l, int* ms, int maxms);
void qcb_gradient(const qcb_calc* h, int n, double pad, double* out, double* origin, double* spacing);
//! The CURRENT ITERATE's density (spin != 0: its spin density, the zero field when unpolarized), sampled as qcb_density does:
//! the wave function's latest diagonalisation, built fresh per call (MoleculeCalculation::MakeIterateDensity).  Call it ONLY
//! from the row callback (`step`, on the compute thread between iterations) or between converges -- never from another thread
//! while an SCF runs.  1 on success, 0 with `err` (no iteration yet).
int  qcb_iterate_density(const qcb_calc* h, int spin, int n, double pad, double* out, double* origin, double* spacing,
                         char* err, int errlen);

// -- periodic runs: the INPUT DECK is the seam (qchem::deck::Prepare).  The GUI translates its own run spec into deck JSON
//    (the same file `rundeck` runs), so the bridge restates none of the deck's resolve logic and every GUI crystal run is a
//    deck `rundeck` reproduces.

//! Parse `deckJson` (schema 1, src/Calculation/Deck.C) and BUILD its calculation, stopping before the SCF (deck::Prepare:
//! resolve, lattice, basis, SolidSetup).  Null on a refusal -- a bad deck, an unknown key, a setup the library refuses --
//! with the library's own text in `err`.
qcb_solid* qcb_solid_make(const char* deckJson, qcb_trap* trap, char* err, int errlen);
void       qcb_solid_free(qcb_solid* h);
//! Converge the deck's schedule (deck::ScheduleToRun), streaming each iteration to `step`.  Returns converged (1) / not
//! (0, the SCFFailure's reason in `err`) / failed (-1, the exception's text in `err`).
int        qcb_solid_converge(qcb_solid* h, qcb_row_fn step, qcb_sink* sink, qcb_trap* trap, char* err, int errlen);
//! As qcb_post, for a crystal's running qcb_solid_converge (`path` null or "": the deck's state.save, else no state is saved).
int        qcb_solid_post(qcb_solid* h, int kind, const char* path, char* err, int errlen);
//! As qcb_failure, for the last qcb_solid_converge (before any: "not converged yet").
int        qcb_solid_failure(const qcb_solid* h, char* out, int outlen);
//! The converged total energy (hartree) into *energy, and 1; 0 when the last SCF did not converge: a failed run's last iterate is not an answer.
int        qcb_solid_energy    (const qcb_solid* h, double* energy);
int        qcb_solid_iterations(const qcb_solid* h);
//! The resolved deck (every default filled in, Nelec / species derived): what `rundeck` would record.  Returns the length
//! it needs (excluding the NUL); writes at most outlen-1 chars.
int        qcb_solid_resolved(const qcb_solid* h, char* out, int outlen);

//! A crystal's density (spin != 0: its magnetization m = ρ↑−ρ↓; the zero field when unpolarized) on the Cartesian box the
//! caller states: n3[0] x n3[1] x n3[2] points (C-order, the last fastest) at origin + (i, j, k) * spacing, bohr -- the unit cell's
//! bounding box or a supercell's, the caller's choice (ρ is periodic, so any box is valid).  iterate == 0: the CONVERGED density
//! (Converged::Density / SpinDensity; refused, saying so, when the last SCF did not converge); iterate != 0: the CURRENT iterate's
//! (SolidCalculation::MakeIterateDensity -- only from the row callback, or between converges).  `out` holds the product of n3.
//! 1 on success, 0 with `err`.
int        qcb_solid_field(const qcb_solid* h, int spin, int iterate, const int* n3, const double* origin, const double* spacing,
                           double* out, char* err, int errlen);
//! As qcb_judge_state / qcb_restarted_from, for a crystal (the deck saves and restarts through state.save / state.restartFrom).
int        qcb_solid_judge_state(const qcb_solid* h, const char* path, char* out, int outlen);
int        qcb_solid_restarted_from(const qcb_solid* h, char* out, int outlen);
int        qcb_solid_levels(const qcb_solid* h, char* out, int outlen);   //!< as qcb_levels
//! CRYSTAL ORBITALS (SolidCalculation::MakeLevelField / MakeBandDensity; OpenWork §2, the user's picks 2026-12-09), sampled on the
//! caller's box as qcb_solid_field, once converged.  qcb_solid_level_field: level `index` (qcb_solid_levels' order); field 0 = |psi|^2
//! summed over its degenerate set, 1 = the signed orbital (Γ and the time-reversal-invariant k only).  qcb_solid_band_density: the band
//! density of a window, each level counted full -- kind 0 = bands [lo, hi] (indices from 0 at each k and spin), 1 = energies [lo, hi]
//! hartree, 2 = the VBM (a crystal's HOMO), 3 = the CBM (its LUMO), lo and hi unused for 2 and 3 -- in spin channel 0 total, 1 up, 2 down,
//! 3 up - down.  Each runs in a report run "<structure> crystal orbital" / "<structure> band density", where the facade's policy rows land.
//! 1 on success, 0 with the reason in `err` (not converged, an index out of range, a signed orbital at a general k, an empty window).
int        qcb_solid_level_field (const qcb_solid* h, int index, int field, const int* n3, const double* origin, const double* spacing,
                                  double* out, char* err, int errlen);
int        qcb_solid_band_density(const qcb_solid* h, int kind, double lo, double hi, int spin, const int* n3, const double* origin,
                                  const double* spacing, double* out, char* err, int errlen);
//! BAND DISPERSION (SolidCalculation::MakeBands; OpenWork item 3, lane G 2026-12-11): e_n(k) along a path at the converged density, no
//! SCF.  `corners` holds 3 x ncorners FRACTIONAL reciprocal coordinates and `breaks` the nbreaks corner indices with a JUMP after them
//! (no points to the next corner); the path has np = 1 + (ncorners - 1 - nbreaks) x pointsPerSegment + nbreaks points, so every buffer is
//! the caller's, sized from its own inputs: k 3 x np, distance np (1/bohr),
//! up and down np x numBands each (row-major, hartree; down untouched when unpolarized), edges 2 x 6 = per channel (up, down) {gapped
//! 0/1, has a vbm 0/1, vbm, has a cbm 0/1, cbm, eFermi}.  *nBands: the band count filled per point (<= numBands: a block may hold fewer);
//! *polarized: 1 when down holds a channel.  Runs in a report run "<structure> bands", where its BandPath policy row lands.  1 on success,
//! 0 with the reason in `err` (not converged, a malformed path, the plane-wave basis).
int        qcb_solid_bands(const qcb_solid* h, int ncorners, const double* corners, int pointsPerSegment, int nbreaks, const int* breaks,
                           int numBands, double* k, double* distance, double* up, double* down, double* edges, int* nBands, int* polarized,
                           char* err, int errlen);
//! THE STANDARD PATH (SolidCalculation::MakeStandardBandPath: Hinuma et al.'s HPKOT convention on spglib): JSON {"corners": [[k1,k2,k3],
//! ...] fractional, "labels": [...], "breaks": [corner indices with a jump after them], "source": "HPKOT cF2, Fd-3m (227)"} or {"error":
//! why}.  Needs no SCF.  Returns the JSON's length (call with outlen 0 to size it).
int        qcb_solid_standard_path(const qcb_solid* h, char* out, int outlen);

// -- a SAVED STATE, DRAWN (qchem::StateView): a reopened run's 3D view and levels with no live calculation -- the run's basis and
//    its saved D, C, eps, f; no Hamiltonian, no grids, no SCF.  A view whose state does not belong to the spec is REFUSED: another
//    kind, another basis / electrons / blocks, ANY moved atom (the spec was edited: reopen the run's own spec, or continue from the
//    run), a missing or foreign file.  The warm differences (functional, meshes, U, policy) are accepted and listed (qcb_view_summary).

//! A molecule's view: `req` states the molecule and the options that identify its basis (Z, positions, basis / basisFile, model, pp,
//! symmetry, polarized, multiplicity, angular; the SCF knobs are ignored).  A crystal's: its deck.  Null on a refusal (*refused = 1,
//! "view refused (<why>): <details>" in `err`; a molecule's refused SETUP: 2, "setup refused (policy <name>): <reason>") or a
//! failure (*refused = 0).  Files the run "<structure> view", its "view" section.
qcb_view* qcb_view_molecule(const qcb_request* req, const char* path, int* refused, char* err, int errlen);
//! A radial atom's saved state, drawn (AtomCalculation::ViewState): `Z`, `charge` and `optionsJson` as qcb_start_atom.
qcb_view* qcb_view_atom(int Z, int charge, const char* optionsJson, const char* path, int* refused, char* err, int errlen);
qcb_view* qcb_view_solid(const char* deckJson, const char* path, int* refused, char* err, int errlen);
void      qcb_view_free(qcb_view* h);
//! As qcb_levels: the saved state's every level, in the live run's order (empty for a state that saved no orbitals).
int       qcb_view_levels(const qcb_view* h, char* out, int outlen);
//! What is drawn: {"path","label","converged","iterations","energy","exact","warm":[...],"electrons"} (the saving run's summary,
//! and the view's judgement: exact = nothing differs, warm = each accepted difference).
int       qcb_view_summary(const qcb_view* h, char* out, int outlen);
//! field 0 = the density, 1 = the spin density (zero when unpolarized), 2 = level `index`'s orbital (0 with the reason when the
//! state saved no orbitals or the level is a complex Bloch orbital).  qcb_view_padded: a molecule's n^3 box padded `pad` past its
//! atoms, as qcb_density; qcb_view_field: the caller's box, as qcb_solid_field.  1 on success, 0 with `err`.
int       qcb_view_padded(const qcb_view* h, int field, int index, int n, double pad, double* out, double* origin, double* spacing,
                          char* err, int errlen);
int       qcb_view_field(const qcb_view* h, int field, int index, const int* n3, const double* origin, const double* spacing, double* out,
                         char* err, int errlen);
//! A reopened crystal's level and band fields, as qcb_solid_level_field / qcb_solid_band_density (the same codes, the same choices) from
//! the saved C, eps, f; a molecule's or an atom's view refuses the band density (its levels draw one by one: qcb_view_field field 2).
int       qcb_view_level_field (const qcb_view* h, int index, int field, const int* n3, const double* origin, const double* spacing,
                                double* out, char* err, int errlen);
int       qcb_view_band_density(const qcb_view* h, int kind, double lo, double hi, int spin, const int* n3, const double* origin,
                                const double* spacing, double* out, char* err, int errlen);

// -- symmetry DETECTED from a structure (the lib's own detectors; nothing is imposed here) -------------------------------

//! The library's run record (report::GlobalReport) as JSON text: every run since the last clear, keyed "<name>@<start>", each
//! holding the sections its providers emitted (basis, grids, scf, ...).  Returns the length; call with outlen 0 to size it.
int  qcb_report(char* out, int outlen);
//! The OPEN run's record so far (report::CurrentRunReport) as JSON text, "" when no run is open.  For a row callback: it
//! runs on the thread that writes the report, so the snapshot is race-free (what setup filed is there by iteration 1).
int  qcb_current_report(char* out, int outlen);
//! Drop the accumulated run record (a no-op while a run is open).
void qcb_clear_report(void);

//! The tolerance (bohr) at which a run detects its symmetry when it states none: RunOptions::symmetryTol, molecules and crystals alike.
double qcb_default_symmetry_tol(void);
//! The molecular point group of `nat` points (`species` labels, flat 3N bohr `pos3`) within `tol` bohr: the full Schoenflies
//! symbol into `symbol`, the abelian subgroup the SCF blocks by into `abelian`.  Returns the group order (0 for C∞v / D∞h),
//! -1 on failure (`symbol` holds the reason).
int qcb_point_group(const int* species, int nat, const double* pos3, double tol,
                    char* symbol, int symlen, char* abelian, int ablen);
//! The space group of a cell (`lattice9`: the three lattice vectors as ROWS, bohr) and a fractional basis (`species`, flat 3N
//! `frac3`) within `tol` bohr.  `moments` (null for none) is 1, -1 or 0 per atom, and the answer is then the group that keeps
//! every moment: the operations that flip the spin are left out.  Writes the crystal class (Schoenflies) into `symbol` and whether
//! no operation has a fractional translation into `symmorphic`.  Returns the number of operations (-1 on failure, the reason in
//! `err`); a cell that is not primitive has the translations inside it among them.
int qcb_space_group(const double* lattice9, const int* species, int nat, const double* frac3, const int* moments, double tol,
                    char* symbol, int symlen, int* symmorphic, char* err, int errlen);

// -- crystal FILES and the MATERIALS layers (qchem.CrystalFiles, StructureData's layers; OpenWork §2, ruled 2026-11-09) --------

//! One materials request as JSON text, its answer as JSON text (`{"error": "..."}` on a refusal, in the library's words).  The
//! library reads no environment: the caller passes every library it layers over the shipped one, as
//! `"libraries": [{"layer": "user"|"workspace", "path": P}, ...]` (the GUI resolves ~/.solid2/materials.json itself):
//!   {"op":"list","libraries":L}                          -> {"materials":[{name, layer: shipped|user|workspace, file, shadowed, entry, lattice_bohr}]}
//!   {"op":"import","path":P,"symmetryToleranceAngstrom":T} -> {entry, name, warnings, lattice_bohr}   (CIF / POSCAR / extended xyz;
//!                                                          T is optional and changes only the warning about a CIF's stated symmetry)
//!   {"op":"importOptions"}                               -> {symmetryToleranceAngstrom}   (the library's default)
//!   {"op":"export","entry":E,"format":F,"name":N}        -> {text}   (F: cif | poscar | xyz)
//!   {"op":"save","into":{layer,path},"name":N,"entry":E,"replace":B}  -> {path}   (a later layer SHADOWS an earlier one: a list's
//!                                                          `shadowed` entry is one a later layer's same name hides)
//!   {"op":"cell","entry":E}                              -> {lattice_bohr}   (rows a, b, c; a Bravais entry's vectors)
//! TWO CALLS: with `out` null the request RUNS and its answer is kept (the return is its length); then a call with a buffer
//! copies that answer (`req` ignored).  So a save runs once.
int qcb_materials(const char* req, char* out, int outlen);

//! A Gaussian94 basis from outside (the Basis Set Exchange's "gaussian94" text) TRANSLATED into the BasisSetData layout
//! (BasisSet::Gaussian::ImportGaussian94): {"text": T, "title": S, "provenance": [lines]} -> {bsd, elements, maxL, notes, ecpOmitted}, or
//! {"error": why} when the library cannot represent it (a malformed ECP section, every element ECP-paired, a scaled shell, ...).  The text is parsed as data only.
//! The same two calls as qcb_materials.
int qcb_basis_import(const char* req, char* out, int outlen);

//! THE BASIS MENU (qchem::OrbitalBasisOffers, the user's 2026-11-21 ruling): every orbital-basis choice a structure admits, unsorted.
//! {"numbers": [Z], "positions": [3N bohr], "symmetryTol"?: t, "route"?: "molecule"} (a molecule; one site is the radial atom, unless
//! route "molecule" asks for the one-atom molecule's Gaussian menu) or {"cell": <materials.json
//! entry>} -> {"offers": [{route, key, name, admitted, reason, blockGroup, note, optIn, kind, ppSet}]}, or {"error"}.  The same two calls as
//! qcb_materials.
int qcb_basis_offers(const char* req, char* out, int outlen);

//! A named pseudopotential set's choice (Pseudopotential::PseudopotentialSet, the ONE reader of pseudopotentials.json and its rule):
//! {"set": S, "elements": [El, ...], "model"?: M} -> {set, functional, valence: {El: q}, fitted: {El: label}, checks?} -- q per element, the set's exception if it lists one, else
//! the smallest q the GTH database holds at the set's functional; `fitted` the functional each resolved potential was FITTED with
//! (PseudopotentialSet::FittedFunctional, a display label such as "PADE" -- compare functionals through the library, never by this name);
//! `checks` (when a model is named, by Hamiltonian::Name): Hamiltonian::PPFunctionalChecks against that model, one per element:
//! {element, fitted, fittedLibxcIDs, run, runLibxcIDs, match, matchingModel ("" = no model offered matches)} -- compared on the libxc ids;
//! or {"error"} (an unknown set or model, an element the database lacks, a fit with no libxc mapping).
//! The same two calls as qcb_materials.
int qcb_pseudopotentials(const char* req, char* out, int outlen);

//! A RUN's thread counts as a scope (qchem::ScopedWorkerThreads; OpenWork §2 "Per-run thread count", user 2026-11-12): while open,
//! the OpenMP regions run `openmp` threads and the BLAS pool `blas` (each when > 0; 0 = the process's own).  The caller opens it around
//! any run, molecule or crystal, and closes it after; closing restores both counts.  A deck's own `threads` nests inside it.
typedef struct qcb_threads qcb_threads;
qcb_threads* qcb_threads_open(int openmp, int blas);
void         qcb_threads_close(qcb_threads* h);

//! THE SHELL WHAT-IF of a deck's basis (deck::MakeBasisContractions; the GUI's conditioning table, the user 2026-11-11): the cell's
//! untrimmed basis analysed ONCE (analytic S per k, no grids), then queried per set of kept shells -- each query a few eigensolves.
typedef struct qcb_contractions qcb_contractions;
qcb_contractions* qcb_contractions_make(const char* deckJson, char* err, int errlen);
void        qcb_contractions_free(qcb_contractions* h);
//! {"kept": [bool per shell]} (absent: the deck's own trim) -> the library's basisTrimAnalysis RECORD (report::GlobalReport): floor,
//! healthy, lambdaMin, worstK, cond, aoDrops, nFunctions, blocks [{k, nFunctions, lambdaMin, cond, aoDrops}], shells [{Z, l,
//! exponents, nAO, kept, lambdaMinToggled, condToggled, aoDropsToggled, participation}], deckKept, autoTrimKept; or {"error"}.
//! The same two calls as qcb_materials.
int         qcb_contractions_query(qcb_contractions* h, const char* req, char* out, int outlen);

#ifdef __cplusplus
}
#endif
