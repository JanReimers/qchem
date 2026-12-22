// File: Common/RunPolicy.C  THE ONE PLACE A RUN'S DEVIATIONS FROM CP2K ARE DECIDED AND NAMED.
//
// WHY THIS EXISTS (doc/OpenWork.md N5, user 2026-08-25: "there will eventually be a number of CP2K
// deviations so we will need one env bool (like CP2K_COMPAT) to trigger off").  This tree runs several
// accelerations and route choices that CP2K does not, and until now each one lived as its own
// `std::getenv` at the point of use.  Two things follow from that, and both bit:
//
//   1. NO RUN COULD STATE WHAT IT WAS.  doc/Benchmark.md's rows are only comparable if every row
//      declares its accelerations, and "declare them" was a matter of DISCIPLINE -- so the low-rank rho
//      route has been ON BY DEFAULT since 07d13bf6 and no timing row since says so.
//   2. NO RUN COULD TURN THEM ALL OFF.  Reproducing a CP2K number meant remembering six env vars.
//
// THE DESIGN, and the reason it is a policy OBJECT rather than a tidier set of getenvs: a flag read deep
// inside a kernel cannot be reported, cannot be overridden coherently, and cannot be reasoned about --
// so the choices are RESOLVED ONCE, here, and consulted where the choice is MADE (the factories),
// exactly as SCFParams::XCCuspDeficit already is.  That is what makes "CP2K parity is a property of
// what was BUILT" true rather than aspirational, and it is what lets a banner print the RESOLVED state
// instead of re-deriving it and hoping the two agree.
//
// D-ENV STEP 6b (2026-10-04): THE POLICY IS A TYPED VALUE, NOT THE ENVIRONMENT.  `RunPolicySpec` (the deck's `policy` block, carried on
// `RunOptions::policy`) states it.  The CP2K_COMPAT / QCHEM_* / GPW_* variables are retired (ignored, reported).  Names below that read as
// env variables are historical: the knob is now the deck key `policy.<camelCase>`.
//
// D-MUTABLE-STATICS-RUNPOLICY (2026-11-24): THERE IS NO PROCESS-WIDE POLICY.  The solid setup resolves the spec into ITS OWN \c RunPolicy
// (\c SolidSetup::policy) and hands each factory the one value it consumes (doc/Records/RunPolicyOnTheRun.md, groups A-E).  The old
// installed global (\c SetRunPolicy / \c theRunPolicy / \c ScopedRunPolicy) is retired: a molecule after a cp2kCompat solid in one process
// took the solid's density route through it (the RunPolicyLeak gate).
//
// THE OVERRIDE RULE: an explicitly-stated individual knob WINS over `cp2kCompat`.  Stating
// `cp2kCompat:true, streamFold:true` is a deliberate act -- "parity everywhere except this one" -- and
// silently overruling it would make the umbrella a trap.  The banner marks which is which, so a run
// that thinks it has parity and does not says so out loud.
//
// STANDING RULE (doc/Benchmark.md): a new accelerator is NOT FINISHED until it is in the table below.
export module qchem.RunPolicy;
import std.compat;

export namespace qchem
{

//! \brief The STATED policy (the deck's `policy` block): an unset field is "not stated", so \c cp2kCompat or the qchem default decides it;
//! a stated one wins over the umbrella.
struct RunPolicySpec
{
    bool cp2kCompat = false;                      //!< the umbrella: every unstated route takes CP2K's value
    //! The QE umbrella (user ruling 2026-12-22, doc/Records/QECompatInventory.md): every unstated route that HAS a pw.x setting takes
    //! QE's value; a route with no QE counterpart (the CP2K-only exact-math accelerations) keeps the qchem default.  Refused beside
    //! \c cp2kCompat (the two reference codes disagree: the XC quadrature, symmetry), at the deck and by \c RunPolicy's constructor.
    bool qeCompat   = false;
    std::optional<bool> dmLowRank, streamFold, mixRhoM, xcFromDM, imposeSymmetry, beckeXC, dAwareScreen, hubbardEigen, prefactorTaskList;
    //! CONTROLS of the xcFromDM route (D-ENV 6c; were QCHEM_XC_DM_MIX / _BOOST): \c xcDMMix overrides the XC-from-D mixing alpha (1 = the
    //! undamped route; unset = the mixer's own); \c xcDMBoost scales it (measured: alpha_eff ~0.20 NaF / ~0.35 MnO, MnO 53 -> 39 iterations at 2).
    //! Only consulted when the xcFromDM route is armed.
    std::optional<double> xcDMMix;
    double                xcDMBoost = 1.0;
    bool operator==(const RunPolicySpec&) const = default;
};

//! \brief The XC-from-D SOURCE route, RESOLVED (D-MUTABLE-STATICS-RUNPOLICY group D): the setup reads it off its \c RunPolicy and the
//! Hamiltonian hands it to the XC sampler that consumes it (\c XCRoute::xcSource).  \c fromDM: V_xc reads the wholesale rho[D] a mixed
//! field retained (policy.xcFromDM); \c mix / \c boost: that route's damping controls (policy.xcDMMix / xcDMBoost), consulted only when
//! \c fromDM is armed.  Default = the qchem default (off).
struct XCSourceRoute
{
    bool   fromDM = false;
    double mix    = -1.0;   //!< the alpha override; negative = none (the mix's own alpha)
    double boost  = 1.0;    //!< the alpha scale
    bool operator==(const XCSourceRoute&) const = default;
};

//! \brief ONE deviation: a named route or acceleration this tree runs and CP2K does not.
//! Carried as data (not as prose in a comment) so the banner is generated from the SAME facts the
//! factories consult -- there is no second list to keep in step.
struct Deviation
{
    const char* knob;    //!< the deck key a user would set, e.g. "policy.dmLowRank"
    const char* what;    //!< one line: what it changes
    bool cp2kValue;      //!< the value CP2K parity requires
    std::optional<bool> qeValue;   //!< the value pw.x parity requires; none = the route has no QE setting (qeCompat keeps the qchem default)
    bool value;          //!< what THIS process resolved to
    bool stated;         //!< the user named this knob explicitly (so CP2K_COMPAT did not overrule it)
    //! The route changes the HAMILTONIAN or its quadrature, so the converged state moves with it: a saved state's fingerprint records
    //! it (WARM).  false = it changes only how the SCF gets there (a mixing basis), or it is a PERMISSION whose resolved effect is the
    //! setup's own decision (the imposition).
    bool movesState;
    bool Deviates() const {return value!=cp2kValue;}
};

//! \brief ONE run's resolved answer to "which non-CP2K routes is this run taking?".
//!
//! Resolved ONCE, by the run's setup, which holds it for the run's lifetime (the values select which objects the factories BUILD, and
//! re-reading them mid-run would mean two halves of one SCF disagreeing about what it is).  A plain value: no process-wide copy exists.
class RunPolicy
{
public:
    explicit RunPolicy(const RunPolicySpec& spec = {});
    const RunPolicySpec& Spec() const [[clang::lifetimebound]] {return itsSpec;}   //!< what was STATED (the record's `policy` block)

    //! \name The routes.  Each is consulted by ONE factory; see the .C file's site list.
    //!@{
    //! Factored / low-rank \f$\rho\f$ (a singles route CP2K does not run).  DEFAULT ON.
    bool DMLowRank()  const {return itsDMLowRank.value;}
    //! The T3 pair-stream orbit fold in the GPW collocation streams.  DEFAULT ON (armed 2026-08-19).
    bool StreamFold() const {return itsStreamFold.value;}
    //! Mix in the \f$(\rho,m)\f$ channel basis (Kerker on \f$\rho\f$, plain linear on \f$m\f$) instead
    //! of \f$(\rho_\uparrow,\rho_\downarrow)\f$.  DEFAULT ON since 2026-09-20 (N3 promoted: 18/21 vs 22/24
    //! iterations on MnO, same energies); (up,dn) is what reproduces CP2K's Kerker, so the umbrella turns it off.
    bool MixRhoM()    const {return itsMixRhoM.value;}
    //! Feed \f$V_{xc}\f$ the WHOLESALE \f$\rho[D]\f$ instead of Hartree's own mixed array.  DEFAULT OFF
    //! (doc/OpenWork.md item 1: measured, and the route -- not the goal -- is what fails).
    bool XCFromDM()   const {return itsXCFromDM.value;}
    //! \brief May a run EXPLOIT SPACE-GROUP SYMMETRY at all?  DEFAULT true (obey the caller); false under
    //! \c CP2K_COMPAT, which forces \c RunOptions::imposeSymmetry off however the caller set it.
    //!
    //! WHY THIS ONE OVERRULES THE CALLER, where the others merely have defaults (user, 2026-08-26:
    //! *"CP2K_COMPAT should do (imply) imposeSymmetry=0"*).  Verified from the CP2K logs: QuickStep does
    //! NO symmetry work in the decks these benchmarks compare against -- no irrep/SALC blocking (K and P
    //! are DBCSR sparse ATOM-BLOCK matrices over the full AO basis), and BZ point-group symmetrization
    //! defaults OFF.  An imposed qchem run folds the BZ, star-averages \f$\rho\f$ every iteration, uses
    //! the site-adapted invariant XC mesh and folds the collocation streams.  So leaving the imposition
    //! ON under a switch called "compat" would keep the single largest advantage the comparison is
    //! supposed to remove, and every banked recipe sets it -- a switch that needed the recipe edited too
    //! would not be one switch.  \c QCHEM_IMPOSE_SYMMETRY=1 is the stated escape hatch.
    bool SymmetryImposition() const {return itsImpose.value;}
    //! \brief May a run use the ATOM-CENTRED (Becke) XC quadrature?  DEFAULT true; false under
    //! \c CP2K_COMPAT, which then routes XC onto the uniform grid however the caller set \c quadratureMesh.
    //!
    //! WHY IT IS ON THIS LIST (2026-08-28).  CP2K evaluates \f$V_{xc}\f$ on the uniform realspace grid;
    //! qchem's default since 2026-08-02 is a periodic Becke atom-centred mesh, and on the MnO benchmark row
    //! that mesh is **158 s of 367 s wall — 43%, the single largest block**, ahead of the collocation.  A
    //! head-to-head row that leaves it on is qchem-with-Becke against CP2K-plain.  It reached this table
    //! late because it is a TYPED option (\c RunOptions::quadratureMesh) rather than an env flag — the same
    //! gap \c raster and \c cutoffFactor still sit in.
    //! ⚠ Like \c SymmetryImposition this OVERRULES the caller, for the same reason: every banked recipe
    //! sets the mesh, and a switch that needed the recipe edited too would not be one switch.
    bool BeckeXC() const {return itsBeckeXC.value;}
    //! \brief D-AWARE COLLOCATION SCREENING: size each collocation box by \f$\varepsilon/|c_{ij}|\f$
    //! rather than a flat \f$\varepsilon\f$.  DEFAULT OFF since 2026-12-18 (user: "1. yes, build A"); \c true opts in.
    //!
    //! WHY OPT-IN.  The D-aware box makes the collocated \f$\rho[D]\f$ NON-LINEAR in D: box radii are whole grid points and a term
    //! drops whole when its box falls below \f$\varepsilon/|c_{ij}|\f$, so both jump as \f$|c_{ij}|\f$ moves.  The gather keeps the floor
    //! boxes (doc/Pins.md pin 19 forbids screening it on D), so the fitted Hartree's H is the gradient of the UNtruncated functional, not
    //! of the energy the run reports (pin 32a).  Measured on LiCoO2 DZVP k222 at a fixed D: E_H jittered 1e-9..1e-8 Ha along a dD and
    //! central-minus-Tr(HX) was 1.2e-6 at a 1e-2 step with a non-constant curvature; geometry-only gives an exact quadratic (2e-11).
    //!
    //! WHY IT IS ON THIS TABLE (2026-09-04, doc/OldPlans/ScreeningPlan.md §7).  CP2K does NOT screen on the
    //! density -- \c task_list_methods.F's radius takes no density argument, its eps is the global
    //! \c eps_rho_rspace, and \c radius_list is fixed task-list data (checked in the source) -- so this
    //! tree has been taking the deviation SILENTLY.  It was worth ~10% on the box walk, weighted (2026-09-04: MnO collocate 1.839 s vs
    //! 2.100 s per call, gather 1.876 s vs 1.982 s, when the gather was D-screened too).  RE-MEASURED 2026-12-18 (lane A, serial, one
    //! run at a time; the gather is never D-screened now, pin 19): collocation per call MnO AFM-II 0.715 s on vs 0.933 s off (+30%),
    //! LiCoO2 DZVP k222 2.28 s vs 2.68 s (+17%); SCF wall over 8 / 6 iterations +16% / +12%.  ~/Code/qchem6-runs/{MnO/lane-a-veefit-cost,
    //! LiCoO2/lane-a-veefit/cost}.  Kept as an opt-in speed lever for a run that needs no exact H = dE/dD.
    //! ⚠ It is also the most defect-dense idea in the collocation path (ScreeningPlan.md §2), which is
    //! why the value now selects a \c LatticeScreener OBJECT rather than a branch in the box walk.
    bool DAwareScreen() const {return itsDAware.value;}
    //! \brief DFT+U on the Löwdin block's EIGENVALUES (Dudarev, rotationally invariant -- Macke 2024 eq 6)
    //! rather than on its DIAGONAL POPULATIONS.  DEFAULT ON; false is CP2K's form.
    //!
    //! WHY IT IS ON THIS TABLE (2026-09-20, user: *"include diagonal Löwdin populations (no
    //! eigen-decomposition) as part of the CP2K_COMPAT flag"*).  CP2K's LOWDIN/MULLIKEN +U
    //! (`src/dft_plus_u.F`, the `IF (isgf == jsgf)` copy) keeps ONLY the diagonal of the atom's
    //! \f$S^{1/2}PS^{1/2}\f$ block -- \f$E_U=\tfrac U2\sum_i q_{ii}(1-q_{ii})\f$, \f$V_{ii}=U(\tfrac12-q_{ii})\f$
    //! over every function of the atom's l LMultiplets, no eigen-decomposition (it CPASSERTs the off-diagonals
    //! away).  On MnO's 8-zeta d span that is 0.61 Ha at U=4 eV where the eigenvalue form gives 0.08 --
    //! the populations are all fractional, the eigenvalues near-integer -- so a +U row compared against
    //! CP2K must run its form, and a physical run must not.  Consulted ONCE, by \c Hubbard_U's constructor.
    bool HubbardEigen() const {return itsUEigen.value;}
    //! \brief QCHEM'S COLLOCATION TASK LIST: image offsets and cube boxes screened on the Gaussian PRODUCT PREFACTOR at the density
    //! tolerance (and sized D-aware when \c DAwareScreen), instead of CP2K's (lane S 2026-12-08; the controller's cp2kCompat matching task).
    //! DEFAULT ON; false builds CP2K's: kind radii for the images, per-primitive radii at EPS_PGF_ORB with the contraction coefficient and
    //! l for the primitive pairs, \c exp_radius_very_extended at EPS_RHO for the boxes (\c GPWTolerances::CP2KTaskList carries the rule).
    //! WHY IT IS ON THIS TABLE: a timing or cube-count row against CP2K's \c grid_collocate_task_list compares kernels only when the two
    //! codes walk the same cubes; the two lists differ in which diffuse pairs they keep (LiCoO₂ Γ, 2026-12-07: 18,502 set-pair cubes against
    //! CP2K's ≈ 13,050).  It changes the truncation of the collocated density (sub-eps terms), so it moves the converged state.
    bool PrefactorTaskList() const {return itsPrefactorTL.value;}
    //!@}

    //! The xcFromDM route's mixing controls (see \c RunPolicySpec): override alpha (negative = none) and boost factor.
    double XCDMMixOverride() const {return itsSpec.xcDMMix.value_or(-1.0);}
    double XCDMBoost()       const {return itsSpec.xcDMBoost;}
    //! The three together, as the XC sampler consumes them.
    XCSourceRoute XCSource() const {return {XCFromDM(), XCDMMixOverride(), XCDMBoost()};}
    bool CP2KCompat() const {return itsCP2KCompat;}   //!< the umbrella was asked for
    bool QECompat()   const {return itsQECompat;}     //!< the QE umbrella was asked for (doc/Records/QECompatInventory.md)
    //! Every deviation, in one list, whatever its value -- the banner prints the WHOLE table, because a
    //! row that lists only what is ON cannot be read as evidence that the rest is OFF.
    std::vector<Deviation> Deviations() const
    {return {itsDMLowRank, itsStreamFold, itsMixRhoM, itsXCFromDM, itsImpose, itsBeckeXC, itsDAware, itsUEigen, itsPrefactorTL};}
    //! Are we actually at parity?  (CP2K_COMPAT=1 plus an explicit knob that contradicts it is NOT.)
    bool AtParity() const;
    //! One line naming every deviation and its state, with `*` on the ones that differ from CP2K.
    std::string Banner() const;

private:
    Deviation Resolve(const char* knob, const char* what, bool cp2kValue, std::optional<bool> qeValue, bool qchemDefault,
                      const std::optional<bool>& stated, bool movesState);
    RunPolicySpec itsSpec;
    bool      itsCP2KCompat = false;
    bool      itsQECompat   = false;
    Deviation itsDMLowRank{}, itsStreamFold{}, itsMixRhoM{}, itsXCFromDM{}, itsImpose{}, itsBeckeXC{},
              itsDAware{}, itsUEigen{}, itsPrefactorTL{};
};

} //export namespace qchem
