// File: Calculation/MinimumCheckPolicy.C  Is the converged state a MINIMUM?  Policy MinimumCheck (doc/MinimumCheckPlan.md M3).
//! \file Calculation/MinimumCheckPolicy.C
//! \brief Is the converged state a MINIMUM?
//! \ingroup qchem
//
// An SCF stops where the gradient [F,D] vanishes, and a vanishing gradient is a STATIONARY point: a minimum, or a saddle (the H₂O
// seed rung once stopped at E = -75.2124 Ha, 0.81 Ha above the DIIS answer, with [F,D] at its gate).  The orbital Hessian of the
// converged state (qchem.Response.OrbitalHessian, M2) answers which: its lowest eigenvalue λ_min, found matrix-free by Davidson (M1),
// is > 0 at a minimum and < 0 at a saddle, whose eigenvector names the soft rotation i -> a.
//
// User ruling 2026-12-20 (OpenWork saddle row; doc/MinimumCheckPlan.md §0): every kind, molecules ON by default; an internal saddle is
// STEPPED (M4: this step only WARNS); an unreliable verdict warns and never steps (doc/Pins.md pin 32a: an H that is not dE/dD gives
// an asymmetric "Hessian", and its λ_min means nothing).
//
// WHAT IS CHECKED: the rotations of each block onto ITSELF (the Symmetry::Invariant rule: real, within-irrep, within-spin) -- the
// INTERNAL check.  A Polarized run's blocks hold both spins' rotations, so it sees the spin-polarizing (RHF -> UHF) direction too; an
// UnPolarized run does not, and a symmetry-blocked run does not see a rotation that would break its symmetry.  Those are the EXTERNAL
// check (M5), which widens the model and never substitutes it (pin 31).  The row says which rotations were checked.
export module qchem.MinimumCheckPolicy;
import std;
import qchem.Response;                  // Reference, OrbitalFrame
import qchem.Response.OrbitalHessian;   // OrbitalHessian, RotationShare
import qchem.Hamiltonian;               // Hamiltonian::ResponseKernel

export namespace qchem::policy
{

//! \brief What the minimum check found.  A VALUE: built by \c CheckMinimum, filed by \c ReportMinimumCheck.
struct MinimumCheckReading
{
    enum class Verdict
    {
        Minimum,      //!< λ_min > 0, proven (the lowest root converged and its residual bound clears zero)
        Saddle,       //!< λ_min < 0, proven (Courant-Fischer: a Ritz value below zero bounds the lowest eigenvalue from above)
        Unreliable,   //!< the operator's asymmetry is comparable to |λ_min|, or Davidson failed: no verdict (pin 32a)
        Flat,         //!< λ_min is ZERO to the accuracy the SCF reached (\c ZeroModeMargin): usually a symmetry; no step, not a warning
        Undecided     //!< the applications allowed ended before λ_min was told from zero, or resolved to the margin
    };
    Verdict     verdict=Verdict::Undecided;
    double      lambda=std::numeric_limits<double>::quiet_NaN();     //!< the lowest Ritz value (Hartree, scaled rotations y = sqrt(w) κ)
    double      residual=std::numeric_limits<double>::quiet_NaN();   //!< its residual norm
    double      asymmetry=std::numeric_limits<double>::quiet_NaN();  //!< ‖(G - G†)/2‖_F on Davidson's last subspace
    double      margin=0.0;       //!< |λ_min| below this is not told from zero (\c ZeroModeMargin; 0: none was given)
    size_t      dimension=0;      //!< the number of rotations checked
    size_t      applications=0;   //!< Hessian applications (one induced-Fock build each)
    size_t      verdictApplications=0;   //!< of those, the ones the verdict took; the rest resolved a saddle's direction (0: no verdict)
    size_t      blocks=0;         //!< the stored blocks the rotations live in
    Response::RotationShare soft; //!< the lowest eigenvector's dominant rotation (meaningful for every verdict but Unreliable)
    vec_t<double> lowest;         //!< the lowest Ritz vector (empty when Davidson failed)
    std::string detail;           //!< Davidson's failure, when it failed
};

//! \brief THE RIGOROUS PART is Davidson's sign rule; these are the CHOSEN thresholds around it (CLAUDE.md: rigorous and empirical apart).
//!  * \c residualTol: the residual norm at which the lowest root counts as converged.  Only λ_min's SIGN is asked, and a molecule's λ_min is
//!    of order its HOMO-LUMO gap (H₂O/dzvp HF 0.369, PBE0 0.330 Ha; M2), so 1e-4 Ha is three decades inside any verdict it settles.
//!  * \c unreliableRatio: asymmetry / |λ_min| above which no verdict is given.  A symmetric operator plus an antisymmetric part A moves an
//!    eigenvalue by at most ‖A‖ (Bauer-Fike), so at 0.1 the sign cannot flip; M2 measured 6e-15 relative on H₂O, so a working H is 13 decades below it.
//!  * \c maxApplications: the cap on Hessian applications (each one an induced-Fock build, an SCF iteration's cost).
//!  * \c directionRatio: on a saddle, go on after the verdict until residual <= this * |λ|, so the DIRECTION is fit to step along
//!    (\c kSaddleDirectionRatio).  Infinite (the default): stop at the verdict, for a check that no step follows (the external one, a solid's).
struct MinimumCheckParams
{
    double residualTol    =1e-4;
    double unreliableRatio=0.1;
    size_t maxApplications=60;
    double directionRatio =std::numeric_limits<double>::infinity();
    double zeroMargin     =0.0;   //!< \c ZeroModeMargin of the state's [F,D]; 0 (or NaN, unmeasured): no Flat verdict, the bare sign decides
    //! M4's SAFETY cap (user ruling 2026-12-20: "2 kicks per stage", like NMaxIter a net, never the recipe): steps off an internal saddle
    //! per stage.  A run that is still on a saddle after them says so (\c ReportSaddleKickCap).
    size_t maxKicks       =2;
};

//! \brief THE ZERO-MODE MARGIN: a lowest eigenvalue within this of zero cannot be told from a zero mode on a state the SCF left with
//! \a fdAllBlocks \f$=\|[F,D]\|_F\f$ over all blocks, of the state's OWN Fock (\c Response::CanonicalOrbitals).  It IS that norm: no fitted constant.
//!
//! DERIVATION (doc/Records/MinimumCheckDesign.md §8.7).  Where E does not change along a family of states (an open p shell turned in space),
//! E(R(φ)x) = E(x) at every φ.  In the check's variables E = E0 + g·y + yᵀHy the family is a curve y(φ) = φ v + φ² a / 2, and its φ² terms must cancel:
//!     vᵀHv + g·a / 2 = 0,   so the Ritz value along v has   |λ0| <= (‖g‖/2) (‖a‖ / ‖v‖²).
//! At the exact stationary point g = 0 and λ0 = 0; at a CONVERGED one λ0 is what the SCF left over, of either sign.
//!  * ‖g‖/2 <= ‖[F,D]‖_F / √2 where a rotation moves at least one electron (weight w >= 1): per pair g_ai = 2 √w F_ai and [F,D]_ai = w F_ai, twice.
//!  * ‖a‖/‖v‖² is the turn's geometry alone (its generator over its occupied-virtual part), of order one for an open p shell.
//! So the norm itself allows a geometric factor up to √2.  NOT A BOUND past that: a larger factor (a shell of high l) or a shared fill's w < 1 can exceed it.
//! MEASURED (lane A 2026-12-27): 68 zero modes (B, C, O, F, singlet O₂, N₂; gates 1e-2 to 1e-7, GDM and Ladder): |λ0| <= 0.34 of it, over five
//! decades, both signs.  The weakest TRUE saddle of 82 (H₂O stretched 1.37x, -1.2e-4 Ha) sits at tens of times it, so none is hidden.
//! OPEN d SHELLS (Sc, Ti, V, Fe, Co, Ni; HF/DZVP, gates 1e-4 to 1e-7, both accelerators): at the run's lowest energy |λ0| <= 0.25 of it, but for Ni 3d9 4s1,
//! which read up to 1.25 below a gate of 1e-6.  That was the check's defect, not the margin's: its orbital energies were one step old (§10; the
//! geometric factor there is 0.58).  Ni and Fe also have
//! REAL weak saddles, -2e-6 to -6e-5 Ha (E falls along them): seen once the gate puts the margin below them, flat before.  f shells: not measured.
inline double ZeroModeMargin(double fdAllBlocks) {return fdAllBlocks;}

//! \brief THE CALIBRATION of a saddle's direction: it is RESOLVED, fit to step along, when its residual ‖r‖ <= this * |θ|, θ its curvature.
//! RIGOROUS PART: an eigenvalue lies within ‖r‖ of θ, so at the ratio c the direction has at least 1/(1+c) of that eigenvalue's curvature
//! (77% at 0.3), and what it mixes in from the stiff rotations, which raises E at the line search's first trial, is bounded by ‖r‖.
//! MEASURED (lane A 2026-12-27, doc/Records/MinimumCheckDesign.md §8.4; 80 saddles, 12 molecules, HF/DZVP): the FIRST negative θ comes with
//! ‖r‖ / |θ| up to 480 and as little as 0.6% of the curvature.  N₂ at 2.30 bohr (Polarized): θ = -0.0014, ‖r‖ = 0.12, true λ_min = -0.058; the first
//! trial rose and the stage stayed on the saddle, 8.9 mHa too high.  At 0.3 the curvature is 99% or more of an eigenvalue's on all 80, for 0 to 8 more
//! applications (17 at most in all); 0.1 costs up to 8 more again for that last 1%.
//! NOT RESOLVED within \c maxApplications (the cap covers verdict and direction together): the verdict stands, the step is tried along the best
//! direction reached, and if no trial lowers E the MinimumCheckStep row says the direction was poor.
inline constexpr double kSaddleDirectionRatio=0.3;

//! \brief One step off a saddle (M4), as the line search found it: the angle along the soft direction and the energies it saw.
struct SaddleStep
{
    size_t kick=0;                       //!< 1-based, per stage
    double t=0.0;                        //!< the chosen step along the unit soft direction y (scaled rotation units; < 0: along -y)
    double e0=0.0;                       //!< E at t = 0 (the saddle)
    double e=0.0;                        //!< E at the chosen t
    std::vector<std::pair<double,double>> trials;   //!< (t, E) for every trial, in order
};

//! \brief THE VERDICT on any symmetric operator \a H with its \a diagonal (the preconditioner): Davidson's lowest root under the Sign stop,
//! then the thresholds of \a p.  Knows no orbitals (no \c soft, no \c blocks): \c CheckMinimum adds them.  Unit-testable on a model matrix.
MinimumCheckReading JudgeMinimum(const LinearOperator<double>& H, const rvec_t& diagonal, const MinimumCheckParams& p={});

//! \brief Find λ_min of the converged state's orbital Hessian, over the rotations of each block onto itself.  Never throws for a failed
//! solve: that is the \c Unreliable verdict, with Davidson's reason in \c detail.
MinimumCheckReading CheckMinimum(const Response::Reference& ref, const Response::OrbitalFrame<double>& frame,
                                 const Hamiltonian::ResponseKernel<double>& kernel, const MinimumCheckParams& p={});

//! The same check on COMPLEX blocks (a solid's Bloch blocks, M6): parameters (Re κ, Im κ) per pair (\c Response::OrbitalHessian<dcmplx>).
MinimumCheckReading CheckMinimum(const Response::Reference& ref, const Response::OrbitalFrame<dcmplx>& frame,
                                 const Hamiltonian::ResponseKernel<dcmplx>& kernel, const MinimumCheckParams& p={});

//! \brief THE SOLID'S SCREEN (doc/MinimumCheckPlan.md M6; the user's 2026-12-20 ruling: solids are checked "behind an iterate-keyed screen").
//! A converged solid is checked only where a saddle is PLAUSIBLE: λ_min = gap_min + (the kernel's contribution along the soft direction),
//! and in the scaled variables the diagonal IS the gap, so λ_min < 0 needs the kernel to lower the softest pair by more than its whole gap.
//! RIGOROUS PART: none cheap -- the kernel's most negative eigenvalue is itself a response solve (it costs what the check does), so the
//! screen is a CALIBRATION:
//! \c kMinimumCheckGapLevel, the gap below which the check runs.  Also checked whatever the gap: a held degenerate frontier (a level split
//! by integers at the first fill, policy DegenerateIntegerFill), where the gap is an artefact of the fill.
struct MinimumCheckScreen
{
    double minGap=std::numeric_limits<double>::quiet_NaN();   //!< the smallest ε_a - ε_i over the rotations that move charge (Ha)
    double level=0.0;                                          //!< the calibration it was screened against (Ha)
    bool   heldFrontier=false;                                 //!< a degenerate level was split by integers at the first fill
    bool   check=false;                                        //!< run the Hessian
};
//! \brief THE CALIBRATION (a named heuristic, CLAUDE.md "a problem-dependent choice is a HEURISTIC"): check when gap_min < this.
//! MEASURED (lane A 2026-12-22, the stated check on every state, LDA GPW, kT 0; L = gap_min - λ_min is the kernel's lowering of the soft pair):
//!     Si Γ      gap_min 0.0697 Ha   λ_min 0.0748   L -0.005   19 applications   (the check's response builds ~22 s, about twice the SCF)
//!     Si k222   gap_min 0.0835      λ_min 0.0868   L -0.003   28 applications
//!     NaF Γ     gap_min 0.2305      λ_min 0.8694   L -0.64    20 applications
//! No solid measured so far LOWERS its soft pair (L <= 0 on all three: the Hartree response outweighs LDA's xc), so the level cannot yet be
//! "a few times the largest L"; it is set to CHECK every case measured (0.25 Ha ~ 6.8 eV), so the screen only clears wide-gap insulators,
//! where a saddle would need a kernel lowering past any gap seen.  PROVISIONAL: re-set it from the first solid whose L > 0 (a held
//! frontier, a TM oxide's d manifold).  A held degenerate frontier is checked at any gap.
inline constexpr double kMinimumCheckGapLevel=0.25;
MinimumCheckScreen ScreenMinimumCheck(double minGap, bool heldFrontier, double level=kMinimumCheckGapLevel);
//! \brief POLICY MinimumCheck, screened out: the check did not run because the screen cleared the state (verdict Choose), with its reading.
void ReportMinimumCheckScreened(const MinimumCheckScreen& s);

//! \brief THE EXTERNAL CHECK RHF -> UHF (doc/MinimumCheckPlan.md M5 (a)): λ_min over the SPIN-POLARISING rotations κ↑ = -κ↓ of an
//! UNPOLARIZED converged state (\c Response::RotationKind::SpinPolarising), the same Davidson and thresholds as \c CheckMinimum.  A
//! negative λ_min says a lower energy exists if the model is widened to Polarized: a MODEL question, so it is reported, never acted on
//! (user ruling 2026-12-20, doc/Pins.md pin 31).  THROWS when \a ref already resolves spin (a Polarized run's internal check holds them).
MinimumCheckReading CheckExternalSpin(const Response::Reference& ref, const Response::OrbitalFrame<double>& frame,
                                      const Hamiltonian::ResponseKernel<double>& kernel, const MinimumCheckParams& p={});

//! \brief POLICY MinimumCheckExternal: file ONE row for an external check toward the widened model \a widened (e.g. "Polarized
//! (UHF / UKS)").  Minimum -> Choose ("stable against ..."); Saddle -> Warn, naming the widened model, the soft rotation and that the run
//! keeps the model it was given; Flat -> Choose (neither stable nor unstable to this accuracy); Unreliable / Undecided -> Warn, with why.  \a scope says which rotations were checked.
void ReportExternalCheck(const MinimumCheckReading& r, const std::string& widened, const std::string& scope);
//! \brief POLICY MinimumCheckExternal, not checked: why the check toward \a widened could not run (verdict Warn; silence would read as stable).
void ReportExternalNotChecked(const std::string& widened, const std::string& why);

//! \brief POLICY MinimumCheck: file ONE row.  Minimum -> verdict Choose ("the stage stopped on a minimum", λ_min); Flat -> Choose too
//! (INFORMATION, user 2026-12-27: "Yes use it."; normal for an open-shell atom); Saddle -> Warn, naming the soft rotation in words and that the run's answer is NOT the ground state of its model; Unreliable / Undecided -> Warn, with why.  \a scope
//! says which rotations were checked (the row's reason carries it: the internal check, and what it cannot see).
void ReportMinimumCheck(const MinimumCheckReading& r, const std::string& scope);

//! \brief THE ONE CHECK every real-block kind runs (molecule and atom, M3 + M5 (a); "no odd man out across kinds", user 2026-12-17): the
//! internal check over \a ref's rotations, its row with \a scope, then -- only on a MINIMUM or a FLAT point of an UNPOLARIZED run -- the external RHF -> UHF
//! check and its row (\a externalScope; every term answers its spin-resolved δ, an UnPol XC term with f^{σσ'} at ζ = 0 since M5 (a)).  Returns the internal reading (the caller's step decision).
struct RealBlockCheckContext
{
    bool        polarized=false;                          //!< the run resolves spin (its internal check holds the spin rotations)
    std::string scope;                                    //!< the internal row's scope (what was checked, and what was not)
    std::string externalScope;                            //!< the external row's scope
    //! THE REAL -> COMPLEX DIRECTION (M5 (b) R1): true when NO term responds to an imaginary δD -- no exact exchange and no +U.  An imaginary
    //! rotation κ = iθ gives an ANTISYMMETRIC imaginary δD, which carries no density (ρ, ∇ρ and τ see only D's symmetric part in a real
    //! basis), so J and a semilocal XC answer zero to it and the real -> complex Hessian IS its gap diagonal: λ_min = the smallest gap.
    //! False (HF, a hybrid, +U): K and the +U occupations see Im D, and the row says the direction is not checked yet.
    bool        complexRotationsSeeOnlyTheirGap=false;
    double      zeroMargin=0.0;                           //!< \c ZeroModeMargin of the checked state, for both checks
};
MinimumCheckReading CheckAndReportRealBlocks(const Response::Reference& ref, const Response::OrbitalFrame<double>& frame,
                                            const Hamiltonian::ResponseKernel<double>& kernel, const RealBlockCheckContext& ctx);

//! \brief M4's LINE SEARCH along a saddle's soft direction, shared by every kind that steps: E(t) = E0 + λ_min t² + O(t³) falls, so t doubles
//! from \c kFirstTrial (the other way, t < 0, when the first trial does not lower E) while E keeps falling (a HOMO <-> LUMO swap sits near t = π/√(2w)), then the vertex of the parabola through the best
//! trial and its neighbours, kept only if it is lower still.  \a energyAt(t) is the kind's energy of the rotated density.
//! \brief POLICY MinimumCheckExternal toward complex orbitals (M5 (b) R1), when no term responds to an imaginary δD
//! (\c RealBlockCheckContext::complexRotationsSeeOnlyTheirGap): λ_min over the real -> complex rotations is the smallest gap ε_a - ε_i over
//! \a ref's rotations (scaled variables).  STABLE BY CONSTRUCTION only when that gap is > 0 (verdict Choose).  A gap at or below zero (a
//! degenerate frontier, a held or non-aufbau fill) is never called stable (Warn): a negative gap is the internal check's business.
//! \a soft: the rotation with the smallest gap (\c SmallestGapRotation; \c nullopt: no rotation moves charge), of \a rotations in all.
struct SmallestGap
{
    Response::RotationShare rotation;   //!< the pair, its block's irrep and its occupations (share 1: it IS the direction)
    size_t block=0;                     //!< its stored block, for the row's detail
    double gap=0.0;                     //!< ε_a - ε_i (Ha)
};
void ReportComplexByConstruction(const std::optional<SmallestGap>& soft, size_t rotations);
//! \brief The \a ref rotation with the smallest gap (the real -> complex λ_min when no term sees an imaginary δD); \c nullopt with no rotations.
std::optional<SmallestGap> SmallestGapRotation(const Response::Reference& ref);
SaddleStep SearchAlongSoftDirection(const std::function<double(double)>& energyAt, size_t kick);

//! \brief POLICY MinimumCheckStep (M4): the stage stepped off the saddle \a r along its soft rotation by \a step and runs again (verdict
//! Choose), or -- \a step.e not below \a step.e0 -- found no lower energy along it and stops on the saddle (Warn); the reason tells a
//! direction that was not resolved (\c kSaddleDirectionRatio) from a resolved one, where the curvature itself is in question (pin 32a).
void ReportSaddleStep(const MinimumCheckReading& r, const SaddleStep& step);
//! \brief POLICY MinimumCheckStep: the stage is still on a saddle after \a cap steps (the safety cap bit; Warn).
void ReportSaddleKickCap(const MinimumCheckReading& r, size_t cap);

//! \brief POLICY MinimumCheck, not checked: file the row (verdict Warn) saying why the check could not run (\a why: e.g. a term with no
//! response kernel).  A run that cannot be checked says so; silence would read as a minimum.
void ReportMinimumNotChecked(const std::string& why);

} // namespace qchem::policy
