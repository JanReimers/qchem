// File: Calculation/OrthoDropFloorPolicy.C  POLICY OrthoDropFloor: the overlap eigenvalue floor lambda_min below which a run's frames drop
//! \file Calculation/OrthoDropFloorPolicy.C
//! \brief POLICY OrthoDropFloor: the overlap eigenvalue floor lambda_min below which a run's frames drop near-null directions, per spatial
//! block, for every kind.
//! \ingroup qchem
// near-null directions, per spatial block, for every kind.
//
// User rulings 2026-12-19 (OpenWork §3 "The orthogonalisation's drop is a LIBRARY HEURISTIC, not a policy-chosen λ_min"): "the drop should
// be controlled by minimum pivot (or eigen value) parameter"; "all of: 10⁻³ ..., 30 ... and absolute floor of 10⁻⁸ should not be hard coded
// deep inside LASolver.  These are advanced/expert user knobs."; "1. per block 2. redefine Auto"; "I agree Precision floor 1e-8, keep gap
// rule as expert option."  So the library (qchem.LASolver) receives ONE number per block, and the choice of it lives here:
//   - a STATED orthoTol > 0 wins (rule "stated");
//   - else, when the deck states the expert gap rule, the rule below on each block's spectrum (rule "gap");
//   - else the PRECISION FLOOR kOrthoPrecisionFloor (rule "precision"), the default.
// Auto then drops the n_drop = #lambda < lambda_min directions by canonical (Eigen) orthogonalisation (none: plain Cholesky; user
// "2. (A) Eigen", 2026-12-19: a count-matched pivoted Cholesky lost SL_Ar 3 uHa against NIST).  A stated truncating
// ortho (Eigen, SVD, CholeskyPivoted) keeps its own orthoTol meaning; Cholesky and Orthonormal drop nothing.  The row prints the rule, each
// dropping block's lambda_min, the kept block's ACTUAL lambda_min (1 / ||V||^2 of its frame: the check the floor was honoured) and the drops.
export module qchem.OrthoDropFloorPolicy;
import std.compat;
export import qchem.LASolver.Blocked;   // OrthoChoice, Blocked_LASolver, SpatialBlockedSpectrum

export namespace qchem::policy
{

//! CALIBRATION (the default rule): the precision floor.  An overlap direction below it is dropped; one above it is kept.  Measured (lane S
//! 2026-12-19, `side-session-notes/.../laneS_ortho_probe_2026-12-19.log`): Ne / Ar LDA on the even-tempered Slater 24 pool (A_DFT
//! SL_Ne / SL_Ar) reach modes to 8.3e-12; KEEPING them (plain Cholesky, cond ~1e12) doubles Ne's [F,D] floor (3.45e-7 -> 7.3e-7) and moves E
//! 0.1-0.6 μHa, while dropping below 1e-8 keeps the floor at 3.45e-7.  And dropping far ABOVE it costs energy: the old 30x gap rule dropped
//! H₂O + a 1 % near-copy H s at lambda 6e-6 / 8e-6 for 1.1 mHa (-76.022902 against -76.024008), a conditioning (1e5) double precision holds.
inline constexpr double kOrthoPrecisionFloor=1e-8;

//! THE GAP RULE (EXPERT option, the deck's `orthoGapRule`; the rule Auto used before 2026-12-19, moved out of the library): in the low
//! spectrum (lambda < lowFraction x lambda_max) find the largest consecutive ratio lambda[i+1]/lambda[i]; above gapRatio, cut there (lambda_min =
//! the geometric middle of the gap); else drop below the absolute floor.  Leading non-positive eigenvalues always drop.
struct OrthoGapRule
{
    //! CALIBRATION, UNMEASURED beyond its first use (doc/GPWPlan §1 step 2, 2026-07): a > 30x consecutive jump reads as a clean gap.
    double gapRatio    = 30.0;
    //! CALIBRATION, UNMEASURED (same origin): the null cluster is hunted only below this fraction of lambda_max.
    double lowFraction = 1e-3;
    //! CALIBRATION: the absolute floor when no clean gap shows; the Ne / Ar record of \c kOrthoPrecisionFloor.
    double floor       = 1e-8;
    bool operator==(const OrthoGapRule&) const = default;
};

//! What a run states about the floor: its orthoTol (> 0 = stated) and the expert gap rule (absent = the precision floor).
struct OrthoFloorInputs
{
    double                      statedTol = 0.0;
    std::optional<OrthoGapRule> gapRule;
};

//! The UNIFORM floor of \a in: a stated orthoTol, else the gap rule's absolute floor, else the precision floor.  For a reader with no
//! basis spectrum to hand (a saved state's S, the conditioning report's redundant-AO count).
inline double UniformOrthoFloor(const OrthoFloorInputs& in)
{
    return in.statedTol>0.0 ? in.statedTol : in.gapRule ? in.gapRule->floor : kOrthoPrecisionFloor;
}

//! The floor one block's spectrum \a w (ascending) gets under \a rule: the geometric middle of a clean gap, else \c rule.floor.
double GapRuleFloor(const rvec_t& w, const OrthoGapRule& rule);

//! \a choice with its Auto floor filled from \a in on \a spectrum: \c tol for every block (stated / precision) or, under the gap rule, one
//! per block.  A choice that is not Auto comes back unchanged.  Pure: \c ReportOrthoDropFloor files the row once the frames exist.
OrthoChoice OrthoDropFloor(OrthoChoice choice, const OrthoFloorInputs& in, const SpatialBlockedSpectrum& spectrum);
//! The policy row for the run's \a frames, built from \a choice under \a in: the rule, the floor and the kept lambda_min per block, the drops.
void ReportOrthoDropFloor(const OrthoChoice& choice, const OrthoFloorInputs& in, const Blocked_LASolver& frames);

} // namespace qchem::policy
