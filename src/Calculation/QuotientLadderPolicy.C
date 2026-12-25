// File: Calculation/QuotientLadderPolicy.C  POLICY QuotientRange's setup ladder: a static term outside its rigorous range -- rebuild it one
// rung finer, or refuse it, and with which "To fix this"?  (Quotient range audit v2, user ruling 2026-11-27 "Yes, at setup".)
//! \file Calculation/QuotientLadderPolicy.C
//! \brief POLICY QuotientRange's setup ladder: a static term outside its rigorous range at setup -- rebuild it one raster rung finer, or refuse?
//! \ingroup qchem
//
// WHY A MODULE OF ITS OWN (lane H 2026-12-23, OpenWork §3A, the land150 tier escape): the decision lived inline in
// SolidCalculation::BuildHamiltonian, and its only gates were three beta-MnO2 dense-d _Long runs whose decks STATED loose routing tolerances
// to make V_long alias.  The l-aware pair routing (land150, SpectralReach) seats V_long's high-l pairs finer at any tolerance, so those decks
// stopped aliasing and the three gates went from "refused" to "runs" -- and the refusal, the stated-raster key and the stall had no live gate
// left.  The decision is a pure function of a handful of numbers, so it is judged here and gated by unit tests on the measured MnO2 sequences.
//
// THE RULE.  The audit (SolidCalculation's AuditTermRanges) returns the worst static term outside its range: its excess (the relative matrix
// error that would explain the quotient's distance outside, Hamiltonian::TermRangeAudit::Excess), whether a raster assembles it, and that
// raster's exponent x.  Then:
//   1. a term no raster assembles: REFUSE (a finer raster cannot fix it; trim the basis or report the term);
//   2. a raster the deck STATED: REFUSE naming the key to raise (a stated choice is never overridden);
//   3. a raster the RUN chose, the last rung did not halve the excess (\c kQuotientLadderStall): REFUSE naming the routing tolerances (the
//      raster is no longer the term's error);
//   4. a raster the run chose already at the cap (the conditioning verdict's \c kConditioningXCap): REFUSE, as 3;
//   5. otherwise REBUILD one rung finer (\c kQuotientRasterRung), capped at the cap, and audit again.
export module qchem.QuotientLadderPolicy;
import std.compat;

export namespace qchem::policy
{

//! \brief THE SETUP LADDER's step: one RUNG = 2 in the raster exponent x (the alias e^{-x} drops by e^{-2} = 0.14 per rebuild).  A POLICY
//! step, not a calibration: it trades rebuilds against overshoot, and the ladder stops at the cap whatever the step.  (beta-MnO2 dense-d,
//! 2026-11-27: x 4 aliased V_long, x 8 was already clean: two rungs.)
inline constexpr double kQuotientRasterRung=2.0;
//! \brief EMPIRICAL: the ladder's STALL test, a named calibration -- a rung must cut the excess by at least this factor to earn the next.
//! MEASUREMENT RECORD (lane H, 2026-11-27, beta-MnO2 dense-d at the default accuracy, stated vlocEps 1e-3): the first rung (x 4.0 -> 6.0)
//! cut V_long's excess 48x (2.9e-5 -> 6.1e-7), the next three 1.03x, 1.00x, 1.00x (5.9e-7: the routing tolerance's floor, not the
//! raster's).  Lane A 2026-12-11 (stated pairRoutingEps 1e-2 too): 6.26e-7 at x 4.0, 6.33e-7 at x 6.0.  So a rung that is still helping
//! gains tens; one that has stopped gains ~1.  1/2 sits between with a wide margin either way.
inline constexpr double kQuotientLadderStall=0.5;

//! What the ladder does with the worst term outside its range.
enum class QuotientLadderAction { Rebuild, RefuseNoRaster, RefuseStated, RefuseStalled, RefuseAtCap };
const char* NameOf(QuotientLadderAction a);

//! What the rule reads.
struct QuotientLadderInputs
{
    double excess          = 0.0;    //!< the worst term's excess (> the allowance eta, or the audit would not have returned it)
    bool   onARaster       = false;  //!< a raster assembles the term (its RasterRole is not None, and the run has a ladder)
    bool   runChoseRasters = false;  //!< the rasters are the run's (the pilot's start, or an earlier rung), not the deck's
    double xHad            = 0.0;    //!< the term's raster exponent: max(delivered, demanded), so it rises strictly per rung
    double xCap            = 0.0;    //!< the ladder's cap (the conditioning verdict's kConditioningXCap)
    std::optional<double> previousExcess;   //!< the excess the previous rung of THIS ladder saw (empty: the first audit)
};

//! The decision.
struct QuotientLadderVerdict
{
    QuotientLadderAction action = QuotientLadderAction::RefuseNoRaster;
    double xNew = 0.0;   //!< Rebuild: the exponent to demand, min(xCap, xHad + kQuotientRasterRung)
};

//! The ladder's rule (the module comment's 1-5).
QuotientLadderVerdict JudgeQuotientLadder(const QuotientLadderInputs& in);

//! What a refusal tells the user to change, the "-- To fix this, please" (the policy layer names keys; the library names roles).
struct QuotientLadderFixContext
{
    std::string key;               //!< the raster's deck key (empty off a raster)
    double      xHad = 0.0, xCap = 0.0, lambdaMin = 0.0;
    double      vlocEps = 0.0, pairRoutingEps = 0.0;   //!< the routing tolerances the run used
};
//! \pre \a v is a refusal.
std::string QuotientLadderFix(const QuotientLadderVerdict& v, const QuotientLadderFixContext& c);

} // namespace qchem::policy
