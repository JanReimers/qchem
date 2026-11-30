// File: Calculation/XCRoutePolicy.C  Selector A's switch: when the raster pilot leaves the uniform XC route for the Becke mesh.
//
// The setup tries the uniform XC route first on an energy run its pilot measures (SolidSetup's ResolveXCRoute, policy SolidXCRoute); this
// module holds the ONE rule that says when the pilot gives it up (policy SolidXCRouteSwitched).  The rule is a pure function of what the
// pilot measured, so it is unit-tested here and called from SolidCalculation::CalibrateRasters.
module;
#include <string>
export module qchem.XCRoutePolicy;

export namespace qchem::policy
{

//! \brief What the pilot does with the uniform XC route after a round (\c JudgeUniformXC).
enum class UniformXCVerdict
{
    Keep,     //!< the uniform route stays: its XC term meets eps, or the uniform demand still has a knob to raise
    Stalled,  //!< switch: over eps, and the uniform XC demand has no knob left that it has not seen fail
    EndsOver, //!< switch: over eps, and the pilot would end here NOT SETTLED if the route stayed (nothing left to raise, or the round cap)
};

//! \brief The verdict, with the sentence the SolidXCRouteSwitched row prints.
struct UniformXCJudgement
{
    UniformXCVerdict verdict=UniformXCVerdict::Keep;
    std::string      why;   //!< empty on Keep
    bool Switch() const {return verdict!=UniformXCVerdict::Keep;}
};

//! \brief SELECTOR A'S TRIGGER: does the raster pilot leave the uniform XC route for the Becke mesh after this round?
//!
//! \param over          the uniform XC term is over the target this round, on any reading the pilot takes of it (its delivered value
//!                      \f$d_k\f$ against \f$\varepsilon_E\f$, eps x atoms on an energy run)
//! \param demandStalled the UNIFORM XC DEMAND says no knob of the uniform route is left that it has not seen fail -- ONE predicate on the
//!                      demand, \c UniformXCDemand::Stalled() (qchem.RasterPilotXC): over the target AND its one knob, L0, refuted (L0
//!                      rose and the error did not fall below 0.9x the previous round's).  A change in how that demand is built is a
//!                      one-line swap at the caller
//! \param pilotEnds     the pilot would end at this round NOT SETTLED if the route stayed: nothing left to raise, or the route's round cap
//! \param delivered, target  \f$d_k\f$ and \f$\varepsilon_E\f$, for the row's sentence
//!
//! THE RULE: switch when the uniform XC term is over AND (the uniform demand is stalled OR the pilot would end here).  The cheapest route
//! that can meet eps is tried first (the setup's choice); this is the measured proof that it cannot, and no constant enters it.
//!
//! WHY NOT "OVER AT ROUND 0".  At round 0 the rasters are the ball's own and every measured uniform run is over (lane B 2026-11-25: MnO,
//! Si, NaF at eps 1e-5 and 1e-6, including the three that SETTLE on uniform): the round-0 reading cannot tell "uniform cannot meet eps"
//! from "the rasters are not raised yet".
//!
//! WHY NOT THE RAW STALL \f$d_k \ge d_{k-1}\f$ (the first trigger, ruled 2026-11-25, REPLACED 2026-11-26 on the evidence below).  A round can
//! raise something that does not act on the term, and then \f$d\f$ does not fall although the route can still meet eps:
//!   - a WRONG-ARM round (lane A): MnO, rho raster x 11.9 -> 15.1 with the XC raster L0 unmoved, d 9.981e-6 both rounds -- raising L0 was
//!     the fix (v_xc error ~ L0^{-2.9}); NaF 1e-5, rho 10.72 -> 11.93 with L0 never raised, d 4.33e-5 both rounds;
//!   - a BALL-ONLY rise (lane B, Si k222 1e-5 on main 6002b2492): the beside-the-ball reading ROSE 4.5e-5 -> 3.1e-4 as the ball doubled
//!     (the reference went from 4 to 8), while the raster XC reading FELL 7.5e-4 -> 3.2e-4: a raw stall test switched it to Becke.
//! And it can MISS: NaF 1e-5 on the same main read the raster XC 1.2e-4, 7.0e-5, 5.3e-5, 2.6e-5 (falling, over the 2e-5 target) and
//! ended NOT SETTLED at the round cap on uniform.  So "stalled" must be the demand's own verdict over the knobs it raised, and the end of
//! the pilot over eps is a switch in its own right.
UniformXCJudgement JudgeUniformXC(bool over, bool demandStalled, bool pilotEnds, double delivered, double target);

} // namespace qchem::policy
