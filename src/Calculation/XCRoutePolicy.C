// File: Calculation/XCRoutePolicy.C  The XC ROUTE POLICIES of a solid run: which XC mesh an unstated run takes (the point-count selector),
//! \file Calculation/XCRoutePolicy.C
//! \brief The XC ROUTE POLICIES of a solid run: which XC mesh an unstated run takes (the point-count selector), what a stated one is told,
//! and selector A's switch, when the raster pilot leaves the uniform XC route for the Becke mesh.
//! \ingroup qchem
// what a stated one is told, and selector A's switch, when the raster pilot leaves the uniform XC route for the Becke mesh.
//
// The setup tries the uniform XC route first on an energy run its pilot measures (SolidSetup's ResolveXCRoute, policy SolidXCRoute); this
// module holds the ONE rule that says when the pilot gives it up (policy SolidXCRouteSwitched).  The rule is a pure function of what the
// pilot measured, so it is unit-tested here and called from SolidCalculation::CalibrateRasters.
//
// THE POINT-COUNT SELECTOR moved here from the library qchem.Mesh.XCPolicy (V-AUTO-XC-SELECTOR-IN-LIBRARY, lane B 2026-12-06): which grid
// an unstated run takes is a policy, and policies live only in the policy layer (CLAUDE.md, framework vs efficiency).  The library keeps
// what it is chosen FROM (the recipes, the uniform sizing, the two meshes' point counts).  Its console lines became policy rows.
//
// THE SELECTOR (V1.26, user ruling 2026-08-07).  Uniform vs Becke is a SMOOTHNESS question, and smoothness
// turns out to be a COST question with a computable crossover, because the two grids scale differently:
//
//   uniform:  n^3, n = UniformDivisions(a, E)          =>  ~ a^3 * alpha_max^(3/2)   -- grows with the
//                                                          cell volume AND the sharpness of the basis
//   Becke:    nAtoms * nRadial * nDirs(scheme, degree) =>  INDEPENDENT of alpha_max  -- grows with nAtoms
//
// So for a soft PP in a big smooth cell uniform wins easily, for sharp Gaussians Becke wins easily, and the
// crossover is a division rather than a judgement call.  Measured with the production recipe: Si/sipp
// (alpha_max=2, a=10.26) wants 6,859 uniform points against ~36,000 free-Becke; F (alpha_max=40, a=8.7)
// wants 357,911 against the same ~36,000.  A factor ~7 either way -- which is why the user's "GPW with any
// high exponents have to, in practice, use Becke" is a statement about cost, not taste.
//
// THREE THINGS THE COST MODEL IS NOT ALLOWED TO FORGET (all one asymmetry -- see kUniformMargin):
//   (1) The comparison is NOT equal-accuracy.  UniformDivisions sizes for the band-limited DENSITY, but the
//       XC integrand v_xc(rho) ~ rho^(1/3) is pointwise-NONLINEAR and not band-limited at all (this is what
//       relCutoff exists for).  So the uniform number is a LOWER BOUND on what uniform really needs, while
//       Becke's radial clustering handles the core natively.  The comparison is biased toward uniform.
//   (2) => therefore a MARGIN, not a tie-break: uniform must win by kUniformMargin to be chosen, so the grey
//       zone defaults to the safe grid.
//   (3) => therefore the diagnostics are ASYMMETRIC: forcing Uniform where Becke is cheaper is usually the
//       dearer AND weaker choice and warns; forcing Becke where uniform is cheaper is usually just wasteful,
//       and only says so.
//
// "USUALLY", NOT "ALWAYS" -- a counterexample the tree already knew about, found by running these diagnostics
// over the suite (GPW_SCF.SiPseudoAtomInBoxMatchesFinite).  BECKE IS NOT UNCONDITIONALLY SAFE: a freely
// rotating DEGENERATE density (that gate's half-filled 3p atom) has orientation-DEPENDENT quadrature error on
// Becke's FIXED-AXIS angular grid -- v_xc is nonlinear, so an anisotropic rho's error rotates with it -- which
// turned an energy-neutral rotation into a ~Ha-scale oscillation.  That test pins Uniform for exactly this
// reason.  So the warning states the COST FACT and names the exception; it does not prescribe Becke.
// (Smearing fixes it -- fractional occupation restores the symmetric density -- so the exception is narrow,
// but it is real, and it is the one case where the asymmetry above inverts.)
export module qchem.XCRoutePolicy;
import std.compat;
export import qchem.Mesh.XCPolicy;   // MeshParams, QuadratureMeshSharpness and the cost model the selector reads

export namespace qchem::policy
{

//! \brief The margin uniform must win by to be selected.  NOT a tuning knob for accuracy -- it exists
//! because the cost comparison is systematically biased toward uniform (see the file header), so a bare
//! `<` would pick the riskier grid throughout the grey zone.
inline constexpr double kUniformMargin = 2.0;

//! \brief THE POINT-COUNT SELECTOR: the XC mesh of a run whose sharpness is \a s (CLIENT: \c SolidSetup's resolve, then selector A's
//! \c ResolveXCRoute, which may send an Auto energy run to the uniform route first).
//!
//! - \c cellKind Auto: uniform when its point count times \c kUniformMargin is at most the calibrated Becke mesh's, SIZED from the basis
//!   (\c RequiredUniformCutoff, never \c nUniform's basis-blind default); else the calibrated Becke recipe.  ARMED 2026-08-08 (V2.4): the
//!   two systems it then routed to uniform were measured by converged-run A/B (uniform at its own cutoff matched the fine reference at
//!   least as well as the production Becke mesh, for 4-15x fewer points).  Its verdict is reported by \c SolidXCRoute.  A sharpness that
//!   is not \c Known() takes the Becke recipe, the SAFE grid: Becke is correct for every system and merely wasteful for smooth ones.
//! - a STATED \c Uniform or \c Becke is HONOURED, with an ASYMMETRIC warn-and-run row: a uniform mesh too coarse for the system
//!   (\c SolidQuadratureMeshUniformCoarse) or dearer than Becke (\c SolidQuadratureMeshUniformDearer), a Becke mesh denser than a smooth system needs
//!   (\c SolidQuadratureMeshBeckeDenser).  Any Becke mesh the run takes is checked radially (\c SolidQuadratureMeshRadial, \c kRadialRatioFloor).
//! - \a allowBecke false (\c RunPolicy::BeckeXC, \c CP2K_COMPAT): the uniform grid, sized from the basis, whatever was asked
//!   (\c SolidQuadratureMeshVetoed): CP2K evaluates V_xc on its uniform realspace grid, so a head-to-head row must too.
//!
//! REFUSES a grid field set beside Auto (\c RefuseRecipeUnderAuto).
//! \a planeWaveFit: the run's Vxc fit is (or resolves on a uniform mesh to) the plane-wave fit, so a uniform route samples v_xc on the density's
//! own L0 raster and builds NO uniform cell mesh: the vetoed row then says so instead of naming a cutoff nothing uses (lane S 2026-12-10).
qcMesh::MeshParams ResolveQuadratureMesh(const qcMesh::MeshParams& asked, const qcMesh::QuadratureMeshSharpness& s, bool allowBecke=true,
                                         bool planeWaveFit=false);
//! \brief WHAT A UNIFORM XC ROUTE IS, for a row or a banner: on the plane-wave fit, v_xc on the density's own L0 raster and no XC mesh (the
//! sized \a eCut is never built: OpenWork 3G "A raster-route run reports an XC mesh it never builds"); on a delta fit, the uniform cell mesh at
//! \a eCut.  ONE wording, so the setup's rows and the run banner cannot drift.
std::string UniformXCRouteName(bool planeWaveFit, double eCut);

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

//! \brief POLICY MeshRecipeUnderAuto (OpenWork §3, 2026-10-26; moved out of the Mesh library, OOD-SOLID G5 (c)): under \c cellKind Auto
//! the run picks the grid KIND and its calibrated recipe, so a recipe field stated beside it would be IGNORED -- REFUSED with its row,
//! naming the field(s) (\c qcMesh::RecipeFieldsSetUnderAuto).  A kind other than Auto, or nothing set, passes.
void RefuseRecipeUnderAuto(const qcMesh::MeshParams& mp);

} // namespace qchem::policy
