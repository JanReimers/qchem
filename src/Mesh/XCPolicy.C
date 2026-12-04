// File: XCPolicy.C  The XC-quadrature RUN POLICY: the Becke recipe, the cost model, and the
// Uniform-vs-Becke selector.
//
// Split from qchem.Mesh deliberately.  qchem.Mesh is the geometry-free VALUE layer (Mesh, MeshParams, the
// Nyquist arithmetic) -- no I/O, no environment, no opinions.  Everything here is POLICY: which grid a run
// should use, what the calibrated resolution is, and what to tell the user when they overrule it.  Keeping
// the two apart is what lets the value layer stay quiet and the policy layer stay loud.
//
// WHY THE POLICY IS HERE AT ALL (D6, 2026-08-07): the production Becke recipe and the Auto resolution used
// to live in the anonymous namespace of IntegrationTests/GPW_SCF_UT.C -- a test file defining production
// behaviour.  Tests read this policy now; they do not define it.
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
export module qchem.Mesh.XCPolicy;
import std.compat;
export import qchem.Mesh;
export import qchem.Mesh.Angular;   // LebedevMenu (the degree -> direction-count table)
export import qchem.Mesh.Recipe;   // MeshParams and the mesh kinds (V-MESH-FACTORY step 5: qchem.Mesh no longer re-exports it)

export namespace qchem::qcMesh
{

//! \brief THE calibrated periodic-Becke XC-quadrature recipe -- the production default for a DFT lattice run.
//!
//! Gate-calibrated on Si (dExc=1.1e-4, dVxc=3.5e-4 against Ecut=60); the angular ladder measured 2026-07-30
//! puts GL-11 at the sub-mHa sweet spot with GL-17/29 on the comparison floor.  Any argument left at its
//! sentinel (\a nRadial<0, \a mhlAlpha<0, \a angularDegree<0) takes the calibrated value, which the matching
//! environment variable may override; an argument passed EXPLICITLY is pinned and ignores the environment,
//! so a probe that has published a resolution keeps it under a sweep.
//!
//! \warning These two defaults carry a lot of weight: they set the ENTIRE Becke side of the selector's cost
//! comparison (nAtoms x nRadial x nDirs), so an over-generous recipe moves the Uniform-vs-Becke crossover
//! against Becke.
//!
//! \par MEASURED (V2.6, 2026-08-07) on FOUR systems -- Si diamond (covalent), NaF rocksalt (ionic), Mn
//! sextet atom-in-box (open-shell d), Al FCC (simple metal).  **The full data tables, the four refuted
//! guesses, and the V2.6a post-mortem live in the section header above
//! \c GPW_SCF.DISABLED_BeckeRecipeLadder_* in IntegrationTests/GPW_SCF_UT.C** -- read that before changing
//! either number.  Instrument: those tests (hand-run) -- one
//! converged density, quadratured on a ladder of meshes against a fine reference in the same family, scored
//! on E_xc and the V_xc MATRIX (never \f$\Delta E_{total}\f$ -- the D8 pin).  Verdicts, at the Becke gate's
//! own \c max|dVxc|<1e-3:
//!   - ANGULAR: on INSULATORS degree 29 is ~2.8x over-generous (needed: Mn 9, Si 11-15, NaF 15-17).  **But
//!     the flip to 17 was TRIED AND BACKED OUT (V2.6a): a fourth system, Al FCC, refutes it.**  A simple
//!     metal puts substantial valence charge ON the fuzzy-Voronoi partition surface, which is where the
//!     angular difficulty lives, so it is the worst case -- and its convergence is NON-MONOTONIC (degree 11
//!     is worse than 9, 23 worse than 17), so no "degree N suffices" statement survives it.
//!   - RADIAL: **40 is right.**  Si/NaF/Mn are inside tolerance by 30; Al needs 40 and is still only 2.6e-4
//!     there (60 gives 9.3e-5).
//!
//! \par Methodological caveat this measurement earned the hard way -- read before trusting any ladder here:
//! a FROZEN-DENSITY quadrature error UNDERSTATES the self-consistent shift on a metal.  Al at degree 17
//! measures \c max|dVxc|=3.9e-4, comfortably inside the gate -- yet both Al SCF anchors moved \b 6.4e-4 in
//! TOTAL ENERGY when the default was flipped.  Grid error feeds back through the density, the Fermi level
//! and the occupations; on an insulator the two numbers agree, across a Fermi surface they do not.  A ladder
//! measures the QUADRATURE, and for a metal that is a lower bound on what the SCF will do with it.
//!
//! \par What actually drives the angular requirement (measured, and it is NOT what one would guess):
//! the BECKE PARTITION between DISSIMILAR neighbours, not the on-site density's asphericity.  Mn is a SINGLE
//! atom in a box -- no interatomic partition at all -- and is trivially easy (degree 9) despite being the
//! "most aspherical" system nominally; NaF, two ions of very different size and sharpness, is the HARDEST.
//! Si (partition between IDENTICAL atoms) sits between.  The prediction that ionic would be the most
//! forgiving, being made of near-spherical closed-shell ions, is REFUTED -- it is the least.  The codebase
//! already recorded the mechanism (\c src/Structure/tests/MolecularMeshTests.C: "the fuzzy Voronoi switching
//! shell is angular-quadrature limited"); the site-asphericity framing simply ignored it.
//!
//! \note A cheap a-priori RADIAL check does work, but not the obvious one.  Counting radial nodes inside the
//! sharpest density feature rates \c nRadial=20 as comfortable where measurement puts it 4-50x out -- MHL
//! clusters as \f$r\propto x^m\f$, so those nodes bunch at tiny \a r and leave a gap exactly at the density
//! peak.  The quantity that DOES track the measurement across all three systems is the LOCAL SPACING at the
//! peak of \f$r^2e^{-2\alpha_{\max}r^2}\f$: \f$r_{peak}/\Delta r(r_{peak})\gtrsim3\f$ marks the first rung
//! inside tolerance for Si (3.4 at nR=30) and Mn (3.0 at nR=40) -- but Al breaks it too (3.2 at nR=30,
//! which the rule passes, where measurement is 9x out).  The SHAPE is right, the threshold is
//! insulator-fitted.  **Standing rule earned here: calibrate a grid criterion on a simple METAL, or do not
//! ship it as a global default.**
//!
//! \par ANGULAR SCHEME: LEBEDEV BY DEFAULT (R2.15 decision 7, FLIPPED 2026-08-17).  At the calibrated
//! degree 29 the Lebedev table delivers 302 directions against GaussLegendre's 450 (67%), and the flip's
//! precondition -- "the measurement is what shows the accuracy side is equal" -- is now met on every axis
//! the record demanded: Si gate PASSES (dExc +7.5e-5 vs GL's +1.1e-4; dVxc 3.6e-4 vs 3.5e-4), NaF (the
//! hardest insulator) internal-convergence equal (1.8e-5 vs 1.5e-5), Mn angularly trivial (V2.6: degree 9
//! suffices), and on the METAL -- per the V2.6a lesson, a CONVERGED-RUN A/B, not a frozen ladder -- Al
//! B-prod lands 3x CLOSER to its fine reference than GL-29 to its own (dEtot +6.0e-5 vs +1.9e-4), better
//! on both drho norms.  The old measured caveat (Lebedev 5-10x worse on rho-weighted integrals, the
//! \f$\langle111\rangle\f$ orbit on diamond's bonds) is a LOW-DEGREE phenomenon: at degree 29 even the
//! unrotated bond-aligned grid is fine (SymmetryUpgradePlan §6a, tables landed 2026-08-02).  The default
//! is therefore DEGREE-GATED: Lebedev at the measured-safe degree>=29, GaussLegendre below (see the
//! implementation note -- an ungated flip failed the MnO seed-mirror gate's degree-11 recipe on its first
//! sweep).  NB the flip also CHEAPENS the selector's Becke side by 33%, moving the Uniform-vs-Becke
//! crossover toward Becke (Si/sipp re-routes Uniform->Becke -- safe, merely denser); imposed runs are
//! untouched (the site-adapted builder consumes the DEGREE, never the tables).
//!
//! Environment instruments (sweep a whole run without rebuilding; the old GPW_BECKE_* names are DEPRECATED aliases):
//!   - \c QCHEM_BECKE_NR    radial point count.                                        Default 40.
//!   - \c QCHEM_BECKE_ALPHA  MHL radial scale (smaller = nodes pulled toward the core). Default 2.0.
//!   - \c QCHEM_BECKE_L     angular POLYNOMIAL DEGREE, one meaning for both schemes (R2.15).  Default 29.
//!   (The angular SCHEME is chosen by degree below -- Lebedev at >= 29, GaussLegendre under it; both read the
//!   degree the same way, so an A/B is like-for-like.  To force a scheme, set \c MeshParams::angular on the result:
//!   the env valve GPW_BECKE_ANG was a silent twin of that typed field and is removed, D-ENV.)
//!   - \c QCHEM_BECKE_ROT    radians; rigid generic rotation of the angular grid, which steers special
//!                         orbits off the bond axes (doc/SymmetryUpgradePlan.md §6a; free runs only --
//!                         needed below degree ~15, not at the calibrated 29).
MeshParams BeckeXCParams(int nRadial=-1, double mhlAlpha=-1.0, int angularDegree=-1);

//! \brief The facade's DEFAULT \c xcMesh (\c SolidCalcOptions::xcMesh): \c cellKind Auto carrying \c BeckeXCParams()'s recipe, so a deck or
//! a caller that states ONLY \c cellKind Becke gets the calibrated (40, 2.0, 29) mesh -- ONE source of the Becke numbers.  Before
//! 2026-11-01 the default carried the bare \c MeshParams struct values (nR 30, Lebedev degree 5): a bare stated Becke silently ran on a
//! 12-direction rule, 1.8e-2 per H element on Si Γ (doc/OpenWork.md §3).  The struct's own defaults stay as they are for the MOLECULAR
//! and projector meshes that default-construct one; only the periodic XC default moved.
MeshParams XCMeshDefault();

//! \brief EMPIRICAL: what the Becke ladder's entry rung and its rule rotation are calibrated on (expert deck `solid.beckeLadder`).  There is NO
//! rigorous bound for the XC mesh, so nothing here is one: these only pick where the pilot STARTS, and its audit stays the gate.
//! MEASURED 2026-11-05 at one converged D, max|dH_xc| against a near-exact reference (`doc/Records/OpenWork_History5.md`, "The Becke mesh's
//! error, axis by axis"; `~/Code/qchem6-runs/{MnO,LiF}/lanea_*`), order 3, MnO AFM-II and LiF:
//!   Lebedev rotated, nR 100:  L 41 1.7e-5 | L 47 8.1e-6 / 1.3e-5 | L 53 6.0e-6 / 5.8e-6 (LiF 4.6e-6) | L 59 5.4e-6 / 4.1e-6 (LiF 8.7e-6) |
//!                             L 65 2.4e-6 / 1.9e-6   (angRot 0.5 / 1.1)
//!   radial, L 65, nR against 100:  60 2.8e-5 (LiF 1.1e-5) | 80 1.9e-6 (LiF 9.3e-6) | 120 2.3e-7 (LiF 2.2e-7)
//! L 59 stays off the ladder: rule-limited on LiF, it is worse than L 53 there.  The gate runs from the Auto entry (the pilot's own audit, at the
//! converged D): MnO L 53 against L 65 5.3e-6, nR 100 against 120 3.1e-7; LiF 3.4e-6, 1.3e-7.  Both settle on the entry rung.
struct BeckeLadderCalibration
{
    double angularError53=6.0e-6;   //!< max|dH_xc| of the rotated Lebedev rule at degree 53 (the worst measured angle)
    double angularFactor =0.4;      //!< its fall per 6 degrees.  ROUGH: the measured sNormDH series reads 0.17, 0.39, 0.60, 0.50
    double radialError100=2.3e-7;   //!< max|dH_xc| of nR 100, on both materials
    double radialFactor  =0.1;      //!< its fall per 20 radial shells: the smooth sNormDH series on both materials
    double radialShare   =0.1;      //!< the share of the target the radial error may take, so the entry rung's error stays angular
    //! \brief The rigid rotation of a default or ladder rule (\c MeshParams::angRot).  An octahedral rule on the cubic axes aliases a cubic
    //! site's own harmonics: 3-4x worse than GL at equal degree (MnO L 47 6.3e-5, LiF 1.0e-4), rotated 7-8e-6.  0.5 has NO theory behind it: at
    //! L >= 53 the two measured angles agree, and the rule-only measure M(theta) ranks |dE|, not max|dH|, so it cannot pick this angle.
    double angRot        =0.5;
    bool operator==(const BeckeLadderCalibration&) const = default;
};

//! \brief The rung a geometry run's pilot ENTERS at: the smallest (nR, L) whose calibrated error meets \a target, never below \a from.  WHY not
//! climb from \c BeckeXCParams(): that is calibrated on ENERGY, and a displacement reads H (lane B's NaF/LiF curvature, 2026-11-01: (20, 2, 24)
//! 4-10x wrong on a 0.1 bohr curvature).  MnO's four-round climb from (40, 29) spent 14 mesh builds and 14 re-convergence iterations and did not
//! settle (2026-11-05).  The same rung on a plain and a site-adapted (invariant) mesh: the ladder is one ladder (lane S 2026-12-03, the NaF PBE
//! tier escape: a site-adapted entry held one rung below a fixed top, L47, settled 31 uHa short of the L65 F needs under PBE).
MeshParams BeckeEntryRung(const MeshParams& from, double target, const BeckeLadderCalibration& cal);
//! \brief THE LADDER'S RUNG named by its (\a nRadial, \a degree) on \a from's recipe: exactly the mesh the entry rung and the climbs build at
//! that pair (the angular scheme the degree takes, the calibration's rotation).  A restart of a saved geometry point rebuilds the rung its pilot
//! settled from the two numbers its state recorded (SolidCalculation's geometry restart).
MeshParams BeckeRungAt(const MeshParams& from, int nRadial, int degree, const BeckeLadderCalibration& cal);

//! \brief The nested ladder's two axes, moved independently: \a mp one rung up in the angular degree, or in the radial count, every other field
//! kept (each audited against the run at a fixed D, not the egg-box: an atom-centred mesh moves with the atoms, so a rigid translation is blind
//! to it).  Degrees 29, 35, 41, 47, 53, 65, 77, 89; counts 40, 60, 80, 100, 120, 140.  Rule: Lebedev where the menu has one, GaussLegendre
//! between and past it; every rung rotated by \c cal.angRot.  None past the end of the axis, which the pilot reports as not settled.  The SAME
//! ladder on a site-adapted (invariant) mesh: whether a site has a positive invariant rule at a degree is the BUILDER's answer, per site (Li's
//! and NaF's Oh sites build L65; MnO's 12-op site has none past 53, 2026-11-05), an Outcome (\c AngularRuleMissing) the climb asks before it
//! builds a rung, and ends that axis on, unaudited (\c ClimbBeckeLadder).  Until 2026-12-03 a fixed
//! top (53, MnO's) capped every site, and NaF under PBE settled at L47, 31 uHa short of the L65 it needs (lane S, the NaF PBE tier escape).
std::optional<MeshParams> BeckeAngularRungAbove(const MeshParams& mp, const BeckeLadderCalibration& cal);

//! \brief A SITE-ADAPTED ANGULAR RULE THAT DOES NOT EXIST: no positive exact rule of \c degree for one site's group (the builder's answer,
//! \c SiteAdaptedAngularRule / \c MeshMaker::AngularRuleOn).  A LEGITIMATE failure, so an Outcome's error, never a throw: the Becke climb acts
//! on it (\c ClimbBeckeLadder ends the angular axis there, unaudited); only a caller that DEMANDS the rule (a mesh build at that degree) throws.
struct AngularRuleMissing
{
    int         degree=0;   //!< the degree the site could not build
    int         site=-1;    //!< the site (the atom-orbit representative's index in the cell)
    std::string why;        //!< the builder's account: the site group, the cause, the way out
};
std::optional<MeshParams> BeckeRadialRungAbove(const MeshParams& mp);

//! \brief The reference an \c xcMeshAudit compares \a run with: the run's own recipe (MHL scale, Becke order, ...) at the stated sizes, Lebedev at
//! degrees 29-35 and GaussLegendre otherwise, and never aligned.  An aligned reference carries the error it is there to measure: (200,35) sat
//! 2.05e-5 Ha off the converged TeF6 box, and L 35 2.4e-4 off MnO (2026-11-06), so a run that states \c angRot 0 is still audited against a rotated rule.
MeshParams XCAuditReference(MeshParams run, int nRadial, int angularDegree, const BeckeLadderCalibration& cal);

//! \brief What the Uniform-vs-Becke comparison needs to know about a run: its geometry and its two
//! SHARPNESS sources, both expressed as Gaussian exponents so one predicate covers both.
//!
//! A default-constructed value means "no information", which the selector reads as "choose the safe grid"
//! rather than guessing -- see \c ResolveXCMesh.
struct XCMeshSharpness
{
    double cellEdge = 0.0;   //!< Longest cell edge (a.u.).  Binds the isotropic uniform division count.
    int    nAtoms   = 0;     //!< Atoms in the cell.  The Becke mesh is one atom-centred grid per atom.
    //! \brief Sharpest orbital primitive exponent \f$\alpha_{\max}\f$ (\c LatticeSum1E::MaxExponent).  The
    //! DENSITY's sharpest feature is the product of the two tightest primitives, exponent
    //! \f$2\alpha_{\max}\f$ -- which is what \c cutoffFactor already calibrates.
    double alphaMax = 0.0;
    //! \brief Sharpest LOCAL-PP Gaussian exponent \f$\alpha_{pp}=1/2r_{loc}^2\f$
    //! (\c SpeciesRadialField_Gaussian::AsGaussians).  0 = no PP, or a model with no closed-Gaussian
    //! short part (which cannot be measured -- do not silently treat that as "smooth").  It matters because
    //! the PP integrand \f$\langle\chi_i|V_{short}|\chi_j\rangle\f$ carries exponent
    //! \f$2\alpha_{\max}+\alpha_{pp}\f$, i.e. a sharp PP raises the uniform grid's requirement even under a
    //! soft basis.  Shipped GTH spread: Na q9 15.4, F 10.5, Si 2.6, Na q1 0.64.
    double alphaPP  = 0.0;
    //! \brief Is the Becke mesh the site-adapted INVARIANT one?  An imposed run builds it, and so does a FREE run with symmetric numerics
    //! (\c xcMeshSymmetric): the client is the mesh, not the imposition (lane S 2026-12-02; it was \c imposed, and a free run priced the plain
    //! mesh it never built).  It prices ~2x the plain mesh (measured 1.97x at degree 29), so it must enter the Becke side of the comparison.
    bool   invariantMesh = false;

    bool Known() const {return cellEdge>0.0 && nAtoms>0 && alphaMax>0.0;}
};

//! \brief The margin uniform must win by to be selected.  NOT a tuning knob for accuracy -- it exists
//! because the cost comparison is systematically biased toward uniform (see the file header), so a bare
//! `<` would pick the riskier grid throughout the grey zone.
inline constexpr double kUniformMargin = 2.0;

//! \brief The density-scale cutoff a uniform mesh must reach for this run: \f$C\alpha_{\max}+\alpha_{pp}\f$.
//!
//! The first term is the density product \f$2\alpha_{\max}\f$ as \c cutoffFactor already calibrates it; the
//! second is the local PP, which sharpens the \f$\langle\chi|V|\chi\rangle\f$ integrand beyond the density.
double RequiredUniformCutoff(const XCMeshSharpness&, double cutoffFactor=2.0);

//! \brief Point count of the uniform mesh that meets \c RequiredUniformCutoff -- \f$n^3\f$.
long UniformMeshCost(const XCMeshSharpness&, double cutoffFactor=2.0);

//! \brief Point count of the atom-centred Becke mesh \a mp builds: \f$n_{atoms}n_{radial}n_{dirs}\f$.
//!
//! An OVER-estimate by design: the builder drops ~30% of points in the diffuse tails, and over-stating the
//! cost of the safe grid biases the selector toward it, which is the direction we want to err in.  Doubled
//! for the site-adapted invariant mesh (\c XCMeshSharpness::invariantMesh: an imposed run, or a free one with symmetric numerics).
long BeckeMeshCost(const MeshParams&, const XCMeshSharpness&);

//! \brief Directions a scheme delivers at a requested degree: \f$(L+1)^2/2\f$ for GaussLegendre, the
//! cheapest sufficient tabulated rule for Lebedev.  QUIET -- unlike \c ResolveLebedev it announces nothing,
//! because a cost probe must not narrate a rounding the run may never perform.
int AngularDirections(AngularKind, int degree);

//! \brief The radial-adequacy statistic (V2.7): the local node density AT the density peak,
//! \f$r_{peak}/\Delta r(r_{peak})\f$, where \f$r_{peak}=1/\sqrt{2\alpha_{\max}}\f$ is the peak of the
//! sharpest density feature \f$r^2e^{-2\alpha_{\max}r^2}\f$ and \f$\Delta r\f$ is the MHL node spacing
//! there (\f$r(x)=\alpha(x/(1-x))^m\f$, \f$x\f$ uniform, so \f$\Delta r=r'(x)/n_{radial}\f$ in closed
//! form).  This is the quantity the V2.6 ladder measurement showed TRACKS radial adequacy where the
//! obvious statistic (radial nodes inside the feature) fails by 4-50x -- MHL clusters nodes at tiny r,
//! leaving the gap exactly at the peak.  MHL-only: any other radial kind returns +infinity (no claim).
double RadialResolutionRatio(const MeshParams&, double alphaMax);

//! \brief The adequacy floor for \c RadialResolutionRatio, MEASURED (V2.6 ladders, first rung inside the
//! Becke gate's max|dVxc|<1e-3): every measured-INADEQUATE rung sits below ~3 (NaF nR=20: 1.55, Si nR=20:
//! 2.2, Al nR=20: 2.1 -- the 4-50x-out class), every production config above it (NaF 3.1, Si 4.4, Al 4.2
//! at nR=40).  INSULATOR-FITTED, deliberately a warning not a selector: Al's first adequate rung is
//! ratio 4.2, so a METAL between 3 and 4.2 passes this floor while measurement says it should not -- the
//! warning text carries that caveat, and the standing rule ("calibrate a grid criterion on a simple
//! metal, or do not ship it as a global default") is why this stays diagnostic.  Re-calibrate on
//! {Si, Mn-atom, Al, MnO} before promoting it -- MnO is the open-shell oxide none of the four cover.
inline constexpr double kRadialRatioFloor = 3.0;

//! \brief Resolve the XC-quadrature choice for a run whose sharpness is KNOWN.
//!
//! - explicit \c Uniform or \c Becke: HONOURED, with an ASYMMETRIC diagnostic -- a warning for the
//!   strictly-dominated choice (forced Uniform where Becke is cheaper, or a Uniform mesh too coarse for the
//!   system), an information line for the merely-wasteful one.  This half is LIVE.
//! - \c cellKind==Auto: the cost comparison is computed and ANNOUNCED, but the answer is still the calibrated
//!   Becke recipe unless the selector is ARMED (\c GPW_XCGRID_AUTOSELECT=1).
//!
//! \warning WHY \c Auto DOES NOT YET ACT ON THE VERDICT.  The margin is not calibrated, and the cost model
//! disagrees with a measurement already in the tree: for Si/sipp it makes uniform ~3-5x cheaper, which would
//! undo the 2026-08-01 Becke-default flip that was itself the result of a measurement.  Since the comparison
//! is known to be biased toward uniform (it sizes for the band-limited density, not for the nonlinear
//! \f$v_{xc}(\rho)\f$ -- see the file header), the disagreement is exactly what \c kUniformMargin is supposed
//! to absorb, and its value is a guess until the D8-compliant grid-convergence measurement fixes it.  Arming
//! it before then would move every pinned anchor on a heuristic.  Announcing it on every run makes each
//! existing GPW test print its own crossover data, which IS the instrument that calibration needs.
MeshParams ResolveXCMesh(const MeshParams& mp, const XCMeshSharpness&);

//! \brief \a allowBecke=false FORCES the uniform grid, sized from the basis, whatever \a mp asked for.
//!
//! The seam for \c qchem::RunPolicy::BeckeXC (\c CP2K_COMPAT): CP2K evaluates \f$V_{xc}\f$ on the uniform
//! realspace grid, so a head-to-head row must too.  The POLICY lives with the caller and the SIZING lives
//! here — handing back a bare \c cellKind would leave \c nUniform's basis-blind default of 20 in charge,
//! which is precisely the under-resolution the selector exists to prevent.  \a allowBecke=true is exactly
//! the two-argument overload above.
MeshParams ResolveXCMesh(const MeshParams& mp, const XCMeshSharpness&, bool allowBecke);

//! \brief The no-information overload: resolve \c Auto to Becke, the SAFE grid.
//!
//! Not a convenience -- a deliberate fallback for a caller that cannot state the run's sharpness.  Becke is
//! correct for every system and merely wasteful for smooth ones, so it is the right answer to "I do not
//! know"; guessing uniform from a default-constructed sharpness would be an under-resolution.
MeshParams ResolveXCMesh(const MeshParams& mp);

} //export namespace qchem::qcMesh
