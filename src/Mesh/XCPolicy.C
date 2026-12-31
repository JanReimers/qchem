// File: XCPolicy.C  The XC-quadrature RECIPES and COST MODEL: the calibrated Becke recipe and its ladder, the uniform sizing, the two
//! \file Mesh/XCPolicy.C
//! \brief The XC-quadrature RECIPES and COST MODEL: the calibrated Becke recipe and its ladder, the uniform sizing, the two meshes' point
//! counts, the radial-adequacy statistic, and the Auto-recipe check.
//! \ingroup qcMesh
// meshes' point counts, the radial-adequacy statistic, and the Auto-recipe check.
//
// Split from qchem.Mesh deliberately.  qchem.Mesh is the geometry-free VALUE layer (Mesh, MeshParams, the
// Nyquist arithmetic) -- no I/O, no environment, no opinions.  Here are the CALIBRATIONS: what the measured resolution of each
// mesh kind is, and what a recipe costs.  (The module keeps its historical name; the choice between the kinds left, below.)
//
// WHY THE CALIBRATIONS ARE HERE AT ALL (D6, 2026-08-07): the production Becke recipe and the Auto resolution used
// to live in the anonymous namespace of IntegrationTests/GPW_SCF_UT.C -- a test file defining production
// behaviour.  Tests read them now; they do not define them.
//
// THE SELECTOR LEFT (V-AUTO-XC-SELECTOR-IN-LIBRARY, lane B 2026-12-06): which grid an unstated run takes (Uniform vs Becke on the point
// counts below, kUniformMargin) and what to say about a stated one is a POLICY, and policies live only in the policy layer (CLAUDE.md,
// framework vs efficiency).  It is \c qchem::policy::ResolveQuadratureMesh (qchem.XCRoutePolicy), beside selector A, and it files its rows there.
// What stays here is what any caller may ask of a mesh recipe: its calibrated values, its size and its cost.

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
//! already recorded the mechanism (\c src/MeshFactory/tests/MolecularMeshTests.C: "the fuzzy Voronoi switching
//! layer is angular-quadrature limited"); the site-asphericity framing simply ignored it.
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
//! \brief The calibrated Becke recipe (\c BeckeXCParams()) on the site partition \a partition: the partition is not a size, so a site that
//! swaps a run's mesh for the calibrated recipe (a route switch, the kind alone, an Auto resolved to Becke) keeps the run's partition.
inline MeshParams BeckeXCParams(const PartitionRecipe& partition) {MeshParams m=BeckeXCParams(); m.partition=partition; return m;}

//! \brief The facade's DEFAULT \c xcMesh (\c SolidCalcOptions::xcMesh): \c cellKind Auto carrying \c BeckeXCParams()'s recipe, so a deck or
//! a caller that states ONLY \c cellKind Becke gets the calibrated (40, 2.0, 29) mesh -- ONE source of the Becke numbers.  Before
//! 2026-11-01 the default carried the bare \c MeshParams struct values (nR 30, Lebedev degree 5): a bare stated Becke silently ran on a
//! 12-direction rule, 1.8e-2 per H element on Si Γ (doc/OpenWork.md §3).  The struct's own defaults stay as they are for the MOLECULAR
//! and projector meshes that default-construct one; only the periodic XC default moved.
MeshParams QuadratureMeshDefault();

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
    double radialFactor  =0.1;      //!< its fall per 20 RadialSpheres: the smooth sNormDH series on both materials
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
//! \brief A Becke XC mesh named by the rule it BUILDS, as the pilot and the grid choice print a rung.  A \a siteAdapted (invariant) mesh takes
//! only the DEGREE from \a m -- each site's own invariant angular set (MakeMesh(cell, ops)) -- so it prints neither scheme nor rotation (OpenWork
//! "A site-adapted audit's label names a rule it does not use", lane A 2026-11-06: an imposed run's reference read "GL rotated").
std::string BeckeRungName(const MeshParams& m, bool siteAdapted);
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

//! \brief The reference a \c meshAudit compares \a run with: the run's own recipe (MHL scale, Becke order, ...) at the stated sizes, Lebedev at
//! degrees 29-35 and GaussLegendre otherwise, and never aligned.  An aligned reference carries the error it is there to measure: (200,35) sat
//! 2.05e-5 Ha off the converged TeF6 box, and L 35 2.4e-4 off MnO (2026-11-06), so a run that states \c angRot 0 is still audited against a rotated rule.
MeshParams XCAuditReference(MeshParams run, int nRadial, int angularDegree, const BeckeLadderCalibration& cal);

//! \brief What the Uniform-vs-Becke comparison needs to know about a run: its geometry and its two
//! SHARPNESS sources, both expressed as Gaussian exponents so one predicate covers both.
//!
//! A default-constructed value means "no information", which the selector reads as "choose the safe grid"
//! rather than guessing -- see \c qchem::policy::ResolveQuadratureMesh.
struct QuadratureMeshSharpness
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
    //! (\c quadratureMeshSymmetric): the client is the mesh, not the imposition (lane S 2026-12-02; it was \c imposed, and a free run priced the plain
    //! mesh it never built).  It prices ~2x the plain mesh (measured 1.97x at degree 29), so it must enter the Becke side of the comparison.
    bool   invariantMesh = false;

    bool Known() const {return cellEdge>0.0 && nAtoms>0 && alphaMax>0.0;}
};

//! \brief The density-scale cutoff a uniform mesh must reach for this run: \f$C\alpha_{\max}+\alpha_{pp}\f$.
//!
//! The first term is the density product \f$2\alpha_{\max}\f$ as \c cutoffFactor already calibrates it; the
//! second is the local PP, which sharpens the \f$\langle\chi|V|\chi\rangle\f$ integrand beyond the density.
double RequiredUniformCutoff(const QuadratureMeshSharpness&, double cutoffFactor=2.0);

//! \brief Point count of the uniform mesh that meets \c RequiredUniformCutoff -- \f$n^3\f$.
long UniformMeshCost(const QuadratureMeshSharpness&, double cutoffFactor=2.0);

//! \brief Point count of the atom-centred Becke mesh \a mp builds: \f$n_{atoms}n_{radial}n_{dirs}\f$.
//!
//! An OVER-estimate by design: the builder drops ~30% of points in the diffuse tails, and over-stating the
//! cost of the safe grid biases the selector toward it, which is the direction we want to err in.  Doubled
//! for the site-adapted invariant mesh (\c QuadratureMeshSharpness::invariantMesh: an imposed run, or a free one with symmetric numerics).
long BeckeMeshCost(const MeshParams&, const QuadratureMeshSharpness&);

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

//! \brief AUTO PICKS THE KIND, NOT THE RECIPE (OpenWork §3, 2026-10-26): under \c cellKind Auto a grid field set beside it would be
//! IGNORED (Auto resolves to a calibrated recipe).  The FACT, for the policy layer: the names of the recipe fields \a mp sets under Auto,
//! comma-separated, or empty when none is set or the kind is not Auto.  "Not set" = equal to the facade default (\c QuadratureMeshDefault)
//! or to the bare struct default.  The REFUSAL is the policy layer's (\c qchem::policy::RefuseRecipeUnderAuto, a `MeshRecipeUnderAuto`
//! row; OOD-SOLID G5 (c): it threw from here, with no row).
std::string RecipeFieldsSetUnderAuto(const MeshParams&);

} //export namespace qchem::qcMesh
