//! \file GPWTolerances.C
//! \ingroup qcGaussian_BS
//! \brief The numerical tolerances of the Gaussian-plane-wave basis, as ONE typed value (D-ENV step 5).
//!
//! These were environment variables read inside the evaluator (a different process-wide static each).  They are tier-2
//! numerical-method policy: sensible defaults, almost never touched, but a CP2K-parity run or a convergence study sets them,
//! so they must be reproducible from a run description and not from the environment.  The facade carries one of these in its options
//! and hands it to the evaluator at construction.  The environment is NOT a way to set them (D-ENV step 6a): the input deck is
//! (`solid.tolerances.*`, or `--set`); the old GPW_* variables are retired, ignored and reported (qchem::WarnRetiredEnvironment).
export module qchem.BasisSet.Gaussian.Lattice.GPWTolerances;
import std.compat;

export namespace qchem::BasisSet::Gaussian
{

//! \brief The V_loc long routing tolerance a run WITHOUT an accuracy target uses (\c GPWTolerances::vlocEps 0): e^{-11.5}-class tails,
//! measured sub-mHa against CP2K -- the value every run used before it was derived from the target.
inline constexpr double kVlocEpsNoTarget = 1.0e-5;

//! \brief The two magnitude screens (\c GPWTolerances::screenEps, \c densityEps) of a run with NO accuracy target: the value every run used
//! before they were derived from the target (lane S 2026-12-26).
inline constexpr double kScreenEpsNoTarget = 1.0e-10;

//! \brief EMPIRICAL: the C of the top completion rung's gate (expert `solid.accuracyCalibration.rungGateC`): the ladder appends a rung
//! when the reference grid sits below relCutoffSafety x C x alpha_max.  Measured when C = 8 was the production cutoffFactor, and
//! deliberately decoupled from cutoffFactor when that fell to 2 (BuildLevels in Imp/GPW_Evaluator.C).
inline constexpr double kRungGateC = 8.0;

//! \brief RIGOROUS: a Gaussian pair product's SPECTRAL REACH at \a eps -- the cutoff a level needs so that the pair's dropped spectral tail
//! is at most \a eps of its own spectral peak.  It is the pair->level ROUTING bound (lane A 2026-11-24 for l = 0; the l > 0 prefactor lane H
//! 2026-12-22) and ONE of the per-pair quantities the collocation seam names (GridOwnershipDesign "S4 PLAN", V-LOCAL-COLLOCATION-SEAM:
//! centre, spatial reach, spectral reach): every routing reader goes through it, none re-derives the formula.
//!
//! The product of two primitive Cartesian Gaussians of exponents \f$\alpha_a,\alpha_b\f$ and degrees \f$l_a,l_b\f$ is, about the product
//! centre \f$P\f$, a polynomial of degree at most \f$L=l_a+l_b\f$ in \f$\mathbf r-P\f$ times \f$e^{-p|\mathbf r-P|^2}\f$, \f$p=\alpha_a+\alpha_b\f$.
//! Its Fourier transform is a polynomial of degree at most \f$L\f$ in \f$\mathbf G\f$ times \f$e^{-G^2/4p}\f$: a degree-\f$n\f$ monomial transforms
//! into an \f$n\f$-th derivative of the Gaussian, a Hermite polynomial in \f$G/2\sqrt p\f$, whose large-\f$G\f$ envelope is
//! \f$t^{n/2}e^{-t}\f$, \f$t=G^2/4p\f$.  That envelope peaks at \f$t=n/2\f$; relative to its own peak it is
//! \f[ R_n(t)=\Big(\frac{2t}{n}\Big)^{n/2}e^{\,n/2-t},\qquad t\ge n/2 \f]
//! and \f$\partial_n\ln R_n=\tfrac12\ln(2t/n)\ge0\f$ there, so the TOP degree \f$L\f$ bounds every lower one.  A level of cutoff \f$E\f$ keeps
//! \f$G^2\le2E\f$, i.e. \f$t\le E/2p\f$, so the reach is \f$E=2p\,t_L(\varepsilon)\f$ with \f$t_L\ge L/2\f$ the root of
//! \f[ t-\tfrac L2\ln\frac{2t}{L}-\tfrac L2=\ln(1/\varepsilon) \f]
//! (\f$L=0\f$: \f$t_0=\ln(1/\varepsilon)\f$, the s-pair bound \f$E\ge2p\ln(1/\varepsilon)\f$).  The prefactor is NOT \f$O(\ln L)\f$, as the l = 0 rule
//! assumed: at \f$\varepsilon=2.7\times10^{-5}\f$, \f$t_L/t_0\f$ = 1.35, 1.60, 1.81 for \f$L\f$ = 2, 4, 6 -- an f x diffuse-d pair under the
//! l = 0 bound kept a 1e-2 relative tail on Li bcc TZV2P + d0.0725 + f0.127, and the fitted Hartree left its rigorous range by 30 Ha along
//! a retained weak direction (OpenWork §3A, the routing row).
//!
//! ABSOLUTE in \a p: no reference grid and no \f$\alpha_{\max}\f$ enter, so a coarse reference (a seed stage, a small cutoffFactor) cannot make
//! the rule lean.  (The relative rule it replaced, \f$s\,e^{ref}_{cut}p/2\alpha_{\max}\f$, read \f$e^{-2}\f$..\f$e^{-4}\f$ tails at a typical
//! reference and \f$e^{-1/4}\f$ on NaF's Ecut-40 seed stage: -98 mHa there once the field floor stopped hiding it.)  No calibration is folded
//! in: the EMPIRICAL part is the eps it is evaluated at (\c GridAccuracy::PairRoutingEps, eps / eta(alpha_max)).  A pair whose reach exceeds
//! the finest level sits on the finest level: its tail is then the ladder's completeness, which the charge calibration and the grid audit
//! own, not the routing.  THROWS for p <= 0 or eps outside (0,1).  The whole story from eps and l to a cutoff: \ref grid_cutoff_from_epsilon.
double SpectralReach(double p, int L, double eps);

//! \brief The core exponent \f$\beta\f$ (bohr^-2) of the FIELD a gathered pair integrand \f$\chi_i V \chi_j\f$ carries, which the routing's
//! field floor (\c RoutingFieldFloor) resolves: \a relFieldSharp when >= 0 (the caller's explicit beta; 0 = a smooth field, no floor -- the
//! HartreeOnly raster), else \a fieldSharp x \a alphaMax (V_xc ~ rho^{1/3} riding the raster carries the core sharpness, HartreeXC).
double RoutingFieldBeta(double relFieldSharp, double fieldSharp, double alphaMax);
//! \brief THE ROUTING'S FIELD FLOOR (Ha): the cutoff below which no pair is seated when its integrand carries a field of core exponent
//! \a beta, \f$s\,e^{ref}_{cut}\,\beta/(2\alpha_{\max})\f$ -- the relative rule's resolution of that field, \a relCutoffSafety s the
//! EMPIRICAL stiffness (\c kRelCutoffSafety), \a ecutRef the reference level.  MAX, not add, with the pair's own \c SpectralReach: a diffuse
//! pair times a sharp field is as sharp as the field alone.  0 when \a beta is 0.  The ONE formula the router (the MnD evaluator's level
//! rule), the ladder's prediction and the near-null routing policy read, so the policy routes a pair where the router will (lane H
//! 2026-12-23: the policy's model omitted it).
double RoutingFieldFloor(double ecutRef, double beta, double alphaMax, double relCutoffSafety);

//! \brief RIGOROUS: the cutoff a UNIFORM lattice mesh needs to integrate a periodic Gaussian pair product of exponent \a p and degree \a L to
//! \a eps by the plain mesh sum (the KB quadrature of a projector with no closed-Gaussian form, \c GPW_Evaluator::PPMeshParams; GridOwnershipDesign
//! S4c step 3, controller ruling D2 (c) 2026-12-24: it replaced \c qcMesh::RequiredUniformCutoff's \f$C\alpha_{\max}+\alpha_\beta\f$ there, which
//! carries no eps).
//!
//! \c qcMesh::UniformDivisions gives every lattice vector \f$n=\lceil 2a\sqrt{2E}/\pi\rceil\f$ divisions, \f$a\f$ the LONGEST cell edge.  On a
//! periodic integrand the mesh sum is exact up to ALIAS terms, the integrand's Fourier coefficients at \f$n\mathbf g\f$, \f$\mathbf g\neq0\f$ a
//! reciprocal vector.  Some component \f$k_i=\mathbf g\cdot\mathbf a_i/2\pi\f$ is a nonzero integer, so \f$|\mathbf g|\,a\ge|\mathbf g\cdot\mathbf a_i|
//! \ge2\pi\f$ and
//! \f[ |n\mathbf g|\;\ge\;\frac{2a\sqrt{2E}}{\pi}\cdot\frac{2\pi}{a}\;=\;4\sqrt{2E}, \f]
//! for a skew cell too.  The pair's transform is a degree-\f$\le L\f$ polynomial times \f$e^{-G^2/4p}\f$ (\c SpectralReach), so at the first alias
//! \f$t=G^2/4p\ge8E/p\f$.  The alias is at most \a eps of the pair's own spectral peak when \f$8E/p\ge t_L(\varepsilon)\f$, \c SpectralReach's
//! root, i.e.
//! \f[ E\;=\;\frac{p\,t_L(\varepsilon)}{8}\;=\;\frac{\mathrm{SpectralReach}(p,L,\varepsilon)}{16} \f]
//! (\f$L=0\f$: \f$E=(p/8)\ln(1/\varepsilon)\f$).  The 1/16 is derived, not fitted.  Like \c SpectralReach the bound is RELATIVE PER PAIR and per
//! alias term (the first shell's multiplicity and the polynomial's coefficients are not in it).  MEASURED (GPW_UT, the analytic KB against this
//! mesh, relative Frobenius): see \c GPW_Evaluator::PPMeshParams.  THROWS as \c SpectralReach does.  The two cutoffs side by side:
//! \ref grid_cutoff_from_epsilon.
double UniformMeshPairCutoff(double p, int L, double eps);

//! \brief CALIBRATION: the routing tolerance \c SpectralReach is evaluated at (\c GPWTolerances::pairRoutingEps, deck
//! `solid.tolerances.pairRoutingEps`).  The bound is per pair and relative; the cell energy sums many pairs whose truncations may add or
//! cancel, so the eps that DELIVERS a given energy accuracy is measured, not derived (like \c GridAccuracy::vlocRoutingEta).
//! MEASURED 2026-11-24 (lane A, ~/Code/qchem6-runs/TiO2/lanea_routing, `GPW_TiO2.k222_CP2KsCellIsStationary_Long`, every level but the
//! routing held): E at ln(1/eps) = 9.21 / 16.12 / 23.03 / 32.24 is -71.33796766 / -71.33795527 / -71.33795527 / -71.33795527 -- 12 uHa
//! at eps 1e-4, converged to < 1e-8 Ha at 1e-7; NaF q9 k222 at 1e-7 reads the all-on-the-reference energy to 3 nHa.  1e-7 is CP2K's
//! REL_CUTOFF 60 Ry class (32 p against its 30 p).  Since 2026-12-12 it is the value a run WITHOUT an accuracy target uses (accuracy 0,
//! \c GPWTolerances::pairRoutingEps 0); a run with one derives its own (\c GridAccuracy::PairRoutingEps).
inline constexpr double kPairRoutingEps = 1.0e-7;

//! \brief EMPIRICAL: one routing calibration law eta(alpha_max) = coefficient x alpha_max^exponent, eta = delivered / bound (see
//! \c GridAccuracy::PairRoutingEta for what each law carries).
struct PairRoutingEtaLaw
{
    double coefficient=0.0;
    double exponent   =0.0;
    double At(double alphaMax) const {return coefficient*std::pow(alphaMax, exponent);}
    bool operator==(const PairRoutingEtaLaw&) const = default;
};
//! \brief CALIBRATION: the pair routing's eta = delivered / bound against the sharpest orbital exponent alpha_max (bohr^-2), for a client
//! that consumes the ENERGY (eta per atom: max|dE| / (eps_route N_atoms)) and one that consumes MATRIX ELEMENTS (max|dH_ij| / eps_route).
//! MEASURED 2026-12-11/12 (lane A's eps_route campaign, rounds 1 and 2; user ruling 2026-12-12 "Yes, have lane A code the alpha_max rule"):
//! at a FIXED converged D, eps_route 1e-3 .. 1e-9 against every pair on the finest level (pairRoutingEps 1e-300), 13 cases (Si, Si16, Li,
//! Al, H2O and O2 boxes, NaF, LiF, TiO2, MnO k222, NiO, MnO2 r015 and dD).  alpha_max is the best predictor (r 0.84 / 0.83; ionicity
//! r 0.66-0.72, the gap none, shell pairs per atom not intensive); Si16 against Si confirms the per-atom normalisation (0.038 both).  Least
//! squares: eta_E/atom ~ alpha_max^0.83 (rms 0.29 dex), eta_H ~ alpha_max^1.06 (rms 0.38 dex).  The law is the ENVELOPE: the fit's exponent,
//! its coefficient the max over the 13 cases (0.0710 at LiF, 0.4419 at MnO2 dD) rounded UP so every measured case is bounded.
//! Plots, data and script: doc/diagrams/pair_routing_eta_round{1,2}.png, pair_routing_eta.py.
//! MEASURED UNDER THE s-PAIR BOUND (2p ln(1/eps) for every L): since 2026-12-22 \c SpectralReach seats an l > 0 pair at least as fine at
//! the same eps, so the delivered error can only fall and this envelope stays an upper bound (conservative, never lean).  Not re-measured.
inline constexpr PairRoutingEtaLaw kPairRoutingEtaEnergy{.coefficient=0.072, .exponent=0.83};
inline constexpr PairRoutingEtaLaw kPairRoutingEtaMatrix{.coefficient=0.45,  .exponent=1.06};

//! \brief EMPIRICAL: the STIFFNESS of the relative pair->level rule (expert `solid.accuracyCalibration.relCutoffSafety`; CP2K's REL_CUTOFF
//! safety).  The RIGOROUS part is the rule's form: a pair of product exponent \f$p\f$ is resolved on a level whose cutoff reaches its own
//! share of the reference, \f$e_{cut}\ge s\,e_{cut}^{ref}\,p/(2\alpha_{\max})\f$ (the sharpest pair sits on the reference).  The factor
//! \f$s\f$ is the measurement: the charge-calibrated fine ratio (ecut/p ~ 5 for the auto floor) leaves ~e^{-ecut/2p} = e^{-2.5} spectral
//! tails on a pair at its own cutoff -- fine for the charge (~1e-5 loss) but a few-mHa ENERGY term once V_H / V_xc couple to it: Si SR
//! Gamma sat ~5 mHa below CP2K at s = 1.  s = 2 moves only the MID pairs one level up (the diffuse tail stays coarse) and squares the tail
//! to ~e^{-5}.  CP2K's REL_CUTOFF default (30 Ry) is a ~3x stiffer ratio than the auto floor, so 2 is still on the lean side.
//! One number for the ladder's completion rung (at \f$s\,e_{cut}^{ref}\f$) and the HartreeXC field floor; moved off the basis to the
//! ladder's tolerances by V-BS-RASTER step 2 (2026-11-07).  Since 2026-11-24 it no longer routes the PAIRS: \c SpectralReach does
//! (absolute in p), and this stiffness only scales the field floor \f$s\,e^{ref}_{cut}\beta/2\alpha_{\max}\f$ that seats every pair on
//! the reference or finer when V_xc rides the raster.
inline constexpr double kRelCutoffSafety = 2.0;

//! \brief WHICH collocation kernel the MnD evaluator runs: two exact routes to one sum, so this is NOT a run input (D-ENV 6c: an
//! accuracy-of-route A/B is not in the deck).  The defaults are production, PRIVATE to the MnD evaluator (D-MUTABLE-STATICS-RUNPOLICY E-b:
//! no public setter on the basis); a unit test sets the reference route on its OWN basis through its friend (\c CollocationRouteTests,
//! src/forward.H) to compare the two.  It was three process-wide static overrides on the evaluator until
//! D-MUTABLE-STATICS (2026-11-23): a test that forgot to reset one changed every later test in the process.
struct CollocationRoute
{
    //! The separable-contraction cube kernel (default, since 2026-08-27); false = the reference box walk \c ForLMultipletPairBox.
    bool contractCube  = true;
    //! The exp recurrence in the cube's Mathieu tables (default); false = a direct exp per entry (ulp-level apart).
    bool expRecurrence = true;
    bool operator==(const CollocationRoute&) const = default;
};

//! \brief HOW the uniform XC raster sees the completion rung's pairs (user ruling 2026-11-26: "I think B and C can each be valid in
//! certain circumstances ... Auto, with B as the fallback"; lane A).  The XC feed is \f$\rho[D]\f$ AT L0's POINTS, exactly: the rung is
//! finer than L0 (or a different raster), and band-truncating it down to L0 was the O2-box 9e-4 Ha XC error.  Two exact realizations,
//! both rho[D] at L0's points to the collocation floor, which differ only in COST (\c XCRungCost, the policy layer's \c Auto):
//!  - \c PairsOnL0 ("B"): Hartree keeps its rung; the XC feed collocates the rung's pairs a second time, directly onto L0's raster
//!    (a D masked to them, \c LatticeCollocation::DensityPairLevels), and shares Hartree's collocation of every other level.
//!  - \c RungMultiple ("C"): the rung's raster is rounded up to an integer multiple m of L0's, so L0's points are a stride-m subset of it,
//!    and XC subsamples Hartree's OWN collocation: one collocation per iteration, Hartree's rung raster raised.
//! A ladder with no rung ignores it.  The deck states \c Auto, \c PairsOnL0 or \c RungMultiple (`solid.xcRungFeed`); the facade
//! resolves Auto to one of these two before the ladder is built.
//!  - \c None: the run has NO raw XC feed (its XC is a Becke mesh or a delta fit, not the plane-wave fit on the raster), so nothing reads
//!    \f$\rho[D]\f$ at L0's points and the rung's pairs are collocated once, for Hartree only.  The facade sets it (\c XCRungNotOnRaster);
//!    a raw assembly on a ladder WITH a rung then THROWS, since dropping the rung would be the band-truncation error above.  Before
//!    2026-12-07 such a run carried \c PairsOnL0 ("B is no work there"), true while the B collocation sat inside the raw closure; once the
//!    level stage collocated it eagerly (D-COLLOCMEMO-DENSITY-STATE, 1c1a68834) every density paid it unread (LiCoO2 k222: +220 s, +30%).
enum class XCRungFeed { PairsOnL0, RungMultiple, None };
//! The realization's short name (the tolerances' Describe and cache key, the policy rows).
inline const char* ShortName(XCRungFeed f)
{ return f==XCRungFeed::RungMultiple ? "C" : f==XCRungFeed::None ? "none" : "B"; }

//! \brief The GPW evaluator's tolerances.  Every default is today's behaviour; none of them is a convenience knob.
struct GPWTolerances
{
    //! Tolerance of the local-pseudopotential LONG-range G-ball (the harmonic per-pair rule that routes each pair over the multigrid
    //! levels).  0 = DERIVED (2026-11-02): the facade writes \c GridAccuracy::VlocEps() (the rigorous per-pair map corrected by the
    //! measured \c GridAccuracy::vlocRoutingEta, expert) when the run has an accuracy target, and the evaluator falls back to \c kVlocEpsNoTarget without one (stated rasters,
    //! accuracy 0).  A value > 0 given by the deck/caller is STATED: it WINS over the derived one and is honoured as is.
    double vlocEps = 0.0;
    //! REPORT-ONLY, written with a DERIVED \c vlocEps (0 = stated, or the no-target fallback): its two pieces, the rigorous per-pair map
    //! (\c GridAccuracy::RigorousVlocEps) and the measured calibration it was divided by (\c GridAccuracy::vlocRoutingEta).  The banner and
    //! the grids report print rigorous, correction and result; no number depends on them.
    double vlocEpsRigorous = 0.0;
    double vlocRoutingEta  = 0.0;
    bool VlocEpsDerived() const {return vlocRoutingEta>0.0;}
    //! The rung gate's calibration: the facade writes \c GridAccuracy::rungGateC.
    double rungGateC = kRungGateC;
    //! The relative pair->level rule's stiffness: the facade writes \c GridAccuracy::relCutoffSafety; bound on the molecular basis with
    //! the other pair-loop tolerances (its \c PairLevel reads it), so the pair rule and the ladder read ONE value.
    double relCutoffSafety = kRelCutoffSafety;
    //! The pair->level ROUTING tolerance: a pair of product exponent p goes to the coarsest level of cutoff >= \c SpectralReach(p,
    //! pairRoutingEps) (the field floor aside).  Bound on the molecular basis with the other pair-loop tolerances (its \c PairLevel reads
    //! it) and printed by the ladder's pairRule report row.  The same bound floors the static field's (V_long) route, sizes the coarse
    //! levels' rasters (PairCap; the reference level keeps the relative cap, it carries the uniform XC feed) and ends the ladder at the
    //! coarsest level a pair can use (2026-12-11).  0 = DERIVED (2026-12-12), as \c vlocEps: the facade writes
    //! \c GridAccuracy::PairRoutingEps (the rigorous per-pair bound over the measured alpha_max law) when the run has an accuracy target,
    //! and \c PairRoutingEps(t) falls back to \c kPairRoutingEps without one.  A value > 0 is STATED and wins.  Read it through
    //! \c PairRoutingEps(t), never directly.
    double pairRoutingEps = 0.0;
    //! REPORT-ONLY, written with a DERIVED \c pairRoutingEps: the rigorous per-pair bound, the calibration eta it was divided by, and the
    //! alpha_max eta was read at.  No number depends on them.
    double pairRoutingEpsRigorous = 0.0;
    double pairRoutingEta         = 0.0;
    double pairRoutingAlphaMax    = 0.0;
    bool PairRoutingEpsDerived() const {return pairRoutingEta>0.0;}
    //! The ABSOLUTE pair->level rule kappa (Ha per unit pair exponent) of the local-PP sweeps: every pair's spectral tail is
    //! bounded by e^{-kappa/2} independent of the field's sharpness.  30 Ha (e^{-15}) is CP2K's REL_CUTOFF 60 Ry; 60 is the
    //! self-convergence check.
    double localPPRelCutoff = 30.0;
    //! The HartreeOnly raster routing floor, as a FRACTION of alpha_max (only used with \c RasterFields::HartreeOnly); 0 = none, pure
    //! pair routing.  It was 1/3 after NaF SR2 Becke DIVERGED at 0 (+904 Ha, 2026-07-31): an under-resolved diffuse pair folded high G
    //! into rho-tilde's low G.  EXPLAINED 2026-11-24 (lane A): that was the RELATIVE pair rule's lean tail (e^{-2} at the then s ~ 1),
    //! which the floor hid by seating every pair on the reference; with the absolute \c SpectralReach the floor protects nothing --
    //! NaF q9 k222 at 0 reads the floored energy to 3 nHa; TiO2 is eps-converged (kPairRoutingEps); Na / Li / MnO / Si read
    //! their eps 1e-12 and all-pairs-on-the-finest-level energies to <= 5 nHa (~/Code/qchem6-runs/anchors/lane-a-pin10).  The Hartree field
    //! is smooth (V_H(G) ~ rho(G)/G^2), so the pair's own bandwidth is the whole requirement.
    double relFieldSharp = 0.0;
    //! EXPLICIT multigrid cutoff list (Ha, descending) replacing the factor-ladder AND the top completion rung: level 0 stays
    //! the reference grid, these follow.  For matching CP2K's `CUTOFF/3^i` ladder, which the factor-4 default cannot
    //! reproduce.  Empty = the automatic ladder.   Deck: `"mgridEcuts":[53.33,17.78,5.926]`.
    std::vector<double> mgridEcuts = {};
    //! Magnitude screen of the ANALYTIC 1E lattice sums (S, <p^2>, V_local) and of the collocation boxes' reach: a pair whose
    //! Gaussian product is below this is dropped (CP2K's EPS_PGF_ORB analogue).  Drops only sub-eps terms, so S stays PSD.  Bound on the molecular basis by its builder (\c ToleranceBinding, D-ENV-TOL option A).
    //! 0 = not stated: DERIVED by the facade when the run has an accuracy target (\c GridAccuracy::MatrixScreenEps, tightened by the
    //! overlap check), else \c kScreenEpsNoTarget.  Read it through \c ScreenEps, never raw.
    double screenEps = 0.0;
    //! KS-field core exponent as a FRACTION of alpha_max (the raster sharpness; pin by rho_lost/N, not wall-clock).
    double fieldSharp = 2.0/3.0;
    //! Forces the ABSOLUTE pair->level rule at this kappa (Ha) when > 0 (CP2K REL_CUTOFF matching); 0 = the evaluator's own
    //! rule.
    double relCutoff = 0.0;
    //! The COLLOCATION tolerance floor: sizes the (LMultiplet pair, offset) task list and is the lowest any screener may answer.
    //! DECOUPLED from \c screenEps -- a collocated density and an analytic lattice sum are not converged by one tolerance.
    //! 0 = not stated: DERIVED by the facade when the run has an accuracy target (\c GridAccuracy::MatrixScreenEps), else
    //! \c kScreenEpsNoTarget.  Read it through \c DensityEps, never raw.
    double densityEps = 0.0;
    //! REPORT-ONLY, written with a DERIVED \c screenEps / \c densityEps: the matrix-element target and the EMPIRICAL calibration it was
    //! divided by (\c GridCalibration::screenEta); and, for \c screenEps, the overlap check: the limit
    //! (\c GridAccuracy::OverlapDropLimit) and the RIGOROUS bound at the value used (\c DroppedSeries::norm).  No number depends on them.
    double screenTarget     = 0.0;
    double screenEta        = 0.0;
    double overlapDropLimit = 0.0;
    double overlapDropBound = 0.0;
    bool ScreensDerived() const {return screenEta>0.0;}
    //! \brief THE IMAGE-TAIL SCREEN (lane S 2026-12-14; user 2026-12-13: "I agree that image cutoff should be derived from ε. Again this
    //! keeps things 'balanced'").  The bound on what the images a lattice sum of ONE function drops can add up to, at every point and
    //! every k (\c PG_Cart_MnD::ImageTailBound: all phases equal, the Gamma case, is the worst), in the function's own units
    //! (bohr^-3/2, normalised Cartesian Gaussians; a spherical view's functions are fixed combinations of those, so theirs is tau times
    //! the transform's column 1-norm).  It sets each function's image reach in the XC orbital tables -- dense and images
    //! alike, their gradients and pullbacks -- so it sets the image record's size.  0 = the old POINTWISE floor (each image kept where
    //! its own bound exceeds 1e-10), every run without an accuracy target.  DERIVED by the facade (\c GridAccuracy::ImageTailEps) when
    //! the run has a target; a value > 0 STATED by the deck wins.  Bound on the molecular basis with the cell by its builder
    //! (\c ToleranceBinding::BindImageScreen).
    double imageTailEps = 0.0;
    //! REPORT-ONLY, written with a DERIVED \c imageTailEps: its rigorous piece (\c GridAccuracy::RigorousImageTailEps) and the calibration
    //! it was divided by (\c GridAccuracy::ImageTailEta: η_tail,E or η_tail,H, by the client).  No number depends on them.
    double imageTailEpsRigorous = 0.0;
    double imageTailEta         = 0.0;
    bool ImageTailEpsDerived() const {return imageTailEta>0.0;}
    //! \brief CP2K's COLLOCATION TASK LIST (lane S 2026-12-08; policy.prefactorTaskList OFF, which \c cp2kCompat implies): the GPW collocation and
    //! the KS gather build their (pair, image, primitive pair) cubes as CP2K's \c task_list_methods.F does, so a cube count and a box-point
    //! count can be set beside CP2K's \c grid_collocate_task_list:
    //!   - an image of an atom pair is kept when \f$d_{AB}\le\f$ the two KIND radii (\c qs_neighbor_lists.F \c pair_radius_setup);
    //!   - a primitive pair is kept when \f$r_a+r_b\ge d_{AB}\f$, each r the primitive's radius at \c epsPgfOrb over its set's contractions
    //!     and l (\c qs_interactions.F \c init_interaction_radii_orb_basis: \c exp_radius of \f$g\,r^l e^{-\zeta r^2}\f$, g CP2K's normalised
    //!     contraction coefficient);
    //!   - its cube's radius is \c exp_radius_very_extended at \c epsRhoRspace with the product prefactor and the set pair's l bounds, NO
    //!     density weight (\c compute_pgf_properties: cutoff 1), and the D-aware screener is not consulted.
    //! Defaults = CP2K's (EPS_PGF_ORB = sqrt(EPS_DEFAULT), EPS_RHO = EPS_DEFAULT at EPS_DEFAULT 1e-10).  \c on = false is qchem's list.
    struct CP2KTaskList
    {
        bool   on           = false;
        double epsPgfOrb    = 1.0e-5;
        double epsRhoRspace = 1.0e-10;
        bool operator==(const CP2KTaskList&) const = default;
    };
    CP2KTaskList cp2kTaskList = {};
    //! \brief Every ladder level's \f$\{G\}\f$ is its raster's WHOLE CUBE (\c PlaneWave::CubeRaster), not its cutoff sphere: CP2K's grids
    //! carry no spherical cutoff, so \c policy.cp2kCompat sets it (lane S 2026-12-10, user: "When CP2K-compat==true then we have to be
    //! compatible").  The sphere drops what a sharp pair puts in the cube's corners: on NaF VALENCE-LOWQ-SR at 800 Ry (L0 400 Ha, the F
    //! alpha 40 pair) the run sat 158 uHa below CP2K's converged energy, and 4 uHa once the sphere held the density (1600 Ry).
    bool levelCube = false;
    //! \brief The RASTER demands (doc/GridEpsilonPlan.md §1 rows 1-2, C2 step 3), each an alias exponent x = G_N^2/p: every level's
    //! raster reaches G_N^2 >= x p_cap, p_cap = the tightest effective pair exponent the pair->level rule can route to that level, so
    //! the routing and the raster are ONE condition (a pair the rule sends to a level is sampled at x or better).  0 = the ball's own
    //! raster (2m+1: CP2K's arrangement).  They are DERIVED from the accuracy target by the facade
    //! (\c GridAccuracy: rigorous, stated calibration, or the run's own pilot audit) -- set one here only to state a raster.
    double rasterX     = 0.0;   //!< the density ladder (collocation + integrate-back: Hartree, and the uniform XC's input)
    double vlocRasterX = 0.0;   //!< V_loc long's own ladder (its static integrate-back; the term forces see first, M2c verdict 3)
    double xcRasterX   = 0.0;   //!< the reference level L0 again, for the UNIFORM XC raster (v_xc[rho] sampled there; MEASURED, no bound)
    //! How the uniform XC feed sees the completion rung (\c XCRungFeed; resolved by the facade, which owns the Auto policy).
    XCRungFeed xcRungFeed = XCRungFeed::PairsOnL0;

    //! One line naming every value that differs from the default (empty when none) -- what a run banner prints.
    std::string Describe() const;
    //! The EXACT form of every field (\c KeyString), for a cache key: equal iff \c operator== (2026-11-12).  NOT \c Describe, which prints
    //! 6 significant digits for a person, so two derived vlocEps agreeing there would share every cached GPW tensor.
    std::string KeyFragment() const;
    bool operator==(const GPWTolerances&) const = default;
    //! \brief THE BLOCK'S PART (GridOwnershipDesign S4c step 4, the tol= split): these tolerances with every RASTER field at its default.
    //! The raster fields are read only where a ladder is built or a fit's levels are routed (the ladder's own record, \c RasterLadderInputs::tol):
    //! \c vlocEps and its report pieces, \c rungGateC, \c relFieldSharp, \c mgridEcuts, \c levelCube, \c rasterX / \c vlocRasterX /
    //! \c xcRasterX, \c xcRungFeed.  What stays is what a GPW block reads itself or what its molecular basis was bound with (the pair-loop
    //! tolerances: \c screenEps, \c fieldSharp, \c relCutoff, \c relCutoffSafety, \c pairRoutingEps and its report pieces, \c densityEps,
    //! the image-tail screen, \c cp2kTaskList, \c localPPRelCutoff of the short sweep).  CLIENT: the block, which holds and keys by this
    //! part, so one block serves every raster recipe at the same pair-loop tolerances, and the checks that a fit's ladder agrees with it.
    GPWTolerances PairLoopPart() const;
};

//! The pair->level routing tolerance a run USES: the stated or derived \c GPWTolerances::pairRoutingEps, else (accuracy 0, nothing
//! stated) the calibration \c kPairRoutingEps.  Every reader goes through here.
inline double PairRoutingEps(const GPWTolerances& t) {return t.pairRoutingEps>0.0 ? t.pairRoutingEps : kPairRoutingEps;}

//! The analytic lattice-sum screen and the collocation floor a run USES: the stated or derived value, else (nothing stated, no accuracy
//! target) \c kScreenEpsNoTarget.  Every reader goes through these two.
inline double ScreenEps (const GPWTolerances& t) {return t.screenEps >0.0 ? t.screenEps  : kScreenEpsNoTarget;}
inline double DensityEps(const GPWTolerances& t) {return t.densityEps>0.0 ? t.densityEps : kScreenEpsNoTarget;}

//! \brief The alias exponent x = G_N^2/p each raster DELIVERS at the tightest pair it serves (C2 step 3) -- what the facade's pilot
//! audit consumes to fit a term's measured tail at the run's TRUE raster (the demand is a floor; the ball and the 5-smooth menu can
//! exceed it).  0 = that raster is not built (V_long before its sweep, or a model with no closed Gaussian long part).
struct RasterExponents
{
    double density  = 0.0;   //!< the finest density level at p = 2 alpha_max (Hartree's binding pair)
    double vlocLong = 0.0;   //!< V_loc long's finest level at p = 2 alpha_max
    double xcL0     = 0.0;   //!< the reference level L0 at the tightest pair routed to it (the uniform XC samples v_xc[rho] there)
};

//! \brief One raster's GRID-AUDIT verdict (the `grids.audit*` row's status and alias): what the facade's fixed-D grid audit records for
//! each side and bounds a raster term's delivered error at (the coarse side's alias).  Asked of the raster's owner
//! (\c GpwRasterLadder::DeliveredRasterVerdicts), never read back out of the run report (V-REPORT-WRITEONLY).
struct RasterVerdict
{
    std::string audit;          //!< the row's key: "auditDensity" | "auditVlocLong"
    std::string status;         //!< "OK" | "UNDER" (the ball tail above the tolerance it was built to)
    double      alias = 0.0;    //!< e^{-x}, x = G_N^2/p at the tightest pair the raster serves
};

//! \brief RIGOROUS (doc/GridEpsilonPlan.md §1, ruled 2026-10-31: "the rigorous math aspect well isolated from the heuristic part"):
//! one term class's raster ALIAS-TAIL model, err(x) <= S x^n e^{-x} at x = G_N^2/p, fitted ONCE against the closed-form oracles
//! (`GPW.RasterAliasCalibration`, M2b: an s+p+d pair's Hermite prefactor makes n = 3) and gated by them.  Pure math, no fudge inside:
//! at eta = 1 it guarantees the single-pair worst case.  Valid for x >= 4 (below it the image is not a small tail).
struct AliasTail
{
    double S;   //!< the term's scale (Ha for a matrix-element bound; relative for the density)
    double n;   //!< the Hermite prefactor's power
    //! The bound at a raster's x.
    double Bound(double x) const;
    //! \brief The x a raster must reach for the bound to meet \a eps: the root L > n of S L^n e^{-L} = eps (the DECREASING branch --
    //! the bare ln(S/eps) under-sizes by ~7 units of x at 1e-5).  THROWS for eps >= the bound's maximum (no raster needed).
    double Exponent(double eps) const;
};
//! The tail's power: an s+p+d pair's Hermite prefactor (M2b).  The SHAPE, shared by the fitted tails and by a tail measured on a run.
inline constexpr double kAliasTailPower=3.0;
//! M2b's fitted tails (n = 3 is the gate; GPW_UT `RasterAliasCalibration` asserts err <= S x^3 e^{-x} with S 2.5 / 0.4).
inline constexpr AliasTail kVlocLongTail{2.35, kAliasTailPower};   //!< V_loc long <chi|V|chi> (Ha)
inline constexpr AliasTail kDensityTail {0.35, kAliasTailPower};   //!< rho~ at low G (relative): Hartree's and the raster XC's input

//! \brief HEURISTIC (the same ruling): how far the DELIVERED error undershoots the rigorous bound, ONE factor per term class,
//! measured by `gridAudit` (doc/GridEpsilonPlan.md §5 M2c): eta = delivered / bound <= 1, so a term meets eps when eta*Bound(x) <= eps,
//! i.e. the sizing uses L(eps/eta) -- LOOSER than rigorous, never tighter.  1 = rigorous mode (geometry/force
//! validation asks for it).  M2c found eta NOT flat across materials (V_long 1e-4 ... 0.15, Hartree 5e-6 ... 1e-2), so it is to be
//! SELF-CALIBRATED per run by a pilot audit, never a shipped per-class table (\c GridAccuracy::eta empty, the default).
//! For FORCES eta is judged on max|dH_ij|, never on energies (dE cancels inside Tr D dH: MnO V_long 0.26 Ha vs dE 5 uHa).
struct AccuracyCalibration
{
    double vlocLong = 1.0;   //!< eta of the V_loc long term
    double density  = 1.0;   //!< eta of the density-raster terms (Hartree; NOT the XC raster -- see GridAccuracy)
    bool operator==(const AccuracyCalibration&) const = default;
};

//! \brief The error MEASURE a client-split calibration is judged on: the energy (eps per atom) or the matrix elements (eps per element,
//! max|dH_ij|).  The policy layer maps the run's \c ClientConsumes onto it; the library needs only which measure, not who the client is
//! (module review of qcCommon step 3, 2026-12-22: qchem.Accuracy moved up to the policy layer).
enum class ErrorMeasure { Energy, MatrixElements };

//! \brief Which of the two MEASURED η_tail,H curves a cell reads (user ruling 2026-12-15 on doc/Records/ImageTailEtaStudy.md §9.7: "I am
//! thinking for now we should treat molecules in big boxes separately").  The bound's slack is the cell circumradius delta (\c
//! PG_Cart_MnD::ImageTailBound); in a FILLED cell atoms sit all through it, in a VACUUM cell most of it is empty space, and the two delivered
//! different η at the same delta sqrt(alpha_min) (§9.7: O2, F2, N2 in a 16-bohr box sat +0.2..+0.5 dex above the crystals' law).  Chosen by the
//! setup's policy (\c ImageTailRegimeOf, a void measure of the structure), never by a library.
enum class ImageTailRegime { FilledCell, VacuumCell };

//! What the image-tail calibrations are formulas in, read off the run by the setup: the basis's most diffuse exponent, the bound's slack
//! (the circumradius of the centred cell, the delta \c Orbital_IBS::BindImageScreen binds), the k sampling, and the regime.
struct ImageTailInputs
{
    double          alphaMin  =0.0;   //!< bohr^-2; 0 = not read (only a stated calibration may then be asked)
    double          cellRadius=0.0;   //!< delta, bohr
    bool            gammaOnly =false;
    ImageTailRegime regime    =ImageTailRegime::FilledCell;
    double XDelta() const {return cellRadius*std::sqrt(alphaMin);}   //!< delta in diffuse decay lengths, the η_tail,H regressor
};

//! \brief THE GPW RASTER CALIBRATIONS (`solid.accuracyCalibration`, expert): every EMPIRICAL factor that turns a rigorous per-term bound into
//! the tolerance a run uses -- the eta of each raster (stated, or none = SELF-CALIBRATED by the run's pilot audit), the V_loc / pair routing
//! and image-tail calibrations, the ladder's rung gate, the sampler.  No accuracy target in here: that is \c GridAccuracy's eps, the RIGOROUS
//! side (CLAUDE.md "keep a rigorous formula and its empirical correction apart": eps is the target, these are the named corrections, and
//! \c GridAccuracy combines the two in one visible place per term).  Default-constructible: the defaults ARE the measured calibrations.
struct GridCalibration
{
    //! The STATED calibration (expert); none = SELF-CALIBRATED by a pilot audit (the default).
    std::optional<AccuracyCalibration> eta;
    //! \brief EMPIRICAL: the V_loc long routing calibration eta = delivered / bound (expert `solid.accuracyCalibration.vlocRouting`); it
    //! carries the term scale and the pair sum the rigorous piece cannot.  The default 10 is NOT itself measured; it decomposes as
    //! (measured max delivered/bound) x (margin), rounded up:
    //!   - measured 2026-12-14 at a fixed D with the V_long raster STATED (13 cases, Li..NiO, two molecules in a box; record
    //!     doc/Records/VLongEtaStudy.md): max 4.46 per matrix element (NaF; eta_H tracks Z_ion of the hardest species) and max 0.93 per
    //!     cell energy (H2O box).  The 2026-11-02 figure (6 per cell, MnO; scan 2 puts MnO at 0.009) was likely the raster confound;
    //!   - times a >= 1.5 x margin (4.46 x 1.5 = 6.7), rounded to 10 (kept by user ruling 2026-12-15).
    //! A re-measurement updates the first factor; the margin is the policy.  The pilot's honest gate (every audited term against the
    //! target) catches a cell where the pair sum is worse.  Without it (fixed vlocEps 1e-5) MnO's V_loc long delivered 6e-5 against a
    //! 4e-5 target, alternating in sign as the ball doubled (the multigrid levels re-place the pairs).  A STATED absolute
    //! \c GPWTolerances::vlocEps (> 0) wins over both pieces.
    double vlocRoutingEta = 10.0;
    //! \brief EMPIRICAL η_tail,E: the image-tail calibration eta = delivered / bound for an ENERGY run, the energy error per atom the screen
    //! delivers per unit of its per-orbital tail tau, a PROVISIONAL FORMULA in the basis's most diffuse exponent alpha_min and the k sampling
    //! (user ruling 2026-12-15 on doc/Records/ImageTailEtaStudy.md §7, relayed by the controller: "The gamma plot for E looks good. The
    //! other 3, H/Gamma and multi k plots still do not look very convincing. Clearly something other than alpha_min is causing all the scatter."):
    //!     η_tail,E(alpha_min, Γ) = etaTailEnergyCoef x alpha_min^(-etaTailEnergyPower) x etaTailEnergyGammaFactor^[Γ only].
    //! HOW FAR TO TRUST IT: the Γ-only branch is the convincing fit; the k-mesh branch is a COVER over scatter alpha_min does not explain
    //! (x1.9 rms about the fit), pending the second factor (OpenWork 3A, the image-tail second-factor row).
    //! WHY Γ (the record's H2): the bound is tight only where every image's phase is equal; ΔE AVERAGES over k, so a k mesh's non-Γ points
    //! cancel part of it (x4.6 across materials, x6.5-110 by design at a fixed D); the per-element max of η_tail,H does not see it.
    //! The constants decompose as (fit) x (largest positive residual) x (margin):
    //!   - measured 2026-12-14/15 (lane S, the same 15-point fixed-D survey as \c etaTailMatrixCoef; ~/Code/qchem6-runs/anchors/lane-s-etatail/
    //!     survey.json): η_E = max over tau of |ΔE_xc|/(tau N_atoms).  Γ only: H2O box 0.41 (alpha_min 0.022), LiCoO2 seed 0.153 (0.033), MnO2
    //!     dD / r015 0.118 / 0.106 (0.100), Si16 0.069 (0.160), O2 box 0.031 (0.391).  k meshes: LiF 0.015 (0.030), Li bcc k444 0.061 (0.030),
    //!     LiCoO2 k222 converged 0.050 (0.033), NiO 0.022 (0.060), MnO 0.015, TiO2 0.035, Al 0.074 (0.100), Si 0.031 (0.160), NaF 0.005 (0.245).
    //!     The fixed-D measure IS the energy client's: SCF-to-SCF pairs on converged NaF k222 and LiCoO2 k222 agree with it to < 1% (record §7);
    //!   - fit log10 η_E = -2.31 - 0.65 log10 alpha_min + 0.66 [Γ only] (R^2 0.70, rms 0.25 dex), times the largest positive residual 10^0.53
    //!     (Al k222): 0.0167 alpha_min^-0.65 x 4.55^[Γ only], the envelope of every point;
    //!   - times a 1.5 x margin: 0.025 alpha_min^-0.65 x 4.55^[Γ only].  Γ only: LiCoO2 1.04, MnO2 0.51, Si16 0.37; k meshes 0.06-0.24.
    //! BOTH REGIMES (\c ImageTailRegime, record §9.7): the molecules in boxes are covered by the same formula (Γ only: H2O 0.41 / 0.32 against
    //! 1.37, F2 0.16 against 0.26 -- the tightest, x1.6 --, O2 triplet 0.031 / unpolarised 0.031 and N2 0.010 against 0.21 / 0.25), so η_tail,E
    //! does not read the regime.
    //! It replaces the PROVISIONAL constant 1/2, set on one-iteration LiCoO2 Γ seed energies (not stationary, record §7).  A STATED
    //! \c etaTailEnergy (> 0, expert `solid.accuracyCalibration.imageTailEnergy`; `imageTail` reads as its alias) replaces the formula; a
    //! STATED \c GPWTolerances::imageTailEps wins over both.
    double etaTailEnergyCoef        = 0.025;
    double etaTailEnergyPower       = 0.65;   //!< see \c etaTailEnergyCoef
    double etaTailEnergyGammaFactor = 4.55;   //!< see \c etaTailEnergyCoef: the Γ-only factor
    //! STATED η_tail,E (expert `solid.accuracyCalibration.imageTailEnergy`): > 0 replaces the formula; 0 (the default) = the formula.
    double etaTailEnergy = 0.0;
    //! η_tail,E at the basis's most diffuse exponent \a alphaMin and sampling \a gammaOnly (the stated constant when there is one).
    //! \pre alphaMin > 0 unless stated.
    double EtaTailEnergy(double alphaMin, bool gammaOnly) const
    {
        if (etaTailEnergy>0.0) return etaTailEnergy;
        if (!(alphaMin>0.0)) throw std::invalid_argument("GridCalibration::EtaTailEnergy: eta_tail,E is a formula in the basis's most diffuse exponent, "
                                                         "and alpha_min was not given (> 0)");
        return etaTailEnergyCoef*std::pow(alphaMin, -etaTailEnergyPower)*(gammaOnly ? etaTailEnergyGammaFactor : 1.0);
    }
    //! \brief EMPIRICAL η_tail,H: the image-tail calibration eta = delivered / bound for a client that consumes MATRIX ELEMENTS (a geometry run,
    //! whose pilot holds max|ΔH_ij| <= eps per element, with no atom count), a FORMULA in x_delta = delta sqrt(alpha_min), the bound's slack
    //! (the cell circumradius delta, \c PG_Cart_MnD::ImageTailBound) in the basis's most diffuse decay lengths, ONE CURVE PER REGIME (user
    //! ruling 2026-12-15 on doc/Records/ImageTailEtaStudy.md §9.7: "The A2 graph does not look as good as the B graph (as also indicated R).
    //! I am not why reducing the spread matters, we have a slop variable to soak up some of that.  I am thinking for now we should treat
    //! molecules in big boxes separately."):
    //!     η_tail,H = coef(regime) x max(x_delta, xMin(regime))^(-power(regime)).
    //! WHY x_delta (record §9.5-9.6, pre-registered arm F6 confirmed 4/4): at a FIXED material, basis and D, the delivered max|ΔH|/tau falls
    //! as the cell grows, x0.47-0.66 per supercell doubling -- nothing physical shrinks, the bound's slack (each image read at |R| - delta)
    //! grows.  So x_delta measures how LOOSE the rigorous bound is; the bound itself stays as proved, and this calibration carries the slack
    //! (tightening the bound per site, option A, was measured in §9.7 and left a x18 material spread with R^2 0.47: not pursued).
    //! WHY xMin: below the smallest measured x_delta the power law would keep growing, i.e. LOOSEN the screen past anything measured; the
    //! curve is held flat there (the tighter side).  Above the largest measured x_delta it keeps falling (tighter): safe.
    //! The constants decompose as (fit) x (largest positive residual) x (margin):
    //!   - measured 2026-12-14/15 (lane S, `gpwprobe routing-audit DECK i:1e-6 i:1e-5 i:1e-4 i:1e-3 --run-eps 0` with the run at imageTailEps
    //!     1e-12, every deck on the Becke XC mesh; ~/Code/qchem6-runs/anchors/lane-s-etatail/{survey2.json,boundA.json,s_*.log,fac2,fac3},
    //!     script fitAB.py): η_H = max over tau of max_ij|ΔH_xc,ij|/tau at a FIXED D, {x_delta: η_H}:
    //!       FILLED, 16 crystal points: Li bcc k444 {0.94: 1.84}, Li trimmed {1.58: 0.47}, LiF {1.93: 0.61}, MnO2 dD {2.05: 0.83}, Al {2.10: 0.49},
    //!       TiO2 {2.13: 0.69}, LiCoO2 k222 {2.39: 0.89}, NiO {3.34: 0.50}, Si {3.55: 0.12}, NaF {3.74: 0.17}, Al 2x2x2 {4.20: 0.27},
    //!       MnO {4.60: 0.21}, Si 2x1x1 {4.81: 0.072}, Si 2x2x1 {5.98: 0.079}, Si16 {7.11: 0.061}, NaF 2x2x2 {7.48: 0.079};
    //!       VACUUM, 6 molecules in boxes: H2O 12 bohr {1.53: 0.76}, H2O 16 {2.04: 0.60}, F2 16 {7.27: 0.23}, N2 16 {7.59: 0.15}, O2 16
    //!       triplet {8.66: 0.24} and unpolarised {8.66: 0.23} (the same: the O2 outlier is the regime, not spin);
    //!   - FILLED: fit 1.905 x_delta^-1.66 (+-0.20, R^2 0.83), times the largest positive residual 10^0.30 (LiCoO2): 3.80 x_delta^-1.66;
    //!     VACUUM: fit 1.025 x_delta^-0.76 (+-0.13, R^2 0.90), times 10^0.08 (O2): 1.25 x_delta^-0.76;
    //!   - times a 1.5 x margin: FILLED 5.7 x_delta^-1.66, x_delta >= 0.94; VACUUM 1.88 x_delta^-0.76, x_delta >= 1.53.  The tightest point
    //!     against them: LiCoO2 1.5 x under (filled), O2 triplet 1.5 x under (vacuum).
    //! It replaces 0.21 alpha_min^-0.76 (record §6), the cover whose scatter x_delta explained.  A STATED \c etaTailMatrix (> 0, expert
    //! `solid.accuracyCalibration.imageTailMatrix`) replaces the formula; a STATED \c GPWTolerances::imageTailEps wins over both.
    double etaTailMatrixCoef         = 5.7;    //!< FILLED: see the brief above
    double etaTailMatrixPower        = 1.66;
    double etaTailMatrixXMin         = 0.94;   //!< the smallest measured x_delta (Li bcc k444)
    double etaTailMatrixVacuumCoef   = 1.88;   //!< VACUUM: see the brief above
    double etaTailMatrixVacuumPower  = 0.76;
    double etaTailMatrixVacuumXMin   = 1.53;   //!< the smallest measured x_delta (H2O, 12-bohr box)
    //! STATED η_tail,H (expert `solid.accuracyCalibration.imageTailMatrix`): > 0 replaces the formula; 0 (the default) = the formula.
    double etaTailMatrix = 0.0;
    //! η_tail,H for the run's \a in (the stated constant when there is one).  \pre alpha_min > 0 and delta > 0 unless stated.
    double EtaTailMatrix(const ImageTailInputs& in) const
    {
        if (etaTailMatrix>0.0) return etaTailMatrix;
        if (!(in.alphaMin>0.0 && in.cellRadius>0.0))
            throw std::invalid_argument("GridCalibration::EtaTailMatrix: eta_tail,H is a formula in delta sqrt(alpha_min), and alpha_min or the "
                                        "cell radius delta was not given (> 0)");
        const bool vac = in.regime==ImageTailRegime::VacuumCell;
        const double x=std::max(in.XDelta(), vac ? etaTailMatrixVacuumXMin : etaTailMatrixXMin);
        return vac ? etaTailMatrixVacuumCoef*std::pow(x, -etaTailMatrixVacuumPower) : etaTailMatrixCoef*std::pow(x, -etaTailMatrixPower);
    }
    //! The calibration for what the run's client consumes: η_tail,E(alpha_min, Γ) for an energy; for MATRIX ELEMENTS the larger of η_tail,H(x_delta,
    //! regime) and η_tail,E, because a geometry run consumes its energy too and must meet both gates (tau = eps / max), so its screen is never
    //! looser than an energy run's -- the user's existing rule (2026-12-14: "I thought η_E < η_H in order to account for the much tougher
    //! max|ΔH_ij| ≤ ε. condition."), enforced here, not a new ruling (controller 2026-12-15).  The setup files it on the ImageTailScreen row
    //! whenever the max picks η_tail,E.
    //! The max binds on η_tail,E only where the x_delta law has fallen under the Γ-only energy cover: a large cell sampled at Γ (Na bcc at
    //! a = 20 bohr, x_delta ~4: 0.37 against 0.54).  η_tail,H's max over blocks does not read the sampling; η_tail,E reads no regime (§9.8).
    double ImageTailEta(ErrorMeasure m, const ImageTailInputs& in) const
    {
        const double etaE=EtaTailEnergy(in.alphaMin, in.gammaOnly);
        return m==ErrorMeasure::MatrixElements ? std::max(EtaTailMatrix(in), etaE) : etaE;
    }
    //! \brief EMPIRICAL: the pair routing's calibration laws (expert `solid.accuracyCalibration.pairRoutingE` / `pairRoutingH`, the
    //! coefficients; the exponents are the fit's): \c kPairRoutingEtaEnergy, \c kPairRoutingEtaMatrix, their measurement record there.
    PairRoutingEtaLaw pairRoutingEtaE = kPairRoutingEtaEnergy;
    PairRoutingEtaLaw pairRoutingEtaH = kPairRoutingEtaMatrix;
    //! eta = delivered / bound for what the client consumes, at the basis's sharpest exponent \a alphaMax (bohr^-2): eta_E for an energy; for
    //! MATRIX ELEMENTS the larger of eta_H and eta_E, because a geometry run consumes its energy too and must meet both gates (the user's rule
    //! for every client-split calibration, 2026-12-14; as \c ImageTailEta).  On the measured laws eta_H is the larger for alpha_max > 4e-4.
    double PairRoutingEta(ErrorMeasure m, double alphaMax) const
    {
        const double etaE=pairRoutingEtaE.At(alphaMax);
        return m==ErrorMeasure::MatrixElements ? std::max(pairRoutingEtaH.At(alphaMax), etaE) : etaE;
    }
    //! \brief EMPIRICAL, NOT a bound: the magnitude screens' calibration, delivered max|dH_ij| per unit of the screen (expert
    //! `solid.accuracyCalibration.screens`).  The two screens drop whatever a pair PREFACTOR \f$e^{-\mu d^2}\f$ puts under them; the prefactor sees
    //! neither the normalisations nor the polynomial, and the scattered density's error reaches H through \f$f_{xc}\f$, which has no bound at low
    //! density, so no bound on dH is claimed.  What was tried (user 2026-12-26: "it looks this is purely heuristic/empirical ... we don't a
    //! rigorous relation between eps and the magnitude cutoff"): the summed magnitude outside the boxes times a field estimate covers V_long but
    //! overstates it by 2 to 10^4, and Li's whole dH exceeds it (x1.3).  The overlap and kinetic series DO have a bound: \c DroppedSeries.
    //!   - measured 2026-12-26 (lane S, `gpwprobe routing-audit DECK d:EPS s:EPS` at a FIXED D, 13 decks, screens 1e-12 .. 1e-4;
    //!     doc/Records/RasterScreenStudy.md): max|dH_ij| / screen, the larger of the two screens, is largest on dense-d beta-MnO2: 3355
    //!     at 1e-10 (3.5e3 at 1e-12).  A flat COVER: the material spread (0.7 dex rms) follows neither the image count, alpha_min, alpha_max,
    //!     the function or atom count, nor the field;
    //!   - times a 1.5 x margin (3355 x 1.5 = 5033), rounded to 5000.
    //! The matrix elements bind: per atom the energy's cover is 790.  A STATED \c GPWTolerances::screenEps / \c densityEps wins over it.
    double screenEta = 5000.0;
    //! \brief A MARGIN, not measured: the share of the run's \c orthoTol the dropped overlap images may reach (expert
    //! `solid.accuracyCalibration.screenOverlapShare`).  \c orthoTol is a hard threshold on S's near-null spectrum (the basis trim, a truncating
    //! ortho); with the RIGOROUS spectral-norm bound of dS (\c DroppedSeries::norm) at half of it, a direction kept at orthoTol still has an
    //! eigenvalue of at least orthoTol/2 in the full sum.  Li bcc is why: at a screen of 1e-8 its near-null spectrum moved past orthoTol 1e-7.
    double screenOverlapShare = 0.5;
    double rungGateC = kRungGateC;   //!< EMPIRICAL: see \c kRungGateC
    double relCutoffSafety = kRelCutoffSafety;   //!< EMPIRICAL: see \c kRelCutoffSafety
    //! \brief EMPIRICAL: the rho-tilde sampler's NUFFT calibration eta = delivered / bound (expert `solid.accuracyCalibration.samplerEta`),
    //! dividing the rigorous alias bound (\c NUFFT::Type2::Bound) in the width choice -- set BEFORE the SCF and never changed inside it
    //! (user ruling 2026-11-04).  The default decomposes, like \c vlocRoutingEta, as (measured max delivered/bound) x (margin):
    //!   - measured 2026-11-04 on REAL runs, the full sweep at eta = 1/30: the samp/τ column jumps each time the falling ||c||_1 lets the
    //!     width drop one step, and at that jump the sizing is exactly met, so delivered/bound = eta x (peak of the column).  Peaks: Si
    //!     Gamma Becke Kerker 4.4, NaF 2.9, MnO 2.2, TiO2 k222 1.4, hence max delivered/bound 4.4/30 = 0.147, rising as the width falls;
    //!   - times a 1.5 x margin: 0.22, rounded up to 1/4.
    //! The synthetic series of UTCommon NUFFT.Type2BoundCoversTheDeliveredError reads only 1/80 .. 1/47: a smooth series cancels more
    //! than an SCF's N4 correction does.  Calibrating on it (1/30, the first cut) left routine runs over target, so re-measure on runs.
    //! Every sized Load is AUDITED against the direct series (the samp/τ column), so a material where this is optimistic shows as a column
    //! over 1 and the run's one tightening of tau (\c SolidCalculation, at the next SCF boundary) -- the calibration can be wrong, the
    //! reported error cannot.  1 = rigorous.
    double samplerEta = 1.0/4.0;
    //! \brief CALIBRATION kappa_R (expert `solid.accuracyCalibration.samplerResidualMargin`): the share of the SCF density gate the
    //! sampled residual pair's error may use.  NOT measured -- a margin: the gate is a hard threshold on a continuous quantity, so the
    //! sampling must stay well below it or it starts deciding when the run stops (the pilot-hand-off row, OpenWork §3, measured how a
    //! 1e-16 perturbation already moves the iteration count where the residual sits within 2x of its gate).  0.1 = an order of
    //! magnitude of headroom.
    double samplerResidualMargin = 0.1;
    bool operator==(const GridCalibration&) const = default;
};

//! \brief The ONE accuracy target eps of a GPW run and its calibrations: the raster demands (\c GPWTolerances::rasterX ...) are DERIVED
//! from it -- by the stated calibration when there is one (eta = 1 is the rigorous mode), else by the run's own PILOT audit (self-calibrated:
//! M2c found eta not flat across materials).  eps is the RIGOROUS side (each \c Rigorous* below is a bound in it), \c cal the EMPIRICAL side,
//! and each derived tolerance (\c VlocEps, \c ImageTailEps, \c PairRoutingEps, \c Calibrated) is the ONE place the two meet; \c Describe
//! prints both and the result.
//! eps is REQUIRED (module review of qcCommon step 3, user 2026-12-22 "Yes, add it"; controller: a library takes eps with NO default, so a
//! forgotten one fails to compile instead of quietly meaning "no target").  "No target" (stated rasters, accuracy 0) is EXPLICIT:
//! \c NoTarget.  The policy layer builds it from the run's \c accuracy (\c SolidSetup's \c GridAccuracyOf).
struct GridAccuracy
{
    //! A run with a target: \a eps > 0 (THROWS otherwise: "no target" is \c NoTarget, never a zero passed here).
    GridAccuracy(double eps, const GridCalibration& calibration);
    //! A run with NO accuracy target (stated rasters): eps 0, which every derived tolerance's consumer checks (it falls back to its
    //! named no-target constant, e.g. \c kVlocEpsNoTarget, or refuses).
    static GridAccuracy NoTarget(const GridCalibration& calibration);
    bool HasTarget() const {return eps>0.0;}

    double          eps;   //!< Ha per atom (an energy run) or per matrix element (a geometry run); 0 = no target (\c NoTarget only)
    GridCalibration cal;   //!< the empirical side

    //! L_rigorous (eta = 1) and L_calibrated = L(eps/eta) (eta = delivered/bound <= 1 loosens) for one tail.  Clamped at x = n (the
    //! tail's maximum) when eps/eta exceeds the bound's maximum: no raster beyond the floor is needed for that term.
    double Rigorous(const AliasTail& t) const {return t.Exponent(eps);}
    double Calibrated(const AliasTail& t, double etaTerm) const;
    //! \brief RIGOROUS: the per-pair RELATIVE bound.  MakeLocalPPLong's harmonic rule (lnE = -ln vlocEps, ball edge 2 p_h lnE) routes each
    //! (pair, offset) to a level whose spectral tail, RELATIVE to that pair's own contribution, is bounded by vlocEps -- no S prefactor,
    //! no x^3 Hermite factor (S_Vlong = 2.35 is the RASTER alias tail's prefactor, a different error).  Turning that into Ha needs two
    //! things the bound does not give: a TERM SCALE (the pair's matrix-element magnitude) and the PAIR COUNT (an element, and a cell
    //! energy, sum many pairs and offsets whose truncation errors may add or cancel).  Neither is provable, so the rigorous map is the
    //! identity: the per-pair relative bound = eps.  \c vlocRoutingEta carries the scale and the pair sum together, MEASURED.
    double RigorousVlocEps() const {return eps;}
    //! The routing tolerance the facade derives: the rigorous per-pair relative bound corrected by the measured calibration -- the ONE
    //! place the two pieces meet.
    double VlocEps() const {return RigorousVlocEps()/cal.vlocRoutingEta;}
    //! \brief RIGOROUS: the image-tail screen's per-function bound (\c GPWTolerances::imageTailEps).  It bounds a POINTWISE error of every
    //! Bloch orbital, every k; turning that into Ha needs what the bound does not see -- the field it is integrated against (v_xc), the
    //! density matrix that weights the pair products, and the point weights -- so, as for \c RigorousVlocEps, the rigorous map is the
    //! identity and the calibrations \c etaTailEnergy / \c etaTailMatrix carry the rest, MEASURED -- one per client measure, as the grid
    //! pilot's target is (user 2026-12-14: "I thought η_E < η_H in order to account for the much tougher max|ΔH_ij| ≤ ε. condition.").
    double RigorousImageTailEps() const {return eps;}
    //! The image-tail bound the facade derives for the measure \a m: the rigorous piece over that client's calibration -- the ONE place they meet.
    double ImageTailEps(ErrorMeasure m, const ImageTailInputs& in) const {return RigorousImageTailEps()/cal.ImageTailEta(m, in);}
    //! \brief RIGOROUS: the pair->level routing's per-pair bound.  \c SpectralReach bounds each pair's dropped spectral tail RELATIVE to the
    //! pair's own spectral peak by eps_route; as for V_loc long, the term scale and the pair count that turn it into Ha are not provable, so the
    //! rigorous map is the identity and the measured eta carries both.  Per atom for an energy client (the target is eps N_atoms), per
    //! element for a matrix-element client.
    double RigorousPairRoutingEps() const {return eps;}
    //! The routing tolerance the facade derives: the rigorous per-pair bound over the measured eta -- the ONE place the two pieces meet.
    double PairRoutingEps(ErrorMeasure m, double alphaMax) const {return RigorousPairRoutingEps()/cal.PairRoutingEta(m, alphaMax);}
    //! \brief The screen the matrix elements allow, one value for \c densityEps and \c screenEps: the target (max|dH_ij| <= eps, for every client,
    //! user 2026-12-26) over the EMPIRICAL \c GridCalibration::screenEta.  Not a bound (see there).
    double MatrixScreenEps() const {return eps/cal.screenEta;}
    //! \brief The limit on the RIGOROUS dropped-overlap bound (\c DroppedSeries::norm) of a run that states \a orthoTol > 0: the named share of it, and
    //! never above eps, as any matrix element.  \c TightenScreenForOverlap meets it.
    double OverlapDropLimit(double orthoTol) const {return std::min(eps, cal.screenOverlapShare*orthoTol);}
    //! \brief \c screenEps before the overlap check.  A run with NO \a orthoTol states no threshold to protect, and its ortho keeps every direction,
    //! so it is never looser than \c kScreenEpsNoTarget.  MEASURED 2026-12-26: LiF on VALENCE_LOWQ_VA is numerically singular (lambda_min -7e-11 at
    //! 1e-10) and refused (policy BasisConditioning); at 2e-9 the dropped images read as lambda_min +3e-8 and the run went on.
    double ScreenBeforeOverlapCheck(double orthoTol) const {return orthoTol>0.0 ? MatrixScreenEps() : std::min(MatrixScreenEps(), kScreenEpsNoTarget);}
    //! \brief The STATED calibration's raster demands written into \a t (rasterX = the density tail's L(eps/eta), vlocRasterX = V_long's,
    //! xcRasterX = rasterX: the XC raster has no bound of its own).  THROWS when there is no stated calibration (that run self-calibrates).
    GPWTolerances Stated(GPWTolerances t) const;
    //! \brief HEURISTIC, the self-calibration's one step: a term that DELIVERED \a delivered at alias exponent \a xRun fixes its own scale
    //! C = delivered / (xRun^3 e^{-xRun}) under the rigorous SHAPE (\c AliasTail n = 3), and demands the x where C x^3 e^{-x} = \a target.
    //! 0 when it already meets the target (no demand beyond the run's raster).  eta = C / S_term is what the report prints.
    static double MeasuredDemand(double delivered, double xRun, double target);
    //! \brief MEASURED, for the uniform XC raster (no bound, no shape: v_xc[rho] is nonlinear, and Si's max|dH_xc| fell only as a POWER
    //! of x -- 1.0e-2 / 6.3e-3 / 1.1e-3 / 4.8e-4 at x 21 / 30 / 37 / 54, where the alias shape predicted e^{-x}): from two of the pilot's
    //! own rounds (x1, d1), (x2, d2), d ~ x^{-k} with k = ln(d1/d2)/ln(x2/x1), demand x2 (d2/target)^{1/k}.  0 when (x2, d2) meets the
    //! target, or when no decrease was measured (no slope: the caller falls back to \c MeasuredDemand).
    static double MeasuredPowerDemand(double x1, double d1, double x2, double d2, double target);
    //! \brief The run banner's accuracy line (after "[label run] accuracy: "): eps, the calibration (stated or self), per term class the
    //! rigorous x, and the raster demands USED.  The XC raster has NO rigorous bound (v_xc[rho] is nonlinear: it aliases even where
    //! rho~ is band-limited -- Si k222 434x over the rho-pair bound, M2c), so it is labelled MEASURED, never rigorous.
    std::string Describe(const GPWTolerances& used) const;
    bool operator==(const GridAccuracy&) const = default;
private:
    GridAccuracy(const GridCalibration& calibration) : eps(0.0), cal(calibration) {}   //!< \c NoTarget's
};

//! \brief RIGOROUS: what the overlap and kinetic lattice series drop at a screen, summed (\c LatticeSum1E::DroppedSeriesBound; lane S 2026-12-26).
//!
//! The image \f$n\f$ of the pair \f$(i,j)\f$ contributes \f$K_{ij}(d_n)\f$, \f$d_n=|R_i-R_j-R_n|\f$, with \f$|K_{ij}(d)|\le b_{ij}(d)\f$ (the per-image kernel
//! bound the series is screened on), and the images with \f$d_n>\rho_{ij}\f$ are dropped, \f$b_{ij}(\rho_{ij})=\varepsilon\f$.  The Bloch phases have modulus 1,
//! so at every \f$k\f$
//! \f[ |\Delta K_{ij}(k)|\;\le\;B_{ij}=\sum_{n:\,d_n>\rho_{ij}} b_{ij}(d_n), \qquad \|\Delta S(k)\|_2\le\|\Delta S(k)\|_\infty\le\max_i\sum_j B_{ij}, \f]
//! the second because \f$\Delta S\f$ is Hermitian; by Weyl it bounds the move of every eigenvalue of S.  Each \f$b_{ij}\f$ falls as
//! \f$P(d)\,e^{-\mu d^2}\f$, and the sum is taken until \f$b_{ij}<10^{-8}\varepsilon\f$: the images past that are left out of \f$B\f$.
struct DroppedSeries
{
    double element = 0.0;   //!< \f$\max_{ij}B_{ij}\f$
    double norm    = 0.0;   //!< \f$\max_i\sum_jB_{ij}\f$: bounds \f$\|\Delta S\|_2\f$
};
//! The two series screened on their own kernel's bound: the overlap, and the kinetic energy (its 1/2 included, Ha).
enum class SeriesKernel {Overlap, Kinetic};

//! \brief The largest screen <= \a start whose dropped-overlap bound \a overlapNorm(screen) meets \a limit, to a few percent: the bound is close to
//! linear in the screen, so each step scales by limit / bound (at most 0.95) and is re-evaluated, and the value returned was itself checked.
//! THROWS for a limit no screen above 1e-30 meets.
double TightenScreenForOverlap(double start, double limit, const std::function<double(double)>& overlapNorm);

} // namespace qchem::BasisSet::Gaussian
