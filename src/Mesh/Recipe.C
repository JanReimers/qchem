// File: Mesh/Recipe.C  qchem.Mesh.Recipe -- what a mesh is TO BE (MeshParams and its kinds), apart from the BUILT point set (qchem.Mesh).
//! \file Mesh/Recipe.C
//! \brief qchem.Mesh.Recipe -- what a mesh is TO BE (MeshParams and its kinds), apart from the BUILT point set (qchem.Mesh).
//! \ingroup qcMesh
//
// V-MESH-FACTORY step 1 (user ruling 2026-11-21, "Please proceed with the plan"; lane H design note §3): a RECIPE churns -- a new
// radial kind, a partition kind, a Becke knob -- while the built Mesh every hub holds rarely changes.  Sharing one module made every
// recipe edit rebuild the ~500 transitive importers of qchem.Mesh.  Step 1 split it out; step 5 ended qchem.Mesh's re-export, so
// every importer states it (507 -> 214 transitive importers of a recipe edit, doc/MeshFactoryPlan.md §6).
export module qchem.Mesh.Recipe;
import std.compat;
export import qchem.Types;
export import qchem.PointSampling;   // SamplingTarget, the math half of SamplingSlot
import qchem.Symmetry.Group;         // Symmetry::GroupPtr / Frame: what a stated point set FORCES (pin 30)

export namespace qchem
{
//! \brief THE ACCURACY a point set's Fourier sampling is sized to (step 2, user rulings 2026-11-04): what its CONSUMER needs, stated by
//! the run (\c SolidCalculation) through the XC mesh recipe (\c MeshParams::sampling).  Default-constructed = UNSET: the NUFFT then runs
//! at the fixed step-1 tolerance \c kNUFFTTolerance.
//!
//! WHY THIS TYPE LIVES HERE (qcMath review, user 2026-12-22 "I agree with your pick for now"): it is run policy, and qcMath holds none.
//! The SETTING was already in the policy layer (\c SolidCalculation fills every field); only the TYPE moved, out of qcMath, to the lowest
//! library that carries it: qcMesh (this recipe), then qcChargeDensity (the sampler's slot) and qcHamiltonian (the XC term).  The
//! tolerance tau is NOT computed up in setup and must not be hoisted there: \c Vxc_DFT::SizeFourierSampling derives it from SEED data
//! only the XC term has (the seed's integrated |v_xc|, its F_xc diagonal, N and the mesh weight), on the first Fock build.
struct SamplingAccuracy
{
    double target         = 0.0;    //!< Ha: eps x atoms (an energy run) or eps (per matrix element, a geometry run); 0 = unset
    bool   perElement     = false;  //!< the run's client consumes matrix elements (a geometry), not only the energy
    double residualGate   = 0.0;    //!< the SCF's density gate (MinΔρPerElectron) the sampled residual pair is judged on; 0 = none
    double residualMargin = 0.1;    //!< kappa_R: the share of that gate the sampling error may use (GridAccuracy::samplerResidualMargin)
    double eta            = 1.0;    //!< the calibration delivered/bound the width choice divides by (GridAccuracy::samplerEta); 1 = rigorous
    //! The run's ONE tightening (<= 1): set by \c SolidCalculation at an SCF BOUNDARY after a previous SCF of the run measured the
    //! sampling over its target (the samp/τ column > 1), never inside an SCF.  1 = untightened.
    double tauScale       = 1.0;
    bool operator==(const SamplingAccuracy&) const = default;   //!< exact: part of "is this the recipe a mesh was built from?" (MeshParams)
};

//! \brief A CONSUMER's sampling slot: the math half the sampler reads and writes (\c SamplingTarget, qcMath) plus the accuracy the
//! consumer was stated (\c SamplingAccuracy), which only the consumer reads.  \c Stated sets both, copying the calibration eta into the
//! math half, so the two never disagree.
struct SamplingSlot : SamplingTarget
{
    SamplingAccuracy accuracy;
    void Stated(const SamplingAccuracy& a) {accuracy=a; eta=a.eta;}
};
}

export namespace qchem::qcMesh
{

//! \brief Radial mesh family.  See the per-scheme formulae in Internal/.  \c DE2 = Mitani's double-exponential rule (the radial rule of
//! Dasgupta & Herbert's SG-2/SG-3), Internal/DE2RadialMesh.C.
enum class RadialKind  {MHL, Log, Linear, DE2};
//! \brief Angular mesh family.  All schemes are normalised so \f$\sum_i w_i = 4\pi\f$.
// EulerMaclaren RETIRED 2026-08-07 (user): it was a CONVERGENCE rule, not an exactness rule -- its
// theta quadrature is a transformed trapezoid, so it has NO algebraic degree at all (measured -1: it
// could not integrate even the constant to 1e-10, its weights summing to 4pi only approximately).
// Nothing selected it in production, and GaussLegendre already provides arbitrary L WITH exactness at
// the same ~L^2/2 product-grid cost.  Both survivors now have a real polynomial degree, which is what
// lets the angular knob become degree-typed (R2.15).
//! \c None (V-XC-ONE-TERM step 5, 2026-11-14): NO angular rule -- the RADIAL-ONLY point set, \f$\int f(r)\,4\pi r^2dr\f$ about one centre
//! (one direction at weight \f$4\pi\f$).  Exact only for a SPHERICAL integrand, so it imposes O(3) about its centre (H_points = O(3),
//! doc/Pins.md pin 30): admitted only on a structure with full rotation symmetry (the atom path; \c Hamiltonian::AdmitVxc refuses it
//! elsewhere).  \c angularDegree is not read for it (its degree is 0).  It used to be spelled Lebedev at degree 0 (the 1-direction rule),
//! which on the molecule doubles as the UNSTATED sentinel -- so the radial-only set could only be inferred, never stated.
enum class AngularKind {Lebedev, GaussLegendre, None};
//! The polynomial degree an angular rule is EXACT to: 0 for the radial-only set, else the stated \c angularDegree (Lebedev rounds UP).
constexpr int ExactAngularDegree(AngularKind k, int angularDegree) {return k==AngularKind::None ? 0 : angularDegree;}
//! \brief Which quadrature a periodic UnitCell builds: the uniform FFT-compatible midpoint grid
//! (Hartree/PP -- resolution from \c eCut / \c nUniform), or the atom-centred periodic Becke
//! fuzzy-Voronoi grid (dense radial near each nucleus, cheap diffuse tails -- the XC quadrature;
//! uses the \c radial / \c angularDegree / \c beckeOrder knobs).  See doc/GPWPlan1.md "Becke XC grid".
//! \brief Which quadrature a UnitCell builds for a lattice mesh.  \c Auto = "the caller did not choose"; the
//! POLICY layer resolves it (\c qchem::policy::ResolveQuadratureMesh in \c qchem.XCRoutePolicy, which weighs the two grids'
//! costs against the run's basis and PP sharpness).  Any consumer reached WITHOUT resolution treats \c Auto as
//! the historical \c Uniform (every consumer compares \c ==Becke, so Auto falls through safely) -- so resolve
//! at the point the mesh spec enters the Hamiltonian.
enum class UnitCellKind {Uniform, Becke, Auto};

//! \brief THE SITE PARTITION's three orthogonal axes (user rulings 2026-11-21 and 2026-12-08, "Yes that like the clean approach";
//! qchem.Mesh.BeckePartition holds the classes, and its factory \c MakeCellPartition is the ONE place these tags become classes).  Every
//! combination is buildable: 2 x 2 x 3.  The paper names are combinations: Becke 1988 = {Becke, Plain, None}; Becke 1988 with its
//! size adjustment = {Becke, Plain, BraggSlater}; Treutler-Ahlrichs 1995 = {Becke, Plain, TreutlerAhlrichs}; Stratmann-Scuseria-Frisch
//! 1996 = {SSF, Plain, None}; Laqua-Kussmann-Ochsenfeld 2018 ("modified Becke") = {Becke, Laqua, None}.
//!  - \c PartitionCell, the cell function s(ν): Becke's iterated polynomial (order \c MeshParams::beckeOrder) | SSF's piecewise polynomial
//!    (a = 0.64; it has no order).
//!  - \c PartitionNormalisation of μ: Becke's (d_i − d_j)/R_ij | Laqua's (d_i − d_j)/min(R_cut, R_ij), clamped to [−1, 1].
//!  - \c PartitionShift, the boundary shift ν = μ + a_ij(1 − μ²): none | Becke's size adjustment on Bragg-Slater radii (χ = R_i/R_j) |
//!    Treutler-Ahlrichs' (χ = sqrt(R_i/R_j)).
enum class PartitionCell          {Becke, SSF};
enum class PartitionNormalisation {Plain, Laqua};
enum class PartitionShift         {None, BraggSlater, TreutlerAhlrichs};

//! \brief LAQUA'S R_cut, AN EMPIRICAL CALIBRATION (kept apart from the formula, CLAUDE.md): H. Laqua, J. Kussmann and C. Ochsenfeld,
//! J. Chem. Phys. 149, 204111 (2018), §III C: "R_cutoff = 5 bohrs provides optimal results in all our test cases and minor variations
//! (±1 bohr) have virtually no influence on the accuracy" (their G2, L7 and S22×5 sets, PBE/def2-TZVP).  An expert knob
//! (\c PartitionRecipe::laquaRCut).
inline constexpr double kLaquaRCut = 5.0;

//! \brief The site partition a mesh is built with (the three axes above).  Default: today's {Becke, Plain, None}.
struct PartitionRecipe
{
    PartitionCell          cell          = PartitionCell::Becke;
    PartitionNormalisation normalisation = PartitionNormalisation::Plain;
    PartitionShift         shift         = PartitionShift::None;
    double                 laquaRCut     = kLaquaRCut;   //!< bohr; read only by the Laqua normalisation
    bool operator==(const PartitionRecipe&) const = default;
};

//! \brief \c MeshParams::cellKind: a \c UnitCellKind that cannot be set to \c Becke by itself (OOD BM(1)).
//!
//! The struct's other defaults are the 30 / 1 / degree-5 grid, not the Becke recipe, so a bare \c MeshParams{.cellKind=Becke} built
//! a degree-5 mesh; that cost a bogus 40 mHa "symmetry bug".  So stating \c Becke does not compile: ask for the recipe,
//! \c BeckeXCParams(), or, where the struct already holds one (the facade's \c quadratureMesh does) or the caller states every field, say so
//! with \c RecipeStated.  A value known only at run time takes \c RecipeStated too.
class CellKind
{
public:
    constexpr CellKind() = default;
    consteval CellKind(UnitCellKind k) : itsKind(k)
    {
        if (k==UnitCellKind::Becke) throw "cellKind Becke alone: use BeckeXCParams() or CellKind::RecipeStated";
    }
    static constexpr CellKind RecipeStated(UnitCellKind k) {CellKind c; c.itsKind=k; return c;}
    constexpr operator UnitCellKind() const {return itsKind;}
private:
    UnitCellKind itsKind=UnitCellKind::Auto;
};



//! \brief EMPIRICAL: the DE2 radial rule's mapping parameter alpha (\c MeshParams::de2_alpha), one value for every element.
//!
//! There is no rigorous alpha: it only shares a fixed node count between core and tail, and the ε radial climb picks the count.  MEASURED
//! 2026-11-21 (lane A; `~/Code/qchem6-runs/radial_de2/fine/`, `scfrun --radial DE2`): free LDA atoms on the atom route (Slater Medium, the
//! XC radial count stated, Hartree at 800), the fewest points from which E stays within ε of the 300-point value, on a 5-point ladder:
//!   ε 1e-6, alpha 0.6 / 0.8 / 1.0 / 1.2 / 1.5 | MHL (m 3, alpha 2: the atom default)
//!     all-electron  F 50/45/40/45/40 | 40    Na 55/45/50/45/45 | 45    Ar 65/55/55/55/60 | 60    Mn 70/65/65/55/60 | 65
//!     GTH           Na q1 25/30/30/35/35 | 45   Na q9 50/50/45/50/55 | 55   O q6 40/35/35/40/40 | 50   F q7 40/40/40/45/45 | 50
//!                   Si q4 35/25/40/35/45 | 55   Mn q15 45/45/45/50/50 | 55
//!   ε 1e-8 at alpha 1.0 vs MHL: all-electron F 60|60, Na 55|70, Ar 70|75, Mn 80|80; GTH Na q1 40|55, Na q9 60|70, O q6 50|60, F q7 50|60,
//!   Si q4 45|65, Mn q15 55|75.
//! The optimum is FLAT from 0.8 to 1.2 on every atom (within one 5-point rung of the best), so one value serves all elements and a
//! per-element table would hold the same number (user 2026-11-21: "a ball park number to keep grid sizes reasonably down").  1.0 is also
//! Mitani 2011's molecular value; his atom-averaged optimum 1.9 (2012) costs 5-20 points on the GTH atoms here.  A crystal revisits it
//! only if its radial climb shows alpha matters.  DE2 against MHL: equal on all-electron atoms, 15-30% fewer points on pseudo-atoms.
inline constexpr double kDE2AlphaCalibrated = 1.0;

//! \brief Typed, fully-defaulted mesh parameters.  Set only the knobs you actually use
//! (C++20 designated initializers); no field is required-but-unused.
struct MeshParams
{
    RadialKind  radial    = RadialKind::MHL;    int    nRadial   = 30;
    int         mhl_m     = 2;                   double mhl_alpha = 1.0;     //!< MHL only.
    double      logStart  = 1.0e-4;             double logStop   = 50.0;     //!< Log only.
    //! DE2 only: the mapping parameter alpha (a SHAPE parameter: how the nodes divide between core and tail; nRadial sets the accuracy)
    //! and the node span [rMin, rMax] (Mitani's truncation, both ends included).  alpha is a calibration, never part of the formula
    //! (Internal/DE2RadialMesh.C): its default is \c kDE2AlphaCalibrated, whose record is at its declaration.
    double      de2_alpha = kDE2AlphaCalibrated;   double de2_rMin = 1.0e-7;   double de2_rMax = 40.0;
    AngularKind angular   = AngularKind::Lebedev;
    //! \brief The requested angular POLYNOMIAL DEGREE -- the same quantity for every scheme (R2.15).
    //!
    //! It was \c nAngular and meant different things per scheme: a DIRECTION COUNT for Lebedev but the
    //! degree L for the others, so the two could not be compared and the Becke default could not be moved
    //! between them.  (A third meaning, EulerMaclaren's resolution knob, was retired with that scheme --
    //! it had no degree at all.)  Now: Lebedev RESOLVES the degree to the cheapest tabulated rule that
    //! delivers at least it (see \c ResolveLebedev, which announces any rounding); GaussLegendre uses it
    //! directly, as it always did.
    int         angularDegree = 5;      //!< default: the 12-direction Lebedev rule (unchanged grid).
    double      angRot    = 0.0;  //!< Rigid rotation of the angular grid (radians, about the fixed generic axis \f$(1,2,3)/\sqrt{14}\f$).  Quadrature exactness is rotation-invariant; the knob steers a grid's special orbits OFF structure axes (e.g. Lebedev's \f$\langle111\rangle\f$ orbit off diamond's bonds -- doc/SymmetryUpgradePlan.md §6a rotation insight, free runs only).  0 = off (bit-identical historical grids).
    int         beckeOrder= 3;   //!< Becke fuzzy-Voronoi smoothing order, molecular and periodic meshes alike (\c BeckeCutoff).  It iterates order+1 times, so order 2 is Becke's published three iterations.
    int         nUniform  = 20;  //!< Uniform periodic real-space grid: points per cell axis (lattice mesh only; \f$n^3\f$ total). Manual fallback when \c eCut<=0.
    double      eCut      = 0.0;  //!< Real-space integration-mesh energy cutoff (a.u.). If >0, the uniform lattice mesh DERIVES its \c nUniform from the Nyquist bound \f$n\gtrsim 2a\sqrt{2E_{cut}}/\pi\f$ (\f$a\f$=longest cell edge; the \f$\times2\f$ is the density bandwidth), and \c nUniform is ignored. 0=use the manual \c nUniform.
    double      relCutoff = 1.0;  //!< Fit-grid density multiplier (CP2K \c REL_CUTOFF): the fit basis scales its \f$E_{cut}\f$ by this. 1=wavefunction bandwidth (LDA); GGA wants >1. Set by the Hamiltonian from the functional's \c GridCutoffFactor().
    //! Which quadrature the STRUCTURE builds: a lattice resolves \c Auto by policy (\c qchem::policy::ResolveQuadratureMesh; unresolved, it reads as
    //! \c Uniform); a molecule or an atom builds its atom-centred mesh for \c Auto or \c Becke and REFUSES a stated \c Uniform
    //! (a cell mesh imposes a translation group the structure lacks).  Default \c Auto (2026-10-31; was \c Uniform, which every
    //! molecular run carried while building Becke anyway -- the default could not be told from a request).
    CellKind cellKind;
    //! \brief THE PERIODIC BECKE PARTITION'S DEFINING TOLERANCE (periodic Becke only; user ruling 2026-11-29, "eps defines it").  The
    //! partition IS the one this eps builds: the gather keeps the images its two magnitude screens admit (\c GatherBeckeImages), and
    //! w = P_t / Sum P over the kept set is an exact partition of unity of THAT set.  It is not a truncation of an infinite-image
    //! partition to be corrected: one image's own P converges slowly (the factors from image layers >= 5 still move P by 1e-5..1e-2 for
    //! members 2-4 bohr away, decaying as s^-5), and the weights agree with a far-gathered run to ~1e-7 only because members of
    //! comparable weight sit at comparable distances (common-mode cancellation).  So no far-field correction is applied.
    //!
    //! WHAT THE BOUND GUARANTEES (rigorous; the derivation is at \c GatherBeckeImages): the P-set is admitted largest bound first until the
    //! bounds left out sum below eps, so the denominator Sum P drops < eps ABSOLUTELY at every point, and each kept weight is off by at
    //! most ~eps / Sum P.  It is NOT an energy bound, and the kept weights are not where the energy error lives.  eps is used three times
    //! (\c GatherBeckeImages, \c PeriodicPartitionWeight): the SERIES STOP (how far the image layers go), the P-set ADMISSION (which
    //! images enter Sum P; a point whose own centre is left out is DROPPED) and the TAIL DROP (a point whose own centre's cell function,
    //! bounded over the nearest images, is below eps is DROPPED).  THE ERROR IS THE DROPPED POINTS (lane B 2026-12-11, each use set alone,
    //! the other two at 1e-9, E1 at a vendored D against eps -> 0; ~/Code/qchem6-runs/laneB-epssplit/):
    //!        use at 1e-6             beta-MnO2 dense-d     beta-MnO2 r015     NiO AFM-II k222      points dropped (dense-d / NiO)
    //!        series stop             +9.0e-7               +1.1e-7            +6.0e-8              0 / 0
    //!        P-set admission         +1.58e-5              -6.5e-7            -1.7e-7              2548 of 132456 / 2640 of 87096
    //!        tail drop               +2.30e-5              +4.8e-7            +7.5e-7              2708 / 2640
    //!    (dense-d at 1e-7: stop +5.6e-8, admission -4.8e-7, tail drop -1.8e-7; the three together drop exactly the tail drop's points.)
    //! The cut is ABSOLUTE on a PARTITION weight, while a dropped point costs (its partition weight) x (its quadrature weight) x (the
    //! integrand there).  Inferred, not measured point by point: a far radial point of one atom (a large quadrature weight) can sit near
    //! another's nucleus, and the dense tight Mn d set (alpha 36) puts a large XC integrand there, so dense-d pays ~2e-5 Ha at 1e-6 where
    //! the others pay < 1e-6.  That is also why a RELATIVE admission (left-out sum < eps x P_near; lane B 2026-12-10, measured null: the
    //! same errors to 1-5 %, the build 1.2-1.9x slower) changed nothing: the tail drop stayed absolute.  An eps in Ha for the drop decisions
    //! (partition weight x quadrature weight x an integrand bound) is an open design row (doc/OpenWork.md §3).  The energy error is not
    //! monotone in how many members are admitted either: admitting more at the same series stop (a left-out sum < 1e-3 eps) made it WORSE
    //! (beta-MnO2 dense-d +2.4e-5).
    //!
    //! THE CHOSEN DEFAULT, 1e-7 (user 2026-12-10, "Tight admission, beckeEps 1e-7"; was 1e-6).  MEASURED (lane B 2026-12-10, pin 10;
    //! ~/Code/qchem6-runs/laneB-reladmit/judge/, the judge decks regenerated after the bisect's dir was retired; they reproduce eps -> 0
    //! to <= 3e-10): the first iterate at a vendored D, 6 threads, against the same D at eps 1e-9 (old and new
    //! admission agree there to <= 1.9e-8; NiO at 1e-11 moves 2.6e-10), with the Becke mesh build's wall at 6 threads:
    //!        deck (its eps -> 0 E1)                     eps 1e-6             1e-7                1e-8
    //!        NiO AFM-II k222, free (-106.3510376727)    -1.39e-7  2.2 s      +4.2e-9   3.2 s     +6.6e-9   7.0 s
    //!        beta-MnO2 r015, imposed (-93.3833860042)   -5.28e-7  1.8 s      -3.9e-8   3.7 s     -1.8e-9   7.0 s
    //!        beta-MnO2 dense-d, imposed (-93.4359562600)  +1.6e-5  2.3 s      -5.6e-7   3.3 s     -1.1e-8   6.5 s
    //!    The dense-d set (tight Mn d, alpha 36) carries the largest integrand onto the dropped points: at 1e-6 it missed its own run's target
    //!    (eps 1e-6 x 6 atoms = 6e-6) by 3x, at 1e-7 it sits 10x inside.  The old per-member admission (~70 members per point, now 3-4) read
    //!    +2.2e-8 / -3.5e-8 / -1.6e-6 at 1e-6: it under-spent eps, so the tight one moved every periodic Becke anchor (land46; the cloud
    //!    box's periodic tier, 2026-12-10).  A gate that needs E to ~1e-8 of the exact partition states eps 1e-8 or 1e-9 (1e-9: NiO's build
    //!    19.7 s, 1e-11: 77 s).
    //! What eps does to the WEIGHTS and FORCES, measured on Si and MnO under the OLD per-member admission (lane B 2026-11-29, before a3e0bf80e;
    //! not re-measured; scratch gtests and logs in ~/Code/qchem6-runs/anchors/epsruling/):
    //!  - JUMPS.  The kept set changes where r crosses a cell face (the image layers centre on r's own cell) or an image crosses a screen,
    //!    and w jumps there.  The cell-face scan: random points 0.3-3 bohr from each atom projected onto each nearest face, w > 1e-6,
    //!    the jump across the face (the smooth slope removed):
    //!        eps      Si diamond, max (mean)     MnO AFM-II, max (mean)
    //!        1e-6     1.4e-8  (4e-10)            5.5e-7  (8e-9)
    //!        1e-8     1.5e-10 (5e-12)            1.6e-9  (7e-11)
    //!        1e-10    1.6e-12 (9e-14)            4.4e-11 (1e-12)
    //!    The jump scales as eps.  A P-set threshold crossing moves w by <~ eps/Sum P.
    //!  - THE STAIRCASE.  E(R) is an integral on a mesh rebuilt at R, so a jump crossed between R and R + h is a step in E.  At a fixed
    //!    geometry the force is the exact derivative of the energy on THAT geometry's partition (the sets held:
    //!    \c PeriodicBeckeWeightGradient); a central difference that straddles a step reads step/2h.  The XC term at fixed D, the mesh
    //!    rebuilt at R +- h, h shrinking:
    //!      Si, the sheared distorted cell, the default mesh (16428 points): |F - FD| falls as h^2 to 6e-10 Ha/bohr at h = 3e-4, then
    //!        an h-independent floor of 1e-10..2.5e-9 down to h = 1e-6 (roundoff below that).  The floor is IDENTICAL at eps 1e-10, so on
    //!        Si eps's steps sit under the other screens' and roundoff.
    //!      MnO AFM-II, free, the (20, L11) mesh (2576 points), Mn 0.05 bohr off its site: at eps 1e-6 the FD is flat to 3e-9 for
    //!        h <= 1e-3 and crosses a step of ~4e-9 Ha from h = 3e-3 (7e-7 Ha/bohr there); at eps 1e-10 there is no step out to
    //!        h = 3e-3 (h^2 only) and it is flat to 2e-9.
    //!    So a finite-difference gate states eps 1e-10.  An optimizer sees forces consistent with E to the floor (the energy's own distance
    //!    from the eps -> 0 partition is the table at the top).
    //!  - THE ANSWER MOVES WITH eps (it is a different partition): the XC force by 9e-9 (Si) and 2.9e-8 (MnO) Ha/bohr from 1e-6 to 1e-10,
    //!    and partition-defined site moments by ~1e-7.  The uniform and Becke routes read the same partition, so they agree at any eps.
    //!  - The Chebyshev image layers are invariant only under signed permutations of the lattice axes, so a FREE run is equivariant to the
    //!    jump scale under other operations (FCC primitive, hexagonal); an imposed run copies weights from its orbit representatives.
    //! The old default 1e-6 held the equivalent-site-share gate (site shares equal to 1e-8 relative) with a decade of margin, and 1e-5
    //! breaks it (the cost table in qcStructure's MakePeriodicBeckeMesh, 2026-08-20).  Was the env override GPW_BECKE_EPS read inside
    //! the mesh build; typed here (D-ENV step 5).
    double      beckeEps  = 1.0e-7;
    //! \brief THE SITE PARTITION (\c PartitionRecipe): which fuzzy cells an atom-centred mesh's weights, its weight response and its site
    //! shares are made of.  Default today's Becke partition.  Read only by the mesh factory.
    PartitionRecipe partition;
    //! \brief The accuracy a Fourier series sampled on this mesh must meet (the rho-tilde sampler's step 2; \c qchem::SamplingAccuracy):
    //! stated by the run for its XC quadrature, unset everywhere else.  It sizes a sampler ON the points, never the points.
    SamplingAccuracy sampling;

    //! EXACT equality, field by field: "was this mesh built from THIS recipe?" (the handed-in XC quadrature's check, \c Hamiltonian::Factory).
    bool operator==(const MeshParams&) const = default;
};

//-- What a point set FORCES (doc/Pins.md pin 30) -----------------------------------------------------------------------------------
//! \brief WHAT A STATED XC POINT SET FORCES on a field sampled on it, as a Group in \a frame (Group face step 3b; it replaced the three-state
//! \c ImposedSymmetry and \c ImposedBy(MeshParams)).  The KIND fixes the group's type and the frame supplies where; no point is built (user
//! 2026-11-21: "We know any radial forces O(3) without creating lists of r,w pairs"):
//!  - a uniform cell mesh forces T of the frame's lattice (a field on the raster is periodic by construction; it reads no angular rule);
//!  - the radial-only set (\c AngularKind::None: one direction at \f$4\pi\f$, exact only for a spherical integrand) forces O(3) about the
//!    frame's centre;
//!  - an atom-centred (Becke) mesh forces nothing, and so does \c Auto: each structure resolves it to a mesh it admits.
//! It FAILS, with the reason, when the frame lacks what the kind needs (no lattice for a uniform mesh, no centre for the radial-only set):
//! that point set cannot exist there.  ONE source of truth: the structures' mesh builders stamp \c Mesh::Forces from this, in their own
//! frame, and the pin-30 pre-flight (\c Hamiltonian::AdmitVxc) asks it of the structure's group's frame.  Spin symmetry is a SEPARATE axis
//! and never enters (user, 2026-11-16: the real-space group "should not be conflated with spin space").
Outcome<Symmetry::GroupPtr,std::string> Forces(const MeshParams& mp, const Symmetry::Frame& frame);

//-- The uniform-mesh resolution bridge --------------------------------------------------------------
// eCut and nUniform are two spellings of ONE quantity: how finely a uniform midpoint mesh samples the cell.
// The mapping between them was a literal inside UnitCell::CreateIntegrationMesh (deleted step 4b), so any consumer that wanted
// to ASK the question ("is this mesh fine enough?", "which grid is cheaper?") had to duplicate it -- the
// R2.12 "name it once" case.  It is named here, beside the two fields it relates.

//! \brief Divisions per axis a uniform midpoint mesh over a cell of longest edge \a cellEdge needs in order
//! to resolve a field of cutoff \a eCut.
//!
//! The midpoint rule integrates \f$e^{iG\cdot r}\f$ exactly only while the fractional spacing \f$a/n\f$
//! out-resolves the field's highest \f$G=\sqrt{2E}\f$: \f$n>aG/\pi\f$, doubled for a density-bandwidth
//! field, giving \f$n=\lceil 2a\sqrt{2E}/\pi\rceil\f$.  The longest cell edge binds an isotropic \a n, so a
//! shorter axis is (harmlessly) over-resolved.
int UniformDivisions(double cellEdge, double eCut);

//! \brief The inverse: the cutoff an \a n-per-axis uniform mesh over edge \a cellEdge actually resolves.
//!
//! This is what makes a bare \c nUniform COMPARABLE to an \c eCut -- i.e. what lets a caller ask whether a
//! hand-set division count is fine enough for a given basis, without re-deriving the Nyquist relation.
//! Exact inverse up to \c UniformDivisions' ceiling, so \c UniformCutoff(a,UniformDivisions(a,E)) >= E.
double UniformCutoff(double cellEdge, int n);

} //export namespace qchem::qcMesh
