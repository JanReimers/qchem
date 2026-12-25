// File: BasisSet/Gaussian/Lattice/RasterLadder.C  THE GPW RASTER LADDER: the density grid and its REL_CUTOFF multigrid levels, as ONE
//! \file BasisSet/Gaussian/Lattice/RasterLadder.C
//! \brief THE GPW RASTER LADDER: the density grid and its REL_CUTOFF multigrid levels, as ONE object (V-BS-RASTER, user + controller
//! 2026-11-02).
//! \ingroup qcGaussian_BS
// object (V-BS-RASTER, user + controller 2026-11-02).
//
// A basis set has TWO jobs (user): serve its irrep blocks, and create the CD / XC fit bases.  The raster ladder is neither, yet every
// k-block built its own copy (GPW_IBS IS-A GPW_Evaluator, whose ctor built the density grid and EnsureLevels the multigrid) -- from
// k-INDEPENDENT inputs: the cell, the molecular basis's exponent range, densityEcut / cutoffFactor / ladderFactor, the raster-fields
// routing policy and the GPWTolerances.  So a k222 run held eight identical ladders.  This is the ladder built ONCE per geometry point
// (the cell moves in a SolidSession) and shared, by \c MakeRasterLadder.
//
// THE BASIS INPUT (step 2, 2026-11-07) is the basis's own answer to "how fine must a grid over your density reach", \c MakeResolution
// at \c kResolutionEps: the ladder reads the sharpest and the most diffuse pair product off it (the basis owns the factor 2), and asks
// no exponent of any block.  The pair rule's stiffness is the run's \c GPWTolerances::relCutoffSafety (a named calibration), the
// same value the basis's own pair->level assignment is bound with.
// MULTIGRID-READY: the pair -> level cap (\c PairCap) is the ladder's, so a per-primitive level scheme replaces only its internals.
export module qchem.BasisSet.Gaussian.Lattice.RasterLadder;
import std.compat;
export import qchem.BasisSet.Gaussian.Lattice.GPWTolerances;   // the typed tolerances the ladder is sized by
export import qchem.BasisSet.PlaneWave.Evaluators;             // PlaneWave::PW_Grid_Evaluator (a level) + RasterFields
export import qchem.BasisSet.GridResolution;                     // Resolution: the basis's answer the ladder is sized from
import qchem.BasisSet;                                           // Real_BS (the molecular basis a ladder is sized from)
import qchem.BasisSet.Orbital_PP_IBS;                            // SpeciesRadialField(_Gaussian): the local PP's sharpness
import qchem.Symmetry.StarGroup;                                 // StarGroup: the imposed group the grids report's {G}-star column asks
import qchem.Structure;
import qchem.UnitCell;
export import qchem.InstanceToken;   // Instance(): which ladder a block collocates through (the k-fold's domain)
import qchem.Reporting;   // report::Unit: a Decision's facts carry their units (Reporting split R4)
import qchem.ReciprocalLattice;
import qchem.Types;

export namespace qchem::BasisSet::Gaussian
{

//! The k-independent statement a ladder is built from (beside the cell and the basis): what a caller that hands a ladder in must
//! have meant, so a block can refuse a ladder built for other settings instead of silently running on it.
struct RasterLadderInputs
{
    double        densityEcut  = -1.0;
    double        cutoffFactor = 2.0;
    double        ladderFactor = 4.0;
    PlaneWave::RasterFields rasterFields = PlaneWave::RasterFields::HartreeXC;
    GPWTolerances tol = {};
    bool operator==(const RasterLadderInputs&) const = default;
};

//! \brief THE ONE RASTER A GPW BLOCK OWNS (GridOwnershipDesign S4c step 3, decision D2 (a)).  A block holds no ladder: every collocation reads
//! the ladder the fit it is handed carries.  The exception is a pseudopotential with no closed Gaussian form, whose short-range sweep and KB
//! mesh quadrature have no fit to read.  Those are sized from the basis, the field and the run's eps by rigorous bounds: the sharpest pair's
//! \c SpectralReach for the sweep's ladder, routed by the field's stated sharpness (\c GPW_Evaluator::FallbackLevels; S4c step 4 after the
//! controller's 2026-12-24 review: the auto floor \f$C\alpha_{\max}\f$ it used missed the field by rel 0.18), and the alias bound
//! \c UniformMeshPairCutoff for the KB mesh (D2 (c)).  So they are per point, as the Gaussian tables are, never move with a run's stated
//! density cutoff, and carry no run-level factor (cutoffFactor, ladderFactor, rasterFields): only the registry their levels come from.
struct GpwFallbackRaster
{
    std::shared_ptr<qcMesh::RasterGridRegistry> grids;   //!< the point's r-grid registry: DEMANDED when a fallback ladder is built (null throws then)
};

//! One ladder over a fine grid: level [0] is that grid (the resolution reference), coarser levels follow, the top completion rung LAST.
struct RasterLevels
{
    std::vector<std::shared_ptr<const PlaneWave::PW_Grid_Evaluator>> levels;
    std::vector<ivec3_t> N;          //!< each level's FFT grid divisions
    std::vector<double>  ecut;       //!< each level's cutoff (reference first)
    std::size_t          nBase = 0;  //!< levels before the top rung (the local-PP sub-ladder)
    //! The rules the ladder that built these levels routes by (GridOwnershipDesign S4c step 3): the levels carry them, so a block that
    //! collocates on a fit's levels reads the fit's ladder's rules, never a ladder of its own.
    double     relFieldSharp = -1.0;                      //!< \c GpwRasterLadder::RelFieldSharp
    XCRungFeed xcRungFeed    = XCRungFeed::PairsOnL0;     //!< the ladder's \c GPWTolerances::xcRungFeed
};

//! \brief The completion rung's raster against L0's (the uniform XC's \c XCRungFeed choice reads it; lane A 2026-11-26).
struct RungShape
{
    bool operator==(const RungShape&) const = default;
    ivec3_t N0  {0,0,0};   //!< L0's raster
    ivec3_t Nown{0,0,0};   //!< the rung's OWN raster (its demand alone; 0: the ladder has no rung)
    ivec3_t m   {0,0,0};   //!< per axis, the least 5-smooth integer with m N0 >= Nown (C's multiple)
    bool    HasRung()   const {return Nown.x>0;}
    ivec3_t MultipleN() const {return ivec3_t(m.x*N0.x, m.y*N0.y, m.z*N0.z);}   //!< C's rung raster
};

//! \brief The LOCAL pseudopotential's sharpness \f$\beta\f$ over the atoms of \a cl: V_loc long's effective Gaussian exponent, the
//! SHARPEST species' \f$1/(2 r_{loc}^2)\f$ (V_long sums over atoms) -- the field side of V_long's harmonic routing rule.  0 when \a loc
//! has no closed Gaussian form (V_long then takes the kappa-sweep path and has no private ladder).  ONE home: \c MakeLocalPPLong and the
//! facade that sizes the ladder both call it, so the ladder's V_long audit and the term's ladder agree by construction.
double LocalPPSharpness(const Structure& cl, const SpeciesRadialField& loc);

//! \brief The Gaussian FUNCTION exponent whose pair product's spectrum falls to \a eps at \a cutoff: \f$\tfrac12G^2=2pL\f$ with
//! \f$p=2\alpha\f$, so \f$\alpha=e_{cut}/4L\f$, \f$L=\ln(1/\epsilon)\f$ -- \c GaussianSharpness::MakeResolution's formula, inverted.  What a
//! Gaussian grid rule written in exponents (the ladder, the XC mesh selector) reads off a basis's \c Resolution.  THROWS on cutoff <= 0.
double ExponentAtCutoff(double cutoff, double eps);

//! \brief A ladder's SIZES, predicted without building it (\c GpwRasterLadder::PredictSizes): each density level's FFT divisions and
//! cutoff, in the order \c Levels() would hold them, and the completion rung's shape.  No level evaluator, no {G}: what a resource
//! policy admits BEFORE the ladder is built (the G spheres of an all-electron basis's ladder were 8.7 GB, lane B 2026-12-01).  Empty
//! (\c N empty) when the DFT tier is off.
struct RasterLadderSizes
{
    std::vector<ivec3_t> N;      //!< each level's FFT grid divisions (reference first, the completion rung last)
    std::vector<double>  ecut;   //!< each level's cutoff
    RungShape            rung;   //!< \c DensityRungShape()'s answer
    //! The routing's field floor under this plan (Ha; 0 = none, the HartreeOnly raster): no pair is seated on a level below it
    //! (\c RoutingFieldFloor at the reference level \c ecut[0] and the ladder's field).
    double               routingFloor = 0.0;
    //! \f$\sum_l N_x N_y N_z\f$: the raster points every level holds.
    double Points() const {double p=0.0; for (const ivec3_t& n : N) p+=double(n.x)*double(n.y)*double(n.z); return p;}
};

//! \brief The GPW density grid and its multigrid ladder, built once from k-independent inputs and shared by every block of a point.
class GpwRasterLadder
{
public:
    //! \param cell the direct lattice (its reciprocal cell spans every level's {G}).
    //! \param resolution the molecular basis's \c MakeResolution at \a resolutionEps: its density's finest and coarsest cutoffs, from
    //!        which the ladder reads the sharpest and the most diffuse pair product (\f$p=\tfrac12G^2/\ln(1/\epsilon)\f$).
    //! \param resolutionEps the tolerance \a resolution was made at (\c kResolutionEps).
    //! \param densityEcut <0 AUTO (floor \a cutoffFactor * alpha_max), 0 no DFT tier (no grid), >0 explicit Ha (warned if under the floor).
    //! \param ppSharpness the local PP's \c LocalPPSharpness (0: none known -- a bare block's ladder; V_long then files no audit row
    //!        here).  STEP 1 states it as this one number; step 2 replaces it with the PP set's own resolution answer, combined with
    //!        the basis's (the PP sharper than the orbital basis is exactly what it must size).
    //! \param cutoffFactor the AUTO floor's factor on alpha_max.
    //! \param ladderFactor the cutoff ratio between two neighbouring levels.
    //! \param rasterFields which fields the raster carries: the Hartree density only, or the XC potential too.
    //! \param tol the run's typed numerical tolerances.
    //! \param grids the point's r-grid registry, which every level's grid comes from.
    GpwRasterLadder(const UnitCell& cell, const Resolution& resolution, double resolutionEps, double densityEcut, double cutoffFactor,
                    double ladderFactor, PlaneWave::RasterFields rasterFields, const GPWTolerances& tol,
                    std::shared_ptr<qcMesh::RasterGridRegistry> grids, double ppSharpness=0.0);

    //! \brief THE SIZES this constructor would build, from the same arguments, WITHOUT building a level (\c RasterLadderSizes): the same
    //! level plan (\c PlanLevels), each level's divisions from \c PlaneWave::PredictFFTGrid.  The ladder the constructor builds is
    //! checked level by level against its own plan (it THROWS on a disagreement), so the two cannot drift.
    static RasterLadderSizes PredictSizes(const UnitCell& cell, const Resolution& resolution, double resolutionEps, double densityEcut,
                                          double cutoffFactor, double ladderFactor, PlaneWave::RasterFields rasterFields, const GPWTolerances& tol);

    //! The tolerance a ladder asks the basis's resolution at.  Any eps in (0,1) names the same pair exponents (the Gaussian answer is
    //! linear in ln(1/eps)); this one is the collocation floor's, so the round trip sits at the ulp.
    static constexpr double kResolutionEps = 1.0e-10;

    //! The density / collocation grid (level 0 of \c Levels()); null when the DFT tier is off (densityEcut 0).
    const std::shared_ptr<const PlaneWave::PW_Grid_Evaluator>& DensityGrid() const [[clang::lifetimebound]] {return itsGrid;}
    //! The ladder over the density grid (built with the ladder, never lazily).  \pre \c DensityGrid() is set.
    const RasterLevels& Levels() const [[clang::lifetimebound]];
    //! The ladder over a REQUESTED fine grid (a fit basis's): the same rule, a different reference.
    RasterLevels MakeLevels(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const;
    //! The tightest pair exponent a level at \a ecut may carry (\a finest: every pair), \a ecutRef the reference level's cutoff.
    double PairCap(double ecut, double ecutRef, bool finest) const;
    //! The HartreeOnly routing floor (a fraction of alpha_max), or <0 when the run routes every pair at the XC floor (HartreeXC).
    double RelFieldSharp() const {return itsRelFieldSharp;}
    //! \brief V_loc long's PRIVATE ladder (\c GPW_Evaluator::MakeLocalPPLong): the density ladder plus ONE top level at the sharpest
    //! pair's harmonic requirement \f$2 L\,p\beta/(p+\beta)\f$ (\f$p=2\alpha_{\max}\f$, \a lnE \f$=L=\ln(1/\epsilon)\f$) when no level
    //! reaches it, every level re-sampled at V_long's own raster demand when it exceeds the density's.  \pre \c DensityGrid() is set.
    RasterLevels MakeVlocLongLevels(double beta, double lnE) const;

    //! \brief The completion rung's shape over the reference \a grid (\c RungShape; no rung: \c HasRung() false).  The same for either
    //! \c XCRungFeed: \c Nown is the rung's own demand, \c m the multiple C would put it on -- what the facade's Auto policy weighs.
    RungShape MakeRungShape(const PlaneWave::PW_Grid_Evaluator& grid) const;
    //! The density ladder's rung shape (\c MakeRungShape over \c DensityGrid()).  \pre \c DensityGrid() is set.
    RungShape DensityRungShape() const {return MakeRungShape(*DensityGrid());}

    //! The local PP sharpness the ladder was sized with (0: none) -- a block's V_long checks its own field against it.
    double PPSharpness() const {return itsPPSharpness;}

    // --- THE LADDER REPORTS ITS OWN GRIDS (V-BS-RASTER): every answer below is a pure function of the ladder, so the facade ASKS it
    //     (never a block, never the report) and no row depends on which term happened to run.
    //! The alias exponents the rasters deliver (V_long's from its private ladder at \c PPSharpness; 0 without one).  None (all 0)
    //! when the DFT tier is off.
    RasterExponents DeliveredRasterExponents() const;
    //! The grid-audit verdicts: the density raster's, then V_long's (with a \c PPSharpness).  Empty when the DFT tier is off.
    std::vector<RasterVerdict> DeliveredRasterVerdicts() const;
    //! \brief The `grids` facts, written CURSOR-RELATIVE into the caller's open scope (the facade opens "grids"): the density-floor
    //! settings, the ladder rows (with the {G}-star count under \a group, null = {E}: no column), the local-PP and V_long
    //! settings, and the audit rows (\c auditDensity, \c auditVlocLong), each with its UNDER line on the console when it fails.
    void ReportGrids(const Symmetry::StarGroup* group) const;
    //! The same facts as console lines, for a run with no report open (\a nFunctions: the basis size the header line names).
    void PrintGrids(std::ostream& os, size_t nFunctions, const Symmetry::StarGroup* group) const;

    //! \brief THE FINEST DENSITY LEVEL'S G SET, judged against its tightest pair (lane S 2026-12-10).  The pair p = 2 alpha_max against the
    //! routing field beta (the harmonic exponent p_h, as the grid audit's) has its density's transform at \f$e^{-G^2/4p_h}\f$; a cutoff
    //! SPHERE of radius \f$G_s=\sqrt{2E_{cut}}\f$ drops the tail beyond it, and a CUBE level (\c GPWTolerances::levelCube) keeps every
    //! index of its raster, so its loss starts at the cube's inscribed radius \f$G_c=\min_i 2\pi h_i/|a_i|\f$, \f$h_i=\lfloor(N_i-1)/2\rfloor\f$.
    //! Pure: a function of the ladder.  The raster pilot judges the sphere on an eps run; a run with no target (cp2kCompat, stated
    //! levels) has only this, so the policy layer reports it.  \pre the DFT tier is on.
    struct SphereTail
    {
        double pPair=0.0, pHarmonic=0.0, ecut=0.0;   //!< the tightest pair, its harmonic exponent against the field, the finest level's cutoff
        double gSphere=0.0, sphereTail=0.0;          //!< the cutoff sphere's radius and the relative tail beyond it
        double gCube=0.0, cubeTail=0.0;              //!< the raster cube's inscribed radius and the tail beyond it
        double gNeed=0.0, tol=0.0;                   //!< the radius that holds the pair to \a tol
        bool   cube=false;                           //!< the level's G set IS the cube (else the sphere)
        bool   rung=false;                           //!< the finest level is a completion rung above L0
    };
    SphereTail DensitySphereTail(double tol=1e-6) const;

    //! \brief One rule on the cutoffFactor -> ladder path as THIS ladder applied it: what it decided, why, and the numbers (lane B 2026-12-11;
    //! user: "if all of these [the completion-level gate (cf < 16); the relative PairCap; the raster's x factor] decisions were logged on the
    //! console output (CurrentReport), then we could probably see the problem before SCF even started").  The library STATES its decisions;
    //! the policy layer files each as a \c policy row (\c SolidCalculation, where it builds a point's ladder), so no library writes a policy.
    struct Decision
    {
        std::string rule, decided, reason;
        std::vector<std::pair<std::string, double>> facts;   //!< the numbers the rule decided from (the row's detail)
        std::vector<std::pair<std::string, qchem::report::Unit>> units;   //!< the units of those facts that have one (Reporting split R4)
    };
    //! The decisions, in the order the ladder makes them: L0's cutoff, the completion level, the pair caps, the rasters, the coarse levels.
    //! \pre the DFT tier is on (a built ladder).
    std::vector<Decision> Decisions() const;

    const RasterLadderInputs& Inputs() const [[clang::lifetimebound]] {return itsInputs;}   //!< what the ladder was built from (a handed-in ladder is checked)
    //! This ladder's identity: blocks that collocate through ONE ladder (and one lattice basis) may fold their densities before the grid.
    const InstanceToken& Instance() const [[clang::lifetimebound]] {return itsInstance;}
    double CutoffFactor() const {return itsInputs.cutoffFactor;}   //!< C in the auto density floor C*alpha_max
    double LadderFactor() const {return itsInputs.ladderFactor;}   //!< the coarse-level progression factor

private:
    //! The rules alone: the members every size reads (alpha_max, the floors, the tolerances, L0's cutoff), no level built.
    struct PlanOnly {};
    GpwRasterLadder(PlanOnly, const UnitCell& cell, const Resolution& resolution, double resolutionEps, double densityEcut,
                    double cutoffFactor, double ladderFactor, PlaneWave::RasterFields rasterFields, const GPWTolerances& tol, double ppSharpness);
    //! One level as the plan states it: its cutoff, its raster (a Nyquist radius, or stated divisions when \c statedN.x > 0), and the
    //! divisions \c PredictFFTGrid gives that raster.
    struct LevelPlan
    {
        double  ecut     = 0.0;
        double  nyquistG = 0.0;
        ivec3_t statedN  = ivec3_t(0,0,0);
        ivec3_t N        = ivec3_t(0,0,0);
        bool    cube     = false;   //!< the level's {G} is its raster's whole cube (GPWTolerances::levelCube), built on N
    };
    //! L0's plan (the density grid).  \pre the DFT tier is on.
    LevelPlan PlanL0() const;
    //! \brief THE LEVEL RULE, sizes only: the levels below a reference (\a efine, \a Nfine) -- the explicit mgridEcuts list, or the
    //! factor-f progression to the diffuse floor (stopping at the degeneracy floor), and the top completion rung (B or C).  The
    //! reference itself is entry 0.  \c MakeLevels builds exactly these, and \c PredictSizes returns their sizes.
    std::vector<LevelPlan> PlanLevels(const ReciprocalLattice& recip, double efine, const ivec3_t& Nfine, size_t& nBase) const;
    //! \c MakeRungShape's rule on a reference's sizes (no evaluator).
    RungShape RungShapeOf(const ReciprocalLattice& recip, double efine, const ivec3_t& N0) const;
    std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> MakeLevel(const ReciprocalLattice& recip, double ecut, double pCap, double x) const;
    //! Build \a plan's level, and check its divisions against the plan's (THROWS on a disagreement: the predictor drifted).
    std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> BuildLevel(const ReciprocalLattice& recip, const LevelPlan& plan) const;

    RasterLadderInputs itsInputs;
    UnitCell      itsCell;          //!< the direct cell (the audits' raster Nyquist radius)
    double        itsPPSharpness=0.0;
    //! The sharpest and the most diffuse FUNCTION exponents, read off the basis's resolution: half its sharpest / most diffuse pair
    //! product.  The ladder's arithmetic (the floor C*alpha_max, the pair caps, the field floors) is written in them.
    double        itsAlphaMax, itsAlphaMin;
    double        itsRelCutoffSafety;   //!< the run's GPWTolerances::relCutoffSafety (EMPIRICAL, record at kRelCutoffSafety)
    double        itsLadderFactor;
    double        itsRelFieldSharp=-1.0;
    GPWTolerances itsTol;
    double        itsL0Ecut=0.0;    //!< L0's cutoff (the auto floor, or the stated densityEcut); 0: the DFT tier is off
    bool          itsL0Rung=false;  //!< a completion rung sits above L0 (L0's pair cap is then the relative rule's, not every pair's)
    //! The point's r-grid registry (GridOwnershipDesign S3b): every level's r-grid object comes from it, so a level on a raster another
    //! ladder (a pilot reference, a V_loc long sub-ladder) already holds shares that object.  Required, never null.
    //! The point's r-grid registry the levels' r-grid objects come from.  DEMANDED by a ladder with a density tier (the constructor
    //! refuses a null one); a ladder with none (densityEcut 0: the analytic vet, an A1 fit block) builds no raster and may carry none.
    std::shared_ptr<qcMesh::RasterGridRegistry> itsGrids;
    qcMesh::RasterGridRegistry& Grids() const;   //!< \c itsGrids, or a throw naming the missing registry
    std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> itsGrid;
    RasterLevels  itsLevels;
    InstanceToken itsInstance;
};

//! \brief Build a ladder over \a cell from \a mol's one Gaussian orbital block (its \c MakeResolution).  The one place a ladder is made
//! from a molecular basis: \c BasisSet::Lattice::MakeRasterLadder (per geometry point) and a bare block's convenience ctor both call it.
//! Throws if \a mol has more than one orbital block, or none that is Gaussian.
//! \a grids: the point's r-grid registry, DEMANDED by a ladder with a density tier (null throws): its levels' r-grid objects come from it.  A caller that is its own point
//! (a unit test, a bare block) makes one.
std::shared_ptr<const GpwRasterLadder> MakeRasterLadder(const UnitCell& cell, const Real_BS& mol, const RasterLadderInputs& in,
                                                        std::shared_ptr<qcMesh::RasterGridRegistry> grids, double ppSharpness=0.0);
//! \brief The SIZES \c MakeRasterLadder would build (\c GpwRasterLadder::PredictSizes), from the same inputs, building no level.
RasterLadderSizes PredictRasterLadderSizes(const UnitCell& cell, const Real_BS& mol, const RasterLadderInputs& in);

//! \brief One primitive pair as the router sees it: p = alpha_i + alpha_j (bohr^-2) and its routing degree L (each side's ExponentSet's
//! largest l: a set pair walks one cube for all its members, so its level is the set pair's, \c NR_Evaluator::RoutingDegrees).
struct PrimitivePairClass
{
    double p = 0.0;
    int    L = 0;
    bool operator==(const PrimitivePairClass&) const = default;
};
//! \brief The DISTINCT primitive pairs of \a mol's one orbital block, as the pair router seats them (lane H 2026-12-22, for policy
//! PairRoutingNearNull's per-pair check): over every pair of its atom-centred LMultiplets (any two centres, the level does not read the
//! distance), every primitive exponent pair, deduplicated on (p, L).  Read through the block's \c AoLMultipletSource face; THROWS if the
//! block has none or carries no exponents (not Gaussian), or \a mol has more than one orbital block.
std::vector<PrimitivePairClass> PrimitivePairSpectrum(const Real_BS& mol);

//! One diagnostic line for any stored grid: FFT divisions, Ecut, nG and the spectral extent |G|min / |G|max (also printed by the fit
//! factories for the grid they wrap).
std::ostream& PrintGrid(std::ostream& os, const std::string& tag, const PlaneWave::PW_Grid_Evaluator& g);

} // namespace qchem::BasisSet::Gaussian
