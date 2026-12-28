// File: BasisSet/Gaussian/Lattice/GPW_Evaluator.C  Gaussian-And-Plane-Waves orbital evaluator.
//! \file BasisSet/Gaussian/Lattice/GPW_Evaluator.C
//! \brief Gaussian-And-Plane-Waves orbital evaluator.
//! \ingroup qcGaussian_BS
//
// The GPW sibling of PlaneWave::PW_Evaluator (BasisSet/PlaneWave/Evaluators): a periodic ORBITAL evaluator whose
// orbitals are GAUSSIANS (compact, good for core/valence) instead of plane waves, standing on a lattice.  It
// satisfies the SAME isLattice_1E_Evaluator concept, so the SAME Lattice::Orbital_1E_IBS<E> mixin builds the concrete
// GPW_IBS -- "GPW is a new evaluator, not a new IBS" (doc/MolecularPP_HarmonizationRound2.md section 2.5).
//
// The genuinely-new numerics of GPW's 1E tier are the PERIODIC Gaussian two-centre integrals -- the Bloch
// lattice sums  M_ij = Sum_R e^{ik.R} <chi_i | O | chi_j(.-R)>.  Rather than re-derive them, this evaluator
// DELEGATES them to the molecular Gaussian basis, which already owns the analytic McMurchie-Davidson kernels
// and GaussianRF::AtCenter (place a radial at an image): it holds a molecular orbital basis built over the
// cell's atoms and asks it the ONE high-level question Gaussian::LatticeSum1E poses -- "sum these two-centre
// integrals over these lattice translations."  The Gaussian internals stay encapsulated on the molecular
// side; this evaluator only supplies the lattice geometry (the translation set from the cell) and complexifies
// the result.  No exponents or radials ever cross this seam (the GPW engine holds an ABSTRACT basis, even now that it lives in the Gaussian library -- TaxonomyPlan 1b).
//
// SCOPE (first increment): the GAMMA point (k=0).  The lattice sums are real (rsmat_t from the molecular side,
// widened to chmat_t here); general-k Bloch phases, the DFT tier (isLattice_DFT_Evaluator: Hartree/XC by
// collocation) and a rigorous periodic nuclear attraction (Ewald) are later increments.
export module qchem.BasisSet.Gaussian.Lattice.GPW_Evaluator;
import std.compat;
export import qchem.BasisSet.KFoldable;   // KFoldTerm (the k-fold of the pullbacks)
export import qchem.BasisSet.Gaussian.Lattice.GPWTolerances;   // the typed tolerances (D-ENV step 5)
export import qchem.BasisSet.Gaussian.Lattice.RasterLadder;    // GpwRasterLadder: the density grid + its levels, shared by every block (V-BS-RASTER)
export import qchem.BasisSet.PlaneWave.Evaluators; // PlaneWave::PW_Grid_Evaluator + RasterFields
                                                       // (re-exported: RasterFields is a public knob; the raster itself is GPWTolerances::rasterX, C2 step 3)
export import qchem.BasisSet.Gaussian.Lattice.GPW_OrbitalCore;   // the block's grid-free tables (S4b; the block owns them since S4c step 4)
export import qchem.BasisSet.Gaussian.Lattice.LocalPPLongStore;   // the point's shared V_loc long matrices (MakeLocalPPLong's store)
export import qchem.BasisSet.Gaussian.Lattice.LatticeScreener;   // LatticeScreener + MakeLatticeScreener: the ctor's injected screener (V-SCREENER-ON-BASIS)
import qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;       // Gaussian::LatticeSum1E (the periodic-1E capability we call)
import qchem.BasisSet.Orbital_PP_IBS;              // SpeciesRadialField / SpeciesProjectorSet(_R): the species-field arguments (V1.2)
import qchem.BasisSet.AtomCentredSet;              // AtomCentredSet_Gaussian (the +U projector functions, HubbardProjectorPlan D2)
export import qchem.Mesh.Maker;                    // qcMesh::MeshParams + MeshMaker (the PP-quadrature mesh, built over the cell; ctor arg)
import qchem.BasisSet;                             // Real_BS (the molecular Gaussian basis we own)
import qchem.BasisSet.Orbital_1E_IBS;              // Real_OIBS (its orbital block: op()/Gradient/size)
export import qchem.BasisSet.PointImages;      // PointImages: the k-independent images of my molecular block (shared Φ)
export import qchem.BasisSet.PairProjection;   // PairProjection<dcmplx>, ΔG_Map
export import qchem.Symmetry.Lattice_3D.SpaceGroup;   // DirectOp, ReciprocalOp
export import qchem.Symmetry.StarGroup;   // StarGroup: the imposed group the T1 {G}-star fold asks (the ctor's group param)
import qchem.UnitCell;                             // UnitCell (the direct lattice; ToCartesian)
import qchem.Structure;                            // Structure (the nuclear-attraction centres)
import qchem.Types;                                // rvec3_t, cvec_t, cvec3vec_t, chmat_t, rmat_t
import qchem.Outcome;                              // OneElectronPullback's refusal
import qchem.AutoDiff;                                   // AutoDiff::NoGradient
import qchem.Parallel;                             // LazyLock (the transition ladders, filled from outer-loop workers)

export namespace qchem::BasisSet::Gaussian
{

// The two grid POLICY knobs a GPW block takes are the plane-wave engine's (the density fit IS a PW fit);
// re-exported here so a GPW client names them where it names the block (the export import above).
using PlaneWave::RasterFields;

//! \brief The GPW orbital evaluator: Gaussian orbitals on a lattice at a k-point (Gamma this increment).  Owns
//! the molecular Gaussian basis built over the cell's atoms and reaches its periodic-1E capability
//! (\c Gaussian::LatticeSum1E) by an abstract cross-cast; supplies the lattice translation set from the cell.
//! Satisfies \c isLattice_1E_Evaluator, so the \c Lattice::Orbital_1E_IBS mixin drives the concrete \c GPW_IBS.
class GPW_Evaluator
{
public:
    //! \param mol   the molecular Gaussian orbital basis built over \a cell's atoms (kept alive here); its one
    //!              orbital block must realise \c Gaussian::LatticeSum1E (a PG Gaussian basis does).
    //! \param cell  the direct lattice (source of the cell geometry + the reciprocal cell).
    //! \param fallback the rules of the ONE raster the block owns, for a pseudopotential with no closed Gaussian form (\c GpwFallbackRaster).
    //!              The block holds NO ladder (GridOwnershipDesign S4c step 3): the density/collocation grid and its levels are the FIT's
    //!              (\c CollocationRecipeSource), so one block serves every recipe over the same functions.
    //! \param kFrac fractional crystal momentum (fractional reciprocal coords; \f$\Gamma=0\f$).
    //! \param kIsReal is \a kFrac a TRIM point (Bloch phases exactly \f$\pm1\f$, block real)?  A FACT pried
    //!              out of the Bloch irrep (\c Symmetry::IsReal(), exact integer arithmetic) by the caller,
    //!              exactly like \a kFrac itself is \c Getk(irrep) -- this evaluator never re-derives
    //!              realness from the float k (doc/RealComplexPlan.md Step 1).  Must match \a kFrac.
    //! \param homeCellOnly  the FINITE-molecule MODE: no lattice images anywhere (1E matrices == the finite
    //!              molecule's; KB bra = the raw home orbital) -- the molecule-in-a-periodic-box configuration
    //!              the finite==lattice gates compare against.  A MODE, not a radius: in the periodic mode
    //!              (default) every lattice sum is an \f$\varepsilon\f$-CONVERGED SERIES enumerated internally
    //!              per LMultiplet pair -- THERE IS NO CUT in r SPACE, and no radius parameter exists
    //!              (user pin; doc/Pins.md pin 1).
    //! \param group  the run's IMPOSED density group (\f$\{W|\tau\}\f$) -- §3 policy-gated (doc/SymmetryUpgradePlan.md):
    //!              \c GPW_IBS passes it only when the caller asserted imposition (imposeSymmetry); null -- stated -- on a free run,
    //!              which is the trivial group {E}.  Asked (\c StarGroup::EvaluateOnGStars) by the T1 {G}-star reduced
    //!              structure-factor assembly (\c MakeLocalPP / \c MakeLocalPPLong -- exact for the static \f$V_{loc}\f$ by
    //!              construction: the ops were detected from these very atoms); no op list reaches the evaluator (Star-average
    //!              remainder (a), 2026-11-18).  A ctor argument with NO default since D4 (was the setter SetSymmetryOps): the
    //!              factory gathers the group, so a caller that forgets it is a compile error, never a silently free evaluator.
    //! \param meshMaker  builds the separable PP's fallback quadrature over \a cell (a projector model with no closed-Gaussian face, at the
    //!              recipe only this evaluator knows, \c PPMeshParams).  DEMANDED, never null (V-MESH-FACTORY §4.4 (ii), user 2026-11-21).
    //! \param tol  the typed numerical tolerances (D-ENV step 5; was env reads inside).
    //! \param screener  the collocation screener, built by the run's setup (D-aware, or CP2K's geometry-only: policy.dAwareScreen) and
    //!              shared by every k-block (OOD-SOLID V-SCREENER-ON-BASIS: the evaluator no longer CHOOSES it).  DEMANDED, never null;
    //!              its \c Floor() must be \a tol's \c densityEps (the box task list is enumerated there), or this throws.
    //! \param streamFold  the T3 stream fold this block collocates under: built by the factory for an imposed Γ-only run
    //!              (\c StreamFoldable::MakeStreamFold), null = a free run (OOD-SOLID V-SYMOPS-ON-BASIS: it was state armed onto the shared basis).
    GPW_Evaluator(std::shared_ptr<const Real_BS> mol, const UnitCell& cell, std::shared_ptr<const qcMesh::MeshMaker> meshMaker,
                  GpwFallbackRaster fallback, const rvec3_t& kFrac, bool kIsReal,
                  bool homeCellOnly,
                  std::shared_ptr<const Symmetry::StarGroup> group,   // NO default: a forgotten one must not build a free evaluator
                  const GPWTolerances& tol,
                  std::shared_ptr<const Gaussian::LatticeScreener> screener,
                  std::shared_ptr<const Gaussian::StreamFold> streamFold);
    //! Polymorphic (reached by the Lattice::*_IBS mixins' Cast() cross-cast); out of line as the key function.
    virtual ~GPW_Evaluator();

    // --- isLattice_1E_Evaluator surface (exact signatures the concept demands) ---
    size_t     size()                          const {return itsN;}
    cvec_t     Eval(const rvec3_t& r)          const;   //!< \f$\sum_R e^{ik\cdot R}\chi_i(r-R)\f$ (real at \f$\Gamma\f$)
    cvec3vec_t EvalGradient(const rvec3_t& r)  const;   //!< \f$\sum_R e^{ik\cdot R}\nabla\chi_i(r-R)\f$
    //! \brief \c Eval on a POINT SET, as an (npts x n) table -- the \f$\Phi\f$ build's entry point
    //! (\c Lattice::Irrep_IBS routes \c VectorFunction's point-set op here when the evaluator has this).
    //! It DELEGATES the image sum to the molecular seam (\c LatticeSum1E::BlochPointValues) instead of
    //! running it here, which is what lets a TRANSFORMED basis apply its transform once per POINT rather
    //! than once per image -- impossible from this side, which holds an abstract basis (OpenWork Step 3).
    mat_t<dcmplx> EvalMany(const rvec3vec_t& pts) const;
    //! \brief \c EvalGradient on a POINT SET, one (npts x n) table per direction: \c EvalMany's twin, delegating to
    //! \c LatticeCollocation::BlochPointGradients (the images and reach screens of the \f$\Phi\f$ table; a view transforms once per point).
    std::array<mat_t<dcmplx>,3> EvalGradientMany(const rvec3vec_t& pts) const;
    //! \name THE SHARED-Φ FACE's engine side (\c BasisSet::BlochImageSource, lane S 2026-11-19): \c EvalMany's image sum split at the phase.
    //! The images are the molecular block's (k-independent, so every k-block over it shares one record); the phases are mine.
    //!@{
    bool CanMakePointImages() const {return !itsHomeOnly;}
    const InstanceToken& ImageSource() const;
    PointImages MakePointImages(const rvec3vec_t& pts) const;   //!< THROWS in the home-only mode (no images)
    std::array<PointImages,3> MakePointGradientImages(const rvec3vec_t& pts) const;   //!< the gradient's, one record per direction
    cvec_t ImagePhases(const PointImages& images) const;
    //!@}
    chmat_t    OverlapMatrix()                 const;   //!< \f$\sum_R\langle i|j(\cdot-R)\rangle\f$
    chmat_t    KineticMatrix()                 const;   //!< \f$\sum_R\langle i|-\nabla^2|j(\cdot-R)\rangle\f$ (no 1/2)
    chmat_t    NuclearMatrix(const Structure* cl) const;//!< \f$\sum_R\langle i|\sum_c -Z_c/|r-R_c||j(\cdot-R)\rangle\f$
    //! THE DERIVATIVES of \c OverlapMatrix (\a which 0) and \c KineticMatrix (\a which 1) at the adjoint \a Abar, beside them
    //! (GeometryOptimizationPlan §13.2; doc/Records/CellHalf_Design.md §5): the per-site gradient and the image virial, the molecular seam's
    //! \c LatticeSum1E::MakeLattice…Pullback at this block's phase and cell.  The home-only MODE refuses (its matrices are the finite
    //! molecule's, which have no cell to strain).  CLIENT: \c Lattice::Orbital_1E_IBS's overlap and kinetic pullbacks and virials.
    bool CanOneElectronPullback() const {return !itsHomeOnly;}
    //! \c LatticeCollocation::BlochPointPullback at this block's phase and cell (the δ XC quadrature's derivative; READY 4).
    Gaussian::LatticeCollocation::PointPullback PointSetPullback(const rvec3vec_t& pts, const rvec_t& c, const chmat_t& D, const Structure* st) const;
    //! \c LatticeCollocation::BlochPointPullbackGGA at this block's phase and cell (the GGA δ XC quadrature's derivative; GGA stage 5c).
    Gaussian::LatticeCollocation::PointPullback PointSetPullbackGGA(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b, const chmat_t& D,
                                                                    const Structure* st) const;
    //! The k-fold domain (BasisSet::IrrepFold / KFoldable, carried by PairProjection::fold): my lattice basis's instance serial, and 0.  The
    //! block holds no ladder (S4c step 3), and every fold groups projections against ONE fit (\c MakeFoldedForward), so the fit pins the raster.
    std::array<uint64_t,2> FoldDomain() const;
    //! My Bloch phase on \a n (\c CellPhase's value): what a fold lead applies to my D (BasisSet::KFoldable::FoldPhase).
    dcmplx FoldPhase(const ivec3_t& n) const;
    //! \c PointSetPullback for SEVERAL blocks of my fold domain at once (\c LatticeCollocation::BlochPointPullbackFolded, each term's
    //! own phase).  THROWS if a term is outside my domain: the caller groups by domain.
    Gaussian::LatticeCollocation::PointPullback PointSetPullbackFolded(const rvec3vec_t& pts, const rvec_t& c,
                                                                       const std::vector<KFoldTerm>& terms, const Structure* st) const;
    //! \c PointSetPullbackGGA for several blocks of my fold domain at once (\c LatticeCollocation::BlochPointPullbackGGAFolded), at one
    //! field {\a c, \a b}.  THROWS as \c PointSetPullbackFolded.
    Gaussian::LatticeCollocation::PointPullback PointSetPullbackGGAFolded(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b,
                                                                          const std::vector<KFoldTerm>& terms, const Structure* st) const;
    //! The lattice overlap (\a which 0) or kinetic (1) pullback and image virial, the density entering as its PAIR WEIGHTS \a w (user
    //! rulings 2026-12-19, V-BLOCK-DENSITY-SEAL; the Pulay leg's energy-weighted W the same way, "same ruling for the overlap pullback").
    Outcome<Gaussian::LatticeSum1E::GeometryPullback,AutoDiff::NoGradient> OneElectronPullback(int which, const PairWeights& w, const Structure* st) const;

    // --- isLattice_DFT_Evaluator surface: the DFT tier by COLLOCATION on the density grid (the genuinely-new GPW
    //     primitive).  All three route through the held PlaneWave::PW_Grid_Evaluator (its {r}/{G}/FFT/Poisson). ---
    //! \brief Coulomb 3-centre tensor.  The per-column WEIGHT is the OVERLAP-metric (single-\f$r\f$) Fourier
    //! coefficient of the orbital product, \f$W_c(i,j)=\tfrac1\Omega\int\chi_i(r)\chi_j(r)\,e^{-iG_c\cdot r}\,d^3r\f$
    //! (\c ONE integration variable -- it is the collocated product FT, i.e. the density-side of the two-electron
    //! integral).  The SECOND electron coordinate and the \f$1/r_{12}\f$ live in the per-column diagonal Poisson
    //! kernel \f$4\pi/|G_c|^2\f$ (the \f$r_2\f$ integral \f$\int e^{iG_c\cdot r_2}/r_{12}\f$ in reciprocal space).
    //! So the full two-electron Coulomb is \c weight\f$\times\f$\c kernel, factorised through G-space -- never a
    //! 2-\f$r\f$ integral.  Density contracts \f$D\f$ against this via \c Contract.
    //! \brief Overlap 3-centre tensor: the same single-\f$r\f$ weight \f$W_c(i,j)\f$, EMPTY kernel -- the density's
    //! Fourier coefficient \f$\tilde\rho(G_c)=\sum_{ij}D_{ij}W_c(i,j)\f$ (no Poisson).
    //! \brief The two tables over the fit grid \a grid (the block has no grid of its own: S4c step 3).
    //! The tensor columns are \a grid's \f$\{G\}\f$ and the collocation multi-grid ladder derives from \a grid --
    //! so the fit-basis GRID/\f$\{G\}\f$ policy (set by \c CreateCD/VxcFitBasisSet) is HONOURED, not silently
    //! overridden by the block's own grid.  These are the seam \c GPW_IBS::MakeRepulsion3C/MakeOverlap3C call
    //! with the requested fit basis's grid.  (doc/GPWPlan §0e -- "return the requested table".)
    //! \a ladder is the FIT's (\c CollocationRecipeSource, GridOwnershipDesign S4c): the levels and their routing rules are made from it.
    PairProjection<dcmplx>  Repulsion3CTensor(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid, const GpwRasterLadder& ladder) const;
    PairProjection<dcmplx>  Overlap3CTensor  (std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid, const GpwRasterLadder& ladder) const;
    //! \brief THROWS unless \a ladder was built at this block's tolerances (a block at other pair-loop tolerances is another block; S4c step 3).
    void RequireCompatibleLadder(const GpwRasterLadder& ladder, const char* who) const;
    //! \brief The potential->KS-matrix bridge (collocation's EXACT adjoint): \f$\langle\chi_i^k|V|\chi_j^k\rangle\f$
    //! by the ANALYTIC per-pair integrate-back (\c Gaussian::LatticeSum1E::IntegratePotential) on the REL_CUTOFF
    //! multi-grid ladder -- \a Vtilde is restricted to each level's own \f$\{G\}\f$ (a SPECTRAL low-pass, no
    //! ringing), inverse-FFT'd to that level's grid, and each orbital pair gathers on the coarsest level that
    //! resolves its product exponent.  Only \f$V\f$ is ever sampled (weighted by the analytic Gaussians), so a
    //! diffuse pair on its matched coarse grid is accurate -- including against the SHARP local PP (the pair's
    //! own bandwidth bounds what it can sense of \f$V\f$).  Reached by the PW-term applyAdjoint closures, NOT by
    //! the lattice spec (a G-lookup bridge is a fit-family fact, TaxonomyPlan §1.7).  (The CP2K analytic method, doc/GPWPlan.md §0 -- replaces the
    //! sampled \c PhiOnGrid dense/patched/multigrid integrate-backs.)
    //! \a lev: the levels to integrate on (a fit ladder's \c Levels(); the block has none of its own, S4c step 3).
    chmat_t OverlapMatrix(const std::function<dcmplx(const ivec3_t&)>& Vtilde, const RasterLevels& lev) const;

    // --- Real-space external (pseudo)potential assembly: the GPW external term.  Unlike the plane-wave
    //     basis (G-space form factors, which Gaussians cannot supply) GPW quadratures the pseudopotential in
    //     REAL SPACE against its Gaussians on the cell's uniform integration mesh -- the SAME machinery the
    //     molecular PP_Local/PP_NonLocal terms use (qcMesh::MatrixOverlap / Overlap), so a Gaussian-in-a-box
    //     GPW run reproduces the finite molecular PP matrices.  At \f$\Gamma\f$ the matrices are real (widened
    //     to complex).  These realise Integrals_Pseudo<dcmplx> on GPW_IBS -> the whole Ham_PW_DFT drives GPW.
    //! \brief Local PP matrix, assembled in G-SPACE from the analytic form factor -- IDENTICALLY to the
    //! plane-wave path (\c PlaneWave::PW_Evaluator::LocalPotentialMatrix), so GPW inherits the PW G=0 / alignment
    //! convention exactly.  \f$\langle\chi_i|V_{loc}|\chi_j\rangle=\langle\chi_i|\tilde V|\chi_j\rangle\f$ with
    //! \f$\tilde V(\Delta G)=\tfrac1\Omega\sum_a v_{loc}(Z_a,|\Delta G|^2)e^{-i\Delta G\cdot\tau_a}\f$,
    //! \f$\Delta G=0\f$ DROPPED (the ill-defined \f$-Z_{ion}/r\f$ cell-mean; carried by \c FormFactorG0
    //! alignment + Ewald background).  Assembled via \c OverlapMatrix (the collocation adjoint reconstructs
    //! \f$V_{loc}(r)\f$ on the density grid, band-limited to \c densityEcut, then quadratures it) -- so it is
    //! box-INDEPENDENT (unlike a real-space quadrature of the raw \f$V_{loc}\f$, whose Coulomb-tail cell-mean
    //! drifts with box size).  The KB nonlocal stays real-space (localized, no G=0 issue): see \c MakeSeparablePP.
    //! Which piece of the local PP a \c MakeLocalPP sweep assembles (the CP2K split, doc/GPWPlan.md 0e-PP):
    //! the FULL \f$V_{loc}\f$, its LONG (softened-Coulomb / deep-well) part, or its SHORT (compact
    //! poly-Gaussian) remainder.  All three route through the SAME sharp-field sweep, so \c Short+\c Long ==
    //! \c Full matrix-for-matrix (the sweep is linear in the form factor) -- the split relocates the LONG
    //! part's ENERGY into the Hartree term without changing the assembled matrices.  The sweep runs on the
    //! FULL ladder with the ABSOLUTE pair->level rule \f$e_{cut}\ge\kappa(\alpha_i+\alpha_j)\f$
    //! (\f$\kappa=30\f$ Ha, \f$e^{-\kappa/2}\f$ pair tails -- CP2K's \c REL_CUTOFF), which makes each
    //! piece STANDALONE-exact (no long/short cancellation partner needed; doc/GPWPlan.md 0e-PP step (a)).
    //! \a lev: the levels the sweep runs on -- the fit's ladder's for the LONG and FULL ranges (the long range is sampled on the run's
    //! density raster), the block's fallback ladder for a non-Gaussian SHORT range (\c GpwFallbackRaster).
    chmat_t MakeLocalPP    (const Structure* cl, const SpeciesRadialField& loc, const RasterLevels& lev,
                            FieldRange part=FieldRange::Full) const;
    //! \brief The LONG-range (softened-Coulomb) local-PP matrix \f$\langle i|V_{long}|j\rangle\f$, folded into
    //! the Hartree Poisson by \c PW_Hartree (doc/GPWPlan.md 0e-PP).  Convenience for \c MakeLocalPP(Long).
    //! \param cl     the structure: its atoms are the potential's sites.
    //! \param loc    the per-species local pseudopotential.
    //! \param store  the point's shared V_loc long matrices (GridOwnershipDesign S3): when non-null the matrix is looked up by the
    //!               assembly's CONTENT (\c LocalPPLongContent) under \a block, and built only on a miss.  null = build here.
    //! \param block  the asking block's key within the store (its symmetry ordering key and label); unused without a store.
    //! \param ladder the FIT's raster ladder (GridOwnershipDesign S4c step 2: the long range is sampled on the raster the caller's density fit
    //!               carries, not on one the block holds).  Its tolerances must be this block's (a block at other pair-loop tolerances is another block).
    chmat_t MakeLocalPPLong(const Structure* cl, const SpeciesRadialField& loc, const GpwRasterLadder& ladder, LocalPPLongStore* store=nullptr,
                            const std::string& block={}) const;
    //! \brief The SHORT-range (compact poly \f$\times\f$ Gaussian) local-PP matrix \f$\langle i|V_{short}|j\rangle\f$.
    //! ANALYTIC when the model exposes its short part in closed Gaussian form (\c SpeciesRadialField_Gaussian): a
    //! lattice-summed 3-centre \c Overlap3C (\c LatticeSum1E::MakeLocalGaussian), NO grid sweep -- the
    //! increment-2 cost win (doc/GPWPlan.md 0e-PP).  Falls back to the grid sweep (\c MakeLocalPP(Short)) for a
    //! model without the closed-Gaussian face, on the block's fallback ladder (sized from the basis's floor, D2 (a)).
    chmat_t MakeLocalPPShort(const Structure* cl, const SpeciesRadialField& loc) const;
    //! \brief KB separable nonlocal matrix \f$\sum_{a,p,m}D_p|b\rangle\langle b|\f$ with the projection vector
    //! \f$b_i=\langle\chi_i|\beta_p(|r-R_a|)Y_{lm}\rangle\f$ (mesh quadrature).  Real symmetric at \f$\Gamma\f$.
    //! == the sum over \c MakeSeparablePPByL's channels.
    chmat_t MakeSeparablePP(const Structure* cl, const SpeciesProjectorSet_R& sep) const;
    //! \brief The per-angular-channel decomposition of \c MakeSeparablePP: one matrix per projector l,
    //! summing exactly to the full \f$V_{NL}\f$ (the l loop is the SAME assembly, accumulated per channel).
    //! Diagnostic face for \f$E_{NL}^{(l)}\f$ (doc/SphericalLatticePlan.md I0).
    std::map<int,chmat_t> MakeSeparablePPByL(const Structure* cl, const SpeciesProjectorSet_R& sep) const;
    //! \brief THE DERIVATIVES of the PP matrices beside them (GeometryOptimizationPlan §13.2; doc/Records/CellHalf_Design.md §5; lane B
    //! 2026-11-19): for the Hermitian \a D, the per-site gradient and the virial of \f$E=\mathrm{Re\,Tr}(DM)\f$ at fixed D and fractional k,
    //! M = \c MakeLocalPPShort or \c MakeSeparablePP.  Each is a lattice Enzyme walk over the energy's own images (\c LatticeSum1E's
    //! \c MakeLatticeLocalGaussianPullback / \c MakeLatticeOverlapPullback).  Both need the CLOSED-GAUSSIAN form of the field (the grid
    //! fallbacks would move with their meshes) and a lattice (the home-only mode's matrices are the finite molecule's, with no cell): the
    //! \c Can answers say so before a \c Make refuses.  The LONG range is the custom-ladder gather's pullback plus the field's own
    //! structure-factor (and, for the virial, its explicit cell) dependence; its virial also needs the field's q-slope.
    //! CLIENT: \c tGPW_IBS's species-field and projector pullbacks and virials.
    bool CanPullbackLocalPP(const SpeciesRadialField& loc, FieldRange r) const;
    bool CanPullbackSeparablePP(const SpeciesProjectorSet& sep) const;
    //! \a virial: which half a LONG-range answer computes (its gradient and its virial are separate gathers; the short walk gives both).
    bool CanVirialLocalPP(const SpeciesRadialField& loc, FieldRange r) const;
    //! The local PP's density enters as its PAIR WEIGHTS \a w (user rulings 2026-12-19); the projectors keep a D (ruling (b)).
    //! \a ladder: the fit's, for the LONG range (as \c MakeLocalPPLong); null for the short range.
    Outcome<Gaussian::LatticeSum1E::GeometryPullback,AutoDiff::NoGradient> LocalPPPullback(const Structure* cl, const SpeciesRadialField& loc,
                                                                                    FieldRange r, const GpwRasterLadder* ladder, const PairWeights& w,
                                                                                    bool virial=false) const;
    Outcome<Gaussian::LatticeSum1E::GeometryPullback,AutoDiff::NoGradient> SeparablePPPullback(const Structure* cl, const SpeciesProjectorSet& sep,
                                                                                        const chmat_t& D) const;
    //! \brief The overlap of every Bloch orbital with every function of an atom-centred set (HubbardProjectorPlan
    //! D2): \f$B_{i,(M,m)}=\sum_Re^{ik\cdot R}\langle\chi_i|R_MY_{lm}(\cdot-C_M-R)\rangle\f$, \f$n\times\f$ \c NumFunctions(),
    //! analytic -- the SAME per-function seam the KB projections use (\c ProjectOntoGaussianYlm).
    mat_t<dcmplx> MakeAtomCentredOverlap(const AtomCentredSet_Gaussian& set) const;
    //! \brief The set's own Bloch overlap \f$O_{ab}=\sum_Re^{ik\cdot R}\langle\chi_a|\chi_b(\cdot-R)\rangle\f$ (D3), from the
    //! engine's pair kernel (\c LatticeSum1E::MakeOverlap(phase,A,g,h)); the orbitals do not enter.
    chmat_t MakeSetOverlap(const AtomCentredSet_Gaussian& set) const;
    //! \brief THE DERIVATIVE of \c MakeAtomCentredOverlap (the +U force and stress, lane A 2026-12-01): \f$E=\mathrm{Re}\sum\overline{G}\,B\f$
    //! at the fixed weight \a G, its gradient per atom of \a cl and its virial in ONE walk -- each column's radial terms through the lattice
    //! overlap pullback, exactly as \c SeparablePPPullback walks the KB columns, manifold \f$M\f$'s terms on atom \a centreAtom[M].
    //! Refuses a home-only block and a set without the closed-Gaussian face.
    bool CanPullbackAtomCentredOverlap(const AtomCentredSet& set) const;
    Outcome<Gaussian::LatticeSum1E::GeometryPullback,AutoDiff::NoGradient> AtomCentredOverlapPullback(const Structure* cl, const AtomCentredSet& set,
                                                                                                const std::vector<size_t>& centreAtom,
                                                                                                const mat_t<dcmplx>& G) const;


    // (The grid diagnostics -- the console lines, the run report's `grids` facts and audits, the delivered alias exponents -- are the
    //  LADDER's: GpwRasterLadder::PrintGrids / ReportGrids / DeliveredRasterExponents / DeliveredRasterVerdicts, V-BS-RASTER.)

    //! Cache-key fragment: the molecular basis's ID + \f$k\f$ + cell + mode + fold + tolerances.  No grid: the block holds none (S4c step 3),
    //! and every grid-dependent value is keyed by the fit it was built against.
    std::string IDFragment() const;

    //! The direct cell (geometry accessor -- the XC-quadrature factory needs the cell matrix the
    //! crystal ops act in).
    const UnitCell& Cell() const [[clang::lifetimebound]] {return itsCell;}
    //! The molecular block these Bloch sums are built over -- for a consumer that needs its LMULTIPLET layout
    //! (the AoLMultipletSource face on the Bloch block forwards here; +U manifolds, 2026-09-19).
    const Real_OIBS& MolecularBlock() const [[clang::lifetimebound]] {return *itsOrb;}

    // --- THE TRANSITION PAIR (doc/LinearResponsePlan.md §3d B2): the (k+q, k) siblings of the four ground-state
    //     closures, over the fit grid \a grid (its ladder cached under \a key, the fit basis's content ID).  This
    //     block is the KET; the bra is any block over the same molecular AOs (the caller checks \c TransitionID).
    //     Built on the B1 kernel (\c Gaussian::TransitionCollocation): geometry-only screen, never folded, never
    //     memoised (every transition density is new).  \a dD is bra x ket; \a q fractional. ---
    //! The identity of the AO set these Bloch functions are built over (the molecular block + the cell).
    std::string TransitionID() const;
    //! \f$\delta V_H(G+q)\f$ on \a grid's ball: collocate the periodic part per level, FFT, nested combine,
    //! \f$4\pi/|G+q|^2\f$ (G = 0 kept iff q != 0).
    ΔGq_Map       TransitionRepulsionField(const std::string& key, const PlaneWave::PW_Grid_Evaluator& grid, const GpwRasterLadder& ladder,
                                           const mat_t<dcmplx>& dD, const rvec3_t& q) const;
    //! Its exact adjoint: restrict \a V to each level's \f$\{G\}\f$, complex inverse FFT, analytic gather.
    mat_t<dcmplx> TransitionPotentialField(const std::string& key, const PlaneWave::PW_Grid_Evaluator& grid, const GpwRasterLadder& ladder,
                                           const ΔGq_Map& V) const;
    //! The periodic part \f$e^{-iq\cdot r}\delta\rho\f$ on \a grid's raster: level 0 raw, the rest spectrally transferred.
    cvec_t        TransitionRawField      (const std::string& key, const PlaneWave::PW_Grid_Evaluator& grid, const GpwRasterLadder& ladder,
                                           const mat_t<dcmplx>& dD, const rvec3_t& q) const;
    //! Its exact transpose for a periodic \a v on the raster.
    mat_t<dcmplx> TransitionRawAdjoint    (const std::string& key, const PlaneWave::PW_Grid_Evaluator& grid, const GpwRasterLadder& ladder,
                                           const cvec_t& v, const rvec3_t& q) const;
    //! My grid-free tables (S4b; owned by this block since S4c step 4).  CLIENT: the block (\c tGPW_IBS::KBChannels hands its shared channels
    //! out without a copy) and the point's block set's census (\c Lattice::GPW_PointBlocks::KBBuilds).
    const GPW_OrbitalCore& Core() const [[clang::lifetimebound]] {return *itsCore;}

private:
    //! The fold's terms as the lattice face takes them (each D with its own block's phase, into \a phases); THROWS on a term outside my
    //! fold domain.  \a who names the caller in the message.
    std::vector<std::pair<const chmat_t*, const Gaussian::LatticeSum1E::cellphase_t*>>
        LatticeFoldTerms(const std::vector<KFoldTerm>& terms, std::vector<Gaussian::LatticeSum1E::cellphase_t>& phases, const char* who) const;
    std::shared_ptr<const Symmetry::StarGroup> itsGroup;   //!< the imposed density group (never null: {E} on a free run -- §3)
    std::shared_ptr<const Real_BS> itsMol;   //!< owns the molecular Gaussian basis (lifetime)
    const Real_OIBS*          itsOrb = nullptr; //!< its single orbital block (op()/Gradient/size)
    const Gaussian::Periodic_Gaussian_IBS* itsLat = nullptr; //!< the same block's periodic-1E capability (cross-cast)
    //! \brief THE COLLOCATION TOLERANCE POLICY (doc/OldPlans/ScreeningPlan.md), chosen by the run's setup (its policy, a declared
    //! CP2K deviation) and INJECTED at construction (V-SCREENER-ON-BASIS, lane B 2026-12-03), and handed to every
    //! \c CollocateDensity / \c IntegratePotential call this evaluator makes -- so the box walk never
    //! branches on which rule answers.  Stateless and immutable, hence safe to share with the cached
    //! closures and with every OpenMP worker inside the walk.
    //! \note \c shared_ptr rather than a value because the closures outlive the call that built them; the
    //! object itself is a few bytes of policy, not state.
    std::shared_ptr<const Gaussian::LatticeScreener> itsScreener;
    //! The T3 stream fold (null = a free run), held here and passed to every collocate / integrate call; its \c Order() keys \c IDFragment.
    std::shared_ptr<const Gaussian::StreamFold> itsFold;
    // INTERNAL Bloch-orbital image set for Eval/EvalGradient + the mesh-path KB quadrature (the ONLY places
    // that still walk an explicit image list -- the 1E matrices and the analytic KB/collocation enumerate
    // inside the molecular seam).  DERIVED from the eps-screen (single-orbital reach + cell span; home-only
    // mode = the origin alone) -- an implementation detail of the series' convergence, never a parameter.
    std::vector<rvec3_t>                itsRc;            //!< Eval/mesh-KB translations (incl. origin)
    cvec_t                              itsPhaseC;        //!< matching Bloch phases e^{ik.R} (origin = 1)
    bool                                itsHomeOnly=false; //!< the finite-molecule MODE (no images anywhere)
    rvec3_t                             itsk;             //!< fractional crystal momentum k
    bool                                itsTRIM=true;     //!< k is TRIM (ctor's kIsReal, from the irrep; phases ±1)
    double  itsMaxReach=0.0;   //!< max orbital reach sqrt(-ln eps/alpha_min) (reported; no longer a screen -- D12)
    rvec3_t itsCellCtr;        //!< cell centre + bounding radius (|r-ctr| <= rad for r in the cell)
    double  itsCellRad=0.0;
    //! D12 (pin 1: a magnitude screen, no radius charged to everything): every orbital CENTRE with ITS OWN eps reach
    //! sqrt(-ln eps/alpha_min(centre)).  An image R contributes at r iff some centre A has |r-R-A| <= reach(A); the image
    //! list is every R that can satisfy that for r in the cell -- |R| <= rad + max_A(|A-ctr|+reach(A)), the triangle
    //! inequality, with no cell-shape formula to get wrong.
    std::vector<rvec3_t> itsCentre;
    std::vector<double>  itsCentreReach;
    bool ImageReaches(const rvec3_t& rMinusR) const   //!< does any centre's eps reach cover r-R?
    {
        for (size_t c=0;c<itsCentre.size();c++)
        {
            const rvec3_t d=rMinusR-itsCentre[c];
            if (d.x*d.x+d.y*d.y+d.z*d.z <= itsCentreReach[c]*itsCentreReach[c]) return true;
        }
        return false;
    }
    UnitCell                            itsCell;          //!< the DIRECT cell (stored, NOT reconstructed by a
                                                          //!< double-reciprocal round trip -- that reconstruction
                                                          //!< can re-orient a non-cubic (FCC) primitive cell and
                                                          //!< silently shift every collocation box)
    size_t                              itsN   = 0;       //!< number of Gaussian orbitals
    GPWTolerances itsTol;          //!< the PAIR-LOOP part of the run's tolerances (\c GPWTolerances::PairLoopPart, S4c step 4): raster fields are the fit's ladder's
    std::shared_ptr<const qcMesh::MeshMaker> itsMeshMaker;   //!< builds the PP fallback quadrature over itsCell (V-MESH-FACTORY §4.4)
    GpwFallbackRaster itsFallback;   //!< the rules of the one raster I own (a non-Gaussian PP's fallbacks, D2 (a); S4c step 3)
    //! The fallback ladder, built on first use from fixed inputs (the cell, the basis, \c itsFallback): a pure function, so cached forever.
    mutable std::shared_ptr<const GpwRasterLadder> itsFallbackLadder;
    qchem::LazyLock                                itsFallbackLock;   //!< \c FallbackLevels is reached from k-block workers
    std::unique_ptr<const GPW_OrbitalCore> itsCore;   //!< my grid-free tables (S, T, nuclear, local-PP short, KB), built once each (S4b, S4c step 4)
    // (No field-sharpness floor or density grid here since S4c step 3: both are the fit's ladder's, read off the levels a closure is built on,
    //  \c RasterLevels::relFieldSharp.)
    // NO hand-rolled tensor cache: the collocation tensor is a stateless build; the FRAMEWORK caches it
    // (BasisSet::Orbital_DFT_IBS<dcmplx>::Repulsion3C/Overlap3C, in the parent's BasisCache keyed by the fit's instance token: S3a).
    //! (No collocation memos since lane G's option A, user ruling 2026-12-05.  CollocMemo, FoldMemo and the rung memos replayed a
    //! density's per-level rho by EXACT equality of D, here on a basis-side object (D-COLLOCMEMO-DENSITY-STATE).  The census showed every
    //! replay was the current iteration's density re-asked by a second consumer, so the replay now lives ON THE DENSITY, keyed by its
    //! own Version() and the projector's ContentKey (tBlocked_CD's ProjectionMemo).  The GPW_COLLOC_MEMO knob went with them.)
    //! The summed blocks' level densities: ONE \c CollocateDensityFolded on \a lat (every term in \a domain).
    static std::vector<rvec_t> FoldedLevels(const std::vector<std::pair<const chmat_t*, const PairProjection<dcmplx>*>>& terms,
                                            const std::array<uint64_t,2>& domain, const Gaussian::Periodic_Gaussian_IBS* lat, const UnitCell& A,
                                            const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                            const Gaussian::LatticeScreener& screen, double relFS, const Gaussian::StreamFold* fold);

    //! (No gather memo since 2026-12-05.  An exact (V_L, screen) -> h replay lived here from the 2026-08-28 census, when 53% of the
    //! gathers repeated a field.  The lane G census of 2026-12-05 found 0 hits in 312 on a k-folded run, and every Γ hit was a
    //! caller rebuilding blocks at a density they were just built for: the first-order energy E_T, fixed to refresh without a
    //! basis.  A memo that only hides a redundant caller is a defect, so it went.  doc/Records/CleanupHistory3.md, D-GATHERMEMO.)
    //! The REL_CUTOFF ladder of a fit grid, as the transition pair needs it -- geometry-fixed, so built once per
    //! fit basis (keyed by its content ID, never a pointer) instead of once per kernel application.
    //! THE XC FEED (defined in the Imp): rho[D] at L0's points, the completion rung's pairs by the ladder's \c XCRungFeed.  ONE
    //! definition for the ground-state raw closures and the transition raw raster, so the response kernel stays dE/dD's derivative.
    struct XCFeed;
    //! \a lad's feed under \a mode.  THROWS on a ladder the feed cannot read (see the Imp).
    static std::shared_ptr<const XCFeed> MakeXCFeed(RasterLevels lad, XCRungFeed mode, const Gaussian::Periodic_Gaussian_IBS* lat, double relFS);
    //! The ladder's \c LevelFinish over \a feed (Ball: FFT + nested G-combine over Hartree's ladder; Raster: the feed's Assemble).
    static std::shared_ptr<const LevelFinish> MakeLevelFinish(std::shared_ptr<const XCFeed> feed);
    struct TransitionLadder
    {
        std::vector<std::shared_ptr<const PlaneWave::PW_Grid_Evaluator>> levels;
        std::vector<ivec3_t> N;
        std::vector<double>  ecut;
        std::shared_ptr<const XCFeed> feed;   //!< the raw raster's XC feed over this ladder (the ground state's own)
        double relFieldSharp = -1.0;          //!< the fit ladder's routing rule (\c RasterLevels::relFieldSharp)
    };
    //! \a key names the fit grid AND its ladder (the caller appends the ladder's instance serial): one block serves several ladders.
    const TransitionLadder& Ladder(const std::string& key, const PlaneWave::PW_Grid_Evaluator& grid, const GpwRasterLadder& ladder) const [[clang::lifetimebound]];
    mutable std::map<std::string,TransitionLadder> itsTransitionLadders;
    qchem::LazyLock                                itsLadderLock;   //!< Ladder() is called from k-block workers (KAxisPlan P1)
    //! The B1 kernel on the molecular block (abstract -> abstract cross-cast; THROWS if the block has none).
    const Gaussian::TransitionCollocation& Transition() const;
    //! The Bloch phase of an integer cell offset \f$n\f$: \f$e^{2\pi i\,k_{frac}\cdot n}\f$ -- the closure the
    //! analytic kernels call back for each screened cross-cell pair offset (the k-CONVENTION stays here,
    //! lattice-side; the molecular basis never sees \f$k\f$).
    Gaussian::LatticeSum1E::cellphase_t CellPhase() const;
    //! \f$b_i=\langle\chi_i^k|R\,Y_{lm}(\cdot-C)\rangle\f$ for \f$R=\sum_tc_tr^{l+2n_t}e^{-\alpha_tr^2}\f$: one analytic
    //! lattice-sum seam call per radial term (home term only in home-only mode).  THE shared projection of the
    //! KB assembly and of \c MakeAtomCentredOverlap.
    //! The function \f$R\,Y_{lm}(\cdot-C)\f$ as one \c GaussianFunction per radial term (their sum).
    // (GaussianYlmTerms is the core module's free function, shared with the core's KB channels: GPW_OrbitalCore.C.)
    cvec_t ProjectOntoGaussianYlm(const rvec3_t& C, int l, int m, const std::vector<Math::Gaussian>& radial,
                                  const Gaussian::LatticeSum1E::cellphase_t& phase) const;
    //! The matrix-free density->\f$\tilde\rho\f$ (\a coulomb=false) or ->\f$V_H\f$ (\a coulomb=true,
    //! \f$4\pi/G^2\f$ folded in) map, as a closure: ANALYTIC per-pair collocation on the multi-grid ladder
    //! (\c LatticeSum1E::CollocateDensity), one FFT per level, \f$\tilde\rho\f$ combined NESTED in G-space --
    //! the \c PairProjection<dcmplx>::apply realization.
    //! The collocator over an EXPLICIT fit grid's ladder \a lad (\c GpwRasterLadder::MakeLevels of the tensor's requested \f$\{G\}\f$,
    //! the block holds no grid of its own, S4c step 3).  The 3-centre producer builds \a lad ONCE and every closure below SHARES its levels
    //! (D-CACHE-BYTES-MATRIXFREE (2), lane G 2026-12-20: each closure used to build its own copy), so the record can state them once.
    //!
    //! ★ ONE COLLOCATION, TWO FINISHES (lane G option A step 2, controller ruling 2026-12-06).  The closure is \c MakeLevelCollocator:
    //! D -> the per-level collocation (\c LevelFields, PairProjection::applyLevels), the completion rung's pairs collocated a second time
    //! when the XC feed is route B.  \f$\tilde\rho\f$ (\c apply) and the raw raster (\c applyRaw) are its two finishes (\c LevelFinish:
    //! Ball, Raster), so a density that keeps the levels (its projection memo, through the projectors' \c Stage) collocates once for both.
    std::function<LevelFields(const chmat_t&)> MakeLevelCollocator(const RasterLevels& lad) const;
    //! \brief The k-FOLDED levels (PairProjection::applyLevelsFolded): \c MakeLevelCollocator for the SUM of several blocks' densities,
    //! every block in this block's fold domain (the same lattice basis and ladder), in ONE collocation (LatticeSum1E::CollocateDensityFolded).
    std::function<LevelFields(const std::vector<std::pair<const chmat_t*, const PairProjection<dcmplx>*>>&)>
        MakeFoldedLevelCollocator(const RasterLevels& lad) const;
    //! The BACKWARD adjoint of the ρ̃ forward (\c MakeLevelCollocator + Ball): a self-contained field->matrix integrate-back over \a grid's
    //! ladder -- the \c PairProjection<dcmplx>::applyAdjoint the Overlap3C/Repulsion3C(grid) tensors carry (doc/GPWPlan §0e step2).
    std::function<chmat_t(const std::function<dcmplx(const ivec3_t&)>&)>
        MakeIntegrator(const RasterLevels& lad) const;
    //! THE DERIVATIVE of \c MakeIntegrator, beside it (GeometryOptimizationPlan §13.2; the user's 2026-11-08 pre-approval): the
    //! \c PairProjection<dcmplx>::applyAdjointPullback the same tensors carry.  The SAME level restriction of the field, then
    //! \c LatticeCollocation::IntegratePotentialPullback at fixed D: \f$\partial_R\mathrm{Re}\,\mathrm{Tr}(D\,h[f])\f$ per site.
    std::function<rvec3vec_t(const std::function<dcmplx(const ivec3_t&)>&, const chmat_t&, const Structure*)>
        MakeIntegratorPullback(const RasterLevels& lad) const;
    //! THE STRAIN DERIVATIVE of \c MakeIntegrator beside its pullback (doc/Records/CellHalf_Design.md §5; lane H 2026-11-11): the
    //! \c PairProjection<dcmplx>::applyAdjointVirial the same tensors carry, the orbital side.  The SAME level restriction of the field
    //! (held per G index, so per raster index), then \c LatticeCollocation::IntegratePotentialVirial at fixed D.
    std::function<rmat3_t(const std::function<dcmplx(const ivec3_t&)>&, const chmat_t&, const Structure*)>
        MakeIntegratorVirial(const RasterLevels& lad) const;
    //! The k-folds of the two above (PairProjection::applyAdjointPullbackFolded / applyAdjointVirialFolded): the same restriction of
    //! the field, then one jet walk over the summed blocks (\c LatticeCollocation::IntegratePotentialPullbackFolded / VirialFolded).
    std::function<rvec3vec_t(const std::function<dcmplx(const ivec3_t&)>&,
                             const std::vector<std::pair<const chmat_t*, const PairProjection<dcmplx>*>>&, const Structure*)>
        MakeIntegratorPullbackFolded(const RasterLevels& lad) const;
    std::function<rmat3_t(const std::function<dcmplx(const ivec3_t&)>&,
                           const std::vector<std::pair<const chmat_t*, const PairProjection<dcmplx>*>>&, const Structure*)>
        MakeIntegratorVirialFolded(const RasterLevels& lad) const;
    //! Each term's D with its block's phase (the projection's fold record, \c PairProjection::fold), THROWING when a block is outside \a domain.
    //! \a phases is the caller's storage the returned pointers point into.
    static std::vector<std::pair<const chmat_t*, const Gaussian::LatticeSum1E::cellphase_t*>>
        PhasedTerms(const std::vector<std::pair<const chmat_t*, const PairProjection<dcmplx>*>>& terms, const std::array<uint64_t,2>& domain,
                    std::vector<Gaussian::LatticeSum1E::cellphase_t>& phases);
    //! \brief The RAW-RASTER pair (doc/GPWPlan 0.5(f2)) -- \c PairProjection<dcmplx>::applyRaw / \c applyRawAdjoint.
    //! The raw forward, \f$D\to\rho_{DM}(r)\f$ on \a grid's raster (\c LevelFinish::Raster of the levels) -- the finest ladder level kept RAW
    //! (its analytic samples are pointwise \f$\ge 0\f$ to screening-\f$\varepsilon\f$ for PSD \f$D\f$), every
    //! other level transferred SPECTRALLY (zero-pad up / band-drop down, no ball restriction anywhere).
    //! \c MakeRawIntegrator: the exact transpose -- \f$v(r)\f$ band-truncates to each level's box, inverse-FFTs,
    //! and gathers through the SAME analytic \c IntegratePotential, so \f$H_{xc}=\partial E_{xc}/\partial D\f$
    //! exactly (the FFT normalisations cancel against the \f$\Omega/N_{pts}\f$ quadrature weights -- no factors).
    std::function<chmat_t(const rvec_t&)> MakeRawIntegrator(const RasterLevels& lad) const;
    //! The derivatives of \c MakeRawIntegrator's closure at fixed \a v and \a D (\c PairProjection::applyRawAdjointPullback / Virial; lane B
    //! 2026-11-19): the SAME ladder and the SAME spectral transfer of \a v onto its levels (\c RawLevelFields), then the gather's pullback /
    //! virial on the SAME screener and relative rule.  No memo: a force is asked once per geometry.
    std::function<rvec3vec_t(const rvec_t&, const chmat_t&, const Structure*)> MakeRawIntegratorPullback(const RasterLevels& lad) const;
    std::function<rmat3_t  (const rvec_t&, const chmat_t&, const Structure*)> MakeRawIntegratorVirial  (const RasterLevels& lad) const;
    //! The KB-quadrature integration mesh params (uniform): what the \f$\langle\chi|\beta\rangle\f$ integrand itself needs, the rigorous
    //! alias bound \c UniformMeshPairCutoff at \f$p=\alpha_{\max}+\alpha_\beta\f$ and \c PairRoutingEps (D2 (c), S4c step 3: no density grid).
    qcMesh::MeshParams PPMeshParams(const Structure* cl, const SpeciesProjectorSet_R& sep) const;

    //! \brief THE FALLBACK LADDER's levels (D2 (a)), built on first use; only a non-Gaussian short-range sweep reads them.  Sized by a
    //! RIGOROUS bound from the orbitals and the run's eps alone (controller 2026-12-24, after the floor \f$C\alpha_{\max}\f$ missed the field
    //! by rel 0.18): its reference level is \c SpectralReach\f$(2\alpha_{\max}, 2l_\chi, \varepsilon)\f$, \f$\varepsilon\f$ = \c PairRoutingEps of the
    //! block's tolerances.  That is the larger of the two terms the static-field rule asks of the sharpest pair (its own reach, and the
    //! harmonic \f$p\beta/(p+\beta)<p\f$ against ANY field), so every pair finds a level and the field's sharpness enters only the routing
    //! (\c MakeLocalPPShortFallback).  So one ladder per block serves every field, and no run-level factor (cutoffFactor, ladderFactor,
    //! rasterFields) enters it: the ladder's other inputs are its defaults.
    const RasterLevels& FallbackLevels() const;
    //! \brief THE SHORT LOCAL PP of a field with NO closed-Gaussian face: its form factor on \c FallbackLevels, each primitive pair routed by
    //! the static-field rule (\c StaticFieldRoute) at the field's stated \c SpeciesRadialField::SharpnessQ and the run's eps.  REFUSES
    //! (throws, with the fix) a field that states no sharpness: the routing has no rigorous default.
    chmat_t MakeLocalPPShortFallback(const Structure* cl, const SpeciesRadialField& loc) const;
    //! The orbitals' top angular momentum (every LMultiplet's degree): a pair's degree is at most twice it.
    int OrbitalTopL() const;

    //! \brief THE LONG-RANGE LOCAL PP's ASSEMBLY, shared by its matrix and its derivatives (one construction, so the force differentiates the
    //! matrix the energy uses): the custom ladder (\c GpwRasterLadder::MakeVlocLongLevels at the field's sharpness \a beta), the explicit
    //! harmonic pair routing (\c StaticFieldRoute), a G-space field put on every level, and the gather on that routing.
    //! \c grid and \c relFS are the FIT's ladder's (its density grid, its field-sharpness routing), so nothing in the assembly reads the
    //! block's own ladder (S4c step 2).
    struct LongPPAssembly { RasterLevels lad; StaticFieldRoute route; std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid; double relFS; };
    LongPPAssembly MakeLongPPAssembly(double beta, const GpwRasterLadder& ladder) const;
    //! The CONTENT of a V_long assembly: everything \c GatherLongPP and \c LongPPFields read beyond the block (each level's raster, cutoff
    //! and G count, the routing, the screener, the fold group, the sites).  The \c LocalPPLongStore key (GridOwnershipDesign S3).
    std::string LocalPPLongContent(const LongPPAssembly& a, const Structure* cl) const;
    chmat_t BuildLocalPPLong(const LongPPAssembly& a, const Structure* cl, const SpeciesRadialField& loc) const;   //!< the gather itself
    //! \a Vt on each level's {G} (dG = 0 dropped by the caller's closure); \a symmetric folds by the run's density group (only for a field
    //! with the group's symmetry: V_long itself, never a derivative field).
    std::vector<rvec_t> LongPPFields(const LongPPAssembly& a, const std::function<dcmplx(const ivec3_t&)>& Vt, bool symmetric) const;
    chmat_t GatherLongPP(const LongPPAssembly& a, const std::vector<rvec_t>& V_L) const;
    //! The derivatives of \c MakeLocalPPLong: the gradient (\a virial false) or the virial (\a virial true) of Re Tr(D M_long).
    Gaussian::LatticeSum1E::GeometryPullback LocalPPLongPullback(const Structure* cl, const SpeciesRadialField& loc, const GpwRasterLadder& ladder,
                                                                 const PairWeights& w, bool virial) const;
};

// (The spec checks -- static_assert(isLattice_{1E,DFT}_Evaluator<GPW_Evaluator>) -- sit beside GPW_IBS, where
//  engine meets spec; an engine never names its spec.  TaxonomyPlan §1.7 / step 1a0.)

} //namespace
