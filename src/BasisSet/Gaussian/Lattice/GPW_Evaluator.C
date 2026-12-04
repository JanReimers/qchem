// File: BasisSet/Gaussian/Lattice/GPW_Evaluator.C  Gaussian-And-Plane-Waves orbital evaluator.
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
import qchem.AD;                                   // AD::NoGradient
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
    //! \param ladder the point's raster ladder (\c MakeRasterLadder): the density/collocation grid -- GPW's ONLY grid (there is no
    //!              orbital/wavefunction cutoff; Gaussians are analytic) -- and its multigrid levels, built ONCE from k-independent inputs
    //!              and shared by every block (V-BS-RASTER).  Its densityEcut / cutoffFactor / rasterFields semantics are documented on
    //!              \c GpwRasterLadder; a ladder with no grid (densityEcut 0) is the 1E-only tier.
    //! \param kFrac fractional crystal momentum (fractional reciprocal coords; \f$\Gamma=0\f$).
    //! \param kIsReal is \a kFrac a TRIM point (Bloch phases exactly \f$\pm1\f$, block real)?  A FACT pried
    //!              out of the Bloch irrep (\c Symmetry::IsReal(), exact integer arithmetic) by the caller,
    //!              exactly like \a kFrac itself is \c Getk(irrep) -- this evaluator never re-derives
    //!              realness from the float k (doc/RealComplexPlan.md Step 1).  Must match \a kFrac.
    //! \param homeCellOnly  the FINITE-molecule MODE: no lattice images anywhere (1E matrices == the finite
    //!              molecule's; KB bra = the raw home orbital) -- the molecule-in-a-periodic-box configuration
    //!              the finite==lattice gates compare against.  A MODE, not a radius: in the periodic mode
    //!              (default) every lattice sum is an \f$\varepsilon\f$-CONVERGED SERIES enumerated internally
    //!              per shell pair -- THERE IS NO CUT in r SPACE, and no radius parameter exists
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
    GPW_Evaluator(std::shared_ptr<const BasisSet::Real_BS> mol, const UnitCell& cell, std::shared_ptr<const qcMesh::MeshMaker> meshMaker,
                  std::shared_ptr<const GpwRasterLadder> ladder, const rvec3_t& kFrac, bool kIsReal,
                  bool homeCellOnly,
                  std::shared_ptr<const Symmetry::StarGroup> group,   // NO default: a forgotten one must not build a free evaluator
                  const GPWTolerances& tol,           //!< the typed numerical tolerances (D-ENV step 5; was env reads inside)
                  //! the collocation screener, built by the run's setup (D-aware, or CP2K's geometry-only: policy.dAwareScreen) and
                  //! shared by every k-block (OOD-SOLID V-SCREENER-ON-BASIS: the evaluator no longer CHOOSES it).  DEMANDED, never null;
                  //! its \c Floor() must be \a tol's \c densityEps (the box task list is enumerated there), or this throws.
                  std::shared_ptr<const Gaussian::LatticeScreener> screener,
                  //! the T3 stream fold this block collocates under: built by the factory for an imposed Γ-only run
                  //! (\c StreamFoldable::MakeStreamFold), null = a free run (OOD-SOLID V-SYMOPS-ON-BASIS: it was state armed onto the shared basis)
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
    BasisSet::PointImages MakePointImages(const rvec3vec_t& pts) const;   //!< THROWS in the home-only mode (no images)
    std::array<BasisSet::PointImages,3> MakePointGradientImages(const rvec3vec_t& pts) const;   //!< the gradient's, one record per direction
    cvec_t ImagePhases(const BasisSet::PointImages& images) const;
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
    //! The k-fold domain (PairProjection::foldDomain, BasisSet::KFoldable): my lattice basis's and my ladder's instance serials.
    std::array<uint64_t,2> FoldDomain() const;
    //! My Bloch phase on \a n (\c CellPhase's value): what a fold lead applies to my D (BasisSet::KFoldable::FoldPhase).
    dcmplx FoldPhase(const ivec3_t& n) const;
    //! \c PointSetPullback for SEVERAL blocks of my fold domain at once (\c LatticeCollocation::BlochPointPullbackFolded, each term's
    //! own phase).  THROWS if a term is outside my domain: the caller groups by domain.
    Gaussian::LatticeCollocation::PointPullback PointSetPullbackFolded(const rvec3vec_t& pts, const rvec_t& c,
                                                                       const std::vector<BasisSet::KFoldTerm>& terms, const Structure* st) const;
    //! \c PointSetPullbackGGA for several blocks of my fold domain at once (\c LatticeCollocation::BlochPointPullbackGGAFolded), at one
    //! field {\a c, \a b}.  THROWS as \c PointSetPullbackFolded.
    Gaussian::LatticeCollocation::PointPullback PointSetPullbackGGAFolded(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b,
                                                                          const std::vector<BasisSet::KFoldTerm>& terms, const Structure* st) const;
    Outcome<Gaussian::LatticeSum1E::GeometryPullback,AD::NoGradient> OneElectronPullback(int which, const chmat_t& Abar, const Structure* st) const;

    // --- isLattice_DFT_Evaluator surface: the DFT tier by COLLOCATION on the density grid (the genuinely-new GPW
    //     primitive).  All three route through the held PlaneWave::PW_Grid_Evaluator (its {r}/{G}/FFT/Poisson). ---
    //! \brief Coulomb 3-centre tensor.  The per-column WEIGHT is the OVERLAP-metric (single-\f$r\f$) Fourier
    //! coefficient of the orbital product, \f$W_c(i,j)=\tfrac1\Omega\int\chi_i(r)\chi_j(r)\,e^{-iG_c\cdot r}\,d^3r\f$
    //! (\c ONE integration variable -- it is the collocated product FT, i.e. the density-side of the two-electron
    //! integral).  The SECOND electron coordinate and the \f$1/r_{12}\f$ live in the per-column diagonal Poisson
    //! kernel \f$4\pi/|G_c|^2\f$ (the \f$r_2\f$ integral \f$\int e^{iG_c\cdot r_2}/r_{12}\f$ in reciprocal space).
    //! So the full two-electron Coulomb is \c weight\f$\times\f$\c kernel, factorised through G-space -- never a
    //! 2-\f$r\f$ integral.  Density contracts \f$D\f$ against this via \c Contract.
    PairProjection<dcmplx>  Repulsion3CTensor() const;
    //! \brief Overlap 3-centre tensor: the same single-\f$r\f$ weight \f$W_c(i,j)\f$, EMPTY kernel -- the density's
    //! Fourier coefficient \f$\tilde\rho(G_c)=\sum_{ij}D_{ij}W_c(i,j)\f$ (no Poisson).
    PairProjection<dcmplx>  Overlap3CTensor() const;
    //! \brief The SAME two tables over an EXPLICIT fit grid \a grid (rather than the block's own \c DensityGrid).
    //! The tensor columns are \a grid's \f$\{G\}\f$ and the collocation multi-grid ladder derives from \a grid --
    //! so the fit-basis GRID/\f$\{G\}\f$ policy (set by \c CreateCD/VxcFitBasisSet) is HONOURED, not silently
    //! overridden by the block's own grid.  These are the seam \c GPW_IBS::MakeRepulsion3C/MakeOverlap3C call
    //! with the requested fit basis's grid; the no-arg overloads above are \c Repulsion3CTensor(itsFFT_R_G_Grids)
    //! convenience (tests + the block's own fit basis).  (doc/GPWPlan §0e -- "return the requested table".)
    PairProjection<dcmplx>  Repulsion3CTensor(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const;
    PairProjection<dcmplx>  Overlap3CTensor  (std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const;
    //! \brief The potential->KS-matrix bridge (collocation's EXACT adjoint): \f$\langle\chi_i^k|V|\chi_j^k\rangle\f$
    //! by the ANALYTIC per-pair integrate-back (\c Gaussian::LatticeSum1E::IntegratePotential) on the REL_CUTOFF
    //! multi-grid ladder -- \a Vtilde is restricted to each level's own \f$\{G\}\f$ (a SPECTRAL low-pass, no
    //! ringing), inverse-FFT'd to that level's grid, and each orbital pair gathers on the coarsest level that
    //! resolves its product exponent.  Only \f$V\f$ is ever sampled (weighted by the analytic Gaussians), so a
    //! diffuse pair on its matched coarse grid is accurate -- including against the SHARP local PP (the pair's
    //! own bandwidth bounds what it can sense of \f$V\f$).  Reached by the PW-term applyAdjoint closures, NOT by
    //! the lattice spec (a G-lookup bridge is a fit-family fact, TaxonomyPlan §1.7).  (The CP2K analytic method, doc/GPWPlan.md \S0 -- replaces the
    //! sampled \c PhiOnGrid dense/patched/multigrid integrate-backs.)
    chmat_t OverlapMatrix(const std::function<dcmplx(const ivec3_t&)>& Vtilde) const;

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
    chmat_t MakeLocalPP    (const Structure* cl, const SpeciesRadialField& loc,
                            FieldRange part=FieldRange::Full) const;
    //! \brief The LONG-range (softened-Coulomb) local-PP matrix \f$\langle i|V_{long}|j\rangle\f$, folded into
    //! the Hartree Poisson by \c PW_Hartree (doc/GPWPlan.md 0e-PP).  Convenience for \c MakeLocalPP(Long).
    chmat_t MakeLocalPPLong(const Structure* cl, const SpeciesRadialField& loc) const;
    //! \brief The SHORT-range (compact poly \f$\times\f$ Gaussian) local-PP matrix \f$\langle i|V_{short}|j\rangle\f$.
    //! ANALYTIC when the model exposes its short part in closed Gaussian form (\c SpeciesRadialField_Gaussian): a
    //! lattice-summed 3-centre \c Overlap3C (\c LatticeSum1E::MakeLocalGaussian), NO grid sweep -- the
    //! increment-2 cost win (doc/GPWPlan.md 0e-PP).  Falls back to the grid sweep (\c MakeLocalPP(Short)) for a
    //! model without the closed-Gaussian face.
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
    Outcome<Gaussian::LatticeSum1E::GeometryPullback,AD::NoGradient> LocalPPPullback(const Structure* cl, const SpeciesRadialField& loc,
                                                                                    FieldRange r, const chmat_t& D, bool virial=false) const;
    Outcome<Gaussian::LatticeSum1E::GeometryPullback,AD::NoGradient> SeparablePPPullback(const Structure* cl, const SpeciesProjectorSet& sep,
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
    Outcome<Gaussian::LatticeSum1E::GeometryPullback,AD::NoGradient> AtomCentredOverlapPullback(const Structure* cl, const AtomCentredSet& set,
                                                                                                const std::vector<size_t>& centreAtom,
                                                                                                const mat_t<dcmplx>& G) const;

    //! \brief The density/collocation grid engine — ONE object carrying TWO layers (don't let the member
    //! name mislead): it IS-A \c PlaneWave::PW_Evaluator = the Ecut BALL \f$\{G:\tfrac12|G|^2<E_{cut}\}\f$ (its
    //! \c size()/\c Gs(), i.e. the FIT-BASIS dimension \f$n_G\f$), and it HOLDS the FFT raster \f$N\f$
    //! (5-smooth-padded, alias-free) as that ball's \f$\{r\}\leftrightarrow\{G\}\f$ QUADRATURE engine.
    //! \c CreateCDFitBasisSet wraps this, so \f$\{G\}_\rho\f$ == the BALL; the raster is scaffolding
    //! (N is never a physics dial — the 5-smooth flip re-pinned nothing).
    const PlaneWave::PW_Grid_Evaluator& DensityGrid() const [[clang::lifetimebound]] {return *itsFFT_R_G_Grids;}

    // (The grid diagnostics -- the console lines, the run report's `grids` facts and audits, the delivered alias exponents -- are the
    //  LADDER's: GpwRasterLadder::PrintGrids / ReportGrids / DeliveredRasterExponents / DeliveredRasterVerdicts, V-BS-RASTER.)

    //! Cache-key fragment: the molecular basis's ID + \f$k\f$ + translation count + the density-grid cutoff
    //! (the collocation tensor depends on the grid, so the framework cache key must pin it).
    std::string IDFragment() const;

    //! The direct cell (geometry accessor -- the XC-quadrature factory needs the cell matrix the
    //! crystal ops act in).
    const UnitCell& Cell() const [[clang::lifetimebound]] {return itsCell;}
    //! The molecular block these Bloch sums are built over -- for a consumer that needs its SHELL layout
    //! (the AoShellSource face on the Bloch block forwards here; +U manifolds, 2026-09-19).
    const BasisSet::Real_OIBS& MolecularBlock() const [[clang::lifetimebound]] {return *itsOrb;}

    // --- THE TRANSITION PAIR (doc/LinearResponsePlan.md §3d B2): the (k+q, k) siblings of the four ground-state
    //     closures, over the fit grid \a grid (its ladder cached under \a key, the fit basis's content ID).  This
    //     block is the KET; the bra is any block over the same molecular AOs (the caller checks \c TransitionID).
    //     Built on the B1 kernel (\c Gaussian::TransitionCollocation): geometry-only screen, never folded, never
    //     memoised (every transition density is new).  \a dD is bra x ket; \a q fractional. ---
    //! The identity of the AO set these Bloch functions are built over (the molecular block + the cell).
    std::string TransitionID() const;
    //! \f$\delta V_H(G+q)\f$ on \a grid's ball: collocate the periodic part per level, FFT, nested combine,
    //! \f$4\pi/|G+q|^2\f$ (G = 0 kept iff q != 0).
    ΔGq_Map       TransitionRepulsionField(const std::string& key, const PlaneWave::PW_Grid_Evaluator& grid,
                                           const mat_t<dcmplx>& dD, const rvec3_t& q) const;
    //! Its exact adjoint: restrict \a V to each level's \f$\{G\}\f$, complex inverse FFT, analytic gather.
    mat_t<dcmplx> TransitionPotentialField(const std::string& key, const PlaneWave::PW_Grid_Evaluator& grid,
                                           const ΔGq_Map& V) const;
    //! The periodic part \f$e^{-iq\cdot r}\delta\rho\f$ on \a grid's raster: level 0 raw, the rest spectrally transferred.
    cvec_t        TransitionRawField      (const std::string& key, const PlaneWave::PW_Grid_Evaluator& grid,
                                           const mat_t<dcmplx>& dD, const rvec3_t& q) const;
    //! Its exact transpose for a periodic \a v on the raster.
    mat_t<dcmplx> TransitionRawAdjoint    (const std::string& key, const PlaneWave::PW_Grid_Evaluator& grid,
                                           const cvec_t& v, const rvec3_t& q) const;

private:
    //! The fold's terms as the lattice face takes them (each D with its own block's phase, into \a phases); THROWS on a term outside my
    //! fold domain.  \a who names the caller in the message.
    std::vector<std::pair<const chmat_t*, const Gaussian::LatticeSum1E::cellphase_t*>>
        LatticeFoldTerms(const std::vector<BasisSet::KFoldTerm>& terms, std::vector<Gaussian::LatticeSum1E::cellphase_t>& phases, const char* who) const;
    std::shared_ptr<const Symmetry::StarGroup> itsGroup;   //!< the imposed density group (never null: {E} on a free run -- §3)
    std::shared_ptr<const BasisSet::Real_BS> itsMol;   //!< owns the molecular Gaussian basis (lifetime)
    const BasisSet::Real_OIBS*          itsOrb = nullptr; //!< its single orbital block (op()/Gradient/size)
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
    GPWTolerances itsTol;          //!< vlocEps / localPPRelCutoff / relFieldSharp / mgridEcuts, injected at construction
    std::shared_ptr<const qcMesh::MeshMaker> itsMeshMaker;   //!< builds the PP fallback quadrature over itsCell (V-MESH-FACTORY §4.4)
    std::shared_ptr<const GpwRasterLadder> itsLadder;   //!< the point's ONE raster ladder, shared by every block (V-BS-RASTER)
    //! The RELATIVE rule's field-sharpness floor handed to every density-path CollocateDensity /
    //! IntegratePotential / stream build: -1 = the historical \f$\tfrac23\alpha_{\max}\f$ rule
    //! (HartreeXC); 0 = pair-only routing (HartreeOnly -- the Becke-XC partner).  The ladder's (\c GpwRasterLadder::RelFieldSharp).
    double  itsRelFieldSharp=-1.0;
    std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> itsFFT_R_G_Grids;     //!< the ladder's density/collocation grid (null if DFT tier off)
    // NO hand-rolled tensor cache: the collocation tensor is a stateless build; the FRAMEWORK caches it
    // (BasisSet::Orbital_DFT_IBS<dcmplx>::Repulsion3C/Overlap3C, in the parent's BasisCache keyed by the fit's instance token: S3a).
    //! \brief Last-density collocation memo, SHARED by every \c MakeCollocator closure of this evaluator (one per fit grid's
    //! overlap tensor): each SCF iteration collocates the SAME \f$D\f$ for several clients -- the XC / mixer
    //! \f$\tilde\rho\f$ and the Hartree fit's -- so a later call on the same ladder replays the level densities for free
    //! (exact-equality keyed on \f$D\f$; the phase/cell/ladder are fixed per evaluator, i.e. per k-block).
    //! The G-space post-processing (FFT + nested combine) stays per-call.
    //! \c ecut pins the LADDER the cached \c rho was collocated on: the memo dedups the two same-grid closures
    //! (Coulomb + overlap) collocating the same \f$D\f$ per iteration, but the SAME \f$D\f$ can be collocated on
    //! a DIFFERENT grid (a coarse block asked for a fine fit grid -- the grid-continuation seed), where replaying
    //! the wrong-ladder \c rho is a dimension mismatch (segfault).  So \c sameD requires \c ecut to match too.
    //! \c Dscr is the D-AWARE SCREEN the shared integrate-back uses -- the UNION (elementwise max
    //! magnitude) of EVERY density this ladder has collocated, NOT the last one: a polarized run
    //! (SymmetryUpgradePlan §4 tier 4b) collocates each SPIN CHANNEL separately through the SAME
    //! evaluator (the ↑/↓ leaves share the block basis), and screening the shared adjoint by the LAST
    //! channel alone blanked the whole \f$V_H\f$ Fock block when the minority channel was empty (the
    //! fully-polarized Na doublet's \f$D_\downarrow=0\f$).  A magnitude screen may only WIDEN (the
    //! no-cut pin): the union keeps the adjoint exact on every channel's active set, at worst
    //! gathering pairs a later iterate abandoned.
    //! LIFETIME PIN (2026-08-18): because \c Dscr only ever WIDENS, the closures capturing this memo
    //! must never outlive their SCF run.  When the matrix-free \c PairProjection closures sat in the
    //! process-wide DBCache, a second identical run inherited the first run's converged union -- its
    //! seed Fock swept the full pair set where a fresh process's (screened by the seed's diagonal SAD
    //! \f$D\f$) is diagonal-only: the first-run anomaly (seed s-levels ~0.24 Ha apart, converged E
    //! ~5e-6).  Fixed by scoping those tensors PER BASIS INSTANCE (tGPW_IBS memoizes them itself, see
    //! GPW_IBS.C), so every run replays fresh-process behaviour bit-for-bit.  (An epoch-reset of the
    //! union was tried and REJECTED: it violates the widen-only pin above, and trailing report-time
    //! collocations -- Density()/charge, never followed by an integrate -- dangle into the next run's
    //! seed burst.)  Gate: GPW_SCF.CrossRunFirstRunAnomalyProbe.
    //! ⚠ AND IT IS A CACHE OF DEPTH \c Depth()+1, NOT 1 (2026-08-28).  A CALL CENSUS on the MnO row
    //! measured **64 closure calls with 4 memo hits — 6%** — because \c sameD compared against the LAST
    //! collocation only, and a POLARIZED run alternates \f$D_\uparrow\f$ and \f$D_\downarrow\f$ through the
    //! same memo: every call evicted the entry the next one wanted.  The unpolarized runs that the memo was
    //! written against never showed it (Si Γ makes 1.45 collocations per iteration; MnO makes ~20).
    //! Keeping a few OLDER (D, ρ) pairs turns that thrash into replay; the match rule is unchanged
    //! (EXACT equality on the upper triangle, plus the ladder), so a hit is bit-identical as before.
    //! \c GPW_COLLOC_MEMO sets how many extra entries are kept (0 restores the old depth-1 behaviour): a RESOURCE knob kept in the
    //! environment by user ruling (2026-12-04, "(a) Keep, report it"; see \c Depth's definition), filed as `cache.memoDepth`.
    struct CollocMemo
    {
        bool valid=false;                        //!< \c D / \c Dscr / \c rho / \c ecut describe the MOST RECENT
        chmat_t D, Dscr;                         //!<   collocation -- \c D is also the seam's density screen
        std::vector<rvec_t> rho;                 //!<   (ApplyAdjoint reads it), so "most recent" is load-bearing
        std::vector<double> ecut;
        std::vector<ivec3_t> N;                  //!<   the ladder's rasters: part of the key with \c ecut (a level's raster can change
                                                 //!<   without its cutoff -- XCRungFeed's rung -- and a replay must say what it holds)
        struct Entry { chmat_t D; std::vector<rvec_t> rho; std::vector<double> ecut; std::vector<ivec3_t> N; };
        std::vector<Entry> past;                 //!< older pairs, most-recent-first, bounded by \c Depth()
        //! Exact (D, ladder) lookup.  A hit is PROMOTED to the most-recent slot, so \c D keeps meaning
        //! "the density this evaluator last collocated" for every other consumer.  \c rho is filled on a hit.
        bool Lookup(const chmat_t& d, const std::vector<double>& ec, const std::vector<ivec3_t>& n, std::vector<rvec_t>& rhoOut);
        //! Record a fresh collocation, retire the previous most-recent into \c past, and WIDEN \c Dscr
        //! (the union screen: reset on a new ladder/shape, else max -- see the pin above).
        void Store(const chmat_t& d, const std::vector<rvec_t>& r, const std::vector<double>& ec, const std::vector<ivec3_t>& n);
        static size_t Depth();                   //!< GPW_COLLOC_MEMO extra entries (default 4)
        //! The bytes it holds (D, Dscr, rho and every past entry), as last filed in the run report's `cache` (D-CACHE-BYTES-MATRIXFREE):
        //! each Store files the CHANGE, so the record totals what the memo holds, counted once here at its owner.
        double heldBytes=0.0;
    };
    mutable std::shared_ptr<CollocMemo> itsCollocMemo;    //!< shared so both framework-cached closures see it
    //! \brief The k-FOLD's collocation memo: the level densities of the last few FOLDED densities (the list of block D's, exact), shared
    //! by this block's ball and raw folded closures -- so when this block leads a fold, the Hartree ρ̃ and the raw XC raster collocate
    //! the summed density ONCE between them (as \c CollocMemo dedups the per-block calls).  Keyed on every term's D and the ladder.
    struct FoldMemo
    {
        struct Entry { std::vector<chmat_t> D; std::vector<double> ecut; std::vector<ivec3_t> N; std::vector<rvec_t> rho; };
        std::vector<Entry> entries;   //!< most recent first, at most CollocMemo::Depth()
        bool Lookup(const std::vector<std::pair<const chmat_t*, const PairProjection<dcmplx>*>>& terms, const std::vector<double>& ecut,
                    const std::vector<ivec3_t>& N, std::vector<rvec_t>& rhoOut);
        void Store (const std::vector<std::pair<const chmat_t*, const PairProjection<dcmplx>*>>& terms, const std::vector<double>& ecut,
                    const std::vector<ivec3_t>& N, const std::vector<rvec_t>& rho);
        double heldBytes=0.0;   //!< as CollocMemo::heldBytes: the bytes it holds, filed as each Store's change
    };
    mutable std::shared_ptr<FoldMemo> itsFoldMemo;
    //! The XC feed's B route (\c XCRungFeed::PairsOnL0): the rung's pairs collocated onto L0, memoised APART from Hartree's collocation
    //! (whose memo's D is also the seam's density screen), keyed on the full D and the feed's rasters.
    mutable std::shared_ptr<CollocMemo> itsRungMemo;
    mutable std::shared_ptr<FoldMemo>   itsRungFoldMemo;
    //! The summed blocks' level densities: \a memo's replay, or ONE \c CollocateDensityFolded on \a lat (every term in \a domain).
    static std::vector<rvec_t> FoldedLevels(const std::vector<std::pair<const chmat_t*, const PairProjection<dcmplx>*>>& terms,
                                            const std::array<uint64_t,2>& domain, const Gaussian::Periodic_Gaussian_IBS* lat, const UnitCell& A,
                                            const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                            const Gaussian::LatticeScreener& screen, double relFS, FoldMemo& memo, const Gaussian::StreamFold* fold);
    //! The raw-raster twin of \c MakeFoldedCollocator (PairProjection::applyRawFolded).
    std::function<rvec_t(const std::vector<std::pair<const chmat_t*, const PairProjection<dcmplx>*>>&)>
        MakeFoldedRawCollocator(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const;

    //! \brief The GATHER's sibling: an exact \f$(V_L,\ \text{screen})\to h\f$ replay cache, per k-block.
    //!
    //! ⚠ WHY IT IS HERE AND NOT THE MOLECULAR SIDE'S \c IntegrateMemo (2026-08-28 census).  That memo
    //! stores the PHASE-INDEPENDENT per-offset reductions \f$B_{ij}(n)\f$ so a second k-block can contract
    //! new phases over one sweep — a different and still valuable capability — and it deliberately bypasses
    //! itself on two paths: screened calls (the active set moves with \f$D\f$ while its key is \f$V\f$
    //! alone) and FOLDED calls (its \c nb records \f$b\f$ WITHOUT the orbit multiplicity \c wm, and the
    //! replay never runs \c fillImages, so a folded replay would be wrong).  An imposed polarized run is
    //! BOTH, so it never memoized at all.
    //!
    //! The census measured what that costs: **30 gathers, 14 distinct, 16 with V AND screen bit-identical**
    //! — 53% pure repeat.  Caching the FINISHED \f$h\f$ sidesteps both bypasses, because if the field, the
    //! screen, the fold and the k-block all match then \f$h\f$ matches, whatever route produced it.  Living
    //! in \c GPW_Evaluator is what makes "the same k-block" true by construction — the molecular evaluator
    //! is SHARED across k and only ever sees the phase as an opaque callable.
    struct GatherMemo
    {
        struct Entry { std::vector<rvec_t> V_L; chmat_t screen; bool hasScreen=false; chmat_t h; };
        std::vector<Entry> entries;                      //!< most-recent-first, bounded by CollocMemo::Depth()
        //! EXACT match on every field sample and every screen element — never a relaxed compare, for the
        //! same reason the density memo is exact: a replay must be bit-identical to the sweep it replaces.
        bool Lookup(const std::vector<rvec_t>& V_L, const chmat_t* screen, chmat_t& hOut) const;
        void Store (const std::vector<rvec_t>& V_L, const chmat_t* screen, const chmat_t& h);
        double heldBytes=0.0;   //!< as CollocMemo::heldBytes: the bytes it holds, filed as each Store's change
    };
    mutable std::shared_ptr<GatherMemo> itsGatherMemo;    //!< shared by the ball and raw integrator closures
    //! The REL_CUTOFF ladder of a fit grid, as the transition pair needs it -- geometry-fixed, so built once per
    //! fit basis (keyed by its content ID, never a pointer) instead of once per kernel application.
    //! THE XC FEED (defined in the Imp): rho[D] at L0's points, the completion rung's pairs by the ladder's \c XCRungFeed.  ONE
    //! definition for the ground-state raw closures and the transition raw raster, so the response kernel stays dE/dD's derivative.
    struct XCFeed;
    //! \a lad's feed under \a mode.  THROWS on a ladder the feed cannot read (see the Imp).
    static std::shared_ptr<const XCFeed> MakeXCFeed(RasterLevels lad, XCRungFeed mode, const Gaussian::Periodic_Gaussian_IBS* lat, double relFS);
    struct TransitionLadder
    {
        std::vector<std::shared_ptr<const PlaneWave::PW_Grid_Evaluator>> levels;
        std::vector<ivec3_t> N;
        std::vector<double>  ecut;
        std::shared_ptr<const XCFeed> feed;   //!< the raw raster's XC feed over this ladder (the ground state's own)
    };
    const TransitionLadder& Ladder(const std::string& key, const PlaneWave::PW_Grid_Evaluator& grid) const [[clang::lifetimebound]];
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
    static std::vector<Gaussian::LatticeSum1E::GaussianFunction> GaussianYlmTerms(const rvec3_t& C, int l, int m,
                                                                                 const std::vector<Math::Gaussian>& radial);
    cvec_t ProjectOntoGaussianYlm(const rvec3_t& C, int l, int m, const std::vector<Math::Gaussian>& radial,
                                  const Gaussian::LatticeSum1E::cellphase_t& phase) const;
    //! The matrix-free density->\f$\tilde\rho\f$ (\a coulomb=false) or ->\f$V_H\f$ (\a coulomb=true,
    //! \f$4\pi/G^2\f$ folded in) map, as a closure: ANALYTIC per-pair collocation on the multi-grid ladder
    //! (\c LatticeSum1E::CollocateDensity), one FFT per level, \f$\tilde\rho\f$ combined NESTED in G-space --
    //! the \c PairProjection<dcmplx>::apply realization.
    //! The collocator over an EXPLICIT fit grid: the ladder derives from \a grid (the tensor's requested
    //! \f$\{G\}\f$), NOT the block's own \c itsFFT_R_G_Grids -- the closure captures its own ladder built from \a grid.
    std::function<ΔG_Map(const chmat_t&)> MakeCollocator(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const;
    //! \brief The k-FOLDED forward (PairProjection::applyFolded): \c MakeCollocator for the SUM of several blocks' densities, every
    //! block in this block's fold domain (the same lattice basis and ladder), in ONE collocation (LatticeSum1E::CollocateDensityFolded).
    std::function<ΔG_Map(const std::vector<std::pair<const chmat_t*, const PairProjection<dcmplx>*>>&)>
        MakeFoldedCollocator(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const;
    //! The BACKWARD adjoint of \c MakeCollocator: a self-contained field->matrix integrate-back over \a grid's
    //! ladder -- the \c PairProjection<dcmplx>::applyAdjoint the Overlap3C/Repulsion3C(grid) tensors carry (doc/GPWPlan §0e step2).
    std::function<chmat_t(const std::function<dcmplx(const ivec3_t&)>&)>
        MakeIntegrator(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const;
    //! THE DERIVATIVE of \c MakeIntegrator, beside it (GeometryOptimizationPlan §13.2; the user's 2026-11-08 pre-approval): the
    //! \c PairProjection<dcmplx>::applyAdjointPullback the same tensors carry.  The SAME level restriction of the field, then
    //! \c LatticeCollocation::IntegratePotentialPullback at fixed D: \f$\partial_R\mathrm{Re}\,\mathrm{Tr}(D\,h[f])\f$ per site.
    std::function<rvec3vec_t(const std::function<dcmplx(const ivec3_t&)>&, const chmat_t&, const Structure*)>
        MakeIntegratorPullback(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const;
    //! THE STRAIN DERIVATIVE of \c MakeIntegrator beside its pullback (doc/Records/CellHalf_Design.md §5; lane H 2026-11-11): the
    //! \c PairProjection<dcmplx>::applyAdjointVirial the same tensors carry, the orbital side.  The SAME level restriction of the field
    //! (held per G index, so per raster index), then \c LatticeCollocation::IntegratePotentialVirial at fixed D.
    std::function<rmat3d_t(const std::function<dcmplx(const ivec3_t&)>&, const chmat_t&, const Structure*)>
        MakeIntegratorVirial(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const;
    //! The k-folds of the two above (PairProjection::applyAdjointPullbackFolded / applyAdjointVirialFolded): the same restriction of
    //! the field, then one jet walk over the summed blocks (\c LatticeCollocation::IntegratePotentialPullbackFolded / VirialFolded).
    std::function<rvec3vec_t(const std::function<dcmplx(const ivec3_t&)>&,
                             const std::vector<std::pair<const chmat_t*, const PairProjection<dcmplx>*>>&, const Structure*)>
        MakeIntegratorPullbackFolded(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const;
    std::function<rmat3d_t(const std::function<dcmplx(const ivec3_t&)>&,
                           const std::vector<std::pair<const chmat_t*, const PairProjection<dcmplx>*>>&, const Structure*)>
        MakeIntegratorVirialFolded(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const;
    //! Each term's D with its block's phase (\c PairProjection::foldPhase), THROWING when a block is outside \a domain.
    static std::vector<std::pair<const chmat_t*, const Gaussian::LatticeSum1E::cellphase_t*>>
        PhasedTerms(const std::vector<std::pair<const chmat_t*, const PairProjection<dcmplx>*>>& terms, const std::array<uint64_t,2>& domain);
    //! \brief The RAW-RASTER pair (doc/GPWPlan 0.5(f2)) -- \c PairProjection<dcmplx>::applyRaw / \c applyRawAdjoint.
    //! \c MakeRawCollocator: \f$D\to\rho_{DM}(r)\f$ on \a grid's raster -- the finest ladder level kept RAW
    //! (its analytic samples are pointwise \f$\ge 0\f$ to screening-\f$\varepsilon\f$ for PSD \f$D\f$), every
    //! other level transferred SPECTRALLY (zero-pad up / band-drop down, no ball restriction anywhere).
    //! \c MakeRawIntegrator: the exact transpose -- \f$v(r)\f$ band-truncates to each level's box, inverse-FFTs,
    //! and gathers through the SAME analytic \c IntegratePotential, so \f$H_{xc}=\partial E_{xc}/\partial D\f$
    //! exactly (the FFT normalisations cancel against the \f$\Omega/N_{pts}\f$ quadrature weights -- no factors).
    //! Both share \c CollocMemo with the ball closures (one collocation per (D, ladder) per iteration).
    std::function<rvec_t(const chmat_t&)> MakeRawCollocator(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const;
    std::function<chmat_t(const rvec_t&)> MakeRawIntegrator(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const;
    //! The derivatives of \c MakeRawIntegrator's closure at fixed \a v and \a D (\c PairProjection::applyRawAdjointPullback / Virial; lane B
    //! 2026-11-19): the SAME ladder and the SAME spectral transfer of \a v onto its levels (\c RawLevelFields), then the gather's pullback /
    //! virial on the SAME screener and relative rule.  No memo: a force is asked once per geometry.
    std::function<rvec3vec_t(const rvec_t&, const chmat_t&, const Structure*)> MakeRawIntegratorPullback(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const;
    std::function<rmat3d_t  (const rvec_t&, const chmat_t&, const Structure*)> MakeRawIntegratorVirial  (std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const;
    //! The KB-quadrature integration mesh params (uniform): the density grid's cutoff FLOORED at what the
    //! \f$\langle\chi|\beta\rangle\f$ integrand itself needs, \f$C\alpha_{\max}+\alpha_\beta\f$ (V2.5).
    qcMesh::MeshParams PPMeshParams(const Structure* cl, const SpeciesProjectorSet_R& sep) const;

    //! The ladder over the density grid (\c GpwRasterLadder::Levels): level [0] the density grid (resolution reference), coarser
    //! levels following, the top completion rung LAST.  The density collocation (MakeCollocator), the integrate-back (OverlapMatrix)
    //! and the local-PP sweep (MakeLocalPP) all run per-pair on the FULL ladder; nBase only labels the top rung (diagnostics).
    const RasterLevels& Levels() const {return itsLadder->Levels();}

    //! \brief THE LONG-RANGE LOCAL PP's ASSEMBLY, shared by its matrix and its derivatives (one construction, so the force differentiates the
    //! matrix the energy uses): the custom ladder (\c GpwRasterLadder::MakeVlocLongLevels at the field's sharpness \a beta), the explicit
    //! harmonic pair routing (\c StaticFieldPairLevels), a G-space field put on every level, and the gather on that routing.
    struct LongPPAssembly { RasterLevels lad; std::vector<size_t> lv; };
    LongPPAssembly MakeLongPPAssembly(double beta) const;
    //! \a Vt on each level's {G} (dG = 0 dropped by the caller's closure); \a symmetric folds by the run's density group (only for a field
    //! with the group's symmetry: V_long itself, never a derivative field).
    std::vector<rvec_t> LongPPFields(const LongPPAssembly& a, const std::function<dcmplx(const ivec3_t&)>& Vt, bool symmetric) const;
    chmat_t GatherLongPP(const LongPPAssembly& a, const std::vector<rvec_t>& V_L) const;
    //! The derivatives of \c MakeLocalPPLong: the gradient (\a virial false) or the virial (\a virial true) of Re Tr(D M_long).
    Gaussian::LatticeSum1E::GeometryPullback LocalPPLongPullback(const Structure* cl, const SpeciesRadialField& loc, const chmat_t& D, bool virial) const;
};

// (The spec checks -- static_assert(isLattice_{1E,DFT}_Evaluator<GPW_Evaluator>) -- sit beside GPW_IBS, where
//  engine meets spec; an engine never names its spec.  TaxonomyPlan §1.7 / step 1a0.)

} //namespace
