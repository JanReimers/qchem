// File: BasisSet/Gaussian/Lattice/GPW_IBS.C  Gaussian-And-Plane-Waves irrep basis set for one k-point.
//! \file BasisSet/Gaussian/Lattice/GPW_IBS.C
//! \brief Gaussian-And-Plane-Waves irrep basis set for one k-point.
//! \ingroup qcGaussian_BS
//
// The GPW sibling of PlaneWave::PlaneWave_IBS: a complex (dcmplx) Orbital_1E_IBS whose functions are periodic GAUSSIANS
// (Bloch sums of contracted Gaussians standing at the cell's atoms) rather than plane waves.  As with the PW
// basis, all the geometry lives in a shared evaluator (GPW_Evaluator) and the evaluator-templated
// Lattice::Orbital_1E_IBS<E> mixin forwards op()/Gradient/GetNumFunctions/MakeOverlap/MakeKinetic/MakeNuclear to it
// -- "GPW is a new evaluator, not a new IBS" (doc/MolecularPP_HarmonizationRound2.md section 2.5), so this
// class is almost empty (ctors + identity).  The periodic Gaussian 1E integrals themselves are computed by the
// molecular Gaussian basis GPW_Evaluator owns (via Gaussian::LatticeSum1E), never here.
//
// SCOPE (first increment): the 1E tier at the GAMMA point.  The DFT tier (Hartree/XC by collocation) and the
// external pseudopotential are NOT mixed in yet -- they are later increments.
export module qchem.BasisSet.Gaussian.Lattice.GPW_IBS;
import std.compat;
export import qchem.BasisSet.Gaussian.Lattice.CellImages;   // CellImages: the lattice-image mode the ctor takes (its own module, D-BUILD-BLAST)
export import qchem.BasisSet.BasisCache;   // a block's constructor takes its parent's cache (IntegralCacheOwnershipPlan S3a)
export import qchem.BasisSet.FunctionLabels;   // AoLMultipletLabels (the usage heat map's function labels)
import qchem.BasisSet.Gaussian.Lattice.GPW_Evaluator;  // GPW_Evaluator (base subobject) -- NOT re-exported (internal)
import qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;   // StreamFold: the primary ctor's stream-fold param (V-SYMOPS-ON-BASIS)
import qchem.BasisSet.Lattice_IBS;                // the G=T spec: isLattice_{1E,DFT}_Evaluator + Lattice::Orbital_{1E,DFT}_IBS<E,T> (mixins)
import qchem.Symmetry.Lattice_3D.SpaceGroup;       // DirectOp {W|τ} -- the direct ops threaded to the Vxc fit basis
export import qchem.Symmetry.StarGroup;            // StarGroup: the imposed density group (the primary ctor's group param)
import qchem.BasisSet.Internal.IrrepBasisSetImp;  // IrrepBasisSetImp<T>: GetSymmetry/GetSymt/GetIrrep
import qchem.BasisSet.Internal.CachedIntegrals;   // CachedFit3C: the DFT tier's 3-centre cache (D-BASISCACHE-FANIN)
export import qchem.BasisSet.Orbital_DFT_IBS;          // Orbital_DFT_IBS<T,dcmplx> (the DFT capability; Create*FitBasisSet)
export import qchem.BasisSet.Orbital_PP_IBS;          // the species-field integral service (V1.2)
export import qchem.BasisSet;                      // Real_BS (the molecular Gaussian basis handed to the ctor)
export import qchem.BasisSet.AoLMultipletSource;          // the LMultiplet-layout face this block forwards to its molecular block
export import qchem.BasisSet.PointImages;            // BlochImageSource: my images, shared by every k-block over my molecular basis (shared Φ)
export import qchem.BasisSet.RasterDensityProjector; // RasterPairCollocation: my pair products collocate RAW on a fit raster (R1.0n/o)
export import qchem.BasisSet.OrbitalImageSource;     // the image of this block's orbitals under a crystal op (KAxisPlan P4)
export import qchem.BasisSet.BareCoulombSource;      // the ACBN0 face it forwards too (+U increment 3, 2026-09-21)
export import qchem.BasisSet.AtomCentredSet;       // the +U projector functions' overlap face (HubbardProjectorPlan D2)
export import qchem.BasisSet.Transition_DFT_IBS;     // the (k+q, k) transition pair (LinearResponsePlan B2)
export import qchem.BasisSet.IrrepFold;              // the irrep fold: my lattice basis's other k-blocks share my real-space walks (D-KFOLDABLE-CAST)
export import qchem.UnitCell;                      // UnitCell (the direct lattice handed to the ctor)
export import qchem.Mesh.Maker;                    // qcMesh::MeshMaker (the PP fallback quadrature's maker handed to the ctor)
export import qchem.BasisSet.Gaussian.Lattice.RasterLadder;  // GpwRasterLadder (the ladder a fit carries, which every collocation reads)
import qchem.Symmetry;                            // sym_t (the Bloch irrep)
import qchem.Structure;                           // Structure (Create*FitBasisSet arg)
import qchem.Types;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

export namespace qchem::BasisSet::Gaussian
{

// The spec is checked where engine meets spec (TaxonomyPlan §1.7 / 1a0): GPW_Evaluator is a Gaussian engine
// that satisfies the LATTICE spec structurally, without inheriting from the plane-wave engine.
static_assert(Lattice::isLattice_1E_Evaluator <GPW_Evaluator>, "GPW_Evaluator must satisfy isLattice_1E_Evaluator");
// NOT isLattice_DFT_Evaluator since GridOwnershipDesign S4c step 3: a GPW block holds no raster, so it has no fit-free 3-centre tensors; the
// DFT tier below builds them on the requested fit's grid and ladder, and lists the face and its cache directly.

//! \brief GPW basis for a single k-point: periodic Gaussians on a lattice.  Built from a molecular
//! Gaussian basis (over the cell's atoms) + the cell.
//!
//! TEMPLATED ON THE ORBITAL SCALAR \c T (doc/RealComplexPlan.md Step 3): \c tGPW_IBS<dcmplx> is the
//! general-k block (the alias \c GPW_IBS keeps every existing spelling); \c tGPW_IBS<double> is a REAL
//! TRIM block -- \c IrrepBasisSet<double> functions, real S/T/V/KB (the evaluator's exactly-real results
//! ASSERT-narrowed via \c ToScalar; bitwise by Step 0) -- while the FIT side stays the run's complex
//! G-space basis: it IS-A \c Orbital_DFT_IBS<double,dcmplx>, exactly the V1.1 two-axis combination.
//! The evaluator base is UNCHANGED (complex internally); making its streams real is a later, purely
//! performance increment.
template <class T> class tGPW_IBS
    : public Lattice::Orbital_1E_IBS<GPW_Evaluator,T>   // op()/Gradient/GetNumFunctions/MakeOverlap/MakeKinetic/MakeNuclear
    , public virtual CachedFit3C<T,dcmplx>        // DFT tier: Overlap3C / Repulsion3C cached in the parent's cache (D-BASISCACHE-FANIN)
    , public virtual Orbital_DFT_IBS<T,dcmplx>    // DFT tier: MakeRepulsion3C/MakeOverlap3C on the requested fit's own grid and ladder
    , public IrrepBasisSetImp<T>          // supplies GetSymmetry/GetSymt/GetIrrep + itsSymmetry
    , public Orbital_PP_IBS<T>                     // species-field assembly (real-space); PW_Pseudo casts ACROSS to this
    , public GPW_Evaluator                          // the shared Gaussian evaluator (Cast() target for the mixins)
    , public virtual AoLMultipletSource        // built from the molecular block's LMultiplets, same order (+U, 2026-09-19)
    , public virtual AoLMultipletLabels        // its functions' labels ARE those LMultiplets' (a Bloch sum per AO; the usage heat map)
    , public virtual OrbitalImageSource   // C_{gk} = M C_k under a crystal op (KAxisPlan P4)
    , public virtual BlochImageSource     // the k-independent images of my functions on a point set (the δ fit's shared Φ)
    , public virtual RasterPairCollocation   // my pair products collocate RAW on a fit raster: the raw XC/mixer route (R1.0n/o)
    , public virtual BareCoulombSource    // the molecular block's bare (m1m2|m3m4): central cell only (ACBN0, 2026-09-21)
    , public virtual AtomCentredOverlapSource<T>   // <chi_i^k|an atom-centred function> (+U projectors, HubbardProjectorPlan D2)
    , public virtual Transition_DFT_IBS   // the (k+q, k) transition density, this block the ket (LinearResponsePlan B2)
    , public Symmetry::DenseRepresentation<T>       // M_g on this block (S3): the Bloch op rep, for g in the little group of k
    , public virtual KFoldable            // the Bloch phases my fold transform carries (lane A 2026-11-22)
    , public virtual IrrepFoldAdjoint<T>  // the irrep fold of my centre adjoint: one walk for every k-block of my basis (D-KFOLDABLE-CAST)
    , public virtual IrrepFoldForward<T>  // ...and of my point tables: the lattice basis's images once per chunk, phased at my k (V-ONE-FOLD (ii))
{
protected:
    //! \f$M_g\f$ = \c OrbitalImage(g) -- the LMultiplet permutation × angular rep × Bloch phase -- when \a g maps k onto itself
    //! (mod a reciprocal lattice vector); THROWS otherwise (g carries this block into the block at gk: no single-block rep).
    //! Built in the block's OWN functions (its LMultiplets and its exact ±1 TRIM phases), then the one exact narrow
    //! (\c Lattice::ToScalar) -- so a real TRIM block, at Γ or not, is a Representation<double> with no TRIM-specific code here.
    virtual mat_t<T> MakeRepMatrix(const Symmetry::SymOp& g) const override;
public:
    //! \name THE TRANSITION PAIR (doc/LinearResponsePlan.md §3d B2): this block is the KET, \a bra any block over the
    //! same molecular AOs (checked: THROWS otherwise, finding 6).  The fit basis's own grid sets the ladder, as for
    //! the ground-state tensors; the evaluator is complex internally, so both block scalars answer.
    //!@{
    virtual std::string TransitionBasisID() const override {return GPW_Evaluator::TransitionID();}
    virtual bool XCReadsRawRaster() const override {return GPW_Evaluator::FeedsRawXC();}   // RasterPairCollocation: the setup's feed decision
    virtual ΔGq_Map TransitionRepulsion(const cFIT_CD_ABS& c, const Transition_DFT_IBS& bra,
                                        const mat_t<dcmplx>& dD, const rvec3_t& q) const override;
    virtual mat_t<dcmplx> TransitionPotential(const cFIT_CD_ABS& c, const Transition_DFT_IBS& bra,
                                              const ΔGq_Map& V) const override;
    virtual cvec_t TransitionOnGrid(const cFIT_SF_ABS& c, const Transition_DFT_IBS& bra,
                                    const mat_t<dcmplx>& dD, const rvec3_t& q) const override;
    virtual mat_t<dcmplx> TransitionGridAdjoint(const cFIT_SF_ABS& c, const Transition_DFT_IBS& bra,
                                                const cvec_t& v, const rvec3_t& q) const override;
    //!@}
    //! \copydoc BasisSet::AoLMultipletSource::GetAoLMultiplets
    //! A Bloch sum per AO keeps the AO's LMultiplet layout, so the molecular block's answer IS this block's.
    virtual std::vector<Symmetry::Molecule::AoLMultiplet> GetAoLMultiplets() const override
    {
        const auto& src=RequireFace<AoLMultipletSource>(GPW_Evaluator::MolecularBlock(), "GPW_IBS::MolecularBlock", "its molecular block");
        return src.GetAoLMultiplets();
    }
    //! \copydoc BasisSet::OrbitalImageSource::OrbitalImage
    //! The Bloch sum keeps the molecular block's LMultiplets, so the image is that LMultiplet list's, on this block's cell and k.
    virtual mat_t<dcmplx> OrbitalImage(const Symmetry::SymOp& g) const override;
    //! \name BasisSet::BlochImageSource: the evaluator's split of \c EvalMany at the phase (the molecular block's images, my k's phases).
    //!@{
    virtual bool CanMakePointImages() const override {return GPW_Evaluator::CanMakePointImages();}
    virtual const InstanceToken& ImageSource() const override {return GPW_Evaluator::ImageSource();}
    virtual PointImages MakePointImages(const rvec3vec_t& pts) const override {return GPW_Evaluator::MakePointImages(pts);}
    virtual std::array<PointImages,3> MakePointGradientImages(const rvec3vec_t& pts) const override {return GPW_Evaluator::MakePointGradientImages(pts);}
    virtual cvec_t ImagePhases(const PointImages& images) const override {return GPW_Evaluator::ImagePhases(images);}
    //!@}
    //! \copydoc BasisSet::BareCoulombSource::BareCoulomb
    //! ACBN0 wants the AO in the CENTRAL CELL, unscreened and un-summed (Agapito et al. eq 4, g=l=m=0): that
    //! is the molecular block's integral, so forward -- the Bloch phase and the image sum are deliberately absent.
    virtual ERI4Block BareCoulomb(const std::vector<size_t>& cols) const override
    {
        const auto& src=RequireFace<BareCoulombSource>(GPW_Evaluator::MolecularBlock(), "GPW_IBS::MolecularBlock", "its molecular block");
        return src.BareCoulomb(cols);
    }
    //! \copydoc BasisSet::AtomCentredOverlapSource::MakeAtomCentredOverlap
    //! Analytic, through the evaluator's KB projection seam (the spherical view answers by congruence beneath
    //! it); THROWS for a set without the closed-Gaussian face.  Real on a TRIM block (the exact narrow).
    virtual mat_t<T> MakeAtomCentredOverlap(const AtomCentredSet& set) const override;
    virtual hmat_t<T> MakeSetOverlap(const AtomCentredSet& set) const override;
    //! \copydoc BasisSet::AtomCentredOverlapSource::MakeAtomCentredOverlapPullback
    //! The evaluator's lattice walk (\c GPW_Evaluator::AtomCentredOverlapPullback), one walk giving the gradient and the virial; a real TRIM
    //! block hands its G over widened (its Bloch sums are real).
    virtual bool CanPullbackAtomCentredOverlap(const AtomCentredSet& set) const override {return GPW_Evaluator::CanPullbackAtomCentredOverlap(set);}
    virtual Outcome<rvec3vec_t,AD::NoGradient> MakeAtomCentredOverlapPullback(const Structure* cl, const AtomCentredSet& set,
                                                                              const std::vector<size_t>& centreAtom, const mat_t<T>& G) const override;
    virtual Outcome<rmat3d_t,AD::NoGradient> MakeAtomCentredOverlapVirial(const Structure* cl, const AtomCentredSet& set,
                                                                            const std::vector<size_t>& centreAtom, const mat_t<T>& G) const override;
    // (The old MakeOverlap overload-set merge is gone with the field bridge -- V1.1(iii): only the no-arg
    //  <i|j> build exists now, and the 1E mixin's override dominates the shared virtual base's.)

    //! \brief Primary constructor: the Bloch symmetry IS the k-label (\f$k=\f$ Symmetry::Lattice_3D::Getk).
    //! \param cell  the direct lattice (its atoms carry the Gaussian centres; source of the cell geometry).
    //! \param irrep the Bloch irrep (a BlochQN); this increment requires \f$k=\Gamma\f$.
    //! \param mol   the molecular Gaussian orbital basis built over \a cell's atoms (kept alive by the evaluator).
    //! \param fallback the rules of the one raster the block owns (\c GpwFallbackRaster: a non-Gaussian PP's fallbacks).  The block holds NO
    //!              ladder (GridOwnershipDesign S4c step 3): every collocation reads the ladder its fit carries.
    //! \param images  the lattice-image MODE (see \c CellImages; default \c Periodic).
    //! \param meshMaker  (every ctor) builds the separable PP's fallback quadrature over \a cell: DEMANDED, never null (V-MESH-FACTORY §4.4).
    tGPW_IBS(const std::shared_ptr<BasisCache>& cache, const UnitCell& cell, std::shared_ptr<const qcMesh::MeshMaker> meshMaker, const sym_t& irrep,
            std::shared_ptr<const Real_BS> mol, GpwFallbackRaster fallback,
            std::shared_ptr<const LatticeScreener> screener,              //!< the run's collocation screener (\c GPWParams::screener): DEMANDED
            std::shared_ptr<const StreamFold> streamFold,                 //!< the T3 stream fold (an imposed Γ-only run's, from the factory); null = free
            CellImages images = CellImages::Periodic,
            std::shared_ptr<const Symmetry::StarGroup> group = nullptr,   //!< the imposed density group the T1 {G}-star fold asks (null = {E})
            const GPWTolerances& tol = {},                                //!< the typed numerical tolerances (D-ENV step 5)
            std::shared_ptr<const GPW_OrbitalCore> core = nullptr,        //!< the point's orbital core for this k-block (\c GPWParams::cores, S4b); null = own
            std::shared_ptr<LocalPPLongStore> longStore = nullptr);       //!< the point's shared V_loc long matrices (\c GPWParams::longStore); null = own

    //! \brief A block built BARE (the unit tests): its fallback raster rules from \a grids, \a cutoffFactor, \a ladderFactor and
    //! \a rasterFields, and the default (D-aware) collocation screener at \a tol's floor (\c MakeLatticeScreener).  No imposed ops.  The block
    //! has no grid (S4c step 3): a caller that collocates builds the point's ladder (\c MakeRasterLadder, the same \a grids and settings) and
    //! hands the block a fit over it (\c MakeGpwDensityFit / \c MakeGpwVxcFit).
    //! \a grids: the r-grid registry of the caller's point (the block is its own point): the fallback ladder's levels come from it.
    tGPW_IBS(const std::shared_ptr<BasisCache>& cache, const UnitCell& cell, std::shared_ptr<const qcMesh::MeshMaker> meshMaker, const sym_t& irrep,
            std::shared_ptr<const Real_BS> mol, std::shared_ptr<qcMesh::RasterGridRegistry> grids,
            CellImages images = CellImages::Periodic, double cutoffFactor = 2.0, double ladderFactor = 4.0,
            RasterFields rasterFields = RasterFields::HartreeXC, const GPWTolerances& tol = {});

    //! \brief The bare block in BZ-grid indices: builds the Bloch irrep \c BlochFactory(N,kIndex).
    tGPW_IBS(const std::shared_ptr<BasisCache>& cache, const UnitCell& cell, std::shared_ptr<const qcMesh::MeshMaker> meshMaker, const ivec3_t& N, const ivec3_t& kIndex,
            std::shared_ptr<const Real_BS> mol, std::shared_ptr<qcMesh::RasterGridRegistry> grids,
            CellImages images = CellImages::Periodic, double cutoffFactor = 2.0, double ladderFactor = 4.0,
            RasterFields rasterFields = RasterFields::HartreeXC, const GPWTolerances& tol = {});

    //! \brief The DFT factory seam (Orbital_DFT_IBS<dcmplx>): THROWS.  A GPW fit is made over the point's ladder, which only the whole set
    //! holds (\c GPW_BasisSet's overrides, \c MakeGpwDensityFit / \c MakeGpwVxcFit); the block holds no ladder (GridOwnershipDesign S4c
    //! step 3, D1 ruled 2026-12-24: the sets keep forwarding, GPW_BasisSet overrides, the block's two factories throw).
    virtual cFIT_CD_ABS* CreateCDFitBasisSet(const Structure* cl, const FitRecipe_CD& recipe) const override;
    virtual cFIT_SF_ABS* CreateVxcFitBasisSet(const Structure* cl, const FitRecipe_Vxc& recipe) const override;

    //! \brief The species-field integral service (Orbital_PP_IBS<T>): assemble \f$\langle i|v|j\rangle\f$ for a
    //! species radial field and \f$\langle i|V_{NL}|j\rangle\f$ for a projector set in REAL SPACE (cross-cast the
    //! projector set to its \c _R face, delegate to the evaluator's mesh quadrature).  This is what lets the
    //! plane-wave \c PW_Pseudo term (and thus the whole \c Ham_PW_DFT) drive a GPW basis unchanged -- GPW answers
    //! the same abstract cross-cast a PW basis does.  The RANGE selects the route (doc/GPWPlan.md 0e-PP): the
    //! LONG (softened-Coulomb) part is assembled analytically on the smooth density-grid integrate-back
    //! (\c GPW_Evaluator::MakeLocalPPLong, folded into \c PW_Hartree); the SHORT (compact poly-Gaussian) part
    //! rides the analytic 3-centre lattice sum (or the sharp-field sweep for a non-Gaussian field); Full is the
    //! sweep over the whole field (a unit-test oracle == Long + Short).
    virtual hmat_t<T> MakeSpeciesFieldMatrix(const Structure* cl, const SpeciesRadialField& f, FieldRange, const IrrepBasisSet_IDs* raster) const override;
    virtual hmat_t<T> MakeProjectorMatrix   (const Structure* cl, const SpeciesProjectorSet& nl) const override;
    //! \brief d/dR and d/dε of the two assemblies (GeometryOptimizationPlan §13.2; doc/Records/CellHalf_Design.md §5; lane B 2026-11-19):
    //! the evaluator's lattice Enzyme walks (\c GPW_Evaluator::LocalPPPullback / \c SeparablePPPullback), one walk giving both the gradient
    //! and the virial (the LONG range's two are separate gathers).  Both local ranges and the KB projectors in closed-Gaussian form; the
    //! home-only mode refuses by name.  A real TRIM block hands its D over widened (the Bloch sums at a TRIM k are real).
    virtual bool CanPullbackSpeciesField(const SpeciesRadialField& f, FieldRange r) const override {return GPW_Evaluator::CanPullbackLocalPP(f, r);}
    virtual bool CanPullbackProjectors  (const SpeciesProjectorSet& ps)            const override {return GPW_Evaluator::CanPullbackSeparablePP(ps);}
    virtual Outcome<rvec3vec_t,AD::NoGradient> MakeSpeciesFieldPullback(const Structure* cl, const SpeciesRadialField& f, FieldRange r, const IrrepBasisSet_IDs* raster, const PairWeights& w) const override;
    virtual Outcome<rvec3vec_t,AD::NoGradient> MakeProjectorPullback(const Structure* cl, const SpeciesProjectorSet& ps, const hmat_t<T>& D) const override;
    virtual bool CanVirialSpeciesField(const SpeciesRadialField& f, FieldRange r) const override {return GPW_Evaluator::CanVirialLocalPP(f, r);}
    virtual bool CanVirialProjectors  (const SpeciesProjectorSet& ps)            const override {return GPW_Evaluator::CanPullbackSeparablePP(ps);}
    virtual Outcome<rmat3d_t,AD::NoGradient> MakeSpeciesFieldVirial(const Structure* cl, const SpeciesRadialField& f, FieldRange r, const IrrepBasisSet_IDs* raster, const PairWeights& w) const override;
    virtual Outcome<rmat3d_t,AD::NoGradient> MakeProjectorVirial(const Structure* cl, const SpeciesProjectorSet& ps, const hmat_t<T>& D) const override;
    virtual std::map<int,hmat_t<T>> MakeProjectorMatrixByL(const Structure* cl, const SpeciesProjectorSet& nl) const override;

    //! \copydoc BasisSet::CentreAdjoint::Adjoint
    //! The molecular seam's \c LatticeCollocation::BlochPointPullback at this block's phase and cell; a real TRIM block's D widened.  The
    //! home-only mode refuses (its functions are the finite molecule's).
    virtual Outcome<typename CentreAdjoint<T>::Result,AD::NoGradient>
        Adjoint(const rvec3vec_t& pts, const rvec_t& c, const hmat_t<T>& D, const Structure* st) const override;
    //! \copydoc BasisSet::CentreAdjoint::AdjointGGA -- \c GPW_Evaluator::PointSetPullbackGGA (the Bloch GGA jets, GGA
    //! stage 5c); a real TRIM block's D widened.  The home-only mode refuses, as \c Adjoint.
    virtual Outcome<typename CentreAdjoint<T>::Result,AD::NoGradient>
        AdjointGGA(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b, const hmat_t<T>& D, const Structure* st) const override;
    //! \copydoc BasisSet::CentreAdjoint::CanAdjoint -- false exactly in the home-only mode, where every Adjoint above refuses.
    virtual bool CanAdjoint() const override {return GPW_Evaluator::CanOneElectronPullback();}
    virtual bool CanAdjointGGA() const override {return GPW_Evaluator::CanOneElectronPullback();}
    //! \copydoc BasisSet::IrrepFoldAdjoint::AdjointFolded -- \c GPW_Evaluator::PointSetPullbackFolded, each member's Bloch phases read off its
    //! fold transform (the members of my domain are k-blocks of my basis, so a Bloch transform; any other THROWS).
    virtual Outcome<typename CentreAdjoint<T>::Result,AD::NoGradient>
        AdjointFolded(const rvec3vec_t& pts, const rvec_t& c, const std::vector<IrrepFoldTerm>& terms,
                                   const Structure* st) const override;
    //! \copydoc BasisSet::IrrepFoldAdjoint::AdjointGGAFolded -- \c GPW_Evaluator::PointSetPullbackGGAFolded.
    virtual Outcome<typename CentreAdjoint<T>::Result,AD::NoGradient>
        AdjointGGAFolded(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b, const std::vector<IrrepFoldTerm>& terms,
                                      const Structure* st) const override;
    //! \brief THE FOLDED FORWARD, Bloch realization (\c IrrepFoldForward; V-ONE-FOLD (ii), lane B 2026-12-19): the parent is my lattice basis's
    //! k-INDEPENDENT image record at a point chunk (\c MakePointImages / \c MakePointGradientImages), and my rows are its Bloch sum at my
    //! phases (\c PointImages::Bloch; a real TRIM block takes the real part, its phases being ±1).  This was the δ fit's chunk-phased fill
    //! (lane S 2026-12-02) and is the same arithmetic: each chunk's images enumerated once, phased into every k-block of the domain.
    //! THROWS when I have no lattice images (the molecule-in-a-box mode: the factory does not list such a block).
    virtual std::array<FoldParentRows,3> ParentRows(const rvec3vec_t& pts, bool gradient) const override;
    virtual mat_t<T>                     FromParent(const FoldParentRows& parent) const override;
    //! \copydoc BasisSet::IrrepFold::FoldDomain -- the one answer to both faces that ask it (\c IrrepFold, \c KFoldable).
    virtual std::array<uint64_t,2> FoldDomain() const override {return GPW_Evaluator::FoldDomain();}
    //! \copydoc BasisSet::IrrepFold::FoldTransform -- my Bloch phases.
    virtual IrrepFoldTransform FoldTransform() const override {return IrrepFoldTransform::Bloch(*this);}
    //! \copydoc BasisSet::KFoldable::FoldPhase
    virtual dcmplx FoldPhase(const ivec3_t& n) const override {return GPW_Evaluator::FoldPhase(n);}

    virtual std::string Name      () const override {return "GPW";}
    virtual std::string BasisSetID() const override; // geometry-aware cache key (Name + molecular ID + k + nR)

    // (The DFT 3-centre tensors are the base accessors' since S3a (doc/IntegralCacheOwnershipPlan.md §7): the PARENT's cache, keyed by
    //  the fit's instance serial.  GPW's tensors are MATRIX-FREE closures capturing this evaluator's per-run state (once the
    //  CollocMemo D-screen, deleted 2026-12-04; the collocation streams), so they must not outlive the run: the 2026-08-18 first-run anomaly was a process-
    //  wide cache carrying one run's converged D-screen into the next.  The parent's cache dies with the basis, which is the run's, so
    //  every run still replays fresh-process behaviour; this class's own instance memo (keyed by the fit's content ID) is retired.)

    virtual std::ostream& Write(std::ostream&) const override;

protected:
    //! \brief The DFT 3-centre tables (Orbital_DFT_IBS<dcmplx>) built over the REQUESTED fit basis's OWN grid -- NOT the
    //! block's \c DensityGrid.  \a c is the fit basis \c CreateCD/VxcFitBasisSet produced (it IS-A
    //! PlaneWave::PW_Grid_Evaluator carrying the density-fit \f${G}\f$/grid policy), so we hand its grid to the evaluator:
    //! the table returned is the one REQUESTED, on the ladder the fit carries (a block holds none since S4c step 3).
    virtual PairProjection<dcmplx> MakeRepulsion3C(const cFIT_CD_ABS& c) const override;
    virtual PairProjection<dcmplx> MakeOverlap3C  (const cFIT_SF_ABS& c) const override;
    //! The reciprocal-space Hartree has no 3-centre pullback face here (its force goes through the fit's contraction pullback), as for every
    //! lattice block (what the shared \c Lattice::Orbital_DFT_IBS mixin said before S4c step 3 left it).
    virtual bool CanPullbackRepulsion3C(const cFIT_CD_ABS&) const override {return false;}
    virtual Outcome<rvec3vec_t,AD::NoGradient> MakeRepulsion3CPullback(const cFIT_CD_ABS&, const hmat_t<T>&, const cvec_t&, const Structure*) const override
        {return NoGeometryDerivativeYet<rvec3vec_t>("a GPW block", "3-centre repulsion pullback");}

    // (The ctor-injected density group lives on GPW_Evaluator -- its group ctor argument: the T1 {G}-star fold asks it.  The
    //  raster star-average is the run's group's since 2026-11-09, not the basis's.)
private:
    //! THROWS unless \a bra is built over my molecular AOs and \a rows x \a cols is bra x ket (finding 6).
    void CheckTransitionPair(const Transition_DFT_IBS& bra, size_t rows, size_t cols) const;
private:
    //! The separable PP's channel matrices: the orbital core's for a closed-Gaussian projector set (built once per k-block per point, S4b), else
    //! the evaluator's mesh quadrature.  Complex, as the evaluator assembles them.
    std::shared_ptr<const GPW_OrbitalCore::Channels> KBChannels(const Structure* cl, const SpeciesProjectorSet_R& sep) const;
    std::shared_ptr<LocalPPLongStore> itsLongStore;   //!< the point's V_loc long matrices (GridOwnershipDesign S3); null = build per block
    std::string StoreLabel() const;   //!< this block's key within the point stores: its symmetry ordering key and label (k and irrep)

};

//! Every pre-Step-3 spelling: the general-k complex block.  A TRIM block is tGPW_IBS<double>.
using GPW_IBS = tGPW_IBS<dcmplx>;

} //namespace
