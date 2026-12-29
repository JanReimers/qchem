// File: BasisSet/Internal/SymmetryAdapted_IBS.C  Symmetry-adapted (SALC) decorator over an orbital IBS.
//! \file BasisSet/Internal/SymmetryAdapted_IBS.C
//! \brief Symmetry-adapted (SALC) decorator over an orbital IBS.
//! \ingroup qcBasisSet
//
// Stage 4 of the molecular-symmetry plan (doc/MolecularSymmetryPlan.md): one point-group
// irrep of a molecular basis, presented as a normal IrrepBasisSet so the SCF/accelerator
// stack is none the wiser.  It wraps the raw (whole-molecule) AO basis and an O_Gamma column
// block (nAO x dGamma) of the SALC transform, and returns every 1-electron matrix transformed
// to that irrep block:  M_Gamma = O_Gamma^T M_raw O_Gamma.  The raw matrix is the public,
// already-cached accessor (computed once, shared by all irreps); the transformed block is
// memoized by the existing cache under an irrep-specific AngularID -- both cached, no new
// cache code.  (The 2-electron Fock path -- build F_AO, slice per irrep -- comes next.)
// ★ WHY `.Internal.` (V1.20, ruled 2026-09-09).  Its ONLY consumers are
// `qchem.BasisSet.Gaussian.Point.SymmetryAdaptedBasisSet` and a molecular unit test — both inside the
// `src/BasisSet/` tree, but in a different CMake target (`qcMolecule_BS`).  The user ruled that the
// **qcBasisSet* family counts as ONE library** for CLAUDE.md's "do not import internals across library
// BOUNDARIES" rule: `.Internal.` marks the family boundary, not the target boundary.  So this decorator —
// which no consumer outside the basis-set family has any business naming — moves in, and the rule keeps
// its teeth where it matters.  (The genuine violations the ruling exposes are the
// `qchem.BasisSet.GMap` imports from `qcChargeDensity` and `qcFitting`, which are unrelated
// libraries; filed as V1.20b.)
export module qchem.BasisSet.Internal.SymmetryAdapted_IBS;
import std.compat;
export import qchem.BasisSet.BasisCache;   // a block's constructor takes its parent's cache (IntegralCacheOwnershipPlan S3a)
export import qchem.BasisSet.Orbital_1E_IBS;
export import qchem.BasisSet.Orbital_HF_IBS;         // HF 2-electron CONTRACTION face (no ERI4 -- R1.7)
export import qchem.BasisSet.Orbital_PP_IBS;         // species fields, forwarded to the raw basis
export import qchem.BasisSet.Orbital_DFT_IBS;        // DFT 3-centre mixin (fitted Coulomb / Vxc)
import qchem.BasisSet.Internal.IrrepBasisSetImp;
export import qchem.BasisSet.HartreeExpansion;   // the exact Hartree energy of a D, the raw basis's
export import qchem.BasisSet.PointCoulomb;       // (ij|δ_g), the δ-projection Hartree's face the decorator forwards
export import qchem.BasisSet.FunctionLabels;     // FunctionLabels_IBS: a SALC's label, from the AOs its column touches
export import qchem.BasisSet.IrrepFold;          // IrrepFoldAdjoint<double>: the irrep blocks of one raw basis fold into one raw pass (D-IRREPFOLD-SALC)
import qchem.BasisSet.Internal.CachedIntegrals;   // the Cached* mixins the family lists beside its Make* (D-BASISCACHE-FANIN)
import qchem.Structure;
import qchem.Types;
import qchem.BasisSet.Fit_Types;   // FitQuadrature: the Vxc fit factory's quadrature argument (V-MESH-FACTORY §5)

export namespace qchem::BasisSet
{

// SymFockCache is GONE (V1.31).  It memoized the AO Coulomb/exchange per cd-irrep, keyed by BasisSetID and
// invalidated by an ELEMENTWISE density compare, to stop the composite's pair loop from doing ~N^2
// whole-molecule AO builds.  The loop is the wrong shape for this basis, not the builds: with the
// WholeSystemFock_IBS route below the composite assembles ONE AO density, this class builds ONCE, and every
// irrep slices that -- so there is nothing left to memoize.  See doc/CleanupCandidates.md V1.31.

class SymmetryAdapted_IBS
    : public virtual CachedFit3C<double>     // the 3-centre pair: the SALC Make* below, cached in the parent's cache (D-BASISCACHE-FANIN)
    , public virtual Orbital_1E_IBS<double>
    , public virtual Orbital_HF_IBS<double>  // HF Coulomb/exchange CONTRACTION only -- no ERI4 substrate
    , public virtual WholeSystemFock_IBS<double>  // ...and it builds the AO Fock ONCE, then slices (V1.31)
    , public virtual Orbital_DFT_IBS<double> // DFT 3-centre fitted Coulomb / Vxc
    , public virtual Orbital_PP_IBS<double>  // species fields: the raw basis's matrix, transformed
    , public IrrepBasisSetImp<double>        // provides GetSymmetry / GetSymt / GetIrrep
    , public Symmetry::IdentityRepresentation<double>   // a 1-D irrep block: M_g = χ(g)·1, |χ|² = 1, so its bilinear images are
                                                         // identities -- for the ops of the group it was adapted under (S3)
    , public virtual HartreeExpansionSource<double>   // the raw basis's, on the AO-folded D: the irreps of one density then add
    , public virtual PointCoulomb<double>       // (ij|δ_g): the raw basis's, forward on the AO-folded D, adjoint transformed (lane S 2026-11-25)
    , public virtual FunctionLabels_IBS         // names its SALCs from the raw block's labels (D-USAGE-LABELS, option A)
    , public virtual IrrepFoldAdjoint<double>   // the blocks of one raw basis fold: Σ_Γ O_Γ D_Γ O_Γᵀ, ONE raw pass (D-IRREPFOLD-SALC, lane B 2026-12-05)
    , public virtual IrrepFoldForward<double>   // ...and evaluate it ONCE per point chunk for every block's Φ table (D-IRREPFOLD-FORWARD)
{
public:
    // raw: the whole-molecule AO basis (not owned).  Oblock: this irrep's SALC columns
    // (nAO x dGamma).  label: Mulliken irrep label (used for the cache key + display).
    // group: the ops the SALCs were adapted under (SALCs::ops), SHARED by every block of the basis; {} = {E}.
    // rawS, rawT: the raw basis's S and <p^2>, SHARES of its one cached copy (tBasisSet::GetOverlap / GetKinetic, user ruling Q1
    // 2026-12-13), read ONCE by the factory and handed to every irrep block, so the raw matrices are built once, not once per irrep.
    SymmetryAdapted_IBS(const std::shared_ptr<BasisCache>& cache, const Orbital_1E_IBS<double>* raw, ReadOnly<rsmat_t> rawS, ReadOnly<rsmat_t> rawT,
                        const rmat_t& Oblock,
                        const std::string& label, const sym_t& sym,
                        std::shared_ptr<const std::vector<Symmetry::SymOp>> group={});

    virtual size_t GetNumFunctions() const override {return itsO.columns();}
    //! A SALC's label from the raw block's (an abstract-to-abstract cross-cast; empty when the raw block names none): its centres are
    //! the orbit of the AOs its column touches; its l, component and exponents are theirs when they all agree (-1 / empty when mixed).
    virtual std::vector<FunctionLabel> MakeFunctionLabels() const override;
    const rmat_t&  GetO() const [[clang::lifetimebound]] {return itsO;}        // this irrep's SALC columns

    // 1-electron integrals in the irrep basis (O^T M_raw O).
    virtual rsmat_t MakeOverlap()                 const override;
    virtual rsmat_t MakeKinetic()                 const override;
    virtual rsmat_t MakeNuclear(const Structure* cl) const override;
    // d/dR (GeometryOptimizationPlan §13.2).  M_Γ = Oᵀ M_raw O with the SALC columns O FIXED (they are symmetry-operation images, not
    // functions of R), so Tr(D ∂M_Γ/∂R) = Tr(O D Oᵀ ∂M_raw/∂R): every pullback below is the RAW basis's, handed this block's density
    // folded up to AO (AddAODensity), and a block can give one exactly when its raw basis can.  Summed over the irreps the AO densities
    // add to the whole-molecule D, so the force is the AO force of the same density -- along a symmetry-breaking direction too, since a
    // symmetric SCF density is stationary against the off-irrep rotations the blocking left out (F has no off-irrep block).
    virtual bool CanPullbackOverlap() const override;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeOverlapPullback(const PairWeights& w, const Structure* st) const override;
    virtual bool CanPullbackKinetic() const override;
    //! The density's PAIR WEIGHTS are already on my raw basis's pairs (the density folded them up, \c SALCPairWeights: user rulings
    //! 2026-12-19, V-BLOCK-DENSITY-SEAL), so they pass straight through; THROWS on weights of another size.
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeKineticPullback(const PairWeights& w, const Structure* st) const override;
    //! The virials forward through the same fold (CellHalf_Design §5): the SALC map is geometry- and strain-free.
    virtual bool CanVirialOverlap() const override;
    virtual Outcome<rmat3_t,AutoDiff::NoGradient> MakeOverlapVirial(const PairWeights& w, const Structure* st) const override;
    virtual bool CanVirialKinetic() const override;
    virtual Outcome<rmat3_t,AutoDiff::NoGradient> MakeKineticVirial(const PairWeights& w, const Structure* st) const override;
    virtual bool CanPullbackNuclear() const override;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeNuclearPullback(const PairWeights& w, const Structure* st) const override;
    //! The point-set quadrature derivative (\c CentreAdjoint::Adjoint), the raw basis's on the AO-folded D as the 1E pullbacks above: φ_Γ = Oᵀφ_raw
    //! at every point, so Σ_q c_q φ_Γᵀ D φ_Γ = Σ_q c_q φ_rawᵀ (O D Oᵀ) φ_raw.  Answers exactly when the raw basis has the face.
    virtual bool CanAdjoint() const override;
    virtual Outcome<CentreAdjoint<double>::Result,AutoDiff::NoGradient>
            Adjoint(const rvec3vec_t& pts, const rvec_t& c, const hmat_t<double>& D, const Structure* st) const override;
    //! The GGA sibling, forwarded to the raw AO block as \c Adjoint is (D folded up).
    virtual bool CanAdjointGGA() const override;
    virtual Outcome<CentreAdjoint<double>::Result,AutoDiff::NoGradient>
            AdjointGGA(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b, const hmat_t<double>& D, const Structure* st) const override;
    //! \brief THE IRREP FOLD (D-IRREPFOLD-SALC; \c IrrepFoldAdjoint): the blocks of one raw basis (my fold domain) fold their densities up into
    //! ONE AO density, D_AO = Σ_Γ O_Γ D_Γ O_Γᵀ, and the raw basis walks the points ONCE: the point-set pullback is linear in D, so this is the
    //! sum of the members' \c Adjoint calls, for one raw pass instead of g (g irreps).  Each member's O_Γ is read off its fold transform.
    virtual std::array<uint64_t,2> FoldDomain() const override;
    virtual IrrepFoldTransform     FoldTransform() const override {return IrrepFoldTransform::SALC(itsO);}
    virtual Outcome<CentreAdjoint<double>::Result,AutoDiff::NoGradient>
            AdjointFolded(const rvec3vec_t& pts, const rvec_t& c, const std::vector<IrrepFoldTerm>& terms, const Structure* st) const override;
    virtual Outcome<CentreAdjoint<double>::Result,AutoDiff::NoGradient>
            AdjointGGAFolded(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b, const std::vector<IrrepFoldTerm>& terms,
                             const Structure* st) const override;
    //! \brief THE FOLDED FORWARD (\c IrrepFoldForward, D-IRREPFOLD-FORWARD): the raw basis at a point set (its own batched op), and a
    //! block's rows from the raw rows, \f$P\,O_\Gamma\f$.  The δ fit basis asks the raw values once per point chunk for every block of my
    //! fold domain, instead of once per block.
    virtual std::array<FoldParentRows,3> ParentRows(const rvec3vec_t& pts, bool gradient) const override;
    virtual mat_t<double>                FromParent(const FoldParentRows& parent) const override {return FromRaw(parent.DenseRows());}
    //! The point-charge Coulomb integrals (PointCoulomb), the raw basis's through the SALC columns: (Γ_iΓ_j|δ_g) = (Oᵀ A_raw(g) O)_ij, so the
    //! forward is the raw forward on the folded-up D (Σ_ij D_ij (Oᵀ A O)_ij = Tr(O D Oᵀ A)) and the adjoint the raw adjoint transformed.  The
    //! raw pass runs per block, so k irreps pay k raw passes (a whole-system pass, built once and sliced, is the later lever).
    virtual bool CanPointCoulomb() const override;
    //! The raw basis's expansion (\c HartreeExpansion), \c Expand on O D Oᵀ.
    virtual bool CanExpandHartree() const override;
    virtual std::shared_ptr<const HartreeExpansion<double>> MakeHartreeExpansion() const override;
    virtual PairProjection<double> MakePointCoulomb(const rvec3vec_t& pts) const override;
    // Species fields (O^T M_raw O), when the raw basis can assemble them.
    virtual bool    CanAssembleField     (const SpeciesRadialField&)  const override;
    virtual bool    CanAssembleProjectors(const SpeciesProjectorSet&) const override;
    virtual rsmat_t MakeSpeciesFieldMatrix(const Structure*, const SpeciesRadialField&, FieldRange, const IrrepBasisSet_IDs* raster) const override;
    virtual rsmat_t MakeProjectorMatrix   (const Structure*, const SpeciesProjectorSet&) const override;
    // d/dR (GeometryOptimizationPlan §13.2): the raw basis's, on the AO-folded D (as the 1E pullbacks above).
    virtual bool CanPullbackSpeciesField(const SpeciesRadialField&, FieldRange) const override;
    virtual bool CanPullbackProjectors  (const SpeciesProjectorSet&) const override;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeSpeciesFieldPullback(const Structure*, const SpeciesRadialField&, FieldRange, const IrrepBasisSet_IDs* raster, const PairWeights&) const override;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeProjectorPullback(const Structure*, const SpeciesProjectorSet&, const hmat_t<double>&) const override;

    // 2-electron (HF): build the AO Coulomb/exchange from the cd-irrep's density block (linear
    // in D, so no 4-index ERI transform) and slice to this irrep.  Summed over the cd irreps by
    // the charge density, this yields O^T J_AO(D_total) O.
    virtual void AccumulateDirect  (rsmat_t& Jab, const rsmat_t& Dcd, const Orbital_HF_IBS<double>* bs_cd) const override;
    virtual void AccumulateExchange(rsmat_t& Kab, const rsmat_t& Dcd, const Orbital_HF_IBS<double>* bs_cd) const override;
    //! The SALC path builds the AO Fock and slices it -- there are no per-irrep-pair ERI4 blocks at all
    //! (this class has no ERI4 substrate face -- R1.7), so the ERI4 bra-ket fusion does not apply.  Fall
    //! back to the two independent AO slices (the whole-AO build already banks the full 8-fold symmetry).
    //! See doc/ERI4Rework.md §5.4.
    virtual void AccumulateDirectBoth(rsmat_t& Ji, rsmat_t& Jj, const rsmat_t& Di, const rsmat_t& Dj,
                                      const Orbital_HF_IBS<double>* cd) const override;
    virtual void AccumulateExchangeBoth(rsmat_t& Ki, rsmat_t& Kj, const rsmat_t& Di, const rsmat_t& Dj,
                                        const Orbital_HF_IBS<double>* cd) const override;
    // d/dR (GeometryOptimizationPlan §13.2): the raw basis's ERI pullback on BOTH blocks' AO-folded densities, the partner folding its own
    // block through the abstract whole-system face (as PairAOFock does).  Correct for any pair, but each call is one whole-AO pullback: the
    // composite's whole-system route (MakeAOPullback below) folds every block first and calls ONE, so a run never walks these N² times.
    virtual bool CanPullbackERI4(const Orbital_HF_IBS<double>* other) const override;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeDirectPullback  (const rsmat_t& Da, const rsmat_t& Db, const Orbital_HF_IBS<double>* other, const Structure* st) const override;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeExchangePullback(const rsmat_t& Da, const rsmat_t& Db, const Orbital_HF_IBS<double>* other, const Structure* st) const override;

    // --- WholeSystemFock_IBS (V1.31): the route the composite density actually takes for a SALC basis ---
    virtual size_t  AODimension() const override {return itsO.rows();}
    virtual void    AddAODensity(rsmat_t& Dao, const rsmat_t& D) const override;   // Dao += O D O^T
    virtual rsmat_t MakeAOFock  (const rsmat_t& Dao, bool exchange) const override;// the ONE whole-AO build
    virtual void    SliceAOFock (rsmat_t& Fab, const rsmat_t& Fao) const override; // Fab += O^T Fao O
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeAOPullback(const rsmat_t& Dao, bool exchange, const Structure* st) const override; // ∂Tr(Dao X[Dao])/∂R

    // DFT 3-centre fitted Coulomb / Vxc.  The cached accessors Overlap3C/Repulsion3C are inherited
    // from Orbital_DFT_IBS unchanged: they key the *transformed* block under this irrep's
    // AngularID and, on a miss, call our MakeXxx3C below.  MakeXxx3C transforms the raw basis's
    // *cached* 3C (now safe -- the integral cache is re-entrant), so the raw 3C is computed once
    // and shared by every irrep.  Fit bases are atom-centred (geometry, not symmetry), so creation
    // delegates to the raw DFT basis.
    virtual rFIT_CD_ABS* CreateCDFitBasisSet(const Structure*, const FitRecipe_CD& recipe) const override;
    virtual rFIT_SF_ABS* CreateVxcFitBasisSet(const Structure*, const FitRecipe_Vxc& recipe) const override;
protected:
    virtual PairProjection<double> MakeOverlap3C  (const rFIT_SF_ABS& c) const override;
    virtual PairProjection<double> MakeRepulsion3C(const rFIT_CD_ABS& c) const override;
public:
    // d/dR (GeometryOptimizationPlan §13.2): the raw DFT basis's, on the AO-folded D (the fit basis is the raw one's, atom-centred).
    virtual bool CanPullbackRepulsion3C(const rFIT_CD_ABS& c) const override;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeRepulsion3CPullback(const rFIT_CD_ABS& c, const hmat_t<double>& D, const rvec_t& a, const Structure* st) const override;

    // The per-irrep cache distinction lives in BasisSetID() (raw id + "[label]"), so each irrep's
    // transformed blocks key separately.  (No RadialID/AngularID -- those are the atom identity face;
    // a SALC basis is molecular, and keys on the raw basis's own BasisSetID.)
    virtual std::string BasisSetID() const override;
    virtual std::string Name()       const override;

    // VectorFunction: a SALC evaluated at r is O^T applied to the raw AO values.
    virtual rvec_t     operator()(const rvec3_t&) const override;
    //! The point-SET op and gradients (VectorFunction's batched faces): the raw basis's, then \f$O_\Gamma\f$ -- so a block alone also takes
    //! the raw basis's batched evaluation, not a pointwise loop.
    virtual mat_t<double>               operator()(const rvec3vec_t& rs) const override {return FromRaw((*itsRaw)(rs));}
    virtual std::array<mat_t<double>,3> Gradients (const rvec3vec_t& rs) const override;
    // d/dR, forward (GeometryOptimizationPlan §13.2): the gradient source awaits the user's ruling, so every family refuses for now.
    virtual Outcome<size_t,AutoDiff::NoGradient> Forward(const rvec3vec_t&, size_t, const Structure*, CentreJets<double>&) const override
        {return ::qchem::BasisSet::NoGeometryDerivativeYet<size_t>("a symmetry-adapted (SALC) block", "function jets");}
    virtual rvec3vec_t Gradient  (const rvec3_t&) const override;

private:
    //! A block's rows from the raw basis's rows, \f$P\,O_\Gamma\f$.  THROWS on a raw width that is not mine.
    mat_t<double> FromRaw(const mat_t<double>& rawRows) const;
    //! The pair route's AO Fock: the PARTNER folds its own block up (through the abstract whole-system
    //! face), we build once.  V1.10 -- no reach into a sibling's private SALC columns.
    rsmat_t      PairAOFock(const rsmat_t& Dcd, const Orbital_HF_IBS<double>* bs_cd, bool exchange) const;
    rsmat_t      Transform(const rsmat_t& Mraw) const;          // O^T Mraw O, symmetrized
    rsmat_t      FoldUp(const rsmat_t& D) const;                // O D O^T, symmetrized: the pullbacks' AO density
    rsmat_t      FoldUp(const std::vector<IrrepFoldTerm>& terms) const;   // Σ_Γ O_Γ D_Γ O_Γᵀ over a fold's members (THROWS on another domain)
    const PairWeights& OnRaw(const PairWeights& w, const char* what) const;   // the density's weights, checked to be on my raw basis's pairs
    PairProjection<double> Transform3C(const PairProjection<double>& raw) const; // Transform each fit-function matrix

    const Orbital_1E_IBS<double>*  itsRaw;            // raw whole-molecule AO basis (not owned)
    const Orbital_HF_IBS<double>*  itsRawHF;          // same object, HF interface (for the AO J/K build)
    const Orbital_DFT_IBS<double>* itsRawDFT;         // same object, DFT interface (raw 3C + fit bases)
    ReadOnly<rsmat_t>             itsRawS, itsRawT;   // the raw basis's S and <p^2>: shares of its one cached copy
    rmat_t                        itsO;               // this irrep's SALC columns (nAO x dGamma)
    std::string                   itsLabel;           // Mulliken irrep label
};

} //namespace
