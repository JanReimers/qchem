// File: Hamiltonian/Internal/PWTerms.C  Plane-wave (dcmplx) Kohn-Sham Hamiltonian terms.
//! \file Hamiltonian/Internal/PWTerms.C
//! \brief Plane-wave (dcmplx) Kohn-Sham Hamiltonian terms.
//! \ingroup qcHamiltonian
//
// These are the THIN terms that complete the dependency inversion: each derives from the dcmplx term
// base (cStatic_HT/cDynamic_HT in qcHamiltonian), holds the abstract orbital basis cobs_t, dynamic_casts
// it UP to the abstract BasisSet::Orbital_DFT_IBS<dcmplx> (G-space) capability (in qcBasisSet), and asks that high-
// level question -- "the external matrix", "the Hartree matrix for this density".  The basis owns the
// integration; the term owns no G-vectors or mesh.  Energies delegate to the density's DM_Contract.
export module qchem.Hamiltonian.Internal.PWTerms;
import std.compat;
import qchem.NanMax;   // NanMax / NanMin: a max or min that keeps a NaN (D-NAN-SWALLOW-PROD)
import qchem.Hamiltonian.Internal.Term;        // cStatic_HT / cDynamic_HT + their _Imp cache bases
import qchem.Hamiltonian.Internal.GeometryGradient;   // the PP terms' force face (GeometryOptimizationPlan §13.2; lane B)
import qchem.Parallel;                          // LazyLock (per-block writes from concurrent Fock blocks)
import qchem.ChargeDensity.DensitySampler; // the XC SAMPLING ENGINE the three XC terms compose with.
                                                // NOT re-exported: it is an .Internal. module, so a client
                                                // that wants MakeDensitySampler imports it by name (CLAUDE.md).
import qchem.BasisSet.Orbital_DFT_IBS;           // the reciprocal-space capability: Hartree/XC + external PP assembly
import qchem.Fitting.FunctionFitter;         // the fitter faces the XC terms hold
import qchem.BasisSet.Orbital_PP_IBS;              // the species-field integral service the terms cross-cast the basis to (V1.2)
import qchem.Pseudopotential.LocalPotential;       // the local / separable models the terms own
import qchem.Pseudopotential.SeparablePotential;
import qchem.Hamiltonian.Internal.ExFunctional; // the LDA functional the XC term composes with the density
import qchem.Hamiltonian.Types;                 // cobs_t
import qchem.Structure;
import qchem.Mesh;                              // qcMesh::Mesh/MeshParams (the XC quadrature the terms integrate on)
import qchem.Symmetry.Lattice_3D.Fold;          // Fold + SymmetrizeValues (the Becke rho star-average, §6a W1)
import qchem.Symmetry.Irrep;                    // Irrep: the Phi-table key (spatial block identity)
import qchem.Symmetry.BlockedMatrix;            // tBlockedMatrix: the NL per-l diagnostic blocks (DM_ContractBlocks)

export namespace qchem::Hamiltonian
{


// THE LOCAL-PP RANGE SPLIT, AS THREE TERMS (naming convention: a term that carries one side of a
// short/long split SAYS SO in its name).  The local pseudopotential is split by range -- the deep-well
// erf tail (LONG) is folded through the G-space Poisson solve as a Gaussian core charge instead of a
// per-orbital-pair sharp-field sweep (the CP2K split, doc/GPWPlan.md 0e-PP), while the compact
// poly-Gaussian remainder (SHORT) rides the direct sweep.  That is a computational decomposition, so it
// used to hide inside two terms whose names claimed something else: the LONG piece lived in the Hartree
// term (making a "Hartree" term contribute to E_een) and the SHORT piece was called simply "the
// pseudopotential" (as if it were the whole PP).  Now:
//
//   Ven_PP_Short     V_loc(short)                                -> E_een   (static)
//   Ven_PP_Long      V_loc(long), the Gaussian-core-charge fold  -> E_een   (static)
//   Ven_PP_NonLocal  the KB separable projectors                 -> E_een   (static)
//   Vee_Fit<dcmplx>  V_H[rho_elec]                               -> E_ee    (dynamic -- the ONLY one that
//                                                                            depends on the density)
//
// The two LOCAL halves own their own dropped-G=0 alignment (E_alphaZ), Short and Long respectively; each
// is evaluated ONCE, in the ctor, so no term re-asks at run time whether its structure is periodic.  A
// configuration without a given piece simply does not ADD that term -- the term list expresses the model,
// so no term carries a runtime "do I have a pseudopotential / projectors?" test (the Ham_PP
// `if (sep) Add(PP_NonLocal)` idiom, and the molecular PP_Local/PP_NonLocal pair this now mirrors).

//! SHORT-range LOCAL (pseudo)potential term for a plane-wave basis (static, density-independent):
//! \f$V_{loc}(\text{short})\f$.  THIS is the
//! pseudo-wall: the TERM owns the pseudopotential MODEL (an abstract local form factor), and asks the
//! basis to ASSEMBLE the matrix from it (MakeLocalPotentialShort) -- physics lives Hamiltonian-side,
//! integral assembly basis-side.  The model is non-owning (the caller keeps it alive).  Pair with
//! \c Ven_PP_Long (the other half of the range split), \c Ven_PP_NonLocal (the KB projectors, when the
//! PP has them), and the kinetic/Hartree/XC terms for a full Kohn-Sham Hamiltonian.
class Ven_PP_Short
    : public virtual cStatic_HT
    , private        cStatic_HT_Imp
    , public         Static_HT_RealBlock_Imp   // real TRIM block capability (Step 3c)
    , public virtual tGeometryGradient_HT<dcmplx>, public virtual tStatic_PC<dcmplx>   // its force (§13.2; lane B), after the private base
    , public virtual tStatic_PC<double>   // ... and a real TRIM block's (§13.2; lane B)
    , public virtual tStrainGradient_HT<dcmplx>, public virtual tStatic_VC<dcmplx>   // its virial (CellHalf_Design §5; user ruling §6.2)
    , public virtual tStatic_VC<double>   // ... and a real TRIM block's
    , public virtual tHT_RangeAuditor<dcmplx>, public virtual tHT_RangeAuditor<double>   // the quotient range audit (user rulings 2026-11-25)
{
public:
    // The force (GeometryOptimizationPlan §13.2; lane B): the structure-factor Hellmann-Feynman term, Imp/PWTerms_PP_Forces.C.
    virtual std::string MissingdE_dR(const tbs_t<dcmplx>* bs, const Structure* st) const override;
    virtual void        AddForces(rvec3vec_t& F, const cDM_CD* D, const Structure* st) const override;
    virtual rvec3vec_t  Pullback(const cobs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    virtual rvec3vec_t  Pullback(const robs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    // The virial (CellHalf_Design §5; lane H): each block's Orbital_PP_IBS virial, plus a local half's G=0 alignment, Imp/PWTerms_PP_Virials.C.
    virtual std::string MissingdE_dε(const tbs_t<dcmplx>* bs, const Structure* st) const override;
    virtual void        AddVirial(rmat3d_t& V, const cDM_CD* D, const Structure* st) const override;
    virtual rmat3d_t    Virial(const cobs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    virtual rmat3d_t    Virial(const robs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    //! \copydoc HT_BlockOwner::BuildBlocks
    //! I OWN TWO IRREP-KEYED CACHES -- the Bloch one and the real TRIM one -- so I prepare both.  The
    //! compiler DEMANDS this override (ambiguous final overrider) rather than silently picking one of my
    //! mixins, which is exactly what the shared \c HT_BlockOwner base is for: two caches is a fact about
    //! this term, and the term is what states it.
    virtual void BuildBlocks(const cbs_t* bs, const ρ* cd) const override
    { cStatic_HT_Imp::BuildBlocks(bs, cd); Static_HT_RealBlock_Imp::BuildBlocks(bs, cd); }
    //! The virial theorem needs a Coulombic (degree -1 homogeneous) potential; a pseudopotential is not
    //! (erf-screened local part + KB projectors), so the SCF drops both the virial gate and column (V1.27).
    //! The pseudopotential acts on both spin channels alike: ONE cached block, not one per channel.
    virtual Spin CacheSpin(const Spin&) const override {return Spin::None;}
    virtual bool IsVirialValid() const override {return false;}
    typedef std::shared_ptr<const Structure> st_t;
    //! \a numElectrons: the FIXED electron count the G = 0 alignment multiplies (the run's resolved Nelec; see itsNumElectrons).
    Ven_PP_Short(const st_t& st, const Pseudopotential::LocalPotential* loc, double numElectrons);
    //! \brief THE QUOTIENT RANGE AUDIT (user rulings 2026-11-25): this term's quotients along a block's weakest directions against
    //! its operator's RIGOROUS range, computed once in the ctor (\c itsRange; the bound and its derivation at \c ShortRangeBound in
    //! Imp/PWTerms_PP.C).  No range (the model has no real-space view) answers \c hasRange false with the reason.
    virtual TermRangeAudit AuditRange(const cobs_t* bs, const Spin& s, const mat_t<dcmplx>& v, const rvec_t& l) const override;
    virtual TermRangeAudit AuditRange(const robs_t* bs, const Spin& s, const mat_t<double>& v, const rvec_t& l) const override;
    virtual void          GetEnergy(EnergyBreakdown&, const cDM_CD*) const override;
    virtual std::ostream& Write(std::ostream&) const override;
    virtual TermRoles Role() const override {return TermRole::ElectronNuclear;}   //!< the short-range local pseudopotential
    virtual std::string_view Name() const override {return "Ven_PP_Short";}   //!< my canonical name (CLAUDE.md term naming)
private:
    virtual chmat_t MakeMatrix(const cobs_t*, const Spin&) const override;
    virtual rsmat_t MakeMatrix(const robs_t*, const Spin&) const override;    // Step 3c: the real TRIM block (V1.35: an overload)
    template <class U> hmat_t<U> MakeMatrixT(const tobs_t<U>*, const Spin&) const;   // the ONE assembly body
    st_t theStructure;
    const Pseudopotential::LocalPotential* itsLocal;   //!< local pseudopotential model (non-owning).
    std::shared_ptr<const BasisSet::cFIT_CD_ABS> itsRaster;   //!< the density fit the long range samples on (S4c step 2); null on a plane-wave basis
    //! The operator's rigorous range, Ha (the quotient range audit), or why there is none.
    struct { double lower=0.0, upper=0.0; std::string none; } itsRange;
    double itsAlphaZ=0.0;   //!< the SHORT G=0 alignment per electron, evaluated ONCE in the ctor (0 if finite)
    //! THE FIXED ELECTRON COUNT the G = 0 alignment multiplies, E_alphaZ = N alpha_Z: the run's resolved Nelec (SolidSetup's rule, the
    //! cell's valence minus the STATED RunOptions::charge -- not the sites' formal charges, which RequireConsistentSiteCharges holds to a
    //! zero sum), handed down by the facade.  NEVER Tr(DS) (lane B 2026-11-19; the user's fixed-N ruling for the Dunlap target, 2026-11-08,
    //! applied to the same defect class): on a GPW basis S moves with the atoms, and alpha_Z = vbar, so an alignment of Tr(DS) alpha_Z would
    //! cancel the -vbar S the block's matrix carries -- E = Tr(D L) at fixed D while the matrix is L - vbar S, breaking H = dE/dD and the
    //! force that pairs with W.  With N fixed, E = Tr(D (L - vbar S)) + N alpha_Z, whose D-derivative is exactly the matrix.
    double itsNumElectrons=0.0;
};

//! The KB-separable NON-LOCAL projectors of the pseudopotential (static, density-independent):
//! \f$\sum_p h_p|\beta_p\rangle\langle\beta_p|\f$.  Its own term, mirroring the molecular lineage's
//! \c PP_Local / \c PP_NonLocal pair: a purely LOCAL pseudopotential simply does not add it, rather than
//! this term carrying a "do I have projectors?" test (\c Ham_PP's `if (sep) Add(...)` idiom).
//! No G=0 alignment -- the projectors are short-ranged by construction.
class Ven_PP_NonLocal
    : public virtual cStatic_HT
    , private        cStatic_HT_Imp
    , private        BasisSet::FoldBorrower   //!< reads its block's lent D (ruling (b) 2026-12-19: not a pair walk; FoldBorrowerAudit)
    , public         Static_HT_RealBlock_Imp   // real TRIM block capability (Step 3c)
    , public virtual tGeometryGradient_HT<dcmplx>, public virtual tStatic_PC<dcmplx>   // its force (§13.2; lane B), after the private base
    , public virtual tStatic_PC<double>   // ... and a real TRIM block's (§13.2; lane B)
    , public virtual tStrainGradient_HT<dcmplx>, public virtual tStatic_VC<dcmplx>   // its virial (CellHalf_Design §5; user ruling §6.2)
    , public virtual tStatic_VC<double>   // ... and a real TRIM block's
    , public virtual tHT_RangeAuditor<dcmplx>, public virtual tHT_RangeAuditor<double>   // the quotient range audit (user rulings 2026-11-25)
{
public:
    // The force (GeometryOptimizationPlan §13.2; lane B): the structure-factor Hellmann-Feynman term, Imp/PWTerms_PP_Forces.C.
    virtual std::string MissingdE_dR(const tbs_t<dcmplx>* bs, const Structure* st) const override;
    virtual void        AddForces(rvec3vec_t& F, const cDM_CD* D, const Structure* st) const override;
    virtual rvec3vec_t  Pullback(const cobs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    virtual rvec3vec_t  Pullback(const robs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    // The virial (CellHalf_Design §5; lane H): each block's Orbital_PP_IBS virial, plus a local half's G=0 alignment, Imp/PWTerms_PP_Virials.C.
    virtual std::string MissingdE_dε(const tbs_t<dcmplx>* bs, const Structure* st) const override;
    virtual void        AddVirial(rmat3d_t& V, const cDM_CD* D, const Structure* st) const override;
    virtual rmat3d_t    Virial(const cobs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    virtual rmat3d_t    Virial(const robs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    // A BORROWER (it reads each block's lent D): walked block by block, never folded (PullbackEachBlock; ruling (b) 2026-12-19).
    virtual rvec3vec_t  PullbackBlocks(const ChargeDensity::WeightedBlocks<dcmplx>& b, const Structure* st) const override
    {return PullbackEachBlock<dcmplx>(*this, b, st);}
    virtual rmat3d_t    VirialBlocks(const ChargeDensity::WeightedBlocks<dcmplx>& b, const Structure* st) const override
    {return VirialEachBlock<dcmplx>(*this, b, st);}
    //! \copydoc HT_BlockOwner::BuildBlocks
    //! I OWN TWO IRREP-KEYED CACHES -- the Bloch one and the real TRIM one -- so I prepare both.  The
    //! compiler DEMANDS this override (ambiguous final overrider) rather than silently picking one of my
    //! mixins, which is exactly what the shared \c HT_BlockOwner base is for: two caches is a fact about
    //! this term, and the term is what states it.
    virtual void BuildBlocks(const cbs_t* bs, const ρ* cd) const override
    { cStatic_HT_Imp::BuildBlocks(bs, cd); Static_HT_RealBlock_Imp::BuildBlocks(bs, cd); }
    //! The virial theorem needs a Coulombic (degree -1 homogeneous) potential; a pseudopotential is not
    //! (erf-screened local part + KB projectors), so the SCF drops both the virial gate and column (V1.27).
    //! The pseudopotential acts on both spin channels alike: ONE cached block, not one per channel.
    virtual Spin CacheSpin(const Spin&) const override {return Spin::None;}
    virtual bool IsVirialValid() const override {return false;}
    typedef std::shared_ptr<const Structure> st_t;
    //! \a nl is REQUIRED (non-owning).  A local-only pseudopotential does not construct this term at all.
    Ven_PP_NonLocal(const st_t& st, const Pseudopotential::SeparablePotential* nl);
    //! \brief THE QUOTIENT RANGE AUDIT (user rulings 2026-11-25): this term's quotients along a block's weakest directions against
    //! its operator's RIGOROUS range, computed once in the ctor (\c itsRange; the bound and its derivation at \c ProjectorRangeBound in
    //! Imp/PWTerms_PP.C).  No range (the model has no real-space view) answers \c hasRange false with the reason.
    virtual TermRangeAudit AuditRange(const cobs_t* bs, const Spin& s, const mat_t<dcmplx>& v, const rvec_t& l) const override;
    virtual TermRangeAudit AuditRange(const robs_t* bs, const Spin& s, const mat_t<double>& v, const rvec_t& l) const override;
    virtual void          GetEnergy(EnergyBreakdown&, const cDM_CD*) const override;
    virtual std::ostream& Write(std::ostream&) const override;
    virtual TermRoles Role() const override {return TermRole::ElectronNuclear;}   //!< the KB projectors
    virtual std::string_view Name() const override {return "Ven_PP_NonLocal";}   //!< my canonical name (CLAUDE.md term naming)
private:
    virtual chmat_t MakeMatrix(const cobs_t*, const Spin&) const override;
    virtual rsmat_t MakeMatrix(const robs_t*, const Spin&) const override;    // Step 3c: the real TRIM block (V1.35: an overload)
    template <class U> hmat_t<U> MakeMatrixT(const tobs_t<U>*, const Spin&) const;   // the ONE assembly body
    st_t theStructure;
    const Pseudopotential::SeparablePotential* itsSep;   //!< KB nonlocal model (non-owning).
    //! The operator's rigorous range, Ha (the quotient range audit), or why there is none.
    struct { double lower=0.0, upper=0.0; std::string none; } itsRange;
    //! GPW_NL_PER_L=1 diagnostic (doc/SphericalLatticePlan.md I0): the per-angular-channel KB blocks,
    //! l -> (block Irrep -> block), filled lazily by MakeMatrix and contracted per l in GetEnergy so the
    //! \f$E_{NL}^{(l)}\f$ decomposition prints beside the lumped \c EenNL.  Empty when the knob is off.
    mutable std::map<int,tBlockedMatrix<dcmplx>> itsByL;
    mutable std::set<Irrep>                             itsByLSeen;   //!< irrep blocks already decomposed
    qchem::LazyLock                                     itsByLLock;   //!< the bank is filled from concurrent Fock blocks
};

//! LONG-range half of the local pseudopotential (static, density-independent): the softened-Coulomb /
//! Gaussian-core-charge matrix \f$\langle i|V_{long}|j\rangle\f$, assembled through the same
//! \c Orbital_PP_IBS cross-cast \c Ven_PP_Short uses.  Electron-ion, so its energy is
//! \f$E_{een,long}=\mathrm{Tr}(D\,V_{long})\f$ with NO \f$\tfrac12\f$ (contrast the Hartree
//! double-counting factor), and it carries the LONG part's dropped-G=0 alignment.
//!
//! It is DENSITY-INDEPENDENT -- \c MakeLocalPotentialLong takes only (structure, model) -- which is why
//! it is a plain static term.  It used to be a cached side-block inside the Hartree term, summed into
//! that term's matrix and then subtracted back out of its energy; being its own term removes both the
//! fold and the subtraction.
class Ven_PP_Long
    : public virtual cStatic_HT
    , private        cStatic_HT_Imp
    , public         Static_HT_RealBlock_Imp   // real TRIM block capability (Step 3c)
    , public virtual tGeometryGradient_HT<dcmplx>, public virtual tStatic_PC<dcmplx>   // its force (§13.2; lane B), after the private base
    , public virtual tStatic_PC<double>   // ... and a real TRIM block's (§13.2; lane B)
    , public virtual tStrainGradient_HT<dcmplx>, public virtual tStatic_VC<dcmplx>   // its virial (CellHalf_Design §5; user ruling §6.2)
    , public virtual tStatic_VC<double>   // ... and a real TRIM block's
    , public virtual tHT_RangeAuditor<dcmplx>, public virtual tHT_RangeAuditor<double>   // the quotient range audit (v2, 2026-11-27)
{
public:
    //! \brief THE QUOTIENT RANGE AUDIT (v2; user rulings 2026-11-25, 2026-11-27): this term's quotients along a block's weakest
    //! directions against its operator's RIGOROUS range \f$[-B,B]\f$, computed once in the ctor (\c itsRange; the bound and its
    //! derivation at \c LongRangeBound in Imp/PWTerms_PP.C).  A finite structure has no reciprocal lattice: \c hasRange false, said why.
    //! Measured on beta-MnO2 dense-d (2026-11-27): this is the term a stated x 4 aliases (R +167.7 Ha against B = 26.0 Ha).
    virtual TermRangeAudit AuditRange(const cobs_t* bs, const Spin& s, const mat_t<dcmplx>& v, const rvec_t& l) const override;
    virtual TermRangeAudit AuditRange(const robs_t* bs, const Spin& s, const mat_t<double>& v, const rvec_t& l) const override;
    // The force (GeometryOptimizationPlan §13.2; lane B): the structure-factor Hellmann-Feynman term, Imp/PWTerms_PP_Forces.C.
    virtual std::string MissingdE_dR(const tbs_t<dcmplx>* bs, const Structure* st) const override;
    virtual void        AddForces(rvec3vec_t& F, const cDM_CD* D, const Structure* st) const override;
    virtual rvec3vec_t  Pullback(const cobs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    virtual rvec3vec_t  Pullback(const robs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    // The virial (CellHalf_Design §5; lane H): each block's Orbital_PP_IBS virial, plus a local half's G=0 alignment, Imp/PWTerms_PP_Virials.C.
    virtual std::string MissingdE_dε(const tbs_t<dcmplx>* bs, const Structure* st) const override;
    virtual void        AddVirial(rmat3d_t& V, const cDM_CD* D, const Structure* st) const override;
    virtual rmat3d_t    Virial(const cobs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    virtual rmat3d_t    Virial(const robs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    //! \copydoc HT_BlockOwner::BuildBlocks
    //! I OWN TWO IRREP-KEYED CACHES -- the Bloch one and the real TRIM one -- so I prepare both.  The
    //! compiler DEMANDS this override (ambiguous final overrider) rather than silently picking one of my
    //! mixins, which is exactly what the shared \c HT_BlockOwner base is for: two caches is a fact about
    //! this term, and the term is what states it.
    virtual void BuildBlocks(const cbs_t* bs, const ρ* cd) const override
    { cStatic_HT_Imp::BuildBlocks(bs, cd); Static_HT_RealBlock_Imp::BuildBlocks(bs, cd); }
    //! The virial theorem needs a Coulombic (degree -1 homogeneous) potential; a pseudopotential is not
    //! (erf-screened local part + KB projectors), so the SCF drops both the virial gate and column (V1.27).
    //! The pseudopotential acts on both spin channels alike: ONE cached block, not one per channel.
    virtual Spin CacheSpin(const Spin&) const override {return Spin::None;}
    virtual bool IsVirialValid() const override {return false;}
    typedef std::shared_ptr<const Structure> st_t;
    //! \a loc is REQUIRED (non-owning).  A run with no local PP does not construct this term at all.
    //! \a numElectrons: as \c Ven_PP_Short's.
    //! \a raster: the run's density fit (REQUIRED on a collocating basis, GPW: the long range is sampled on the raster it carries; a plane-wave
    //! basis ignores it, so null is fine there).  The term's static cache is per term instance, so one term samples one raster (S4c step 2).
    Ven_PP_Long(const st_t& st, const Pseudopotential::LocalPotential* loc, double numElectrons, std::shared_ptr<const BasisSet::cFIT_CD_ABS> raster);
    virtual void          GetEnergy(EnergyBreakdown&, const cDM_CD*) const override;
    virtual std::ostream& Write(std::ostream&) const override;
    virtual TermRoles Role() const override {return TermRole::ElectronNuclear;}   //!< the long-range local pseudopotential
    virtual std::string_view Name() const override {return "Ven_PP_Long";}   //!< my canonical name (CLAUDE.md term naming)
private:
    virtual chmat_t MakeMatrix(const cobs_t*, const Spin&) const override;
    virtual rsmat_t MakeMatrix(const robs_t*, const Spin&) const override;    // Step 3c: the real TRIM block (V1.35: an overload)
    template <class U> hmat_t<U> MakeMatrixT(const tobs_t<U>*, const Spin&) const;   // the ONE assembly body
    st_t theStructure;
    const Pseudopotential::LocalPotential* itsLocal;   //!< local pseudopotential model (non-owning).
    std::shared_ptr<const BasisSet::cFIT_CD_ABS> itsRaster;   //!< the density fit the long range samples on (S4c step 2); null on a plane-wave basis
    double itsAlphaZ=0.0;   //!< the LONG G=0 alignment per electron, evaluated ONCE in the ctor (0 if finite)
    //! The operator's rigorous range, Ha (the quotient range audit), or why there is none.
    struct { double lower=0.0, upper=0.0; std::string none; } itsRange;
    double itsNumElectrons=0.0;   //!< the FIXED electron count the alignment multiplies: \c Ven_PP_Short::itsNumElectrons's doc
};

// The non-relativistic kinetic ENERGY term is now the T-templated Kinetic<T>
// (qchem.Hamiltonian.Internal.Kinetic); the plane-wave Hamiltonian builds Kinetic<dcmplx>.

// The ion-ion (Ewald) ENERGY term is now the T-templated IonIon<T>
// (qchem.Hamiltonian.Internal.IonIon); the plane-wave Hamiltonian builds IonIon<dcmplx>.

// The periodic HARTREE term is Vee_Fit<dcmplx> (qchem.Hamiltonian.Internal.Terms, V-ONE-OF-N 3b): the first-order fitted Hartree
// term, generic over the fit basis, on the plane-wave density fitter.  Its response half is Vee_Response, beside it.

//! \brief WHAT ONLY A BLOCH RUN HAS, on \c tVxc_DFT<dcmplx> (present on that instantiation only, like \c RealPullbackBase): the real
//! TRIM block's cache (Step 3c).  (The ALDA response moved onto the term itself, both block scalars: lane A 2026-12-19.)  A virtual cannot carry a \c requires
//! clause, so the term writes each body ONCE (\c BlockOn, \c RefreshResponse, \c ResponseMatrix, constrained to `<dcmplx>`) and this
//! mixin's overrides route to them.  It replaced the derived class \c Vxc_Quadrature (2026-11-15): a periodic XC term is the same
//! term as a molecular one, with two more faces, not a subclass of it.
template <class D> class Vxc_DFT_BlochFaces
    : public         Dynamic_HT_RealBlock_Imp   // real TRIM block capability (Step 3c)
{
protected:
    //! The real TRIM block (Step 3c; V1.35), on the sampler's periodic face.
    virtual rsmat_t MakeMatrix(const robs_t* bs, const Spin& s, DensityID id) const override
    {return static_cast<const D&>(*this).RealBlock(bs, s, id);}
    //! The second irrep-keyed cache's build, for the term's own \c BuildBlocks (which owns both caches).
    void BuildRealBlocks(const cbs_t* bs, const ρ* cd) const {Dynamic_HT_RealBlock_Imp::BuildBlocks(bs, cd);}
};
//! The `<double>` instantiation's stand-in: a molecular run has one block cache and no response face.
struct NoBlochFaces { template <class B, class C> void BuildRealBlocks(const B*, const C*) const {} };
template <class T, class D> using Vxc_DFT_BlochBase =
    std::conditional_t<std::is_same_v<T,dcmplx>, Vxc_DFT_BlochFaces<D>, NoBlochFaces>;

//! \brief THE exchange-correlation term of a periodic Kohn-Sham Hamiltonian -- ONE term for either imposed
//! spin subgroup (V1.37 step 3; it replaced Vxc_Quadrature + Vxc_QuadraturePol + Vcorr_QuadraturePol),
//! carrying ONE functional (a full LDA is a \c CompositeExFunctional of Dirac exchange + VWN correlation,
//! summed so the gather runs once -- 2026-09-04).
//!
//! It owns the PHYSICS and nothing else: map the functional's SPIN-NATIVE face over the channel rasters at
//! the quadrature's points, hand the resulting field back for the adjoint assembly, and integrate the
//! energy density on the same weights.  The imposed subgroup, given at construction, decides which rasters
//! those are: Up/Down from \c RhoPol on a polarized run; on an SU(2) run the folded doublet's ONE raster
//! from \c Rho, handed to the functional as \f$\rho/2\f$ per channel -- the exact \f$\zeta=0\f$ collapse,
//! bit-identical to the old scalar path.  WHICH points, WHICH representation and WHICH assembly strategy
//! are all inside the \c DensitySampler it was built with, so this one term serves every combination --
//! δ on Becke, δ on the uniform cell mesh, plane-wave on the raster.
//!
//! It was \c DeltaFittedVxc, the Becke-route term, while the raster route had a term of its own
//! (\c PWFittedVxc) that duplicated this logic around its own ρ/H pair.  Two terms for one formula
//! \f$H_{ij}=\sum_g w_g v(r_g)\chi_i\chi_j\f$: the difference between them was never the physics, only the
//! evaluation order, which is exactly what \c DensitySampler's two implementations now hold.
template <class T> class tVxc_DFT
    : public virtual tDynamic_HT<T>
    , protected      tDynamic_HT_Imp<T>
    , private        BasisSet::FoldBorrower   // reads its blocks' lent D for the sampler (ruling (b) 2026-12-19; FoldBorrowerAudit)
    , public virtual tGeometryGradient_HT<T>           // its force at fixed D (§13.2; lane B 2026-11-09): Imp/Vxc_Forces.C
    , public virtual tStatic_PC<T>                     // the per-block pullback client DM_Pullback walks
    , public         RealPullbackBase<T,tVxc_DFT<T>>   // ... and on <dcmplx> the real TRIM block's
    , public virtual tStrainGradient_HT<T>             // its virial at fixed D (CellHalf_Design §5; lane H 2026-11-10): Imp/Vxc_Virials.C
    , public virtual tStatic_VC<T>                     // the per-block virial client DM_Virial walks
    , public         RealVirialBase<T,tVxc_DFT<T>>     // ... and on <dcmplx> the real TRIM block's
    , public         Vxc_DFT_BlochBase<T,tVxc_DFT<T>>  // ... and on <dcmplx> the real TRIM block's cache
    , public virtual tResponse_HT<T>                   // the ALDA kernel f_xc(rho0) on the same quadrature (R2; both block scalars, lane A 2026-12-19)
    , public virtual tHT_RangeAuditor<T>               // the quotient range audit at the refreshed density (v2 §3, user ruling 2026-11-27)
    , public         RealRangeAuditorBase<T,tVxc_DFT<T>> // ... and on <dcmplx> the real TRIM block's
{
public:
    //! \brief THE QUOTIENT RANGE AUDIT AT A DENSITY (v2 §3, user ruling 2026-11-27): the quotients of the blocks the last refresh BUILT
    //! (a pure read: \c GetMatrix at the refresh's \c DensityID, so nothing is sized or rebuilt) against the range of the potential that
    //! refresh made, per spin channel:
    //! \f[ R\in\Big[\min_g v^\sigma_g,\ \max\big(0,\max_g v^\sigma_g\big)\Big]. \f]
    //! The matrix is the quadrature \f$\sum_g w_g\phi_i^*v_g\phi_j\f$ while the quotient divides by the ANALYTIC \f$v^\dagger Sv\f$, so a
    //! mesh that over-integrates a weak direction (\f$\sum_gw_g|\phi|^2\gg\lambda\f$) leaves the range: that is the defect this catches.
    //! ⚠ RIGOROUS ONLY IF \f$\rho_0\f$ IS BOUNDED ON THE MESH: the continuous operator's \f$v_{xc}(\rho(\mathbf r))\f$ reaches its extremes
    //! where \f$\rho\f$ does, and the range is taken over the mesh points (atom-centred Becke points sample the nuclear peaks densely; a
    //! density peak between points widens the true range beyond this one).  The upper side's 0 is the LDA limit \f$v_{xc}\to0\f$ as
    //! \f$\rho\to0\f$.  LDA / LSDA only (this term); the GGA term answers no range.  Before any refresh: no range, said why.
    virtual TermRangeAudit AuditRange(const tobs_t<T>* bs, const Spin& s, const mat_t<T>& v, const rvec_t& l) const override
    {return AuditBlock<T>(bs, s, v, l);}
    template <class U> TermRangeAudit AuditBlock(const tobs_t<U>* bs, const Spin&, const mat_t<U>& v, const rvec_t& l) const
    {
        const Refreshed& R=itsRefreshed;
        if (R.id.IsNone() || R.v[0].size()==0)
        { TermRangeAudit r; r.why="density-dependent: no density refreshed yet (the audit at the seed asks after the first Fock build)"; return r; }
        TermRangeAudit worst; bool any=false;
        for (const Spin& sp : BlockSpins())
        {
            const rvec_t& pot=R.v[sp==Spin::Down ? 1 : 0];
            double lo=pot[0], hi=0.0;
            for (size_t g=0;g<pot.size();g++) { lo=qchem::NanMin(lo,pot[g]); hi=qchem::NanMax(hi,pot[g]); }
            // a NaN potential would leave the range finite and the audit passing, with no rebuild (D-NAN-SWALLOW-PROD)
            if (std::isnan(lo) || std::isnan(hi))
                throw std::runtime_error("TermRangeAudit: the refreshed potential has a NaN point -- the density it was built from went NaN");
            const hmat_t<U> M=static_cast<const ChargeDensity::tDynamic_CC<U>&>(*this).GetMatrix(bs, sp, R.id).Ref();
            const TermRangeAudit a=AuditAlong<U>(M, lo, hi, v, l);
            if (!any || a.Excess()>worst.Excess()) worst=a;
            any=true;
        }
        return worst;
    }
    //! \name THE VIRIAL AT FIXED D (doc/Records/CellHalf_Design.md §5).  The sampler's quadrature side, the pure dilation
    //! \f$\delta_{ab}(E_{xc}-\sum_\sigma\sum_g w_g v^\sigma_g\rho^\sigma_g)\f$ on the channel rasters the energy integrates (a sampler whose points
    //! do not stay fractional refuses: \c HasDilationVirial), plus every block's orbital side (\c MakeMatrixVirial at the fixed v the refresh
    //! built for D; a plane-wave block: an exact zero).
    //!@{
    virtual std::string MissingdE_dε(const tbs_t<T>* bs, const Structure* st) const override;
    virtual void        AddVirial(rmat3d_t& V, const tDM_CD<T>* D, const Structure* st) const override;
    virtual rmat3d_t    Virial(const tobs_t<T>* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override
    {return VirialBlock<T>(bs, s, w, st);}
    template <class U> rmat3d_t VirialBlock(const tobs_t<U>* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const;
    //! The whole density's orbital side at once (user ruling 2026-11-22 "yes"): the sampler's \c MakeMatrixVirialBlocks, which folds the
    //! k-blocks of one lattice basis.
    virtual rmat3d_t    VirialBlocks(const ChargeDensity::WeightedBlocks<T>& b, const Structure* st) const override;
    //!@}
    typedef std::shared_ptr<ExFunctional> xc_t;
    //! \name THE FORCE AT FIXED D (doc/GeometryOptimizationPlan.md §13.2).  \f$E_{xc}=\sum_g w_g e(\rho(r_g))\f$ with \f$\rho\f$ the
    //! sampler's \c Rho of D, whose \c Matrix is its exact adjoint; so at fixed D, \f$\partial E_{xc}/\partial R
    //! = \mathrm{Re\,Tr}(D\,\partial_R\,\mathrm{Matrix}(v))\f$ at the FIXED \f$v=\partial e/\partial\rho\f$ -- the sampler's
    //! \c MakeMatrixPullback, block by block and spin by spin, with the v the refresh built for D.  A plane-wave block's is an exact
    //! zero; the δ and raw-raster routes refuse by name (a MissingdE_dR() entry, never a silent zero).
    //!@{
    virtual std::string MissingdE_dR(const tbs_t<T>* bs, const Structure* st) const override;
    virtual void        AddForces(rvec3vec_t& F, const tDM_CD<T>* D, const Structure* st) const override;
    virtual rvec3vec_t  Pullback(const tobs_t<T>* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override
    {return PullbackBlock<T>(bs, s, w, st);}
    template <class U> rvec3vec_t PullbackBlock(const tobs_t<U>* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const;
    //! The whole density's pullback at once (user ruling 2026-11-22 "yes"): the sampler's \c MakeMatrixPullbackBlocks, which folds the
    //! k-blocks of one lattice basis (the Becke mesh's point evaluations shared).
    virtual rvec3vec_t  PullbackBlocks(const ChargeDensity::WeightedBlocks<T>& b, const Structure* st) const override;
    //! The field block \a s sees (the refresh's v for its spin; a folded doublet sees Up), for \a who's message.
    const rvec_t& FieldFor(const Spin& s, const char* who) const;
    //! The sampler's view of \a b: each block with its field.
    ChargeDensity::SampledBlocks<T> Sampled(const ChargeDensity::WeightedBlocks<T>& b, const char* who) const;
    //!@}
    typedef std::shared_ptr<const ChargeDensity::tDensitySampler<T>> sampler_t;   //!< const: every accessor is const (R2.9(i))
    //! \a g is the imposed spin subgroup: which rasters the sampler is asked for (its Rho / RhoPol caches
    //! are mutually exclusive on one engine, so the choice is fixed for the run).
    tVxc_DFT(const xc_t&, sampler_t, SpinGroup g) requires std::is_same_v<T,double>;
    //! A Bloch run DEMANDS the periodic sampler: the real TRIM block and the response are on its periodic face (ONE engine, two views).
    tVxc_DFT(const xc_t&, std::shared_ptr<const ChargeDensity::DensitySampler>, SpinGroup g) requires std::is_same_v<T,dcmplx>;
    //! Pre-warm the channel raster(s) on the quadrature's points for \a cd (the EAGER REFRESH PHASE): all the energy pass needs.
    virtual void          RefreshForDensity(const ρ* cd) const override;
    //! \copydoc HT_BlockOwner::BuildBlocks
    //! Builds v^sigma (\c BuildPotential) first: block-only state, so only a Fock refresh pays for it.  On `<dcmplx>` I OWN TWO
    //! IRREP-KEYED CACHES -- the Bloch one and the real TRIM one -- so I prepare both (the compiler DEMANDS this override: an
    //! ambiguous final overrider, rather than silently picking one mixin).
    virtual void          BuildBlocks(const tbs_t<T>* bs, const ρ* cd) const override;
    virtual void          GetEnergy(EnergyBreakdown&, const tDM_CD<T>*) const override;
    //! The spins the Fock loop asks for: the imposed subgroup's (V1.41 stage 3: BuildBlocks builds exactly these).
    virtual std::vector<Spin> BlockSpins() const override {return SpinIrreps(itsGroup);}
    virtual std::ostream& Write(std::ostream&) const override;
    virtual TermRoles Role() const override {return itsXc->Role();}   //!< the functional's own: Slater alone is {Exchange}
    virtual std::string_view Name() const override {return "Vxc_DFT";}   //!< my canonical name (CLAUDE.md term naming)
    //! \brief THE RESPONSE (doc/LinearResponsePlan.md R2/H3): \f$\delta v^\sigma(r_g)=\sum_{\sigma'}f_{xc}^{\sigma\sigma'}(\rho_{0\uparrow},
    //! \rho_{0\downarrow})\,\delta\rho_{\sigma'}(r_g)\f$, gathered by the SAME adjoint as \f$v_{xc}\f$ -- so the response is the derivative of
    //! exactly the operator the SCF used.  The kernel arrays at \a D0 live in the returned linearisation; δρ is sampled per δ, uncached
    //! (\c ChargeDensity::tTransitionSampler::Sample, cross-cast from my sampler: a strategy without it is NAMED here).  SU(2):
    //! \f$\delta\rho_\uparrow=\delta\rho_\downarrow=\delta\rho/2\f$, the ζ = 0 collapse.  ONE body for both block scalars (lane A 2026-12-19):
    //! a molecule's real q = 0 δρ, a solid's complex Bloch-q one in the sampler's own representation (f_xc is periodic, so the pointwise
    //! product is too).
    virtual std::unique_ptr<const TermLinearisation<T>> Linearise(const tbs_t<T>*, const ρ* D0) const override;
    virtual std::string MissingδF_δD() const override;
protected:
    virtual hmat_t<T> MakeMatrix(const tobs_t<T>*, const Spin&, DensityID) const override;
    friend class Vxc_DFT_BlochFaces<tVxc_DFT<T>>;
    //! The ONE block body (Bloch block, or a real TRIM block on \a sampler's periodic face): read the refresh's v^sigma, size tau, contract.
    template <class U, class S> hmat_t<U> BlockOn(const S& sampler, const tobs_t<U>* bs, const Spin& s, DensityID id) const;
    //! \name The Bloch faces' bodies (\c Vxc_DFT_BlochFaces routes to them)
    //!@{
    rsmat_t       RealBlock(const robs_t* bs, const Spin& s, DensityID id) const requires std::is_same_v<T,dcmplx>;
    //!@}
    //! The two channel rasters of \a cd as the functional sees them: the sampler's Up/Down pair, or the
    //! folded doublet's one raster halved (borrowed reference + scratch, hence the pair of references).
    struct Rasters { const rvec_t& up; const rvec_t& dn; };
    Rasters ChannelRasters(const ρ* cd, rvec_t& scratch) const;
    //! \f$e(\rho^\uparrow_g,\rho^\downarrow_g)\f$ at the sampler's points for \a cd (the energy density GetEnergy integrates): what the
    //! quadrature-side derivatives contract against -- the raster's dilation and an atom-centred mesh's weight response (Imp/Vxc_Virials.C).
    rvec_t EnergyDensityAt(const ρ* cd) const;
    //! \f$v^{fs}\f$ on the channel rasters \a r: what every \f$V_{xc}\f$ build (Bloch block or real TRIM block) contracts against.
    //! Called by the refresh only.
    rvec_t PotentialAt(const Spin& fs, const Rasters& r) const;
    //! \brief What the refresh builds for ONE density and every block then reads (V1.41 stage 2, ruling C): v^sigma per channel
    //! (index 0 = Up or the folded doublet, 1 = Down), the pin-28 rho source and group residual the potential saw, and on the seed
    //! the |f_xc| fields and the charge the tau sizing needs.  One current state, checked against the density's serial.
    struct Refreshed
    {
        DensityID id=DensityID(static_cast<const ρ*>(nullptr));
        rvec_t v[2];
        std::optional<ChargeDensity::XCRhoSource> source;
        bool densityIsRhoD=false;   //!< the density's own pin-28 answer (\c ρ::HasNoFitComponent), fail closed
        std::optional<double> groupResidual;
        rvec_t seedFxc[2];
        double seedN=0.0;
    };
    //! The block path's read of \c itsRefreshed: throws if the refresh never saw \a cd; records the Fock pass's pin-28 source.
    const Refreshed& RefreshedFor(DensityID) const [[clang::lifetimebound]];
    //! Fill \c itsRefreshed for \a cd: what the blocks read and the energy does not.  Called by \c BuildBlocks only.
    void BuildPotential(const tbs_t<T>* bs, const ρ* cd) const;
    //! \brief THE rho-tilde SAMPLER'S ONE TOLERANCE tau (step 2, user rulings 2026-11-04), derived HERE because only this term has
    //! v_xc and f_xc in hand: on the SEED density (every Fock block of the first build, before the sampler's first sized use freezes
    //! it), from the accuracy the run stated on my quadrature.  \a matrixOf contracts a field into this block's matrix.
    template <class Mat> void SizeFourierSampling(const Spin& s, const Refreshed& R, Mat matrixOf) const;
    //! Reports tau ONCE, when the sampler's first sized use froze it (the settings the SCF runs under).
    void ReportFourierSampling() const;


    xc_t      itsXc;
    sampler_t itsSampler;   //!< the Hamiltonian's nonlinear integration mesh (V-NONLINEAR-MESH): I am one client of it, the Hamiltonian holds it
    SpinGroup itsGroup;     //!< the imposed subgroup this term was built for
    //! The pin-28 audit: the source of the rho my most recent V_xc BUILD sampled (MakeMatrixT), which my energy pass
    //! reports in \c ChargeBreakdown::xcRho.  The latest build, not a drained log: GDM's line search calls the energy
    //! many times per iteration, and a log emptied by each call would hand the trace an empty cell.
    mutable Refreshed itsRefreshed;   //!< the refresh's one current state (V1.41 stage 2)
    mutable std::optional<ChargeDensity::XCRhoSource> itsFockSource;
    mutable bool itsFockDensityIsRhoD=false;              //!< the same build's density: rho[D] and nothing else?  (fail closed)
    mutable std::optional<double> itsFockGroupResidual;   //!< R2.1: the same build's density vs the imposed group (\c xcGroupResidual)
    qchem::LazyLock itsFockSourceLock;   //!< every Fock block writes it (the same value): concurrent blocks take turns
    //! The seed's consumer prefactors (SizeFourierSampling): P_E per channel = Integral |v_xc^sigma|, P_H = max_i <i| sum_t |f_xc^{st}| |i>.
    mutable double itsSeedPE[2]={0.0,0.0};
    mutable double itsSeedPH=0.0;
    mutable bool   itsSamplingReported=false;
    mutable size_t itsSamplingLastLoads=0;   //!< the slot's load count when the samp/τ column last read its window
    mutable double itsSamplingShown=0.0;     //!< ...and the value it read (repeated by an energy pass with no new samplings)
    qchem::LazyLock itsSamplingLock;
    //! \brief A Bloch run's extra state: the same sampler through its periodic face.  (The response state is NOT here: it lives in the
    //! linearisation and response objects \c LineariseResponse returns, V-RESPONSE-STATE stage 2.)
    struct BlochState
    {
        std::shared_ptr<const ChargeDensity::DensitySampler> periodic;   //!< == itsSampler, through its periodic face
    };
    struct NoBlochState {};
    [[no_unique_address]] std::conditional_t<std::is_same_v<T,dcmplx>, BlochState, NoBlochState> itsBloch;
};

//! The periodic XC term: \c tVxc_DFT on Bloch blocks (its real TRIM block and ALDA response are \c Vxc_DFT_BlochFaces).
using cVxc_DFT = tVxc_DFT<dcmplx>;
//! The molecular / atom XC term.
using rVxc_DFT = tVxc_DFT<double>;

} //namespace
