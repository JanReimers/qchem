// File: HamiltonianImp.C  General matrix implementation of a Hamiltonian operator.
export module qchem.Hamiltonian.Internal.Hamiltonian;
import std.compat;
export import qchem.Hamiltonian;
import qchem.Hamiltonian.Types;
export import qchem.Hamiltonian.HubbardHandle;   // MakeHubbardHandle's record (the factory's, beside the Hamiltonian)
import qchem.ChargeDensity.DensitySampler;   // the nonlinear integration mesh the Hamiltonian holds (V-NONLINEAR-MESH)
import qchem.Structure;
import qchem.Streamable;   // a TermView's term, whichever family (its Write and its capability cross-casts)

export namespace qchem::Hamiltonian
{

//! \brief THE PER-TERM LISTS of a term-list Hamiltonian, in its one walk order (static, dynamic, then whole-system HF), for the tests that
//! check each term's own derivative against the finite difference of its own energy (CleanCode D-TERMS-OMIT-HF step 4: they left the hub,
//! whose clients compare terms through \c TermValues / \c TermEnergyValues and their differences; tests may import internals).
//! One term's identity and OWN energy at a density: \c label = its own description (its Write's first line); \c entries = the
//! \c EnergyBreakdown names it reports (two terms may share one, e.g. the local-PP halves both report Een); \c E = its own sum.
struct TermEnergy { std::string label, entries; double E=0.0; };
//! One term's force at fixed D (GeometryOptimizationPlan §13.2), MakeTermEnergies' derivative twin, index for index (HF terms included): \c label as there;
//! \c missing = the term's MissingdE_dR (empty exactly when \c F holds its −∂E_term/∂R_A, one entry per atom).
struct TermForce { std::string label, missing; rvec3vec_t F; };
//! One term's virial at fixed D (MakeTermVirials, the strain twin of TermForce): EMPTY missing = V is its ∂E/∂ε, gradient sign, Ha.
struct TermVirial { std::string label, missing; rmat3d_t V; };

//! \brief The REAL-BLOCK assembly (Step 3c-2) of a COMPLEX-run Hamiltonian: fold the terms' real block faces
//! (tStatic_CC<double> / tDynamic_CC<double>) into one real Fock/KS block for a real TRIM basis block -- the
//! \c Ham_RealBlock face the real WF children drive.  CRTP on the implementation (\a Imp, whose term lists it reads),
//! the shape of \c Blocked_HFSystem (ChargeDensity/Blocked_CD.C): the face exists on \c tHamiltonian<dcmplx> only,
//! so its implementation is a base of \c tHamiltonianImp<dcmplx> only, and the real Hamiltonian declares nothing it
//! cannot override (it once carried this member unconditionally, overriding nothing on <double>).
template <class Imp> class HamiltonianImp_RealBlock : public virtual tHamiltonian<dcmplx>
{
public:
    virtual hmat_t<double> MakeMatrix(const tobs_t<double>*,const Spin& S,const ρ*,
                                     const tbs_t<dcmplx>* wholeBasis) const override;
    //! The REAL-TRIM-block twin of \c tHamiltonianImp::MakeTermMatrices (per term, the real-block \c MakeMatrix's terms).  A test holding a
    //! complex-run Hamiltonian reaches it by an upcast to this base.
    std::vector<hmat_t<double>> MakeTermMatrices(const tobs_t<double>*, const Spin&, const ρ*) const;
private:
    const Imp& self() const {return static_cast<const Imp&>(*this);}
};
struct NoHamiltonianImp_RealBlock {};
template <class T, class Imp> using HamiltonianImpRealBlockBase =
    std::conditional_t<std::is_same_v<T,dcmplx>, HamiltonianImp_RealBlock<Imp>, NoHamiltonianImp_RealBlock>;

//! \brief ONE TERM, whichever family it belongs to (V-HAM-COMPOSE step 2, lane S 2026-11-25; the V-ONE-OF-N shape): exactly one of the
//! three term pointers is filled, plus the nonlinear integration mesh an XC term brings with it (null otherwise).  A term FACTORY returns
//! one (\c MakeCoulombTerm can answer a fitted \c Vee_Fit, a dynamic term, or the four-centre \c Vee_HF, a whole-system HF term), and
//! \c tHamiltonianImp::Add(tTerm) is the one dispatcher: no constructor asks which member is filled.
template <class T> struct tTerm
{
    std::unique_ptr<   tStatic_HT<T>> statik;
    std::unique_ptr<  tDynamic_HT<T>> dynamic;
    std::unique_ptr<tDynamic_HF_HT<T>> hf;
    std::shared_ptr<const ChargeDensity::tDensitySampler<T>> mesh;   //!< the nonlinear mesh the term is a client of (held BEFORE the term)

    static tTerm Of(   tStatic_HT<T>* p) {tTerm t; t.statik.reset(p);  return t;}
    static tTerm Of(  tDynamic_HT<T>* p) {tTerm t; t.dynamic.reset(p); return t;}
    static tTerm Of(tDynamic_HF_HT<T>* p) {tTerm t; t.hf.reset(p);      return t;}
};
using rTerm=tTerm<double>;
using cTerm=tTerm<dcmplx>;   //!< the plane-wave (solid) factories' record (PWTermFactories)

//! \brief ONE TERM AS THE WALK HANDS IT (CleanCode D-TERMS-OMIT-HF step 1; user 2026-12-20: "Yes the stepping stone sounds like a good
//! plan"): whichever family the term belongs to, the same read-only questions.  Every per-term loop in this library is then ONE walk
//! (\c tHamiltonianImp::ForEachTerm) in ONE order -- static, dynamic, then whole-system HF -- with ONE label.  The V-ONE-OF-N shape:
//! exactly one family pointer is set.  BORROWED from the Hamiltonian: valid while it lives.  INTERNAL: a client outside the Hamiltonian
//! library asks the Hamiltonian a question, it never walks the terms (tests may).
template <class T> class TermView
{
public:
    enum class Family { Static, Dynamic, WholeSystem };   //!< WholeSystem: an HF / DHF / exact-J term, whose block needs the whole basis
    explicit TermView(const    tStatic_HT<T>& t) : itsStatic (&t), itsAny(&t), itsFamily(Family::Static)      {}
    explicit TermView(const   tDynamic_HT<T>& t) : itsDynamic(&t), itsAny(&t), itsFamily(Family::Dynamic)     {}
    explicit TermView(const tDynamic_HF_HT<T>& t) : itsHF     (&t), itsAny(&t), itsFamily(Family::WholeSystem) {}

    Family GetFamily() const {return itsFamily;}
    //! THE term's label: the first non-blank line of its \c Write, trimmed; EMPTY when it writes none (the caller picks its fallback).
    std::string Label() const;
    std::ostream& Write(std::ostream& os) const {return itsAny->Write(os);}
    //! What the term IS (its face's \c Role(): the closed physics list, user rulings 2026-12-20): what pairing and filters read.
    TermRoles Role() const;
    //! The term's canonical name (its face's \c Name()): what a refusal names it by.
    std::string_view Name() const;
    //! Add this term's own energy at \a cd into \a e (the refresh for \a cd has run).
    void GetEnergy(EnergyBreakdown& e, const tDM_CD<T>* cd) const;
    //! This term's block of \a bs / \a s at \a cd, a READ of what the refresh built: a static term ignores \a cd; a whole-system term reads
    //! against \a wholeBasis, the composite basis its refresh latched (it THROWS on another one, or on null).
    ReadOnly<hmat_t<T>> GetMatrix(const tobs_t<T>* bs, const Spin& s, const ρ* cd, const tbs_t<T>* wholeBasis) const;
    //! A REAL TRIM block of a complex run, through the term's real block face (\c tStatic_CC<double> / \c tDynamic_CC<double>, a
    //! cross-cast between abstract faces).  THROWS for a whole-system term (no periodic exact exchange) and for a term without the face.
    ReadOnly<hmat_t<double>> GetRealMatrix(const tobs_t<double>* bs, const Spin& s, const ρ* cd) const;
    //! The term's capability face \a Face (a cross-cast between abstract faces: tGeometryGradient_HT, tResponse_HT, ...), or null.
    template <class Face> const Face* As() const {return dynamic_cast<const Face*>(itsAny);}
    //! The term itself, for a checked cross-cast (\c RequireFace) that must name what is missing.
    const Streamable& Term() const {return *itsAny;}
private:
    const    tStatic_HT<T>* itsStatic =nullptr;
    const   tDynamic_HT<T>* itsDynamic=nullptr;
    const tDynamic_HF_HT<T>* itsHF     =nullptr;
    const Streamable*        itsAny    =nullptr;
    Family                   itsFamily;
};

// Templated on T (rX/cX convention): the bare rHamiltonianImp is the <double> alias the existing concrete
// Hamiltonians derive from; cHamiltonianImp is the dcmplx (plane-wave) instantiation.
template <class T> class tHamiltonianImp
    : public virtual tHamiltonian<T>
    , public HamiltonianImpRealBlockBase<T,tHamiltonianImp<T>>   // the real-block assembly: complex instantiation only
{
    friend class HamiltonianImp_RealBlock<tHamiltonianImp<T>>;   // it folds this Hamiltonian's own term lists
public:
    explicit tHamiltonianImp(SpinGroup g);   //!< the imposed spin subgroup this Hamiltonian is built for
    virtual void Add(   tStatic_HT<T>* ) override;
    virtual void Add(  tDynamic_HT<T>*) override;
    virtual void Add(tDynamic_HF_HT<T>*) override;

    using tHamiltonian<T>::MakeMatrix;   // keep the base 3-arg (null-basis) convenience overload visible
    virtual hmat_t<T>       MakeMatrix(const tobs_t<T>*,const Spin& S,const ρ*,const tbs_t<T>* wholeBasis) const override;
    virtual std::optional<tBlockedMatrix<double>> MakeRoundoffBound(const tbs_t<T>* wholeBasis, const Spin& s, const ρ* cd) const override;
    //! The REAL-BLOCK assembly lives in \c HamiltonianImp_RealBlock (a base on the complex instantiation only).
    virtual EnergyBreakdown GetTotalEnergy  (const tDM_CD<T>* ) const override;
    //! \brief THE PER-TERM LISTS (tests only; off the hub since D-TERMS-OMIT-HF step 4): every term's own energy at \a cd, and its own
    //! block -- the SAME assembly as \c MakeMatrix / \c GetTotalEnergy, NOT summed, in the one walk order, shared with \c MakeTermForces /
    //! \c MakeTermVirials.  \a cd must have been refreshed for (with the whole basis: an HF term's block reads against it).
    std::vector<TermEnergy>     MakeTermEnergies(const tDM_CD<T>*) const;
    std::vector<hmat_t<T>>      MakeTermMatrices(const tobs_t<T>*, const Spin&, const ρ*) const;
    virtual std::vector<TermRangeAudit> MakeTermRangeAudit(const tbs_t<T>*, const std::vector<WeakDirections<T>>&) const override;
    //! \copydoc tHamiltonian::MakeTermValues
    virtual TermValues<T>   MakeTermValues(const tbs_t<T>* wholeBasis, const ρ* cd) const override;
    //! \copydoc tHamiltonian::MakeTermEnergyValues
    virtual TermEnergyValues MakeTermEnergyValues(const tDM_CD<T>* cd) const override;
    virtual SpinGroup       GetSpinGroup() const override {return itsSpinGroup;}
    virtual bool            IsRelativistic() const override {return itsIsRelativistic;}
    //! CONJUNCTIVE over the terms -- see the base declaration.  One non-Coulombic term (a PP) invalidates
    //! the virial for the whole Hamiltonian, so this is AND-ed in Add() where the two flags above are OR-ed.
    virtual bool            IsVirialValid () const override {return itsIsVirialValid;}
    //! CONJUNCTIVE like IsVirialValid: one SOC / vector-potential term flips every block complex
    //! (doc/RealComplexPlan.md); AND-ed in Add().
    virtual bool            PreservesReal () const override {return itsPreservesReal;}
    //! A density MATRIX (not a matrix-free fit) is required to seed the SCF iff a TERM says so (folded at \c Add: a whole-system HF
    //! term, J or K, needs D by its family unless it answers \c DensityMatrixRequirement otherwise; a dynamic term only when it answers
    //! it, the analytic (ij|δ) Hartree) or the Hamiltonian is relativistic (the non-rel LDA-sibling SAD bootstrap does not apply -- see
    //! SCFIterator).  Asked of the terms, so no concrete Hamiltonian need declare it.
    virtual bool            RequiresDensityMatrix() const override {return itsIsRelativistic || itsTermNeedsDensityMatrix;}
    //! \copydoc tHamiltonian::SiteMoments
    //! Asked of the Hamiltonian's NONLINEAR INTEGRATION MESH (V-NONLINEAR-MESH): its atom-centred partition integrates
    //! \f$\rho_\uparrow-\rho_\downarrow\f$.  Empty with no mesh, on a mesh with no site blocks, or on a run that resolves no spin.
    virtual rvec_t          SiteMoments(const ρ* cd) const override;
    //! \copydoc tHamiltonian::DeltaRho
    virtual double          DeltaRho(const ρ* in, const ρ* out) const override;
    //! \copydoc tHamiltonian::DeltaRhoLabel
    virtual std::string     DeltaRhoLabel() const override {return itsNonlinearMesh ? "Δρ" : "‖ΔD‖";}
    //! \brief THE +U HANDLE the factory returns beside this Hamiltonian (user ruling 2026-12-12): aliasing shared_ptrs onto the FIRST
    //! dynamic term answering \c HubbardChannels (abstract->abstract), so the handle co-owns it; empty when no term does.  Not a hub
    //! face: only the factory, which knows this concrete class, asks.
    std::optional<HubbardHandle> MakeHubbardHandle() const;
    virtual std::unique_ptr<ResponseKernel<T>> MakeResponseKernel(const tbs_t<T>* wholeBasis,
                                                                  const ρ* D0) const override;
    virtual TermGaps MissingδF_δD() const override;
    // The force fold (GeometryOptimizationPlan §13): Imp/HamiltonianForces.C.
    virtual TermGaps MissingdE_dR(const tbs_t<T>* wholeBasis, const Structure* st) const override;
    virtual rvec3vec_t MakeForces(const tbs_t<T>* wholeBasis, const tDM_CD<T>* D, const BlockedMatrix& W, const Structure* st) const override;
    virtual TermGaps MissingdE_dε(const tbs_t<T>* wholeBasis, const Structure* st) const override;
    virtual rmat3d_t MakeVirial(const tbs_t<T>* wholeBasis, const tDM_CD<T>* D, const BlockedMatrix& W, const Structure* st) const override;
    //! THE PER-TERM FORCE and VIRIAL at \a D (tests only, as \c MakeTermEnergies): in its term order, with no Pulay term (that is the
    //! basis's, not a term's), for the gates that check each against the finite difference of the term's own energy at fixed D.
    std::vector<TermForce>  MakeTermForces (const tbs_t<T>* wholeBasis, const tDM_CD<T>* D, const Structure* st) const;
    std::vector<TermVirial> MakeTermVirials(const tbs_t<T>* wholeBasis, const tDM_CD<T>* D, const Structure* st) const;
    //! THE EAGER REFRESH PHASE (doc/OpenWork.md item **KP**): pre-warm every term's k-independent,
    //! density-dependent memo, once, before the caller's per-block Fock loop.  Folded over the DYNAMIC
    //! terms only -- a static term is density-independent by definition, so it has nothing to warm.
    //! Priced in its own report bucket by the caller, not here (this face is I/O-free).
    //! ⚠ TWO DUTIES SINCE 2026-09-09 (R1.0h), and they are one phase: everything that must happen before
    //! the block loop so the loop can be read-only.
    //!  1. PRE-CREATE this iteration's per-irrep cache slots (needs \a bs -- the block list).
    //!  2. PRE-WARM the k-independent density-derived memos (needs \a cd).
    //! Duty 1 runs over STATIC terms too, and that does not breach the "the phase must never reach a static
    //! term" rule: that rule is about refreshing FOR A DENSITY, which a static term has no business doing.
    //! Creating its slots is density-INDEPENDENT -- and a static term's cache is never cleared, so after the
    //! first iteration the calls are pure lookups.
    virtual void            RefreshForDensity(const tbs_t<T>* bs, const ρ* cd) const override
    {
        // ONE call per term, whatever caches it owns (R1.0h + V1.35, 2026-09-10).  This used to be four
        // calls with two cross-casts and an `if constexpr`, because the real-block cache sat behind a
        // SEPARATE hook on a SEPARATE face.  Both faces now inherit `HT_BlockOwner<T>` virtually, so a term
        // with two caches presents ONE `BuildBlocks` that prepares both -- the fold stopped needing to know
        // that two caches are even possible.
        if (bs) itsWholeBasis=bs;   // the composite basis the HF terms latch too: what a per-term block read hands them (MakeTermMatrices)
        if (cd)
        {
            for (const auto& t : itsDHTs) t->RefreshForDensity(cd);           // each term's own state, for cd...
            for (const auto& t : itsHF_HTs) t->RefreshForDensity(bs, cd);     // whole-system J/K (V1.41 stage 2)
        }
        for (const auto& t : itsSHTs) t->BuildBlocks(bs, cd);
        for (const auto& t : itsDHTs) t->BuildBlocks(bs, cd);   // ...then every block from it, STAMPED: GetMatrix only reads
    }
    virtual std::ostream&   Write(std::ostream&) const override;
    //! \brief THE TERM WALK (CleanCode D-TERMS-OMIT-HF step 1): \a visit(TermView) for every term, static, then dynamic, then
    //! whole-system HF -- the one order every per-term loop here uses (energies, matrices, forces, virials, the range audit, the response
    //! kernel).  INTERNAL: this class is the Hamiltonian library's own (tests may import it).
    template <class F> void ForEachTerm(F&& visit) const
    {
        for (const auto& t : itsSHTs)   visit(TermView<T>(*t));
        for (const auto& t : itsDHTs)   visit(TermView<T>(*t));
        for (const auto& t : itsHF_HTs) visit(TermView<T>(*t));
    }

protected:
    typedef std::shared_ptr<const Structure> st_t;
    typedef std::vector<std::unique_ptr<   tStatic_HT<T>>> shtv_t;
    typedef std::vector<std::shared_ptr<  tDynamic_HT<T>>> dhtv_t;   // shared: a HubbardHandle co-owns the +U term
    typedef std::vector<std::unique_ptr<tDynamic_HF_HT<T>>> hf_htv_t;

    //! \brief THE NONLINEAR INTEGRATION MESH (V-NONLINEAR-MESH, user ruling 2026-11-20 1(a)): the run's one real-space quadrature for
    //! whatever has no closed form in the basis -- the sampler (points, weights, fold, site partition) plus \f$\rho[D]\f$ at its points.
    //! The HAMILTONIAN holds it and answers \c DeltaRho and \c SiteMoments on it; the XC term is one client, holding the same object by
    //! \c shared_ptr.  The FACTORY builds it, only when a term needs one (an HF run holds none), and hands it here BEFORE the first
    //! client term is added.  THROWS on a second mesh: one Hamiltonian, one nonlinear mesh (a broken factory, not a case to average).
    using mesh_t=std::shared_ptr<const ChargeDensity::tDensitySampler<T>>;
    void HoldNonlinearMesh(mesh_t m);
    //! Add a factory's term: its mesh first (if it brings one), then the term through the overload for its family.  THROWS on a record
    //! with no term or more than one (a broken factory).
    void Add(tTerm<T>&& t);
    //! A factory's term LIST (the XC axis: one term, or two for a hybrid), each through \c Add(tTerm), in order.
    void Add(std::vector<tTerm<T>>&& ts) {for (auto& t : ts) Add(std::move(t));}

    shtv_t   itsSHTs;
    dhtv_t   itsDHTs;
    mesh_t   itsNonlinearMesh;   //!< null when no term needs one (HF, 1-electron, an auxiliary-only route)
    hf_htv_t itsHF_HTs;   // HF capable terms require a widened interface for efficient J/K table handling.
    //! The COMPOSITE basis of the last non-null refresh (\c RefreshForDensity): what \c MakeTermMatrices hands a whole-system HF term, whose
    //! block reads against it (each HF term latches the same basis and THROWS on another).  A handle, not density state and not a key: one
    //! Hamiltonian serves one wave function's basis, as its HF terms already assume.  Null until the first refresh with a basis.
    mutable const tbs_t<T>* itsWholeBasis=nullptr;

    SpinGroup itsSpinGroup;
    bool   itsIsRelativistic;
    bool   itsIsVirialValid=true;   //!< AND of the terms' IsVirialValid() (see Add); true for an empty H
    bool   itsPreservesReal=true;   //!< AND of the terms' PreservesReal() (see Add); true for an empty H
    bool   itsTermNeedsDensityMatrix=false;   //!< OR of the terms' density-matrix need (see Add)
};

// NO InsertStandardTerms.  There is no "standard" term set to insert (R2.8; user 2026-08-07: the whole
// idea was too clever by half).  Every concrete Hamiltonian now spells its own core out in three Adds,
// because the core genuinely varies along axes the one helper could not express:
//   * BARE vs PSEUDISED nuclei decides BOTH the ion charge (Z vs Zion) AND the electron-nuclear term(s) --
//     and that is NOT the double/dcmplx axis it was filed under: Ham_PP is <double> and never called the
//     helper either.
//   * the BASIS lineage then decides WHICH electron-nuclear implementation (PP_Local's closed form or mesh quadrature vs
//     Ven_PP_Short/_Long's G-space route) -- a second, independent axis.
//   * the Dirac Hamiltonians replace the kinetic term outright (DiracKinetic + RestMass) and carry no
//     ion-ion at all.
// Seven of eleven Hamiltonians shared the helper; for the other four it was noise, and its <dcmplx>
// specialization was a bare assert(false).  Three explicit Adds read better than a name that hides them.
using rHamiltonianImp = tHamiltonianImp<double>;
using cHamiltonianImp = tHamiltonianImp<dcmplx>;

} //namespace