// File: Hamiltonian/Internal/Hubbard.C  DFT+U -- the Hubbard on-site correction, ORBITAL-RESOLVED by
//! \file Hamiltonian/Internal/Hubbard.C
//! \brief DFT+U -- the Hubbard on-site correction, ORBITAL-RESOLVED by construction, born on the MatrixForward/MatrixAdjoint pair.
//! \ingroup qcHamiltonian
// construction, born on the MatrixForward/MatrixAdjoint pair.  Programme step 5 (doc/OpenWork.md section 1);
// the ruling is doc/Pins.md pin 23.
//
// WHAT IT IS.  For each Hubbard MANIFOLD M -- the 2l+1 functions of the l NLManifold on one atom, an INPUT list on
// the run (never "the transition metal's d NLManifold" by assumption) -- and each spin channel sigma, the
// Loewdin occupation matrix
//     n^sigma_M = Sum_k T_k^dagger D^sigma_k T_k ,      T_k = S_k^{1/2}[:, M]   (n x m, m = 2l+1)
// is eigen-decomposed, n = Sum_i lambda_i v_i v_i^T, and the Dudarev functional in that eigenbasis is
//     E_U = Sum_{sigma,M} Sum_i (U_i/2) lambda_i (1 - lambda_i)                (Macke et al. 2024, eq 6)
//     W^sigma_M = Sum_i U_i (1/2 - lambda_i) v_i v_i^T,   V^sigma_k = T_k W^sigma_M T_k^dagger.
// Increment 1 carried ONE U per manifold (U_i == U: the manifold-averaged special case, exactly what CP2K's
// &DFT_PLUS_U computes).  Increment 2 (2026-09-21) is the per-site-irrep U_i: the SlotTable (below) names
// every eigenvector of the density's OWN n by a (site irrep, chemical parent irrep) SLOT -- a1g<t2g,
// e_g<e_g, e_g<t2g on an AFM-II Mn -- and HubbardManifold::Uirrep is one U per slot.  n is never
// symmetrised; equal Uirrep is bit-identical with the manifold-averaged run (gates: UTSymmetry
// IsotypicDecomposition.*, UTHamiltonian SlotTable.*, UTStructure SiteGroups.*, gpwprobe mno MNO_U_IRREP).
//
// ★ BORN ON THE PAIR (user, 2026-09-11).  The occupation-matrix FORWARD (D -> n) and the potential ADJOINT
// (W -> V) are the two faces of ONE object per orbital block, LowdinProjector<TBlock>: the same T_k
// contracted both ways, so H = dE/dD holds exactly.  The density gets the forward through its own
// ProjectOnto (this term realises Fitting::ScalarProjector for it, exactly as DeltaScalarFitter does on
// the XC route); the term keeps the adjoint.  Neither can name the other direction.
//
// ★ SCALAR-GENERIC (ruled 2026-09-19, so CleanupCandidates V1.35 collapses it for free): ONE template body
// per operation over the BLOCK scalar; the two MakeMatrix overloads are one-line instantiations, as Vee_Hartree.
//
// WHERE D COMES FROM.  The Fock build sees the MIXED density, which on the Kerker/Pulay recipes has no D;
// the occupations are taken from the DM-backed SOURCE the mixer retains (tDM_Sourced_CD::DMSource, one cast
// away, as XC's cusp-deficit route does).  A matrix-free SEED gives n = 0 (V = U/2 P, E_U = 0) -- CP2K
// ramps U from zero for the same reason.  Declared: "+U occupations from D_out" is a CP2K deviation (they
// mix P); same fixed point, different trajectory.  SpinGroup::None: n = n_tot/2 in both channels -- the
// zeta=0 collapse (pin 5).
//
// THE FORM (RunPolicy::HubbardEigen, knob QCHEM_U_EIGEN, off under CP2K_COMPAT): Dudarev on the block's
// EIGENVALUES (above) or CP2K's DIAGONAL POPULATIONS -- dft_plus_u.F keeps only q_ii, so E_U = U/2 Sum q_ii(1-q_ii)
// and V_ii = U(1/2 - q_ii), no eigen-decomposition.  Read once at construction, like every deviation.
//
// FROZEN-OCCUPATION MODE (day one): FreezeOccupations(true) keeps the stored n^sigma through every refresh
// -- Macke fixes V_U at its unperturbed value during LR-cDFT perturbation runs, and a polaron study puts the
// carrier on a chosen site the same way.
export module qchem.Hamiltonian.Internal.Hubbard;
import std.compat;
import qchem.Hamiltonian.Internal.Term;        // cDynamic_HT + the _Imp cache mixins (Bloch + real TRIM)
import qchem.Hamiltonian.Internal.GeometryGradient;   // the force and virial faces (lane A 2026-12-01)
export import qchem.Hamiltonian.Model;          // HubbardManifold (the public input vocabulary)
import qchem.Hamiltonian.Types;                 // cobs_t / robs_t / tobs_t<U>
export import qchem.Hamiltonian.HubbardChannels; // the public projector face HubbardProjection extends (LinearResponsePlan R0)
export import qchem.Hamiltonian.HubbardUTarget;  // the public write face HubbardProjection extends (LinearResponsePlan §3d Q6)
import qchem.Fitting.FunctionFitter;            // the fitter faces (the forward vendor is BasisSet::PairProjector, via the density hub)
import qchem.BasisSet.Orbital_DFT_IBS;
import qchem.BasisSet.AtomCentredSet;            // the pseudo-atomic projector functions (HubbardProjectorPlan D1/D2)
import qchem.BasisSet.BareCoulombSource;         // ERI4Block (ManifoldIntegrals)          // Orbital_DFT_IBS<U,dcmplx> (what ProjectOnto hands the vendor)
import qchem.Mesh.Integrator;                   // qcMesh::MatrixForward / MatrixAdjoint
import qchem.Symmetry;                          // sym_t
import qchem.SlotMap;                           // InstanceSlotMap: the per-block projectors
import qchem.Symmetry.Molecule.OperationRep;    // AoLMultiplet (rep + per-component norm), BuildOnSiteRep -- the site group on a manifold
export import qchem.Symmetry.IsotypicDecomposition;   // the slot table IS its branches (V1.40)
import qchem.Symmetry.Irrep;                    // Spin, SpinGroup, SpinIrreps
import qchem.Structure;
import qchem.Parallel;                           // LazyLock (the per-block projector lazy; concurrent Fock blocks)

export namespace qchem::Hamiltonian
{

//! \brief THE PAIR for one orbital block: \f$n=T^\dagger DT\f$ forward, \f$V=TWT^\dagger\f$ adjoint,
//! \f$T=S^{1/2}[:,M]\f$ per manifold.  \c NumCoefficients is \f$\sum_M m_M^2\f$: the real
//! \f$m\times m\f$ occupation blocks of every manifold, flattened row-major and concatenated -- the
//! coefficient axis the term reads and writes.
template <class U> class LowdinProjector
    : public virtual qcMesh::MatrixForward<U>
    , public virtual qcMesh::MatrixAdjoint<U>
{
public:
    //! CP2K's LOWDIN pair (a SITE-LMULTIPLET manifold): \a S is the block's overlap, \a columns[M] the block's function
    //! indices of manifold M -- every \f$l\f$ LMultiplet on the site -- and \f$T=S^{1/2}[:,M]\f$.  (The site-LMultiplet
    //! CONTRACTION that used to ride here, \c radial / \c atomicRadial, retired at HubbardProjectorPlan increment 5:
    //! an atomic projector is \c Atomic below.)
    LowdinProjector(const hmat_t<U>& S, const std::vector<std::vector<size_t>>& columns);
    //! \brief THE ATOMIC-SET PAIR (doc/HubbardProjectorPlan.md D4): projector functions that are NOT basis
    //! functions -- an \c BasisSet::AtomCentredSet, independent of the orbital basis.  \a B (\f$n\times\sum m\f$) is
    //! the block's overlap with the set (\c AtomCentredOverlapSource::MakeAtomCentredOverlap), \a O the set's own
    //! TRUE overlap (\c MakeSetOverlap), \a sizes each manifold's \f$m\f$ (partitioning B's columns in order) and
    //! \a ortho per manifold.  An ATOMIC manifold projects onto its functions as they are, \f$T_M=B_M\f$
    //! (\f$T^\dagger c=\langle\chi|\psi\rangle\f$, QE's `atomic`); the ORTHO-ATOMIC manifolds are Löwdin-orthogonalised
    //! together in their TRUE metric, \f$T=B_o\,\tilde O^{-1/2}\f$ with \f$\tilde O\f$ = \a O over their columns (QE's
    //! `ortho-atomic`).  \f$Q_M=T_M^\dagger\f$.  Ruled: \f$\tilde O\f$ is the true overlap (QE semantics), never the
    //! represented \f$B^\dagger S^{-1}B\f$ (\c Represented, a diagnostic: how much of each function the block spans).
    //! The trace of \f$n\f$ over all manifolds is NOT bounded by \f$N\f$ (QE's is not either).  No columns, no
    //! columns: \c Columns is empty for every manifold.
    static LowdinProjector Atomic(const mat_t<U>& B, const hmat_t<U>& O, const std::vector<size_t>& sizes,
                                  const std::vector<bool>& ortho);
    //! \f$B^\dagger S^{-1}B\f$: the part of the set's overlap the block REPRESENTS (\f$=O\f$ for a set inside the block's
    //! span; its diagonal is each function's captured norm).  \f$S^{-1}\f$ is the pseudo-inverse over \f$w>10^{-12}w_{\max}\f$.
    static hmat_t<U> Represented(const mat_t<U>& B, const hmat_t<U>& S);

    using qcMesh::MatrixForward<U>::Forward;   // un-hide the factored overload (qchem.Mesh.Integrator)
    //! The forward's axis is the occupation blocks: the \c rvec_t realization of \c Projections (this term is the
    //! consumer of its own projections, so it reads them with \c Vector()).  The adjoint takes its own W (an \c rvec_t).
    virtual Projections Forward(const hmat_t<U>& D) const override;
    virtual hmat_t<U> Adjoint(const rvec_t& W)    const override;
    //! The "integral" of an occupation-shaped vector is its TRACE per manifold, summed: the manifold charge.
    virtual double    Integrate(const rvec_t& f) const override;
    virtual size_t    NumCoefficients() const override {return itsN;}
    size_t NumManifolds() const {return itsT.size();}
    size_t Size(size_t M) const {return itsT[M].columns();}   //!< \f$m_M=2l+1\f$
    const mat_t<U>& T(size_t M) const {return itsT[M];}       //!< the manifold's \f$T\f$ (the ACBN0 estimator's Löwdin coefficients \f$\ell=T^\dagger c\f$)
    //! THE COEFFICIENT MAP \f$Q_M\f$ (\f$m\times n\f$): an orbital's AO coefficients \f$c\f$ → its coefficients on the
    //! manifold's functions, \f$Q_Mc\f$.  Site-LMultiplet manifold: the selector (the raw coefficients on those columns --
    //! the ACBN0 paper's eq 9); atomic set: \f$T^\dagger\f$.
    const mat_t<U>& Coefficients(size_t M) const {return itsQ[M];}
    //! A site-LMultiplet manifold's block columns (its functions); EMPTY for an atomic-set manifold.
    const std::vector<size_t>& Columns(size_t M) const {return itsCols[M];}
private:
    std::vector<mat_t<U>> itsT;   //!< per manifold: \f$T\f$, \f$n\times m\f$
    std::vector<mat_t<U>> itsQ;   //!< per manifold: the coefficient map, \f$m\times n\f$
    std::vector<std::vector<size_t>> itsCols;
    size_t                itsN;   //!< \f$\sum_M m_M^2\f$
    LowdinProjector() : itsN(0) {}   //!< for \c Atomic
};

//! \brief THE U SLOTS OF ONE HUBBARD MANIFOLD (increment 2, the orbital resolution of pin 23): the branches of
//! the manifold's \c Symmetry::IsotypicDecomposition.
//!
//! The manifold's \f$m\f$ functions carry a representation of two groups (\c Symmetry::Molecule::BuildOnSiteRep).
//! The SITE group is the declared magnetic decoration's stabiliser (AFM-II MnO: \f$D_{3d}\f$, which splits
//! \f$t_{2g}\to a_{1g}+e_g\f$); the GREY group is the spin-blind stabiliser (\f$O_h\f$), the decomposition's
//! PARENT, kept for parentage only -- so a level is named "\f$e_g\f$ (site) < \f$t_{2g}\f$ (grey)".  A U SLOT is
//! a BRANCH: the intersection of a site isotypic component with a grey one, fixed by group theory before any
//! density -- so \c HubbardManifold::Uirrep addresses slots that never move.  MnO's d under \f$D_{3d}<O_h\f$:
//! {1, 2, 2}.  The slot order is the decomposition's branch order.
//!
//! \f$n\f$ IS NEVER SYMMETRISED (user, 2026-09-21): the functional is evaluated on the density's OWN
//! occupations; \c IsotypicDecomposition::Label only NAMES their eigenvectors, and its \c purity / \c parentage
//! keep an impure n visible, never hidden.
//!
//! All that is Hubbard's here is the word "slot", the U per slot, and the printed table (OOD-SOLID-Cleanup V1.40,
//! 2026-12-07: the group theory moved to qcSymmetry).
using SlotTable = Symmetry::IsotypicDecomposition;
using Slot      = SlotTable::Branch;
//! The slot table as the term prints it: "[k] dim d (site irrep i dim di) < grey irrep p dim dp  U=... eV".
std::ostream& WriteSlots(std::ostream&, const SlotTable&, double U, const std::vector<double>& Uirrep);

//! \brief Dudarev with ONE U PER SLOT (Macke et al. 2024 eq 6), on the occupation matrix \a n itself: with \f$A=\sum_iU_iv_iv_i^T\f$,
//! \f$E_U=\tfrac12\mathrm{Tr}[A(n-n^2)]\f$ and \f$W=\tfrac12A-\tfrac12(An+nA)\f$, in the manifold's own basis.
//!
//! On exact eigenvectors that is eq 6, \f$E_U=\sum_i\tfrac{U_i}2\lambda_i(1-\lambda_i)\f$, \f$W=\sum_iU_i(\tfrac12-\lambda_i)v_iv_i^T\f$.  But the
//! slots' named vectors (\c IsotypicDecomposition::Label) are eigenvectors only to their cluster's spread, 1e-7, and which ones they are is
//! the eigensolver's choice: eq 6 on them put 5e-8 of the CPU's choice into the Fock matrix (2026-12-30).  \a v enters only through
//! \f$A\f$, which no rotation among the vectors of one U changes; one U everywhere gives \f$W=U(\tfrac12-n)\f$.
//!
//! \f$U_i\f$ is \a Uirrep[slot[i]] when \a Uirrep is filled (and \a slot names the vector), else \a U.  \a v's columns are orthonormal and
//! complete.  Returns \f$E_U\f$.
double DudarevInSlots(const rsmat_t& n, const rmat_t& v, const std::vector<size_t>& slot,
                           const std::vector<double>& Uirrep, double U, rmat_t& W);

//! \brief WHAT A U-ESTIMATOR CONSUMES FROM THE +U TERM (increment 3, ACBN0): the manifolds, their
//! equivalence (same species and l -- the paper's \f$\{\bar m\}\f$ set the renormalised occupation is
//! summed over), each block's manifold functions (for the bare integrals) and the Löwdin coefficients of
//! given orbitals in every manifold.  An abstract face so the composite Hamiltonian finds the term by an
//! abstract->abstract cast and the estimator never names \c Hubbard_U.
class HubbardProjection
    : public virtual HubbardChannels   //!< the projectors, public: what a linear response perturbs and measures
    , public virtual HubbardUTarget    //!< the writes, public: SetU (the outer loop), the alpha*P perturbation, freeze
{
public:
    virtual ~HubbardProjection() = default;
    virtual const std::vector<HubbardManifold>& Manifolds() const = 0;
    virtual SpinGroup Group() const = 0;
    //! The manifolds of the same (species, l) as \a M, \a M itself included.
    virtual std::vector<size_t> EquivalentManifolds(size_t M) const = 0;
    //! Per manifold: the BARE two-electron integrals over the manifold's functions on \a block (a column
    //! manifold: the block's own; a pseudo-atomic one: the set's own, one-centre).
    virtual std::vector<BasisSet::ERI4Block> ManifoldIntegrals(const BasisSet::Orbital_DFT_IBS<double,dcmplx>& block) const = 0;
    virtual std::vector<BasisSet::ERI4Block> ManifoldIntegrals(const BasisSet::Orbital_DFT_IBS<dcmplx,dcmplx>& block) const = 0;
    //! Per manifold: the orbitals' COEFFICIENTS on the manifold's functions, \f$Q_MC\f$ (\f$m_M\times n_{\rm orb}\f$;
    //! \c LowdinProjector::Coefficients) -- what pairs with \c ManifoldIntegrals in an on-site HF energy.
    virtual std::vector<mat_t<double>> ManifoldCoefficients(const BasisSet::Orbital_DFT_IBS<double,dcmplx>& block, const mat_t<double>& C) const = 0;
    virtual std::vector<mat_t<dcmplx>> ManifoldCoefficients(const BasisSet::Orbital_DFT_IBS<dcmplx,dcmplx>& block, const mat_t<dcmplx>& C) const = 0;
    // Per manifold \f$\ell=T_M^\dagger C\f$, the LÖWDIN coefficients -- what a charge is made of -- is
    // HubbardChannels::ProjectorAmplitudes since 2026-09-27 (hoisted to the public face so a linear response
    // perturbs and measures through the SAME projector; it was LowdinCoefficients here).
    // THE OTHER DIRECTION -- what the estimator does to the term (SetU: the paper's outer loop, SCF at U^(n),
    // estimate, run again) -- is HubbardUTarget's since 2026-09-29, public so the facade can also freeze.
};

//! \brief The DFT+U term.  Periodic (Bloch, dcmplx run) with the real-TRIM corner, spin-native.
class Hubbard_U
    : public virtual cDynamic_HT
    , private        cDynamic_HT_Imp
    , private        BasisSet::FoldBorrower   //!< reads its block's lent D (ruling (b) 2026-12-19: not a pair walk; FoldBorrowerAudit)
    , public         Dynamic_HT_RealBlock_Imp
    , public virtual BasisSet::PairProjector<dcmplx>   //!< the FORWARD vendor the density projects onto
    , public virtual HubbardProjection             //!< what the ACBN0 estimator consumes (increment 3)
    , public virtual tResponse_HT<dcmplx>          //!< its linearisation: ZERO when frozen or U = 0 (R2, H4)
    , public virtual tGeometryGradient_HT<dcmplx>, public virtual tStatic_PC<dcmplx>   //!< its force (lane A 2026-12-01), after the private base
    , public virtual tStatic_PC<double>                                                //!< ... and a real TRIM block's
    , public virtual tStrainGradient_HT<dcmplx>, public virtual tStatic_VC<dcmplx>     //!< its virial
    , public virtual tStatic_VC<double>                                                //!< ... and a real TRIM block's
{
public:
    //! \name THE FORCE AND THE VIRIAL AT FIXED D (lane A 2026-12-01; OpenWork 3I "+U has no force and no stress", lane H's row).
    //! At fixed D the term's energy moves only through its projector T: \f$dE_U=\sum_{\sigma,M}\mathrm{Tr}[W\,dn]\f$ with
    //! \f$W=\partial E_U/\partial n\f$ the refresh's own (Dudarev on the eigenvalues, the population form, the alpha shifts, and the
    //! frozen W0 alike: each is the derivative of the energy \c GetEnergy reports), and \f$n=\sum_kT_k^\dagger D_kT_k\f$, so per block
    //! \f$dE=\mathrm{Re}\sum\overline{G}\,dT\f$ with \f$G=2DTW\f$.  On the PSEUDO-ATOMIC projector \f$T=B\f$, the block's overlap with the
    //! set, so the block's \c AtomCentredOverlapSource pullback / virial at that G is the whole answer (the set rides its atoms; an
    //! overlap has no explicit cell dependence).  An unpolarized run's \f$E=2E_\sigma(n_{tot}/2)\f$ gives the same G on the total D.
    //! The site-LMultiplet (LOWDIN, \f$T=S^{1/2}[:,M]\f$) and ORTHO-ATOMIC (\f$T=BO^{-1/2}\f$) projectors need the derivative of a matrix
    //! square root: not implemented, so \c MissingdE_dR / \c MissingdE_dε NAME them (never a silent zero).
    //!@{
    virtual std::string MissingdE_dR(const tbs_t<dcmplx>* bs, const Structure* st) const override;
    virtual void        AddForces(rvec3vec_t& F, const cDM_CD* D, const Structure* st) const override;
    virtual rvec3vec_t  Pullback(const cobs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    virtual rvec3vec_t  Pullback(const robs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    virtual std::string MissingdE_dε(const tbs_t<dcmplx>* bs, const Structure* st) const override;
    virtual void        AddVirial(rmat3_t& V, const cDM_CD* D, const Structure* st) const override;
    virtual rmat3_t    Virial(const cobs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    virtual rmat3_t    Virial(const robs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    // A BORROWER (it reads each block's lent D): walked block by block, never folded (PullbackEachBlock; ruling (b) 2026-12-19).
    virtual rvec3vec_t  PullbackBlocks(const ChargeDensity::WeightedBlocks<dcmplx>& b, const Structure* st) const override
    {return PullbackEachBlock<dcmplx>(*this, b, st);}
    virtual rmat3_t    VirialBlocks(const ChargeDensity::WeightedBlocks<dcmplx>& b, const Structure* st) const override
    {return VirialEachBlock<dcmplx>(*this, b, st);}
    //!@}
    //! \name THE RESPONSE (doc/LinearResponsePlan.md R2 / H4).  With the occupations FROZEN (Timrov eq 20:
    //! V_Hub held at its ground-state value) or every U zero -- the U_0 case -- the term's first-order Fock
    //! change is exactly ZERO, by its own state: the kernel needs no "exclude +U" flag.  The UNFROZEN kernel
    //! \f$\delta V=-U\,T\,\delta n\,T^\dagger\f$ (eigen form: plus the eigenvector rotation) is not built, and
    //! asking for it THROWS rather than returning a silently wrong zero.
    //!@{
    virtual std::unique_ptr<const TermLinearisation<dcmplx>> Linearise(const cbs_t* wholeBasis, const ρ* D0) const override;
    virtual std::string MissingδF_δD() const override;
    //!@}
    //! What a manifold is on a block: its column indices (from the AoLMultipletSource face; throws on a Cartesian
    //! d) and the LMultiplets that carry its angular rep (ALL the selected ones: a LOWDIN manifold is every l LMultiplet).
    struct Selection
    {
        std::vector<std::vector<size_t>>                      cols;
        std::vector<std::vector<Symmetry::Molecule::AoLMultiplet>> lMultiplets;
    };
    Selection Select(const BasisSet::Orbital_1E_IBS<double>&) const;
    Selection Select(const BasisSet::Orbital_1E_IBS<dcmplx>&) const;

    //! \name HubbardProjection
    //!@{
    virtual const std::vector<HubbardManifold>& Manifolds() const [[clang::lifetimebound]] override {return itsManifolds;}
    virtual SpinGroup Group() const override {return itsGroup;}
    virtual std::vector<size_t> EquivalentManifolds(size_t M) const override;
    virtual std::vector<BasisSet::ERI4Block> ManifoldIntegrals(const BasisSet::Orbital_DFT_IBS<double,dcmplx>&) const override;
    virtual std::vector<BasisSet::ERI4Block> ManifoldIntegrals(const BasisSet::Orbital_DFT_IBS<dcmplx,dcmplx>&) const override;
    virtual std::vector<mat_t<double>> ManifoldCoefficients(const BasisSet::Orbital_DFT_IBS<double,dcmplx>&, const mat_t<double>&) const override;
    virtual std::vector<mat_t<dcmplx>> ManifoldCoefficients(const BasisSet::Orbital_DFT_IBS<dcmplx,dcmplx>&, const mat_t<dcmplx>&) const override;
    virtual std::vector<mat_t<double>> ProjectorAmplitudes(const BasisSet::Orbital_DFT_IBS<double,dcmplx>&, const mat_t<double>&) const override;
    virtual std::vector<mat_t<dcmplx>> ProjectorAmplitudes(const BasisSet::Orbital_DFT_IBS<dcmplx,dcmplx>&, const mat_t<dcmplx>&) const override;
    virtual std::vector<HubbardChannel> Channels() const override;
    virtual HubbardSlots SlotProjectors(size_t M) const override;
    //!@}
    //! \name HubbardUTarget
    //!@{
    virtual void SetU(size_t M, double U) override;
    virtual void SetPerturbation(size_t M, double alpha) override;
    //! Hold the current occupations through every refresh (LR-cDFT perturbation runs; occupation control).
    virtual void FreezeOccupations(bool frozen) override;
    virtual bool OccupationsFrozen() const override {return itsFrozen;}
    //!@}

    //! \brief THE PSEUDO-ATOMIC PROJECTOR SET the manifolds name, on the sites of \a st: manifold M's (site, l, atomicFunction), in manifold
    //! order.  Null when the manifolds take the site-LMultiplet (LOWDIN) route.  Throws on a broken list (a mixed projector kind, a
    //! pseudo-atomic manifold with no atomicFunction, a site the cell does not have).  Building it is free (no integral); what it buys is
    //! IDENTITY: the run's policy layer builds it once per geometry point and hands it to every Hamiltonian there (the ctor's \a set), so a
    //! table over it is one f.  (The factory's \c MakeHubbardSet is this.)
    static std::shared_ptr<const BasisSet::GaussianAtomCentredSet> MakeSet(const Structure& st, const std::vector<HubbardManifold>& manifolds);
    //! \brief Why \a set is NOT the set \c MakeSet builds for (\a st, \a manifolds) -- EMPTY = it is (the same manifolds in order, centres, l and
    //! normalised radials, exactly).  \a set null asks "do these manifolds take no set?".  The one rule a handed-in set is checked by.
    static std::string SetDiffers(const BasisSet::GaussianAtomCentredSet* set, const Structure& st, const std::vector<HubbardManifold>& manifolds);
    //! \a st names the sites the manifolds index; \a g the imposed spin subgroup (which channels exist).  \a set: the pseudo-atomic
    //! projector set BUILT ELSEWHERE (\c MakeSet, by the run's policy layer once per geometry point, so every Hamiltonian at the
    //! point carries the SAME f and a table keyed by it can hit); CHECKED (\c SetDiffers) and refused when it is not the set these
    //! manifolds and sites make.  Null = build it here.
    Hubbard_U(const std::shared_ptr<const Structure>& st, std::vector<HubbardManifold> manifolds, SpinGroup g,
              std::shared_ptr<const BasisSet::GaussianAtomCentredSet> set={});
    ~Hubbard_U();

    //! \copydoc HT_BlockOwner::BuildBlocks  (two caches: the Bloch one and the real TRIM one) -- AND the
    //! geometry phase of this term: every block's pair is built here, so \c NumCoefficients is known before
    //! the first density asks for its occupations (the composite sizes its sum by it BEFORE any block runs).
    virtual void BuildBlocks(const cbs_t* bs, const ρ* cd) const override;
    //! The spins the Fock loop asks for: the imposed subgroup's (V1.41 stage 3).
    virtual std::vector<Spin> BlockSpins() const override {return SpinIrreps(itsGroup);}
    //! THE EAGER PHASE: the occupations are k-independent, so they are taken here, once per density.
    virtual void          RefreshForDensity(const ρ* cd) const override;
    virtual void          GetEnergy(EnergyBreakdown&, const cDM_CD*) const override;
    virtual TermRoles Role() const override {return TermRole::Hubbard;}   //!< +U (and its +J)
    virtual std::string_view Name() const override {return "Hubbard_U";}   //!< my canonical name (CLAUDE.md term naming)
    virtual bool          IsVirialValid() const override {return false;}   //!< an occupation functional is not Coulombic

    //! The current occupation eigenvalues of manifold \a M, channel \a s (empty before the first refresh).
    const rvec_t& Occupations(size_t M, const Spin& s) const;
    virtual std::vector<rvec_t> OccupationSpectra() const override;   //!< HubbardChannels: \c Occupations, every channel x manifold
    virtual void CompleteKSum(std::vector<rmat_t>& perManifold) const override;   //!< HubbardChannels: THE one completion (the vector form packs onto it)
    double HubbardEnergy() const {return itsEU;}   //!< \f$E_U\f$ of the last refresh
    //! \name Orbital resolution (increment 2): the U slots and what each level holds
    //!@{
    //! The manifold's U slots: one per (site irrep, grey parent) intersection, in \c Uirrep order; empty
    //! before \c BuildBlocks (or under CP2K's population form, which has no eigenvectors to name).
    const std::vector<Slot>& Slots(size_t M) const;
    //! \f$\sum\lambda\f$ per slot of manifold \a M in channel \a s (the occupation of each level).
    const rvec_t& OccupationByLabel(size_t M, const Spin& s) const;
    //! How well the last density's eigenvectors sat in the slots (1 = a site-symmetric \f$n\f$).
    const SlotTable::Labelling& LastLabelling(size_t M, const Spin& s) const;
    //!@}

    //! \name BasisSet::PairProjector<dcmplx> -- the forward vendor (what ρ::Project asks)
    //!@{
    virtual const qcMesh::MatrixForward<double>& Forward(const BasisSet::Orbital_1E_IBS<double>&) const override;
    virtual const qcMesh::MatrixForward<dcmplx>& Forward(const BasisSet::Orbital_1E_IBS<dcmplx>&) const override;
    //! A density with no D carries no occupations: zero on every manifold (the term never asks one; see DensityOccupations).
    virtual Projections ProjectField(const DifferentiableFunction<double>&) const override {return Projections(rvec_t(NumCoefficients(),0.0));}
    virtual size_t NumCoefficients() const override {return itsNCoeff;}
    //!@}

private:
    virtual chmat_t MakeMatrix(const cobs_t*, const Spin&, DensityID) const override;
    virtual rsmat_t MakeMatrix(const robs_t*, const Spin&, DensityID) const override;   // the real TRIM block (V1.35: an overload)
    template <class U> hmat_t<U> MakeMatrixT(const tobs_t<U>*, const Spin&, DensityID) const;

    //! The block's pair, built on first use (the overlap is geometry-fixed) and keyed like the XC route's.
    template <class U> const LowdinProjector<U>& Projector(const BasisSet::Orbital_DFT_IBS<U,dcmplx>&) const;
    template <class U> InstanceSlotMap<LowdinProjector<U>>& Cache() const;
    bool NoBlockSeen() const {return itsProj.Filled()==0 && itsProjR.Filled()==0;}   //!< before the first projector (the seed)
    //! Bring the occupations up to \a cd (a no-op when frozen or already at this serial).  THE REFRESH's, and no other caller's.
    void EnsureOccupations(const ρ* cd) const;
    //! The block's and the energy's check: the refresh saw the density \a id names, and no U / alpha write since.  THROWS otherwise.
    void RequireRefreshedFor(DensityID id) const;
    void BuildGeometry(const cbs_t* bs) const;   //!< the Lowdin pairs and manifold symmetry of \a bs's blocks (geometry-fixed)
    //! Per channel: eigen-decompose \a n (flattened, all manifolds), fill the channel's occupations, slot
    //! sums, labelling and \f$W\f$, return its \f$E_U\f$.
    struct Channel;
    double Analyse(Spin s, Channel& ch) const;   //!< \a s picks the spin-resolved part of alpha

    //! \name THE PSEUDO-ATOMIC ROUTE (doc/HubbardProjectorPlan.md D4/D6): the manifolds' functions are an
    //! atom-centred set, not basis functions.  The pair comes from the block's overlaps with the set; the site
    //! group acts on the set's own real harmonics (one synthetic LMultiplet per manifold).
    //!@{
    bool PseudoAtomic() const {return bool(itsSet);}
    template <class U> LowdinProjector<U> AtomicProjector(const BasisSet::Orbital_DFT_IBS<U,dcmplx>&) const;
    std::vector<Symmetry::Molecule::AoLMultiplet> SetLMultiplets(size_t M) const;
    //!@}
    //! \name The derivative's pieces (Imp/Hubbard_Forces.C)
    //!@{
    std::string MissingDerivative(const tbs_t<dcmplx>* bs, const char* what) const;   //!< the force's and the virial's shared reason
    template <class U> mat_t<U> DerivativeWeight(const tobs_t<U>* bs, const Spin& s, const hmat_t<U>& D) const;   //!< \f$G=2DBW\f$
    std::vector<size_t> CentreAtoms() const;   //!< per manifold, the atom its projector rides (the manifold's site)
    //!@}
    //! Build \c itsSym[M] from the manifold's LMultiplets and its \c siteOps / \c greyOps (once, in BuildBlocks),
    //! and say the slot table once (pin 17).
    void BuildSymmetry(size_t M, const std::vector<Symmetry::Molecule::AoLMultiplet>& lMultiplets) const;

    std::shared_ptr<const Structure> itsSt;
    std::vector<HubbardManifold>     itsManifolds;
    std::shared_ptr<const BasisSet::GaussianAtomCentredSet> itsSet;   //!< the manifolds' functions when PseudoAtomic (null otherwise)
    mutable bool                     itsCapturedSaid = false;          //!< the captured-norm line, said once (pin 17)
    std::vector<rvec3_t>             itsSites;          //!< the cell's site positions, ForEachSite order
    std::vector<int>                 itsSiteZ;          //!< their species (EquivalentManifolds)
    SpinGroup                        itsGroup;
    bool                             itsEigenForm;      //!< the manifolds' one \c eigenForm (false = CP2K's populations)
    mutable size_t                   itsNCoeff = 0;     //!< \f$\sum_M m_M^2\f$, fixed by the first block seen
    //! A write (U, alpha) to a FROZEN term: rebuild W and E_U from the HELD occupations now -- the frozen
    //! refresh never runs Analyse, so without this the write would never reach the Fock matrix.  No-op before
    //! the first refresh (there is no n to hold yet).  Unfrozen, the next refresh rebuilds W from the density.
    void ApplyWrite();
    //! Per spin channel, the manifold occupations of \a cd's D (EMPTY where the channel has no D behind it).
    std::map<Spin,rvec_t> DensityOccupations(const ρ* cd) const;
    //! \brief THE FOLDED k-SUM'S COMPLETION (lane H 2026-12-11; \c HubbardKSumImage says why): \f$n_M\leftarrow\frac1{|G|}\sum_g
    //! D(R_g)\,n_{src(g)}D(R_g)^\top\f$ over every manifold's images.  A no-op on an unfolded run.  This COMPLETES the k-sum the fold cut
    //! short; it is not the symmetrisation the term never does (\c IsotypicDecomposition below): a full-mesh run has no images.
    void CompleteKSum(rvec_t& n) const;   //!< the packed occupation vector: unpacks per manifold and calls the matrix form
    bool Folded() const {return !itsManifolds.front().kSumImages.empty();}   //!< the constructor checked all or none
    //! Per manifold, per image: \f$D(R)\f$ on the manifold's functions (built with the symmetry, in BuildGeometry).
    mutable std::vector<std::vector<rmat_t>> itsKSumRep;
    bool                             itsFrozen = false;

    struct Channel
    {
        rvec_t              n;     //!< the flattened occupation blocks (the forward's output, k-summed)
        rvec_t              W;     //!< the flattened potential blocks (the adjoint's input)
        std::vector<rvec_t> occ;   //!< per manifold: the eigenvalues \f$\lambda_i\f$
        std::vector<rvec_t> byLabel;   //!< per manifold: \f$\sum\lambda\f$ per slot (the printed resolution)
        std::vector<SlotTable::Labelling> lab;   //!< per manifold: the last labelling's diagnostics
    };
    mutable std::vector<std::shared_ptr<const SlotTable>> itsSym;   //!< per manifold, built in BuildBlocks (null = C_1 or the population form)
    mutable std::vector<std::vector<std::string>> itsComponents;          //!< per manifold: its functions' names (BuildSymmetry)
    mutable std::map<Spin,Channel> itsChannels;   //!< one per spin irrep of the subgroup
    mutable size_t itsOccVersion = size_t(-1);
    mutable DensityID itsRefreshedID=DensityID(static_cast<const ρ*>(nullptr));   //!< the density the last refresh saw (RequireRefreshedFor)
    mutable double itsEU = 0.0;
    mutable InstanceSlotMap<LowdinProjector<dcmplx>> itsProj;    //!< per Bloch block, by the block's instance (not its symmetry: lane H 2026-11-15)
    mutable InstanceSlotMap<LowdinProjector<double>> itsProjR;   //!< per real TRIM block
    mutable std::vector<size_t> itsManifoldSizes;               //!< per manifold, its projector's size: fixed by the first block seen, as itsNCoeff
    qchem::LazyLock itsProjLock;                         //!< the two lazies above: the seed iteration's Fock blocks fill them concurrently
    //! The run basis's whole-basis overlap (\c tBasisSet::GetOverlap, user ruling Q1 2026-12-13), taken at \c BuildGeometry -- the first
    //! call that carries the whole basis -- so a block's projector reads its share of the ONE cached S.  Not a key; null before it.
    mutable const SpatialBlockedMatrix* itsOverlap=nullptr;
};


} // namespace
