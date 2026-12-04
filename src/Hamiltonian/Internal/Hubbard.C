// File: Hamiltonian/Internal/Hubbard.C  DFT+U -- the Hubbard on-site correction, ORBITAL-RESOLVED by
// construction, born on the MatrixForward/MatrixAdjoint pair.  Programme step 5 (doc/OpenWork.md section 1);
// the ruling is doc/Pins.md pin 23.
//
// WHAT IT IS.  For each Hubbard MANIFOLD M -- the 2l+1 functions of shell l on one atom, an INPUT list on
// the run (never "the transition metal's d shell" by assumption) -- and each spin channel sigma, the
// Loewdin occupation matrix
//     n^sigma_M = Sum_k T_k^dagger D^sigma_k T_k ,      T_k = S_k^{1/2}[:, M]   (n x m, m = 2l+1)
// is eigen-decomposed, n = Sum_i lambda_i v_i v_i^T, and the Dudarev functional in that eigenbasis is
//     E_U = Sum_{sigma,M} Sum_i (U_i/2) lambda_i (1 - lambda_i)                (Macke et al. 2024, eq 6)
//     W^sigma_M = Sum_i U_i (1/2 - lambda_i) v_i v_i^T,   V^sigma_k = T_k W^sigma_M T_k^dagger.
// Increment 1 carried ONE U per manifold (U_i == U: the shell-averaged special case, exactly what CP2K's
// &DFT_PLUS_U computes).  Increment 2 (2026-09-21) is the per-site-irrep U_i: ManifoldSymmetry (below) names
// every eigenvector of the density's OWN n by a (site irrep, chemical parent irrep) SLOT -- a1g<t2g,
// e_g<e_g, e_g<t2g on an AFM-II Mn -- and HubbardManifold::Uirrep is one U per slot.  n is never
// symmetrised; equal Uirrep is bit-identical with the shell-averaged run (gates: UTHamiltonian
// ManifoldSymmetry.*, UTStructure SiteGroups.*, gpwprobe mno MNO_U_IRREP).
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
export import qchem.Hamiltonian.Factory;        // HubbardManifold (the public input vocabulary)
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
import qchem.Symmetry.Molecule.OperationRep;    // AoShell (rep + per-component norm) -- the site group on a shell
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
    //! CP2K's LOWDIN pair (a SITE-SHELL manifold): \a S is the block's overlap, \a columns[M] the block's function
    //! indices of manifold M -- every \f$l\f$-shell on the site -- and \f$T=S^{1/2}[:,M]\f$.  (The site-shell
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
    //! manifold's functions, \f$Q_Mc\f$.  Site-shell manifold: the selector (the raw coefficients on those columns --
    //! the ACBN0 paper's eq 9); atomic set: \f$T^\dagger\f$.
    const mat_t<U>& Coefficients(size_t M) const {return itsQ[M];}
    //! A site-shell manifold's block columns (its functions); EMPTY for an atomic-set manifold.
    const std::vector<size_t>& Columns(size_t M) const {return itsCols[M];}
private:
    std::vector<mat_t<U>> itsT;   //!< per manifold: \f$T\f$, \f$n\times m\f$
    std::vector<mat_t<U>> itsQ;   //!< per manifold: the coefficient map, \f$m\times n\f$
    std::vector<std::vector<size_t>> itsCols;
    size_t                itsN;   //!< \f$\sum_M m_M^2\f$
    LowdinProjector() : itsN(0) {}   //!< for \c Atomic
};

//! \brief THE SITE GROUP ON ONE HUBBARD MANIFOLD, and the names it gives the occupation eigenvectors
//! (increment 2, the orbital resolution of pin 23).
//!
//! The manifold's \f$m\f$ functions carry a representation \f$D(g)\f$ of the site group (block-diagonal
//! over its shells, one \c ShellRep::Rep block each).  Its irreps are CLUSTERED, not looked up -- the
//! molecular character tables are abelian-only and a d shell on a cubic or trigonal site carries 3-D and
//! 2-D irreps: a generic symmetric matrix symmetrised under \f$D\f$ has degenerate clusters that ARE irrep
//! copies, and a cluster's character vector \f$\chi(g)=\mathrm{Tr}(P\,D(g))\f$ names it.  The isotypic
//! projectors \f$P_k\propto\sum_g\chi_k(g)D(g)\f$ then say, for ANY vector, how much of it lies in irrep k.
//!
//! TWO GROUPS.  The SITE group is the declared magnetic decoration's stabiliser (AFM-II MnO: \f$D_{3d}\f$,
//! which splits \f$t_{2g}\to a_{1g}+e_g\f$); the GREY group is the spin-blind stabiliser (\f$O_h\f$), kept
//! for PARENTAGE only -- so a level is named "\f$e_g\f$ (site) < \f$t_{2g}\f$ (grey)".  A U SLOT is the
//! INTERSECTION of a site isotypic component with a grey one, \f$\dim=\mathrm{Tr}(P^{site}_kP^{grey}_p)\f$
//! (the two commute: the site group is a subgroup), fixed by group theory before any density -- so
//! \c HubbardManifold::Uirrep addresses slots that never move.  MnO's d under \f$D_{3d}<O_h\f$: {1, 2, 2}.
//!
//! \f$n\f$ IS NEVER SYMMETRISED (user, 2026-09-21): the functional is evaluated on the density's OWN
//! occupations; symmetry only NAMES their eigenvectors -- each takes the slot whose projectors carry most
//! of it, and the labelling reports its \c purity (min site weight) and per-slot \c parentage (min grey
//! weight) so an impure n is visible, never hidden.  Inside a DEGENERATE cluster the eigenbasis is
//! LAPACK's arbitrary choice, so the cluster is rotated to diagonalise the projectors first (the seed
//! n = 0 is one big cluster; an exact symmetric n has them by construction) -- the spectral decomposition
//! of n is unchanged, the names become well-defined.
class ManifoldSymmetry
{
public:
    //! ONE irrep of the manifold's representation: its characters over the ops and its dimension.  Two
    //! clusters with the same characters are the same irrep.
    struct IrrepSig { rvec_t chi; size_t dim=0; };
    //! ONE U SLOT: (site irrep, grey parent) with \f$\dim=\mathrm{Tr}(P^{site}_kP^{grey}_p)\f$ -- more than
    //! the irrep's dimension when the irrep occurs several times inside one parent.
    struct Slot { size_t irrep; size_t parent; size_t dim; };
    //! What one eigen-decomposition was told about itself.
    struct Labelling
    {
        std::vector<size_t> slot;        //!< per eigenvalue: its slot index
        double              purity=1.0;  //!< min over eigenvectors of the chosen site irrep's weight (1 = symmetric n)
        rvec_t              parentage;   //!< per slot: min over its eigenvectors of the grey parent's weight (1 if unused)
    };

    //! \a D the site group on the manifold, \a Dgrey the grey stabiliser on it (the same list when the run
    //! has no magnetic decoration).  Both lists must contain the identity and be closed under products.
    ManifoldSymmetry(std::vector<rmat_t> D, std::vector<rmat_t> Dgrey);
    //! The manifold representation of the Cartesian ops \a ops on the shells \a shells: block-diagonal, one
    //! block per shell in \a shells order, each \f$(N_a/N_b)\,\mathrm{Rep}(b,a)\f$ -- the shell's angular
    //! rep carried from its RAW components to its NORMALISED ones by \c AoShell::norm, exactly as
    //! \c BuildOperationRep does (the occupation matrix lives in the normalised functions; the raw real
    //! harmonics' norms differ across m, so the raw rep is not orthogonal).  An empty op list is
    //! \f$C_1\f$ (the identity only).
    static std::vector<rmat_t> Rep(const std::vector<Symmetry::Molecule::AoShell>& shells, const std::vector<rmat3d_t>& ops);

    //! Eigen-decompose \a n (\a lam ascending, \a v its eigenvectors in columns) and name each eigenvector.
    Labelling Label(const rsmat_t& n, rvec_t& lam, rmat_t& v) const;

    size_t Size()       const {return itsM;}              //!< \f$m\f$, the manifold's function count
    size_t NumOps()     const {return itsD.size();}
    size_t NumGreyOps() const {return itsDgrey.size();}
    bool   Graded()     const {return itsDgrey.size()!=itsD.size();}   //!< is there a parentage to report?
    const std::vector<IrrepSig>& Irreps() const [[clang::lifetimebound]] {return itsIrreps;}
    const std::vector<IrrepSig>& Grey()   const [[clang::lifetimebound]] {return itsGrey;}
    const std::vector<Slot>&     Slots()  const [[clang::lifetimebound]] {return itsSlots;}
    const rmat_t& SiteProjector(size_t k) const {return itsPsite[k];}
    const rmat_t& GreyProjector(size_t p) const {return itsPgrey[p];}
    //! The slot table as the term prints it: "[k] dim d (site irrep i) < grey irrep p dim dp  U=... eV".
    std::ostream& WriteSlots(std::ostream&, double U, const std::vector<double>& Uirrep) const;

private:
    size_t                itsM;
    std::vector<rmat_t>   itsD, itsDgrey;
    std::vector<IrrepSig> itsIrreps, itsGrey;
    std::vector<rmat_t>   itsPsite, itsPgrey;
    std::vector<Slot>     itsSlots;
};

//! \brief Dudarev in the occupation eigenbasis with ONE U PER SLOT (Macke et al. 2024 eq 6):
//! \f$E_U=\sum_i\tfrac{U_i}2\lambda_i(1-\lambda_i)\f$, \f$W=\sum_iU_i(\tfrac12-\lambda_i)v_iv_i^T\f$
//! rotated back to the manifold's own basis.  \f$U_i\f$ is \a Uirrep[slot[i]] when \a Uirrep is filled
//! (and \a slot names the eigenvector), else \a U -- the shell-averaged special case.  Returns \f$E_U\f$.
double DudarevInEigenbasis(const rvec_t& lam, const rmat_t& v, const std::vector<size_t>& slot,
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
    //! The site-shell (LOWDIN, \f$T=S^{1/2}[:,M]\f$) and ORTHO-ATOMIC (\f$T=BO^{-1/2}\f$) projectors need the derivative of a matrix
    //! square root: not implemented, so \c MissingGradient / \c MissingVirial NAME them (never a silent zero).
    //!@{
    virtual std::string MissingGradient(const tbs_t<dcmplx>* bs, const Structure* st) const override;
    virtual void        AddForces(rvec3vec_t& F, const cDM_CD* D, const Structure* st) const override;
    virtual rvec3vec_t  Pullback(const cobs_t* bs, const Spin& s, const chmat_t& D, const Structure* st) const override;
    virtual rvec3vec_t  Pullback(const robs_t* bs, const Spin& s, const hmat_t<double>& D, const Structure* st) const override;
    virtual std::string MissingVirial(const tbs_t<dcmplx>* bs, const Structure* st) const override;
    virtual void        AddVirial(rmat3d_t& V, const cDM_CD* D, const Structure* st) const override;
    virtual rmat3d_t    Virial(const cobs_t* bs, const Spin& s, const chmat_t& D, const Structure* st) const override;
    virtual rmat3d_t    Virial(const robs_t* bs, const Spin& s, const hmat_t<double>& D, const Structure* st) const override;
    //!@}
    //! \name THE RESPONSE (doc/LinearResponsePlan.md R2 / H4).  With the occupations FROZEN (Timrov eq 20:
    //! V_Hub held at its ground-state value) or every U zero -- the U_0 case -- the term's first-order Fock
    //! change is exactly ZERO, by its own state: the kernel needs no "exclude +U" flag.  The UNFROZEN kernel
    //! \f$\delta V=-U\,T\,\delta n\,T^\dagger\f$ (eigen form: plus the eigenvector rotation) is not built, and
    //! asking for it THROWS rather than returning a silently wrong zero.
    //!@{
    using cDynamic_HT::RefreshForDensity;
    using cDynamic_HT::GetMatrix;   // the per-block GetMatrix stays visible beside the transition overload (D-WARNINGS)
    virtual void   RefreshForDensity(const cbs_t* wholeBasis, const cChargeDensity* D0,
                                     const TransitionDensity<dcmplx>& delta) const override;
    virtual mat_t<dcmplx> GetMatrix(const cobs_t* bra, const cobs_t* ket, const Spin& s,
                             const TransitionDensity<dcmplx>& delta) const override;
    //!@}
    //! What a manifold is on a block: its column indices (from the AoShellSource face; throws on a Cartesian
    //! d) and the shells that carry its angular rep (ALL the selected shells: a LOWDIN manifold is every l-shell).
    struct Selection
    {
        std::vector<std::vector<size_t>>                      cols;
        std::vector<std::vector<Symmetry::Molecule::AoShell>> shells;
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

    //! \a st names the sites the manifolds index; \a g the imposed spin subgroup (which channels exist).
    Hubbard_U(const std::shared_ptr<const Structure>& st, std::vector<HubbardManifold> manifolds, SpinGroup g);
    ~Hubbard_U();

    //! \copydoc HT_BlockOwner::BuildBlocks  (two caches: the Bloch one and the real TRIM one) -- AND the
    //! geometry phase of this term: every block's pair is built here, so \c NumCoefficients is known before
    //! the first density asks for its occupations (the composite sizes its sum by it BEFORE any block runs).
    virtual void BuildBlocks(const cbs_t* bs, const cChargeDensity* cd) const override;
    //! The spins the Fock loop asks for: the imposed subgroup's (V1.41 stage 3).
    virtual std::vector<Spin> BlockSpins() const override {return SpinIrreps(itsGroup);}
    //! THE EAGER PHASE: the occupations are k-independent, so they are taken here, once per density.
    virtual void          RefreshForDensity(const cChargeDensity* cd) const override;
    virtual void          GetEnergy(EnergyBreakdown&, const cDM_CD*) const override;
    virtual std::ostream& Write(std::ostream&) const override;
    virtual bool          IsVirialValid() const override {return false;}   //!< an occupation functional is not Coulombic

    //! The current occupation eigenvalues of manifold \a M, channel \a s (empty before the first refresh).
    const rvec_t& Occupations(size_t M, const Spin& s) const;
    double HubbardEnergy() const {return itsEU;}   //!< \f$E_U\f$ of the last refresh
    //! \name Orbital resolution (increment 2): the U slots and what each level holds
    //!@{
    //! The manifold's U slots: one per (site irrep, grey parent) intersection, in \c Uirrep order; empty
    //! before \c BuildBlocks (or under CP2K's population form, which has no eigenvectors to name).
    const std::vector<ManifoldSymmetry::Slot>& Slots(size_t M) const;
    //! \f$\sum\lambda\f$ per slot of manifold \a M in channel \a s (the occupation of each level).
    const rvec_t& OccupationByLabel(size_t M, const Spin& s) const;
    //! How well the last density's eigenvectors sat in the slots (1 = a site-symmetric \f$n\f$).
    const ManifoldSymmetry::Labelling& LastLabelling(size_t M, const Spin& s) const;
    //!@}

    //! \name BasisSet::PairProjector<dcmplx> -- the forward vendor (what tChargeDensity::Project asks)
    //!@{
    virtual const qcMesh::MatrixForward<double>& Forward(const BasisSet::Orbital_DFT_IBS<double,dcmplx>&) const override;
    virtual const qcMesh::MatrixForward<dcmplx>& Forward(const BasisSet::Orbital_DFT_IBS<dcmplx,dcmplx>&) const override;
    //! A density with no D carries no occupations: zero on every manifold (the term never asks one; see DensityOccupations).
    virtual Projections ProjectField(const ScalarFunction<double>&) const override {return Projections(rvec_t(NumCoefficients(),0.0));}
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
    //! Bring the occupations up to \a cd (a no-op when frozen or already at this serial).
    void EnsureOccupations(const cChargeDensity* cd) const;
    void BuildGeometry(const cbs_t* bs) const;   //!< the Lowdin pairs and manifold symmetry of \a bs's blocks (geometry-fixed)
    //! Per channel: eigen-decompose \a n (flattened, all manifolds), fill the channel's occupations, slot
    //! sums, labelling and \f$W\f$, return its \f$E_U\f$.
    struct Channel;
    double Analyse(Spin s, Channel& ch) const;   //!< \a s picks the spin-resolved part of alpha

    //! \name THE PSEUDO-ATOMIC ROUTE (doc/HubbardProjectorPlan.md D4/D6): the manifolds' functions are an
    //! atom-centred set, not basis functions.  The pair comes from the block's overlaps with the set; the site
    //! group acts on the set's own real harmonics (one synthetic shell per manifold).
    //!@{
    bool PseudoAtomic() const {return bool(itsSet);}
    template <class U> LowdinProjector<U> AtomicProjector(const BasisSet::Orbital_DFT_IBS<U,dcmplx>&) const;
    std::vector<Symmetry::Molecule::AoShell> SetShells(size_t M) const;
    //!@}
    //! \name The derivative's pieces (Imp/Hubbard_Forces.C)
    //!@{
    std::string MissingDerivative(const tbs_t<dcmplx>* bs, const char* what) const;   //!< the force's and the virial's shared reason
    template <class U> mat_t<U> DerivativeWeight(const tobs_t<U>* bs, const Spin& s, const hmat_t<U>& D) const;   //!< \f$G=2DBW\f$
    std::vector<size_t> CentreAtoms() const;   //!< per manifold, the atom its projector rides (the manifold's site)
    //!@}
    //! Build \c itsSym[M] from the manifold's shells and its \c siteOps / \c greyOps (once, in BuildBlocks),
    //! and say the slot table once (pin 17).
    void BuildSymmetry(size_t M, const std::vector<Symmetry::Molecule::AoShell>& shells) const;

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
    std::map<Spin,rvec_t> DensityOccupations(const cChargeDensity* cd) const;
    bool                             itsFrozen = false;

    struct Channel
    {
        rvec_t              n;     //!< the flattened occupation blocks (the forward's output, k-summed)
        rvec_t              W;     //!< the flattened potential blocks (the adjoint's input)
        std::vector<rvec_t> occ;   //!< per manifold: the eigenvalues \f$\lambda_i\f$
        std::vector<rvec_t> byLabel;   //!< per manifold: \f$\sum\lambda\f$ per slot (the printed resolution)
        std::vector<ManifoldSymmetry::Labelling> lab;   //!< per manifold: the last labelling's diagnostics
    };
    mutable std::vector<std::shared_ptr<const ManifoldSymmetry>> itsSym;   //!< per manifold, built in BuildBlocks (null = C_1 or the population form)
    mutable std::vector<std::vector<std::string>> itsComponents;          //!< per manifold: its functions' names (BuildSymmetry)
    mutable std::map<Spin,Channel> itsChannels;   //!< one per spin irrep of the subgroup
    mutable size_t itsOccVersion = size_t(-1);
    mutable DensityID itsRefreshedID=DensityID(static_cast<const cChargeDensity*>(nullptr));   //!< the density the last refresh saw: the block path's check (V1.41 stage 2)
    mutable double itsEU = 0.0;
    mutable InstanceSlotMap<LowdinProjector<dcmplx>> itsProj;    //!< per Bloch block, by the block's instance (not its symmetry: lane H 2026-11-15)
    mutable InstanceSlotMap<LowdinProjector<double>> itsProjR;   //!< per real TRIM block
    mutable std::vector<size_t> itsManifoldSizes;               //!< per manifold, its projector's size: fixed by the first block seen, as itsNCoeff
    qchem::LazyLock itsProjLock;                         //!< the two lazies above: the seed iteration's Fock blocks fill them concurrently
};

} // namespace
