// File: Fitting/CoulombOperator.C  The DENSITY fits a Hartree term holds: the first-order face and the Dunlap face, and their factories.
//! \file Fitting/CoulombOperator.C
//! \brief The DENSITY fits a Hartree term holds: the first-order face and the Dunlap face, and their factories.
//! \ingroup qcFitting
//
// (The module keeps its 2026-11-06 name; its operators moved to qcMesh in V-ONE-OF-N 3b-ii, and since 3c it is the home of the
// density-fit faces the qchem.Fitting.FunctionFitter hub used to carry.)  A fit basis says what a function is and answers its own
// Coulomb integrals (ruling (f)); a fitter projects, solves in its own metric, and keeps its coefficients private (ruling (b)).
// The concrete classes stay Internal: a caller holds these faces and the Make functions below, where the concrete pairing lives.
//
// MEASURED (lane S prototype, TeF₆ at a fixed density, doc/Records/ on the row): at a mesh's own rung the J error of any
// route that forms v at points is floored by the final contraction, 4.7e-4 per element at 80/29.  Analytic (ij|a) has no
// such floor.  The direct sum sits well above it (about 1e-2, flat in the radial count).
export module qchem.Fitting.CoulombOperator;
import std.compat;
export import qchem.BasisSet.PairProjector;    // what both density-fit faces are (the density projects itself onto them)
export import qchem.BasisSet;                  // BasisSet_DFT (the orbital set a fit is built with), the fit-basis faces, the orbital block
export import qchem.Mesh;                     // qcMesh::Mesh (the points a direct sum runs over)
export import qchem.Mesh.SiteMultipoles;      // what a radial solve runs over
export import qchem.Mesh.CoulombOperator;     // the point set's Coulomb integrals (moved to qcMesh, V-ONE-OF-N 3b-ii)
export import qchem.BasisSet.Fit_Types;       // FitQuadrature: the δ basis's own point set, folded or not
export import qchem.BasisSet.IrrepFold;       // FoldPlan: MakeDeltaDensityFitter's which-blocks-fold argument (D-IRREPFOLD-SALC)

export namespace qchem::Fitting
{

//! \brief THE FIRST-ORDER FITTED HARTREE FACE, GENERIC OVER THE FIT BASIS (V-ONE-OF-N 3b; user rulings 2026-11-08 (b), (f),
//! (g), doc/Records/VOneOfN_D2Design.md §1a): what \c Vee_Fit holds, whichever fit basis -- Gaussian, \f$\delta\f$ mesh,
//! plane wave -- the fitter is over.
//!   - The density's projections onto the fit basis arrive through \c DoFit, from \c ρ::Project(*this): the fitter
//!     IS the projector.  It keeps its coefficients PRIVATE, in its own type, and does its own solve (identity on an
//!     orthogonal basis).
//!   - \c Repulsion is the PHYSICS round: the private coefficients contracted with the fit basis's COULOMB 3-centre integrals,
//!     \f$\sum_f c_f\langle ab|1/r|f\rangle\f$.  So the term applies the repulsion by asking for it, and the basis answers in its own
//!     realization (a \f$\delta\f$ mesh through its Coulomb operator; a plane wave as \f$k(G)\langle ab|G\rangle\f$).  No basis-kind
//!     branch anywhere above.
//!   - \c HartreeEnergy is the fit's own energy, from its own coefficients (X-a-2 retired the density's Tr(DV) argument).
//! One specialization per fit lineage, as \c PairProjector: the periodic one serves both block scalars.
//! \brief A density fit of a first-order density change δρ (lane A 2026-12-19): what a molecular fitted Hartree's linear response holds
//! for one δ (\c Vee_FitDunlap, \c Vee_Fit<double>).  Immutable once built, so any number of block queries may read it concurrently.
class DensityResponseFit
{
public:
    virtual ~DensityResponseFit() = default;
    //! \f$\delta J_{ab}\f$ on one orbital block, the fitted Coulomb potential of δρ -- the response sibling of the fit face's \c Repulsion.
    virtual hmat_t<double> Repulsion(const BasisSet::Orbital_1E_IBS<double>&) const=0;
};

template <class T> class FirstOrderDensityFit;
template <> class FirstOrderDensityFit<double> : public virtual BasisSet::PairProjector<double>
{
public:
    virtual ~FirstOrderDensityFit() = default;
    virtual void DoFit(const Projections& rho)=0;                                          //!< \f$\langle f|\rho\rangle\f$ from \c Project(*this)
    virtual hmat_t<double> Repulsion(const BasisSet::Orbital_1E_IBS<double>&) const=0; //!< \f$\sum_f c_f\langle ab|1/r|f\rangle\f$
    virtual double HartreeEnergy() const=0;                                                //!< the first-order \f$E_H\f$ of the last fit
    virtual double Integral() const=0;                                                     //!< the fit's charge \f$\int\tilde\rho\f$
    //! \brief The estimated energy (Ha) the operator's cut in \f$l\f$ leaves out of the last \c DoFit's \f$E_H\f$, built there; nullopt for a
    //! fit with no such cut (a Gaussian fit).  CLIENT: Vee_Fit's energy, for the trace's error/epsilon column.
    virtual std::optional<double> LTail() const {return std::nullopt;}
    //! \brief A BOUND ON THE COULOMB FIELD this fit represents, for the quotient range audit (v2 §3; the user's 2026-11-27 framing ruling:
    //! the bound belongs to the face whose operator it bounds, and \c Repulsion is Coulomb, so the kernel is this face's own):
    //! \f[ \sup_{\mathbf r}|v(\mathbf r)|,\qquad v(\mathbf r)=\int\frac{\rho_{\rm fit}(\mathbf r')}{|\mathbf r-\mathbf r'|}d\mathbf r', \f]
    //! the field whose matrix \c Repulsion returns, at the last \c DoFit (built there: the block query stays a pure read).  EMPTY where the
    //! realization cannot bound it (a delta fit's point weights).
    virtual std::optional<double> RepulsionBound() const {return std::nullopt;}
    //! \brief THE RESPONSE FIT (lane A 2026-12-19): δρ's fit from its projections \a dp on my axis (\c PairProjectableTransition::Project),
    //! by the same linear map \c DoFit applies (a first-order fit is linear in D), so \c Repulsion of it is the exact derivative of my Fock.
    //! Touches none of my ground-state state.  \c Can is false exactly when \c FitResponse refuses.  CLIENT: Vee_Fit<double>'s response.
    //! Default: a named refusal (a fit with no response yet).
    //!@{
    virtual bool CanFitResponse() const {return false;}
    virtual std::unique_ptr<const DensityResponseFit> FitResponse(const Projections&) const
    {throw std::logic_error("this first-order density fit gives no response fit (FirstOrderDensityFit<double>::FitResponse)");}
    //!@}
    //! \name THE DERIVATIVE of \c Repulsion beside it, at the FIXED fit (GeometryOptimizationPlan §13.2, lane B 2026-11-09; the user's
    //! 2026-11-08 pre-approval): \f$F_A=\partial_{R_A}\mathrm{Re}\,\mathrm{Tr}(D\,\mathrm{Repulsion}(orb))\f$, the block's centres moving.
    //! On an orthonormal fit basis whose functions do not move that is the first-order Hartree term's whole fixed-D force: \f$E_H\f$ is
    //! quadratic in D through the projection, and its R-derivative at fixed D is this, once.  \c Can is false exactly when \c Make refuses.
    //! CLIENT: Vee_Fit's force.
    //!@{
    virtual bool CanPullbackRepulsion(const BasisSet::Orbital_1E_IBS<double>&) const=0;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeRepulsionPullback(const BasisSet::Orbital_1E_IBS<double>&, const hmat_t<double>& D,
                                                                     const Structure* st) const=0;
    //! \brief THE WHOLE DENSITY's orbital side (the irrep fold, D-IRREPFOLD-SALC, lane B 2026-12-05; the `<dcmplx>` face's k-fold twin): the SUM
    //! of \c MakeRepulsionPullback over \a blocks, each with its D in \a Ds (the same order), asked once.  A fit whose blocks share one raw
    //! walk (the δ fitter over a SALC basis, through the fold plan its factory hands it) overrides it to walk once.  DEFAULT: block by
    //! block, the first refusal the answer.  CLIENT: Vee_Fit's PullbackBlocks.
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeRepulsionPullbackBlocks(const std::vector<const BasisSet::Orbital_1E_IBS<double>*>& blocks,
                                                                           const std::vector<const hmat_t<double>*>& Ds, const Structure* st) const;
    //!@}
    //! \name THE FIT SIDE of the fixed-D force, the derivative of \c HartreeEnergy beside it (lane S 2026-11-23; the user's 2026-11-08
    //! pre-approval of derivative faces): what \f$\partial E_H/\partial R_A|_D\f$ holds BESIDES the blocks' \c MakeRepulsionPullback, from the
    //! fit's OWN geometry -- a quadrature whose weights and operator move with the atoms (the δ mesh).  Taken once per term, at the last fit.
    //! So the term's whole fixed-D gradient is this plus \f$\sum_{blocks}\f$\c MakeRepulsionPullback.  A fit whose functions and metric do not
    //! move says so with an explicit zero; the default is a named refusal, never a silent zero.  \c Can is false exactly when \c Make refuses.
    //! CLIENT: Vee_Fit's force.
    //!@{
    virtual bool CanPullbackHartree() const {return false;}
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeHartreePullback(const Structure*) const
    {return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Fail({"this density fit gives no fit-side Hartree pullback"});}
    //!@}
};
template <> class FirstOrderDensityFit<dcmplx> : public virtual BasisSet::PairProjector<dcmplx>
{
public:
    virtual ~FirstOrderDensityFit() = default;
    virtual void DoFit(const Projections& rho)=0;
    virtual hmat_t<double> Repulsion(const BasisSet::Orbital_1E_IBS<double>&) const=0;   //!< a real TRIM block
    virtual hmat_t<dcmplx> Repulsion(const BasisSet::Orbital_1E_IBS<dcmplx>&) const=0;   //!< a Bloch block
    virtual double HartreeEnergy() const=0;
    virtual double Integral() const=0;
    //! \brief The estimated Hartree energy (Ha) beyond the fit's last \f$G\f$ at the last \c DoFit, built there; nullopt when the fit cannot
    //! say.  An extrapolation of the outer layers' decay, so it means nothing for a ball that holds every orbital pair (a plane-wave
    //! orbital basis): the caller knows which it has.  CLIENT: Vee_Fit's energy, for the trace's error/epsilon column.
    virtual std::optional<double> BallTail() const {return std::nullopt;}
    //! \brief A BOUND ON THE COULOMB FIELD this fit represents, for the quotient range audit (v2 §3; the user's 2026-11-27 framing ruling:
    //! the bound belongs to the face whose operator it bounds, and \c Repulsion is Coulomb, so the kernel is this face's own):
    //! \f[ \sup_{\mathbf r}|v(\mathbf r)|,\qquad v(\mathbf r)=\int\frac{\rho_{\rm fit}(\mathbf r')}{|\mathbf r-\mathbf r'|}d\mathbf r', \f]
    //! the field whose matrix \c Repulsion returns, at the last \c DoFit (built there: the block query stays a pure read).  EMPTY where the
    //! realization cannot bound it (a delta fit's point weights).
    virtual std::optional<double> RepulsionBound() const {return std::nullopt;}
    //! \name The derivative of \c Repulsion beside it, as on \c FirstOrderDensityFit<double>: a real TRIM block and a Bloch block.
    //!@{
    virtual bool CanPullbackRepulsion(const BasisSet::Orbital_1E_IBS<double>&) const=0;
    virtual bool CanPullbackRepulsion(const BasisSet::Orbital_1E_IBS<dcmplx>&) const=0;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeRepulsionPullback(const BasisSet::Orbital_1E_IBS<double>&, const hmat_t<double>& D,
                                                                     const Structure* st) const=0;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeRepulsionPullback(const BasisSet::Orbital_1E_IBS<dcmplx>&, const hmat_t<dcmplx>& D,
                                                                     const Structure* st) const=0;
    //!@}
    //! \name The fit side of the fixed-D force, as on \c FirstOrderDensityFit<double>.
    //!@{
    virtual bool CanPullbackHartree() const {return false;}
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeHartreePullback(const Structure*) const
    {return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Fail({"this density fit gives no fit-side Hartree pullback"});}
    //!@}
    //! \name THE STRAIN DERIVATIVES beside them (doc/Records/CellHalf_Design.md §5; user ruling §6.2, 2026-11-10).  The first-order
    //! \f$E_H\f$'s fixed-D virial splits in two (\c BasisSet::PairProjection::applyAdjointVirial):
    //!   - the FIT side, \c MakeHartreeVirial: \f$\partial E_H/\partial\varepsilon\f$ with the pair counts \f$N_G=\Omega\tilde\rho(G)\f$ held --
    //!     a function of my coefficients, the kernel and \f$\Omega\f$ alone;
    //!   - the ORBITAL side, \c MakeRepulsionVirial, per block: \f$\partial\,\mathrm{Re\,Tr}(D\,\mathrm{Repulsion}(orb))/\partial\varepsilon\f$ with
    //!     my fit held and only the block's pair counts moving (a plane-wave block: an exact zero).
    //! Their sum is the term's whole fixed-D virial.  Each \c Can is false exactly when its \c Make refuses.  CLIENT: Vee_Fit's virial.
    //! Default: a named refusal (a fit with no strain derivative yet).
    //!@{
    virtual bool CanHartreeVirial() const {return false;}
    virtual Outcome<rmat3_t,AutoDiff::NoGradient> MakeHartreeVirial() const
    {return Outcome<rmat3_t,AutoDiff::NoGradient>::Fail({"this density fit gives no Hartree virial"});}
    virtual bool CanVirialRepulsion(const BasisSet::Orbital_1E_IBS<double>&) const {return false;}
    virtual bool CanVirialRepulsion(const BasisSet::Orbital_1E_IBS<dcmplx>&) const {return false;}
    virtual Outcome<rmat3_t,AutoDiff::NoGradient> MakeRepulsionVirial(const BasisSet::Orbital_1E_IBS<double>&, const hmat_t<double>&,
                                                                 const Structure*) const
    {return Outcome<rmat3_t,AutoDiff::NoGradient>::Fail({"this density fit gives no repulsion virial"});}
    virtual Outcome<rmat3_t,AutoDiff::NoGradient> MakeRepulsionVirial(const BasisSet::Orbital_1E_IBS<dcmplx>&, const hmat_t<dcmplx>&,
                                                                 const Structure*) const
    {return Outcome<rmat3_t,AutoDiff::NoGradient>::Fail({"this density fit gives no repulsion virial"});}
    //!@}
    //! \name THE WHOLE DENSITY's orbital-side derivatives (user ruling 2026-11-22 "yes", the k-fold): the SUM of \c MakeRepulsionPullback /
    //! \c MakeRepulsionVirial over \a blocks (each with its D in \a Ds, the same order), asked once.  A fit whose blocks share one jet walk
    //! (GPW: one lattice basis at several k) overrides them to walk once.  DEFAULT: block by block, the first refusal the answer.
    //! CLIENT: Vee_Fit's PullbackBlocks / VirialBlocks.
    //!@{
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeRepulsionPullbackBlocks(const std::vector<BasisSet::FoldBlockRef>& blocks,
                                                                           const std::vector<BasisSet::FoldBlockD>& Ds, const Structure* st) const;
    virtual Outcome<rmat3_t,AutoDiff::NoGradient>   MakeRepulsionVirialBlocks  (const std::vector<BasisSet::FoldBlockRef>& blocks,
                                                                           const std::vector<BasisSet::FoldBlockD>& Ds, const Structure* st) const;
    //!@}
};

//! \brief THE DUNLAP FITTED HARTREE FACE, GENERIC OVER THE FIT BASIS (V-ONE-OF-N 3b, user ruling 2026-11-08 (g)): what
//! \c Vee_FitDunlap holds.  The second-order formula \f$2E_{fit}-E_{fitfit}\f$ is the TERM's; the fitter supplies its pieces.
//!   - \c DoFit takes the density's projections on the fitter's own axis (from \c ρ::Project(*this)) and the charge the
//!     fit must carry, \a charge: Dunlap's fit is charge-CONSTRAINED, and the charge is the density's, not the projections'.
//!   - \c Repulsion is the physics round, as on \c FirstOrderDensityFit; \c SelfRepulsion is
//!     \f$\tfrac12\langle\tilde\rho|1/r_{12}|\tilde\rho\rangle\f$, the fit basis's Coulomb metric.
//! Realized today on a Gaussian fit basis only (\c ConstrainedFF).  A plane-wave one is ACCEPTED by the ruling (its metric is
//! diagonal, so it reduces to \c Vee_Fit) and not built; a \f$\delta\f$ basis has no Coulomb metric to offer (OpenWork row).
template <class T> class DunlapDensityFit;
template <> class DunlapDensityFit<double> : public virtual BasisSet::PairProjector<double>
{
public:
    virtual ~DunlapDensityFit() = default;
    virtual void DoFit(const Projections& rho, double charge)=0;                           //!< fit, constrained to \a charge
    virtual hmat_t<double> Repulsion(const BasisSet::Orbital_1E_IBS<double>&) const=0; //!< \f$\sum_f c_f\langle ab|1/r|f\rangle\f$
    virtual double SelfRepulsion() const=0;                                                //!< \f$\tfrac12\langle\tilde\rho|1/r_{12}|\tilde\rho\rangle\f$
    virtual double Integral() const=0;                                                     //!< the fit's charge
    //! \brief THE RESPONSE FIT (lane A 2026-12-19): δρ's fit from its projections \a dp on my axis (\c PairProjectableTransition::Project),
    //! by the SAME linear map \c DoFit applies, with the charge HELD: \f$\Delta N=0\f$ when the constraint is on (the electron count is fixed,
    //! so a first-order change carries none).  The fit of a fixed-N density is affine in D, so this is its exact derivative.  Touches none of
    //! my ground-state coefficients.
    virtual std::unique_ptr<const DensityResponseFit> FitResponse(const Projections& dp) const=0;
    //! \name The geometry derivatives AT FIXED FIT COEFFICIENTS (GeometryOptimizationPlan §13.2, lane B; the user's 2026-11-08
    //! pre-approval of derivative faces beside a face's methods).  What the Dunlap force needs, since the constrained fit is
    //! variational and N is fixed.  CLIENT: Vee_FitDunlap's force.  Each \c Can is false exactly when its \c Make would refuse.
    //!@{
    //! \f$F_A=\sum_{ij}D_{ij}\,\partial\,\mathrm{Repulsion}(orb)_{ij}/\partial R_A\f$, the block's and the fit's centres moving.
    virtual bool CanPullbackRepulsion(const BasisSet::Orbital_1E_IBS<double>&) const=0;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeRepulsionPullback(const BasisSet::Orbital_1E_IBS<double>&, const hmat_t<double>& D,
                                                                     const Structure* st) const=0;
    //! \f$\partial\,\mathrm{SelfRepulsion}()/\partial R_A\f$, the fit's centres moving -- scaled as the value is (the ½ included).
    virtual bool CanPullbackSelfRepulsion() const=0;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeSelfRepulsionPullback(const Structure* st) const=0;
    //!@}
};

//! \brief THE CONSTRAINT AXIS of a Gaussian density fit (V-FIT-AXES, user 2026-11-25: "{constrained, unconstrained} and {overlap,coulomb/dunlap}
//! should be orthogonal axes in code"; design note lane-s-V-FIT-AXES-design.md).  \c Charge: \f$\sum_kc_k\int f_k=N\f$ exactly, by one
//! Lagrange step (Dunlap); \c None: the plain least-squares fit in the metric.  In the COULOMB metric neither changes the Fock
//! (\f$\sum_kc_k(ij|f_k)\f$, the fit is stationary either way), and with \c None the robust energy equals the plain \f$\tfrac12(\rho|\tilde\rho)\f$.
enum class DensityFitConstraint {Charge, None};

//! \brief The Dunlap fit on a Gaussian (non-orthogonal, Coulomb-metric) fit basis \a fbs, charge-constrained or not (\a constraint).
//! \a orbitals is the orbital basis set whose blocks the fit will serve: its 3-centre tables are taken here, once.
//! THROWS when \a fbs has no Coulomb metric.  (The METRIC axis, overlap, is V-FIT-AXES step 2: not built.)
std::unique_ptr<DunlapDensityFit<double>> MakeDunlapDensityFitter(const BasisSet::BasisSet_DFT<double>& orbitals, std::shared_ptr<const BasisSet::rFIT_CD_ABS> fbs,
                                                                  DensityFitConstraint constraint=DensityFitConstraint::Charge);

//! \brief A density fit on \a deltaBasis (an orthogonal, \f$\delta\f$-like fit basis that answers its own Coulomb integrals,
//! \c BasisSet::PointCoulombIntegrals: a \c CoulombDeltaFit_IBS).  THROWS when the basis is not orthogonal or
//! carries no Coulomb integrals.
//! \a quad is the δ basis's own quadrature: the fixed-D force reads its points' owners and its weight response.  On the
//! REPRESENTATIVES of a folded mesh (\c FitQuadrature::IsRepresentatives) the force reads the PARENT's: its weight response and its
//! related atoms, which turn the representatives' contributions into the full mesh's gradient (the A1 projection).
//! \a folds: which of the run's orbital blocks fold together (the SALC blocks of one raw basis, D-IRREPFOLD-SALC), from the term factory
//! that knows its blocks: their force's orbital leg walks the raw basis once.  Empty = every block alone.
std::unique_ptr<FirstOrderDensityFit<double>>
MakeDeltaDensityFitter(const BasisSet::BasisSet_DFT<double>& orbitals, std::shared_ptr<const BasisSet::rFIT_SF_ABS> deltaBasis, const BasisSet::FitQuadrature& quad, BasisSet::FoldPlan folds={});

//! \brief The δ-PROJECTION density fit on \a deltaBasis (lane S 2026-11-25): the same δ fit and overlap projection, with the Coulomb side the
//! orbital blocks' analytic point-charge integrals \f$(ij|\delta_g)\f$ at \a mesh's points (\c BasisSet::PointCoulomb) instead of an
//! operator, \f$E_H=\tfrac12(\rho|\tilde\rho)\f$ (the derivation at \c DeltaProjectionDensityFitter).  \a deltaBasis needs no Coulomb
//! operator (a bare δ basis will do); \a mesh is its own point set.  THROWS when the basis is not orthogonal or the mesh is not its points.
std::unique_ptr<FirstOrderDensityFit<double>>
MakeDeltaProjectionDensityFitter(const BasisSet::BasisSet_DFT<double>& orbitals, std::shared_ptr<const BasisSet::rFIT_SF_ABS> deltaBasis, std::shared_ptr<const qcMesh::Mesh> mesh);

//! \brief A density fit on a PLANE-WAVE fit basis \a pw (orthonormal {G}): the fit is \f$\tilde\rho(G)\f$ itself, held privately;
//! the physics is the basis's Coulomb integrals.  THROWS when \a pw is not orthonormal or lacks the G-space faces.
std::unique_ptr<FirstOrderDensityFit<dcmplx>> MakeGSpaceDensityFitter(const BasisSet::BasisSet_DFT<dcmplx>& orbitals, std::shared_ptr<const BasisSet::cFIT_CD_ABS> pw);

} //namespace
