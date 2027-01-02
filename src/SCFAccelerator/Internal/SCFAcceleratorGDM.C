// File: SCFAcceleratorGDM.C  Geometric Direct Minimization (Grassmann-manifold SCF).
//! \file SCFAccelerator/Internal/SCFAcceleratorGDM.C
//! \brief Geometric Direct Minimization (Grassmann-manifold SCF).
//! \ingroup qcSCFAccelerator
//
// First cut: preconditioned steepest descent on the Grassmann manifold, per irrep.
//   - gradient            g   = occupied-virtual block of the (pseudo-canonical) Fock matrix
//   - preconditioned step  d   = -g_ai / (eps_a - eps_i)   (diagonal orbital Hessian)
//   - geodesic step (t=1)  via the SVD of the tangent (Edelman-Arias-Smith geodesic)
// The preconditioner is the inverse diagonal Hessian, so the natural step length is t=1
// (a Newton step), which sidesteps a line search.  Conjugate-gradient + parallel
// transport can be layered on top of this later for faster convergence.
//
// TEMPLATED on T (double | dcmplx): the whole Grassmann machinery generalises to the COMPLEX
// Stiefel/Grassmann manifold by replacing every transpose with a conjugate-transpose and every
// tangent-space inner product <A,B> with its real part Re Tr(A^H B).  For T=double conj is a
// no-op, so tSCFAcceleratorGDM<double> is bit-identical to the original real code.  The complex
// instantiation is what lets a plane-wave / GPW SCF at a genuinely complex k polish past a DIIS
// limit cycle (and converge a degenerate open shell), which DIIS alone cannot.
//
// Ref: Van Voorhis & Head-Gordon, Mol. Phys. 100, 1713 (2002);
//      Edelman, Arias & Smith, SIAM J. Matrix Anal. Appl. 20, 303 (1998).
export module qchem.SCFAccelerator.Internal.SCFAcceleratorGDM;
import std.compat;
export import qchem.SCFAccelerator;
export import qchem.SCFAccelerator.Internal.GDMDirection;

export namespace qchem::SCFAccelerators
{

// (GDMParams moved to the public qchem.SCFAccelerator 2026-08-09 -- documented there.)


//! \brief The SCALAR AGGREGATION face one per-irrep GDM block shows its manager (doc/RealComplexPlan.md
//! §6): the manager only ever folds scalar answers (error norms, readiness, engageability, step
//! rejection) over its blocks, so it needs no view of the block scalar T -- one non-template manager
//! serves real and complex blocks alike.
class GDM_Block
{
public:
    virtual ~GDM_Block() {};
    virtual double GetError()   const=0;   //!< this block's ||[F',D']||
    virtual OccupiedNorm GetOccupiedShare() const=0;   //!< its share of [F,D]_occ (BlockShare)
    virtual bool   Ready()      const=0;   //!< geodesic step ready THIS iteration (seeded, gated, not forced-diag)
    virtual bool   Engageable() const=0;   //!< STANDING precondition (idempotent + leading-block D')
    virtual bool   Active()     const=0;   //!< contributing to the current step (the Nactive display)
    virtual bool   SawADensity() const=0;  //!< the last UseFD read [F',D'] against a density (orbitals held or D' != 0), not the zero placeholder
    virtual bool   RejectStep()      =0;   //!< bail-out (same final overrider as tSCFIrrepAccelerator's)
    //! The tangent face (GDMDirection): what the manager's spaces ask of one block, AFTER its ComputeStep built the gradient.
    //! Every BlockTangent is ambient (n x nocc) at the block's current point; a passive block's is empty.
    virtual bool         Continues() const=0;                              //!< committed its last direction, history unbroken
    virtual BlockTangent Gradient() const=0;
    virtual BlockTangent PreconditionedGradient() const=0;
    virtual BlockTangent Precondition(const BlockTangent&) const=0;
    virtual double       ModelCurvature(const BlockTangent&) const=0;
    virtual BlockTangent Transport(const BlockTangent&) const=0;
    virtual BlockTangent LastStep() const=0;
    virtual void         SetDirection(const BlockTangent&)=0;
    virtual BlockTangent OccupiedFrame() const=0;   //!< the pseudo-canonical occupied orbitals at this point (empty when passive)
    //! A tangent stored against occupied frame \a frame, carried to this point (\c CarryToFrame); empty when passive or \a x is.
    virtual BlockTangent CarryFrom(const BlockTangent& x, const BlockTangent& frame) const=0;
    //! The block's identity, as a saved history records it (\c GDMHistory::Block): its irrep's label, its function count, the
    //! occupied orbitals it last read off D'.
    virtual GDMHistory::Block Identity() const=0;
    //! RejectStep's per-block half: break the history and shrink the trust radius; false = EXHAUSTED (a diagonalize is armed).
    virtual bool         ShrinkTrust()=0;
    //! The block's next step is a diagonalisation of F', whatever it holds: no direction, no history (SCFAcceleratorGDM::SeedRow).
    virtual void         ArmDiagonalise()=0;
    //! \brief The FIRST-ORDER change in the energy of the trial at line-search fraction \a t: this block's dE/dt at t = 0 times the
    //! fraction of its direction it actually moves at \a t (the trust cap applied).  0 for a passive block.
    //!
    //! THE FACTOR IS EXACT, NOT CALIBRATED (the derivation).  The block holds D' = g Y Y^H in the orthonormal frame: Y the
    //! occupied pseudo-canonical orbitals, g the level capacity read off D' (\c itsCap: 2 for an unpolarized doublet, 1 per spin
    //! channel, times a block's own degeneracy where its occupations carry one -- a wedge k's star).  The trial moves Y along the
    //! geodesic Y(s) = Y V cos(Σ s) V^H + U sin(Σ s) V^H, H = U Σ V^H the direction (t = 1), so Y(s) = Y + s H + O(s²) with s the
    //! fraction actually taken: s = t, or t·Trust/(t·max Σ) = Trust/max Σ once the cap applies (\c OrbitalsAt).  Then
    //!   dD'/ds = g (H Y^H + Y H^H),   dE/ds = Tr(F_D dD'/ds) = 2 g Re Tr(Y^H F_D H),
    //! where F_D = dE/dD' is this block's derivative of the run's energy.  The run's density is Σ_k w_k D'_k (\c TOrbitals::
    //! MakeChargeDensity weights a Bloch block by its \c Symmetry::GetWeight, 1/N_mesh; 1 for a molecule or an atom), so F_D = w F'
    //! with F' the block's Fock (\c UseFD).  H = C_vir h with C_vir the pseudo-canonical virtuals (C_vir^H C_vir = 1, C_vir^H Y = 0),
    //! so Re Tr(Y^H F' C_vir h) = Re Tr(g_ov^H h) with g_ov = C_vir^H F' Y the gradient this block lifts as \c Gradient().  Hence
    //!   dE/ds (0) = 2 g w Re<Gradient, H>   (the Grassmann metric \c Dot of GDMDirection),
    //! real and complex blocks alike (Re Tr is the real part of a Hermitian trace).  THE CLAIM F' = dE/dD' IS THE HAMILTONIAN'S
    //! (doc/Pins.md pin 32a): where it fails this prediction and the energy disagree, and the line search says so.  Checked against a
    //! finite difference of E = w Tr(F' D') on a consistent toy (SCFAcceleratorGDM.LinearΔE*, g 1 and 2, w 1 and 1/8, real and complex).
    virtual double       LinearΔE(double t) const=0;
};

template <class T> class tSCFIrrepAcceleratorGDM
    : public virtual tSCFIrrepAccelerator<T>
    , public virtual GDM_Block
{
public:
    //! \a solo is the direction model this block steps with when it steps ALONE (a fixed-point step, a block-local retry): under
    //! the PerBlock partition it is the very model the manager steps this block's space with, so the history runs on unbroken
    //! across both kinds of step (\a soloKeepsHistory); under Joint it serves solo steps only, restarts for each, and breaks the
    //! history after it (the joint model cannot follow one block's lone step).  Demanded, never null (the manager's factory wires it).
    tSCFIrrepAcceleratorGDM(const GDMParams&,const LASolver<T>*,const Irrep&,int occ,
                            std::shared_ptr<GDM_DirectionModel> solo, bool soloKeepsHistory);
    virtual ~tSCFIrrepAcceleratorGDM();

    virtual void UseFD(const hmat_t<T>& F, const hmat_t<T>& DPrime);
    virtual typename LASolver<T>::UUd_t NextOrbitals();
    //! The blocked step (see the base): \c NextOrbitals split at its diagonalisation.  F' when no geodesic is computed (the seed, a
    //! forced or declined step); nothing when \c ComputeStep built one, which \c SelfStep then takes at full length.
    virtual std::optional<hmat_t<T>> DiagonalisingFock();
    virtual void AdoptDiagonalised(const typename LASolver<T>::UUd_t&);
    virtual typename LASolver<T>::UUd_t SelfStep();   //the full step on this block's solo model (see the definition)
    // Direct-minimization line-search hooks (see the base interface):
    //   ComputeStep() does gradient -> CG direction -> geodesic SVD (no orbital change), and
    //     returns false in the seed/diagonalize case (the caller should diagonalize);
    //   OrbitalsAt(t,commit) returns the orbitals at geodesic fraction t of the default step.
    // NextOrbitals() == ComputeStep() ? OrbitalsAt(default_t,true) : diagonalize.
    virtual bool ComputeStep();
    virtual typename LASolver<T>::UUd_t OrbitalsAt(double t, bool commit);
    //! Bail-out callback (see the base contract), for a block driven ALONE: ShrinkTrust, then a fresh steepest-descent step
    //! of its own.  The manager's RejectStep does the same for every block and asks its models for the new directions.
    virtual bool RejectStep();
private:
    // The GDM_Block scalar face (private overrides; the manager calls through GDM_Block*).
    virtual double GetError() const {return itsEn;}
    virtual OccupiedNorm GetOccupiedShare() const {return itsShare;}
    //! Ready to take a geodesic step THIS iteration (mirrors ComputeStep's gate, minus the Fock build):
    //! seeded, a well-posed occ/virt split, and the residual [F,D] already below EngageBelowFD.  itsFp is empty
    //! before the first UseFD, so this is false (unsigned itsNocc < 0 rows) until seeded -- as intended.
    //! (itsForceDiag: armed by an EXHAUSTED RejectStep, so both this and ComputeStep() report "no geodesic"
    //! until a diagonalizing step has actually been taken -- the safety guarantee the bail-out contract owes
    //! the caller.  Cleared in NextOrbitals' diagonalize branch, NOT in ComputeStep, so it cannot be consumed
    //! by a mere query.)
    //! A PASSIVE block (itsNocc 0 or every orbital: no occupied-virtual pair) is ready too -- its step is a diagonalization.
    virtual bool Ready() const { return itsHaveC && itsFp.rows()>0 && itsEn<itsParams.EngageBelowFD
                                && !itsForceDiag && itsBlockOccupied && itsIdempotent; }
    //! The STANDING precondition (see tSCFAccelerator::Engageable): an integer-occupation density
    //! (D' idempotent -- false under Fermi smearing, knowable from the very first UseFD with no orbitals)
    //! that occupies THIS minimizer's leading block (false under MOM; knowable only once seeded, so it
    //! stays true -- optimistic -- until then and the ladder's retreat covers the late discovery).
    virtual bool Engageable() const { return itsIdempotent && itsBlockOccupied; }
    virtual bool Active()     const { return itsActive; }
    virtual bool SawADensity() const { return itsSawADensity; }
    virtual bool         Continues() const;
    virtual BlockTangent Gradient() const;
    virtual BlockTangent PreconditionedGradient() const;
    virtual BlockTangent Precondition(const BlockTangent&) const;
    virtual double       ModelCurvature(const BlockTangent&) const;
    virtual BlockTangent Transport(const BlockTangent&) const;
    virtual BlockTangent LastStep() const;
    virtual void         SetDirection(const BlockTangent&);
    virtual BlockTangent OccupiedFrame() const {return itsActive ? BlockTangent(mat_t<T>(itsScoccPC)) : BlockTangent(mat_t<T>());}
    virtual BlockTangent CarryFrom(const BlockTangent& x, const BlockTangent& frame) const;
    virtual GDMHistory::Block Identity() const;
    virtual bool         ShrinkTrust();
    virtual void         ArmDiagonalise() {itsForceDiag=true;}
    virtual double       LinearΔE(double t) const;
    //! The fraction of the direction the trial at line-search \a t moves: t, or Trust/max Σ once the largest principal angle
    //! t·max Σ passes the trust radius (one rule for \c OrbitalsAt and \c LinearΔE).
    double               StepFraction(double t) const;
    void                 StepAlone();   //this block's direction from its solo model over a one-block space (no manager in the loop)

    GDMParams               itsParams;
    std::shared_ptr<GDM_DirectionModel> itsSolo;   //see the constructor
    bool                    itsSoloKeepsHistory;
    const LASolver<T>*      itsLASolver;
    Irrep                   itsIrrep;
    size_t                  itsCap=1;   //level capacity g read off D' (2 unpolarized folded doublet, else 1)
    size_t                  itsNocc;    //occupied ORBITALS = Tr(D')/itsCap, read off each idempotent D' (NOT the reservoir's count)
    typename LASolver<T>::UUd_t itsPassiveStep; //a PASSIVE block's step: F' diagonalized (ComputeStep, taken by OrbitalsAt)
    bool                    itsHaveC;   //Have we cached a set of orbitals yet?
    mat_t<T>                itsCp;      //Orthonormal-basis orbitals (n x n), columns = MOs.
    hmat_t<T>               itsFp;      //Orthonormal-basis Fock matrix.
    double                  itsEn;      //||[F',D']|| error for this irrep.
    OccupiedNorm            itsShare;   //its share of [F,D]_occ, of the last UseFD
    bool                    itsSawADensity=false;  //the last UseFD read against a density (orbitals held, or a non-zero D'): see UseFD
    bool                    itsActive;
    double                  itsTrust;      //LIVE trust radius (starts at itsParams.Trust; RejectStep shrinks
                                           //  it, an ACCEPTED step restores it -- the backoff is per-step
                                           //  recovery, not a permanent ratchet).
    bool                    itsForceDiag=false; //EXHAUSTED, or a seed row: force a diagonalizing step (see Ready()).
    //! GDM's UNSTATED PRECONDITION, now checked (see UseFD).  Every block below -- Cocc, Cvir, the o-v
    //! gradient, the geodesic -- is carved out of itsCp BY INDEX, i.e. GDM assumes the occupied states are
    //! the LEADING itsNocc columns.  Aufbau makes that true.  MOM (which occupies by overlap, deliberately
    //! NOT the lowest) and Fermi smearing (fractional over all states) make it FALSE, and the gradient is
    //! then built for a different manifold than the density actually occupies -- silently, since nothing
    //! here ever looked at D' beyond its commutator norm.  MEASURED on MnO: the leading-block occupation is
    //! 14.5 Ha ABOVE the MOM/smeared one at the SAME orbitals, so the minimizer was optimising a state the
    //! run had already rejected.  When this is false, GDM declines to engage at all.
    bool                    itsBlockOccupied=true;
    //! Is D' IDEMPOTENT (D'^2 == D', i.e. integer occupations)?  The half of the standing precondition that
    //! needs NO orbitals: computed on every UseFD from D' alone, so the ladder can veto a hand-off BEFORE
    //! this rung ever diagonalizes.  Fermi smearing makes it false (fractional occupations over all states);
    //! a MOM occupation is a genuine projector and passes (itsBlockOccupied is what catches MOM).
    bool                    itsIdempotent=true;
    //! Aufbau re-picks taken by this block (GDMParams::AufbauMaxRepicks caps it; see ComputeStep).
    int                     itsRepicks=0;
public:
    //! How many times this block re-picked its occupied set by aufbau (the unit tests read it).
    int Repicks() const {return itsRepicks;}
private:

    // The LAST COMMITTED geodesic: what Transport and LastStep carry vectors along (the direction model's history lives in the
    // model; only the geometry of the step it took lives here).  itsHavePrev = a geodesic was committed from a direction the
    // manager handed us, and no diagonalize / re-pick / rejection has broken the chain since.
    bool     itsHavePrev=false;
    mat_t<T> itsYprev;            //prev pseudo-canonical occupied orbitals (start of last geodesic)
    mat_t<T> itsUgeo, itsVtgeo;   //SVD factors of last geodesic tangent (H = Ugeo diag Vtgeo)
    rvec_t   itsSgeo;             //last geodesic angles (singular values * step length)
    mat_t<T> itsHprev;            //the last committed tangent, projected (ambient at itsYprev), BEFORE the step fraction
    double   itsFracPrev=0.0;     //the fraction of it committed (line-search t after the trust cap)
    bool     itsPrevPassive=false; //the last committed step was a PASSIVE one (so a passive block Continues: nothing to carry)

    // The CURRENT point, built by ComputeStep() (the gradient phase): pseudo-canonical frame, gradient, transport.
    mat_t<T> itsScoccPC, itsScvirPC; //pseudo-canonical occupied/virtual orbitals
    rvec_t   itsSeo, itsSev;         //pc occupied/virtual orbital energies
    mat_t<T> itsSRo;                 //occupied rotation into this point's pc frame (the transport's right factor)
    mat_t<T> itsSg, itsSPG;          //compact (nv x no) gradient and preconditioned gradient
    mat_t<T> itsSTr;                 //transport operator from the last point (valid when itsHavePrev)
    // The DIRECTION handed in by SetDirection, consumed by OrbitalsAt.
    bool     itsHaveDir=false;
    bool     itsManagerDirected=false;   //the manager's direction phase ran at this point (passive blocks too): SelfStep takes it, history kept
    mat_t<T> itsSH;                  //the projected tangent H (ambient), t = 1 of the line search
    mat_t<T> itsSU, itsSVt;          //its SVD H = itsSU diag(itsSs) itsSVt
    rvec_t   itsSs;
};

//! The GDM MANAGER -- non-template (doc/RealComplexPlan.md §6): "no global coupling, each irrep steps
//! on its own", so its state is a parameter block and a scalar; the typed \c Create overloads hand out
//! block-typed minimizers and register their scalar GDM_Block face.
class SCFAcceleratorGDM : public virtual SCFAccelerator
{
public:
    //! The DIRECTION is injected (DIP): a model FACTORY, because the PerBlock partition needs one model per block.  No default,
    //! no null -- the factory (qchem.SCFAccelerator.Factory) is the one place that chooses it.  GDMParams::DirectionModel /
    //! BlockPartition are the user's vocabulary that factory reads; this constructor takes the partition explicitly.
    SCFAcceleratorGDM(const GDMParams&, GDMParams::Partition, GDM_ModelFactory);
    ~SCFAcceleratorGDM();
    virtual tSCFIrrepAccelerator<double>* Create(const LASolver<double>*,const Irrep&, int occ);
    virtual tSCFIrrepAccelerator<dcmplx>* Create(const LASolver<dcmplx>*,const Irrep&, int occ);
    virtual bool   CalculateProjections() {return true;} //No global coupling: each irrep steps on its own.
    virtual void   ShowLabels     (std::ostream&) const;
    virtual void   ShowConvergence(std::ostream&) const;
    virtual double GetError() const;
    virtual OccupiedNorm GetOccupiedNorm() const;
    virtual const char* Tag() const {return "GDM";}
    virtual bool   WantsLineSearch() const {return true;} //GDM is run by the direct-min loop.
    virtual bool   CanLineSearch() const; //true once every irrep is Ready() (seeded + [F,D]<EngageBelowFD)
    virtual bool   Engageable() const;    //every irrep's STANDING precondition (idempotent + leading-block D')
    virtual double DirectMinEngageGate() const {return itsParams.EngageBelowFD;}
    //! Bail-out: reject the step in EVERY irrep.  A retry is offered only if EVERY irrep can still retry --
    //! the line search takes ONE t across all of them, so a step is only meaningful if they all still have a
    //! usable direction.  One exhausted irrep exhausts the whole accelerator (and each irrep has armed its
    //! own forced diagonalize, so the caller's fallback is safe for all of them).
    virtual bool   RejectStep();
    //! The direction phase: build the spaces over the blocks per the partition (once, on first use: the block set is fixed by
    //! then), and let each space's model Step.  Passive blocks belong to no space (they diagonalize).
    virtual void   ComputeDirection();
    //! Σ over the blocks of \c GDM_Block::LinearΔE (the derivation is there): the trial's first-order energy change.
    virtual std::optional<double> LinearΔE(double t) const;
    //! The models' pairs with the blocks' identities (\c GDMHistory): one Space per model holding pairs (the Joint model, or each block's).
    virtual std::optional<GDMHistory> MakeGDMHistory() const;
    //! Kept until the first direction phase, which hands each model its space's pairs (\c GDM_DirectionModel::Adopt).  FALSE when the
    //! models keep no history (PR-CG); THROWS there when \a h's blocks are not this run's.
    virtual bool AdoptGDMHistory(const GDMHistory& h);
    //! \brief The next step starts from a gradient that is roundoff by construction (an exact resume's first row): every block
    //! diagonalises F' and NOTHING IS STORED, so a saved history meets the first real gradient instead.
    //!
    //! Taken as a geodesic, that row left PR-CG a <g,Pg> of ~1e-28 to divide the next row's by: beta ~1e23, a direction made of the stored
    //! noise alone, kept or restarted on the noise's sign (Si k222, 12 roundoff nudges: a null second step in 9, 12 to 18 iterations against
    //! 12; L-BFGS stored the noise step as a curvature pair in 2; none of 12 each with the row diagonalised; lane A 2027-01-01).
    virtual void SeedRow();
private:
    template <class T> tSCFIrrepAccelerator<T>* CreateT(const LASolver<T>*,const Irrep&, int occ);
    void           Directions();          //every model Steps over its space (fresh after a reset)

    GDMParams itsParams;
    GDMParams::Partition itsPartition;
    GDM_ModelFactory     itsModelFactory;
    std::vector<GDM_Block*> itsIrreps;   // the scalar aggregation face -- children may differ in T
    double itsEn;
    // The models.  One per block, shared with that block (its solo model, see the block's constructor): under PerBlock these ARE the
    // partition's models.  Under Joint one more model steps the space over every block.  Spaces are cheap views, built per use.
    std::vector<std::shared_ptr<GDM_DirectionModel>> itsBlockModels;   // parallel to itsIrreps
    std::unique_ptr<GDM_DirectionModel>              itsJointModel;    // Joint only
    std::optional<GDMHistory>                        itsAdopted;       // a saved history, handed to the models at the first direction phase
    void HandOverAdopted();                                            // ...that hand-over (Directions)
    bool                                             itsSeeded=false;  // a seed row was taken: a history still waiting is this state's own (MakeGDMHistory)
};

using SCFIrrepAcceleratorGDM  = tSCFIrrepAcceleratorGDM<double>;  using cSCFIrrepAcceleratorGDM = tSCFIrrepAcceleratorGDM<dcmplx>;

} //namespace
