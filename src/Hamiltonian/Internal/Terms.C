//! \file Hamiltonian/Internal/Terms.C
//! \ingroup qcHamiltonian
// Hamiltonian/Internal/Terms.C  Declare and export all Hamiltonian term types.
export module qchem.Hamiltonian.Internal.Terms;
import std.compat;
import qchem.Hamiltonian.Internal.Term;
import qchem.Hamiltonian.Internal.GeometryGradient;   // Ven's force face (GeometryOptimizationPlan §13.2; lane B)
import qchem.Hamiltonian.Internal.ExFunctional;
import qchem.Structure;
import qchem.Fitting.FunctionFitter;          // Fitting::FunctionFitter (composed; clients never see the impl)
import qchem.Fitting.ExactHartree;            // the exact Hartree energy: Vee_FitDunlap's fit-error probe
import qchem.Fitting.CoulombOperator;         // Fitting::FirstOrderDensityFit (what Vee_Fit holds)
import qchem.ChargeDensity;
import qchem.ChargeDensity.TransitionDensity;   // δD: the response face (LinearResponsePlan C1/H2)
import qchem.Hamiltonian.Types;
import qchem.Hamiltonian.XCQuadrature;          // NuclearShare (the point's one nuclear matrix, which Ven reads)
import qchem.BasisSet.Orbital_PP_IBS;          // SpeciesRadialField / SpeciesProjectorSet_R (the real-space views the molecular PP terms quadrature)
import qchem.Mesh;                             // qcMesh::MeshParams (the quadrature mesh spec)
import qchem.BasisSet.ImplicitAngular_IBS;      // the radial/implicit-Y_lm capability (atomic KB route)
import qchem.Mesh.Recipe;   // MeshParams and the mesh kinds (V-MESH-FACTORY step 5: qchem.Mesh no longer re-exports it)


export namespace qchem::Hamiltonian
{

using ChargeDensity::ChannelOf;      // the spin channels of a density, through the face (V1.37)
using ChargeDensity::DM_ChannelOf;

// The non-relativistic kinetic ENERGY term is now the T-templated Kinetic<T>
// (qchem.Hamiltonian.Internal.Kinetic); the molecular Hamiltonians build Kinetic<double>.

// Relativistic kinetic ENERGY term (Dirac \f$c\,\vec\sigma\cdot\vec p\f$); consumes the RKB-assembled
// relativistic kinetic block directly (no 1/2). See Imp/DiracKinetic.C for the unverified-factor note.
class DiracKinetic : public virtual rStatic_HT, private rStatic_HT_Imp
{
public:
    virtual void          GetEnergy(EnergyBreakdown&,const rDM_CD* cd ) const override;
    virtual TermRoles     Role() const override {return TermRole::Kinetic;}   //!< the Dirac kinetic operator c α·p
    virtual std::string_view Name() const override {return "Kinetic_Dirac";}   //!< my canonical name (CLAUDE.md term naming)
    virtual bool          IsRelativistic() const override {return true;}
private:
    virtual rsmat_t MakeMatrix(const robs_t*,const Spin&) const override;
};

class RestMass : public virtual rStatic_HT, private rStatic_HT_Imp
{
public:
    virtual void          GetEnergy(EnergyBreakdown&,const rDM_CD* cd ) const override;
    virtual TermRoles     Role() const override {return TermRole::RestMass;}   //!< its own role (user ruling 2026-12-20)
    virtual std::string_view Name() const override {return "RestMass";}   //!< my canonical name (CLAUDE.md term naming)
    virtual bool          IsRelativistic() const override {return true;}
private:
    virtual rsmat_t MakeMatrix(const robs_t*,const Spin&) const override;
};

// The ion-ion (nuclear-nuclear) repulsion energy is now the T-templated IonIon<T>
// (qchem.Hamiltonian.Internal.IonIon); the molecular Hamiltonians build IonIon<double>.

//
//  Electron-Nuclear attraction potential.
//
class Ven : public virtual rStatic_HT, private rStatic_HT_Imp
          , public virtual tGeometryGradient_HT<double>, public virtual tStatic_PC<double>   // its force (§13.2; lane B): Imp/Ven_Forces.C
{
public:
    typedef std::shared_ptr<const Structure> st_t;
    //! \a nuclear: the run point's one nuclear matrix (\c NuclearShare), read when filled and filled when not; null = this term keeps its own.
    Ven(const st_t& st, std::shared_ptr<NuclearShare> nuclear={});
    virtual void          GetEnergy(EnergyBreakdown&,const rDM_CD* cd) const override;
    virtual TermRoles     Role() const override {return TermRole::ElectronNuclear;}   //!< the nuclear attraction
    virtual std::string_view Name() const override {return "Ven";}   //!< my canonical name (CLAUDE.md term naming)
    // The force (GeometryOptimizationPlan §13.2; lane B): Imp/Ven_Forces.C.
    virtual std::string MissingdE_dR(const tbs_t<double>* bs, const Structure* st) const override;
    virtual void        AddForces(rvec3vec_t& F, const rDM_CD* D, const Structure* st) const override;
    virtual rvec3vec_t  Pullback(const robs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    //! A PURE READ of the whole-basis matrix \c BuildBlocks built: the block of \a bs's spatial symmetry.  THROWS before the build.
    //! WHY NOT BUILD ON FIRST USE HERE (V depends on no density, so the lazy rule would allow it): this block query is handed ONE
    //! block, and the build is a WHOLE-BASIS call (\c tBasisSet::MakeNuclear, user ruling Q1/Q2) that a block cannot reach.  A per-block
    //! fallback (the old \c Orbital_1E_IBS::MakeNuclear route) would be a second, uncounted build path -- the repeat Q2 asks the guard to
    //! catch.  So the refresh is not a density phase for Ven: it is simply the first call that carries the run's whole basis (and where
    //! the point's \c NuclearShare is filled).  Every production caller refreshes with the basis before the first block read
    //! (Molecule/AtomCalculation's run, seed and reference Hamiltonians; the SCF iterator's null-basis energy refreshes come after its
    //! first Fock refresh); a bare term-level test must call \c RefreshForDensity(bs, nullptr) itself.
    virtual ReadOnly<hmat_t<double>> GetMatrix(const robs_t* bs, const Spin&) const override;
    //! THE ONE BUILD (user ruling Q2, 2026-12-13: "'The Ven term caches it.' yes"): the first call with the run's basis asks it for
    //! the WHOLE nuclear matrix, once per SHARE (\c tBasisSet::MakeNuclear, which counts the call); later calls (every SCF refresh, and
    //! every other Hamiltonian of the point on the same share) build nothing.  THROWS when the share was filled for another basis or
    //! structure.  Here, not at construction: the basis-free \c Factory(Model,SpinGroup,st) builds this term with no basis to hand it.
    virtual void BuildBlocks(const rbs_t* bs, const ρ*) const override;
private:
    virtual rsmat_t MakeMatrix(const robs_t*,const Spin&) const override;   //!< a copy of the block \c GetMatrix reads
    st_t theStructure;
    std::shared_ptr<NuclearShare> itsNuclear;   //!< the one copy of the nuclear matrix (ruling 5 of 2026-11-12): never null
};

//###############################################################################
//
//  Local pseudopotential electron-ion term: the pseudized replacement for Ven.  Instead of the analytic
//  -Z/r nuclear attraction: a basis that answers Orbital_PP_IBS assembles V_loc in closed form; otherwise it
//  quadratures the smooth real-space V_loc(r) on the molecular/atomic mesh,
//  <chi_i|V_loc|chi_j> = Sum_g w_g chi_i(r_g) chi_j(r_g) V_loc(r_g) (= the XC-path MatrixOverlap shape).
//  STATIC (density-independent), so it is built once.  V_loc is the species radial field's real-space view (SpeciesRadialField::ValueR).
//
class PP_Local : public virtual rStatic_HT, private rStatic_HT_Imp
              , public virtual tGeometryGradient_HT<double>, public virtual tStatic_PC<double>   // its force (§13.2; lane B): Imp/PP_Forces.C
{
public:
    // The force (GeometryOptimizationPlan §13.2; lane B): Imp/PP_Forces.C.
    virtual std::string MissingdE_dR(const tbs_t<double>* bs, const Structure* st) const override;
    virtual void        AddForces(rvec3vec_t& F, const rDM_CD* D, const Structure* st) const override;
    virtual rvec3vec_t  Pullback(const robs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    //! The virial theorem needs a Coulombic (degree -1 homogeneous) potential; a pseudopotential is not
    //! (erf-screened local part + KB projectors), so the SCF drops both the virial gate and column (V1.27).
    virtual bool IsVirialValid() const override {return false;}
    typedef std::shared_ptr<const Structure> st_t;
    typedef std::shared_ptr<const BasisSet::SpeciesRadialField> vloc_t;
    typedef std::shared_ptr<const qcMesh::Mesh> mesh_t;
    //! \a mesh: the run's PP quadrature, built ONCE by the Hamiltonian in its own build phase and shared with PP_NonLocal (it is
    //! geometry-only, so one mesh serves every basis block) -- never built lazily at the first matrix request.  Null when every
    //! basis block assembles the field in closed form (\c Orbital_PP_IBS).
    PP_Local(const st_t& st, vloc_t vloc, mesh_t mesh);
    virtual void          GetEnergy(EnergyBreakdown&,const rDM_CD* cd) const override;   // Een (PP local) = DM_Contract
    virtual TermRoles     Role() const override {return TermRole::ElectronNuclear;}   //!< the local pseudopotential: electrons in the ions' field
    virtual std::string_view Name() const override {return "Ven_PP_Local";}   //!< my canonical name (CLAUDE.md term naming)
private:
    virtual rsmat_t MakeMatrix(const robs_t*,const Spin&) const override;
    st_t             theStructure;
    vloc_t           itsVloc;
    mesh_t           itsMesh;
};

//###############################################################################
//
//  Separable (Kleinman-Bylander) NON-LOCAL pseudopotential term.  V_NL = Sum_{a,p} D_p Sum_m |beta_p Y_lm>
//  <beta_p Y_lm| -- real symmetric, STATIC.  This is the repulsive (for the occupied valence l-channels)
//  piece that lifts the over-bound local-only spectrum back to the all-electron valence eigenvalues.
//
//  THREE assemblies, chosen by capability cross-casts on the block:
//   * CLOSED FORM (a basis that answers Orbital_PP_IBS, the molecular Gaussians): exact, no mesh.
//   * EXPLICIT-angular (molecular/Cartesian) -- the 3-D mesh route: per atom, per projector, per m=-l..l a
//     rank-1 D|b><b| with b_i = <chi_i|beta_p(|r-R|) Y_lm(rhat)> (mesh quadrature).
//   * IMPLICIT-angular (ATOMIC, radial: BasisSet::ImplicitAngular_IBS) -- the per-l RADIAL route, because a
//     radial block's stored chi_i OMIT the irrep's Y_lm and the 3-D route would silently give nonsense
//     (an l=0 projector leaking into every l block; every l>=1 projector integrating to zero -- the
//     occupied-d defect found via MnO, doc/SymmetryUpgradePlan.md sec 7 step 7).  See MakeMatrixRadial.
//  Verified against the reciprocal (2l+1)P_l form; per-l gate A_PP.PerLKleinmanBylanderOracle (s,p,d,f).
//
class PP_NonLocal : public virtual rStatic_HT, private rStatic_HT_Imp, private BasisSet::FoldBorrower   // reads its block's lent D (ruling (b) 2026-12-19)
                 , public virtual tGeometryGradient_HT<double>, public virtual tStatic_PC<double>   // its force (§13.2; lane B): Imp/PP_Forces.C
{
public:
    // The force (GeometryOptimizationPlan §13.2; lane B): Imp/PP_Forces.C.
    virtual std::string MissingdE_dR(const tbs_t<double>* bs, const Structure* st) const override;
    virtual void        AddForces(rvec3vec_t& F, const rDM_CD* D, const Structure* st) const override;
    virtual rvec3vec_t  Pullback(const robs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    // A BORROWER (it reads its block's lent D): walked block by block, never folded (PullbackEachBlock; ruling (b) 2026-12-19).
    virtual rvec3vec_t  PullbackBlocks(const ChargeDensity::WeightedBlocks<double>& b, const Structure* st) const override
    {return PullbackEachBlock<double>(*this, b, st);}
    //! The virial theorem needs a Coulombic (degree -1 homogeneous) potential; a pseudopotential is not
    //! (erf-screened local part + KB projectors), so the SCF drops both the virial gate and column (V1.27).
    virtual bool IsVirialValid() const override {return false;}
    typedef std::shared_ptr<const Structure> st_t;
    typedef std::shared_ptr<const BasisSet::SpeciesProjectorSet_R> sep_t;
    typedef std::shared_ptr<const qcMesh::Mesh> mesh_t;
    //! \a mesh: the run's shared PP quadrature (see PP_Local) for the explicit-angular route, null when no block needs it; \a mp still states the radial
    //! route's radial rule (an atomic block never touches the 3-D mesh).
    PP_NonLocal(const st_t& st, sep_t sep, const qcMesh::MeshParams& mp, mesh_t mesh);
    virtual void          GetEnergy(EnergyBreakdown&,const rDM_CD* cd) const override;   // Een (PP nonlocal) = DM_Contract
    virtual TermRoles     Role() const override {return TermRole::ElectronNuclear;}   //!< the non-local (KB) pseudopotential: electrons in the ions' field
    virtual std::string_view Name() const override {return "Ven_PP_NonLocal";}   //!< my canonical name (CLAUDE.md term naming)
private:
    virtual rsmat_t MakeMatrix(const robs_t*,const Spin&) const override;
    //! The ATOMIC (implicit-angular / radial) assembly -- see the body: a radial block's stored functions
    //! omit the irrep's Y_lm, so the 3-D mesh route cannot form <chi|beta Y_lm> and must not be used.
    rsmat_t MakeMatrixRadial(const BasisSet::ImplicitAngular_IBS&, size_t n) const;
    st_t             theStructure;
    sep_t            itsSep;
    qcMesh::MeshParams itsMeshParams;   //!< the radial route's radial rule
    mesh_t           itsMesh;           //!< the explicit-angular route's shared PP quadrature
};

//###############################################################################
//
//  Implementation of the Coulomb potential
//
//            /
// Vee(r_1) = | Ro(r_2)/r_12 d^3 r_2
//           /
//
// Ro is the exact charge density calculated from sum(Dab*a*b) using the density
// matrix and orbital basis functions.  This is the coulomb potential used in Hartree-Fock
// calculations.
//
// Shared whole-system machinery for the 4-index HF terms (Coulomb/exchange).  Owns the version guard, the
// composite-basis walk, the per-irrep block cache, and the Fock-build/energy plumbing that Vee and Vxc used
// to duplicate.  A concrete term supplies ONLY the one line that differs -- which canonical-pair contraction
// to run (AccumulateAll: Direct vs Exchange) -- plus an optional Fock Scale (Vxc's K coefficient).  Mirrors
// the tDynamic_HT / tDynamic_HT_Imp interface/impl split, so the tDynamic_HF_HT interface itself stays
// data-free.
class Dynamic_HF_HT_Imp
    : public virtual rDynamic_HF_HT
    , public virtual tResponse_HT<double>   //!< J and K are LINEAR in D: their response is their own sweep of δD
{
public:
    //! Fock build: assemble the whole-system blocks ONCE per (density, spin) from the composite \a wholeBasis
    //! using ERI4 bra-ket symmetry (canonical pairs -> ScatterBoth), cache the per-irrep blocks, return this
    //! irrep's block.  \a wholeBasis is required (HF is whole-system); a null basis throws.
    virtual ReadOnly<rsmat_t> GetMatrix(const robs_t*,const Spin&,DensityID,const rbs_t* wholeBasis) const override;
    //! The ground-state refresh: latch \a wholeBasis (null = keep the latched one) and build the blocks of every spin irrep
    //! \a cd resolves (\c SpinIrrepsOf, folded through \c CacheSpin).
    virtual void RefreshForDensity(const rbs_t* wholeBasis, const ρ* cd) const override;
    //! THE RESPONSE (doc/LinearResponsePlan.md H2): J[δD] / K[δD] through the SAME contraction body, into blocks OWNED by each δ's
    //! response object (V-RESPONSE-STATE stage 2) -- a response build never touches the ground-state blocks.  \a D0 is not needed:
    //! the operators are linear.  Latches \a wholeBasis, as the ground-state refresh does.  q = 0 only (bra == ket).
    virtual std::unique_ptr<const TermLinearisation<double>> Linearise(const rbs_t* wholeBasis, const ρ* D0) const override;
    //! THE ROUNDOFF BOUND (OpenWork row 381; user ruling 2026-12-20): \f$\gamma_M|w_s|\sum|(ab|cd)||D_{cd}|\f$ per block, the bound sweep
    //! of \a cd's own blocks (\c tHF_System_CD::Accumulate*BoundAll), M the terms in one element's sum.  No refreshed state is read.
    virtual std::optional<tBlockedMatrix<double>> MakeRoundoffBound(const Spin& s, const ρ* cd, const rbs_t* wholeBasis) const override;
    virtual std::string MissingδF_δD() const override {return "";}   //!< J and K are linear: always
protected:
    //! The bound twin of \c AccumulateAll: the same sweep with magnitudes; false when the density's bases cannot give it.
    virtual bool   AccumulateBoundAll(tBlockedMatrixBuilder<double>& X,const ChargeDensity::tHF_System_CD<double>& sweep) const=0;
    //! The one operation that distinguishes Coulomb from exchange: scatter the \a sweep operand across the
    //! canonical irrep pairs into the zeroed per-irrep blocks \a X (one per SPATIAL irrep, keyed by it: V-BLOCKED-MATRIX step B).
    //! It takes the narrow HF face -- the ONLY thing the scatter consumes -- so the SAME call serves a ground-
    //! state density and a transition density (doc/LinearResponsePlan.md §3c: the J/K chain is not duplicated).
    virtual void   AccumulateAll(tBlockedMatrixBuilder<double>& X,const ChargeDensity::tHF_System_CD<double>& sweep) const=0;
    //! \name THE SPIN AXIS (V1.37 step 3) -- two questions, answered by the concrete term, that used to
    //! be answered by WHICH TYPE it was (Vee / Vxc(-1/2) / two Vxc(-1) inside a VxcPol).
    //!@{
    //! Which spin keys my blocks, and so which channel of the density they are built FROM: \c Spin::None when
    //! the operator ignores the channel (Coulomb sees the total), \a s itself when it is per channel (exchange
    //! is same-spin).
    virtual Spin           CacheSpin (const Spin& s) const=0;
    //! Fock coefficient applied to every block after the scatter (1 for Coulomb; the K coefficient for Vxc,
    //! which depends on whether the block is a folded doublet or one channel).
    virtual double         Scale(const Spin& s) const=0;
    //!@}
    //! The density my spin-\a s blocks are built from: the \c CacheSpin(s) channel of \a cd (the whole of \a cd
    //! for \c Spin::None).  THROWS if \a cd does not resolve that channel or carries no density matrix.
    const rDM_CD*  DensityFor(const ρ* cd, const Spin& s) const;
    //! The blocks the refresh built for \a cd and spin \a s (a CacheSpin): a READ, for \c GetMatrix and \c GetEnergy.  THROWS if
    //! the refresh never saw \a cd (a caller that skipped \c RefreshForDensity).
    const tBlockedMatrix<double>& RefreshedBlocks(DensityID id, const Spin& s) const;

    mutable const rbs_t* itsWholeBasis=nullptr;    //!< whole basis (latched by the first Fock refresh; stable across the run)
    //! The J (Coulomb) or K (exchange) per-irrep blocks of ONE spin: accumulated (over irreps) and contracted
    //! (over that spin's D) for the density ID'd by \c version.  Keyed by the block's spatial Irrep
    //! (\c GetIrrep(Spin::None)), already scaled, each a \c ReadOnly share (GetMatrix hands one out: V-CACHED-TABLE-RETURN closed).
    struct Blocks
    {
        size_t version=size_t(-1);   //!< the operand's serial (a ground-state density, or a transition density for the response)
        DensityID id=DensityID(static_cast<const ρ*>(nullptr));   //!< a ground-state density's identity (GetMatrix's check)
        tBlockedMatrix<double> jk;
    };
    mutable std::map<Spin,Blocks> itsJKs;          //!< one Blocks per CacheSpin this run asks for
private:
    //! Latch the composite basis on first use; THROW on a changed one, or on a null one before any latch.
    void LatchWholeBasis(const rbs_t* wholeBasis) const;
    //! Contract \a cd into the whole-system blocks for spin \a s (a CacheSpin) if stale for this density (the refresh's body).
    const tBlockedMatrix<double>& ContractAll(const ρ* cd, const Spin& s) const;
    //! The response blocks of CacheSpin \a s for \a delta (its \a s channel through the HF sweep face), contracted into \a slot.
    void ContractResponse(Blocks& slot, const ChargeDensity::TransitionDensity<double>& delta, const Spin& s) const;
    class HF_Linearisation;   //!< the linearisation (stateless: J and K are linear); Imp/HF_HT.C
    class HF_Response;        //!< one δ's response J/K blocks, per CacheSpin; Imp/HF_HT.C
    //! THE ONE CONTRACTION BODY: scatter \a sweep (identified by \a version) into \a slot for spin \a s, unless
    //! \a slot already holds that version.  Every entry -- the Fock build, the energy, a response -- comes here.
    const tBlockedMatrix<double>& Contract(Blocks& slot, const ChargeDensity::tHF_System_CD<double>& sweep,
                                                  size_t version, const Spin& s) const;
};

class Vee_HF : public Dynamic_HF_HT_Imp
         , public virtual tGeometryGradient_HT<double>   // its force (§13.2; lane B): Imp/HF_Forces.C
{
public:
    // The force (GeometryOptimizationPlan §13.2; lane B): Imp/HF_Forces.C.
    virtual std::string MissingdE_dR(const tbs_t<double>* bs, const Structure* st) const override;
    virtual void        AddForces(rvec3vec_t& F, const rDM_CD* D, const Structure* st) const override;
    virtual void          GetEnergy(EnergyBreakdown&,const rDM_CD* cd ) const override;
    virtual TermRoles     Role() const override {return TermRole::Hartree;}   //!< exact J
    virtual std::string_view Name() const override {return "Vee_Exact";}   //!< my canonical name (CLAUDE.md term naming)
protected:
    virtual void          AccumulateAll(tBlockedMatrixBuilder<double>& X,const ChargeDensity::tHF_System_CD<double>& sweep) const override;
    virtual bool          AccumulateBoundAll(tBlockedMatrixBuilder<double>& X,const ChargeDensity::tHF_System_CD<double>& sweep) const override
        {return sweep.AccumulateDirectBoundAll(X);}
    // Coulomb sees the TOTAL density and ignores the channel: one set of blocks serves every spin.
    virtual Spin          CacheSpin (const Spin&) const override {return Spin::None;}
    virtual double        Scale(const Spin&) const override {return 1.0;}
};

//###############################################################################
//
//  Hartree-Fock exchange -- ONE term for either imposed spin subgroup (V1.37 step 3).
//
//  Exchange is SAME-SPIN: \f$F^\sigma\mathrel{+}=-K[D_\sigma]\f$.  The block's spin says what \f$D_\sigma\f$ is:
//    * Up/Down (imposed U(1)_z): that channel of the density, coefficient -1;
//    * None (imposed SU(2), the folded doublet): the whole density IS \f$2D_\sigma\f$, so \f$-K[D_\sigma]=
//      -\tfrac12K[D_{tot}]\f$ -- the RHF \f$-\tfrac12\f$, read off the label instead of a second type.
//  (This replaced Vxc(-1/2) + a VxcPol forwarding to two Vxc(-1): the coefficient and the density were the
//  only differences, and both are functions of the block's spin.)
//
class Vxc_HF : public Dynamic_HF_HT_Imp
         , public virtual tGeometryGradient_HT<double>   // its force (§13.2; lane B): Imp/HF_Forces.C
{
public:
    // The force (GeometryOptimizationPlan §13.2; lane B): Imp/HF_Forces.C.
    virtual std::string MissingdE_dR(const tbs_t<double>* bs, const Structure* st) const override;
    virtual void        AddForces(rvec3vec_t& F, const rDM_CD* D, const Structure* st) const override;
    virtual void           GetEnergy(EnergyBreakdown&,const rDM_CD* cd ) const override;
    virtual TermRoles     Role() const override {return TermRole::Exchange;}   //!< exact exchange
    virtual std::string_view Name() const override {return "Vxc_HF";}   //!< my canonical name (CLAUDE.md term naming)
protected:
    virtual void          AccumulateAll(tBlockedMatrixBuilder<double>& X,const ChargeDensity::tHF_System_CD<double>& sweep) const override;
    virtual bool          AccumulateBoundAll(tBlockedMatrixBuilder<double>& X,const ChargeDensity::tHF_System_CD<double>& sweep) const override
        {return sweep.AccumulateExchangeBoundAll(X);}
    virtual Spin          CacheSpin (const Spin& s) const override {return s;}          // same-spin: per channel
    virtual double        Scale(const Spin& s) const override {return s==Spin::None ? -0.5 : -1.0;}
};

//###############################################################################
//
//  Implementation of the Coulomb potential
//
//            /
// Vee(r_1) = | Ro_fit(r_2)/r_12 d^3 r_2
//           /
//
// Where Ro is actually a fitted charge density.  Two terms, because two formulas (V1.1b, ruled 2026-11-06; shapes in
// doc/Records/HartreeFitConsistency.md).  Neither serves a solid: neither constructor takes a complex fit, and the periodic route is
// Vee_Fit<dcmplx>.
//
// DUNLAP, C^T G^-1 C.  Ro_fit is expanded in an auxilliary basis in the Coulomb metric, charge constrained, so the matrix elements
// are three center integrals and the four center ones of Hartree-Fock never appear.  Second order in the fit error.  Refused on
// solids by construction: a periodic Gaussian fit has no (ij|f) to call, and on plane waves this and Vee_Fit are one formula.
//
class Vee_FitDunlap : public virtual rDynamic_HT, private rDynamic_HT_Imp, private BasisSet::FoldBorrower   // reads its block's lent D (ruling (b) 2026-12-19)
                    , public virtual tGeometryGradient_HT<double>, public virtual tStatic_PC<double>   // its force (§13.2; lane B): Imp/Vee_FitDunlap_Forces.C
                    , public virtual tResponse_HT<double>   // its linear response: δρ's Dunlap fit at ΔN = 0 (lane A 2026-12-19)
{
public:
    //! \copydoc tResponse_HT::Linearise
    //! Linear in D at fixed N (the fit is affine), so \a D0 is unused: each δ's fit is \c DunlapDensityFit::FitResponse of δρ's own
    //! Coulomb projections (\c PairProjectableTransition), q = 0 and one block at a time.
    virtual std::unique_ptr<const TermLinearisation<double>> Linearise(const tbs_t<double>* wholeBasis, const ρ* D0) const override;
    virtual std::string MissingδF_δD() const override {return "";}   //!< the Dunlap fit is affine: always
    // The force (GeometryOptimizationPlan §13.2; lane B): Imp/Vee_DFT_Dunlap_Forces.C.
    virtual std::string MissingdE_dR(const tbs_t<double>* bs, const Structure* st) const override;
    virtual void        AddForces(rvec3vec_t& F, const rDM_CD* D, const Structure* st) const override;
    virtual rvec3vec_t  Pullback(const robs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override;
    // A BORROWER (it reads its block's lent D): walked block by block, never folded (PullbackEachBlock; ruling (b) 2026-12-19).
    virtual rvec3vec_t  PullbackBlocks(const ChargeDensity::WeightedBlocks<double>& b, const Structure* st) const override
    {return PullbackEachBlock<double>(*this, b, st);}
    typedef std::shared_ptr<const BasisSet::rFIT_CD_ABS> fbs_t;   //!< the charge-density (Coulomb-metric) fit face
    typedef std::unique_ptr<Fitting::DunlapDensityFit<double>> FitPtr;
    //! The fitter is the factory's choice (\c Fitting::MakeDunlapDensityFitter); this term holds only its face (ruling (g)).
    //! \a numElectrons is the FIXED N the fit is constrained to (user ruling 2026-11-08, via lane B: not the density's Tr(DS),
    //! which moves with the geometry at fixed D and would put a λ Tr(D ∂S/∂R) term into the force).
    //! \a exact: the probe that measures the fit (user 2026-12-29: an error/ε column for every approximation with a cheap measure).  With one, each
    //! energy also states \c EeeFitError \f$=E_H-(2E_{fit}-E_{fitfit})\f$, the fit's whole energy error at that density (\c Fitting::ExactHartree);
    //! nothing reads it back.  Null: no measure (a radial atom's blocks cannot give one, and a test asks for none).
    Vee_FitDunlap(FitPtr fit, double numElectrons, std::unique_ptr<const Fitting::ExactHartree> exact=nullptr);
    ~Vee_FitDunlap();
    //! \copydoc tDynamic_HT::RefreshForDensity
    //! The fitted charge density: k-INDEPENDENT, fitted once per density.
    virtual void RefreshForDensity(const ρ* cd) const override;
    //! \f$2E_{fit}-E_{fitfit}\f$, which needs \a cd's fit to be the Coulomb one.  A seed (\c NumericCD) is overlap-fitted, and the formula
    //! would be wrong for it: taking a density MATRIX here is the one thing keeping a seed out, so this argument type is load-bearing.
    virtual void          GetEnergy(EnergyBreakdown&,const rDM_CD* cd) const override;
    virtual TermRoles     Role() const override {return TermRole::Hartree;}   //!< the Dunlap-robust fitted Coulomb
    virtual std::string_view Name() const override {return "Vee_Fit_Dunlap";}   //!< my canonical name (CLAUDE.md term naming)
    //! Hartree depends on the TOTAL density: one block for every spin channel.
    virtual Spin CacheSpin(const Spin&) const override {return Spin::None;}
    //! The ENERGY block GetEnergy contracts: BUILT from the fit the energy pass refreshed, with no memo -- the energy refresh has
    //! no basis, so it builds no blocks (V1.41 stage 3; the same shape as FittedVxc's eps block).
    virtual ReadOnly<rsmat_t> GetEMatrix(const robs_t* bs,const Spin& s,DensityID id) const override
    {return ReadOnly<rsmat_t>(MakeMatrix(bs,s,id));}
private:
    virtual rsmat_t MakeMatrix(const robs_t*,const Spin&,DensityID) const override;
    //! The density projects ITSELF onto the fitter, and the fit is constrained to the fixed electron count N.
    void Fit(const ρ& cd) const {itsFit->DoFit(cd.Project(*itsFit), itsNumElectrons);}
    FitPtr itsFit;   //!< owned
    double itsNumElectrons;   //!< the fixed N of the charge constraint
    std::unique_ptr<const Fitting::ExactHartree> itsExact;   //!< the fit-error probe, or null
    mutable std::optional<double> itsExactEnergy;   //!< its answer for the density last refreshed for
};

//
// NORMAL, O^T K O.  q = O D, v = K q, H = O^T v: rho on a mesh, K a CoulombOperator, whose energy this term asks for.  First order in
// the mesh.  Unconstrained, so it reports the mesh's charge error (\c HartreeChargeError) and the first-order energy effect of it
// (\c HartreeChargeEnergy, \f$2E_H\,\delta q/N\f$; ruled 2026-11-06, reported not rescaled).
//
//! \brief THE RESPONSE HALF of the periodic fitted Hartree term (the user's \c Vee_Response, 2026-11-08): the transition density's
//! own G+q Poisson, \f$\delta V_H(G+q)=4\pi\,\delta\tilde\rho(G+q)/|G+q|^2\f$, then each (k+q, k) pair's exact adjoint
//! (doc/LinearResponsePlan.md R2, R3).  Linear, so no D0.  A Bloch-q field (\c ΔGq_Map), so it stays its own machinery until the
//! response route is redone; \c Vee_Fit<dcmplx> carries it as a mixin.
class Vee_Response : public virtual tResponse_HT<dcmplx>
{
public:
    explicit Vee_Response(std::shared_ptr<const BasisSet::cFIT_CD_ABS> fb) : itsFitBasis(std::move(fb)) {}
    //! Linear, so stateless: the linearisation only carries the fit basis; each δ's response holds its own \f$\delta V_H(G+q)\f$.
    virtual std::unique_ptr<const TermLinearisation<dcmplx>> Linearise(const cbs_t* wholeBasis, const ρ* D0) const override;
    virtual std::string MissingδF_δD() const override
    {return itsFitBasis ? "" : "this fitted Hartree term was built without a CD fit basis for the response";}
private:
    std::shared_ptr<const BasisSet::cFIT_CD_ABS> itsFitBasis;   //!< the CD fit basis the transition density projects on
};

//! The per-run-scalar corners of \c Vee_Fit: nothing on the molecular instantiation; on the periodic one, the real TRIM block's
//! cache (its matrix is the same \c MakeBlock) and the response half.
//! The real (molecular) corner: the linear response, through the fitter's \c FitResponse (lane A 2026-12-19).  (The periodic one, below,
//! answers it through \c Vee_Response's δV_H(G+q).)
template <class T, class D> class VeeFitCorners
    : public virtual tResponse_HT<T>
{
    static_assert(std::is_same_v<T,double>, "VeeFitCorners: the generic corner is the real one; dcmplx is specialized");
public:
    explicit VeeFitCorners(std::shared_ptr<const BasisSet::FIT_CD_ABS<T>>) {}
    //! \copydoc tResponse_HT::Linearise
    //! Linear in D, so \a D0 is unused; REFUSES (names the fit) when the fitter gives no response fit.
    virtual std::unique_ptr<const TermLinearisation<T>> Linearise(const tbs_t<T>*, const ρ*) const override
    {return static_cast<const D&>(*this).LineariseFit();}
    virtual std::string MissingδF_δD() const override {return static_cast<const D&>(*this).MissingFitResponse();}
};
template <class D> class VeeFitCorners<dcmplx,D>
    : public Dynamic_HT_RealBlock_Imp
    , public Vee_Response
{
public:
    explicit VeeFitCorners(std::shared_ptr<const BasisSet::cFIT_CD_ABS> fb) : Vee_Response(std::move(fb)) {}
    //! The real block's ENERGY block: built, as the scalar one is (the energy refresh builds no blocks).
    virtual ReadOnly<rsmat_t> GetEMatrix(const robs_t* bs,const Spin& s,DensityID id) const override
    {return ReadOnly<rsmat_t>(MakeMatrix(bs,s,id));}
protected:
    virtual rsmat_t MakeMatrix(const robs_t* bs,const Spin& s,DensityID id) const override
    {return static_cast<const D&>(*this).template MakeBlock<double>(bs,s,id);}
private:
};

//
// THE FIRST-ORDER FITTED HARTREE TERM, GENERIC OVER THE FIT BASIS (V-ONE-OF-N 3b; user rulings 2026-11-08 (c), (e), (f), (g),
// doc/Records/VOneOfN_D2Design.md §1, §1a).  It was Vee_DFT (molecular δ mesh) and Vee_Hartree (plane wave / GPW), the same
// formula written twice.  ONE code path, no basis-kind branch:
//   - the density projects itself onto the fitter (\c ρ::Project), and the fitter keeps its coefficients;
//   - the matrix is the PHYSICS round: the fitter contracts them with its basis's COULOMB 3-centre integrals,
//     \f$\sum_f c_f\langle ab|1/r|f\rangle\f$ -- a δ mesh through its Coulomb operator, a plane wave as \f$k(G)\langle ab|G\rangle\f$;
//   - the energy is the fitter's first-order \f$E_H\f$; \f$\mathrm{Tr}(DV)\f$ is computed only for a fitter that reads it.
// Unconstrained, so it reports the fit's charge error (\c HartreeChargeError) and its first-order energy effect
// (\c HartreeChargeEnergy, \f$2E_H\,\delta q/N\f$; ruled 2026-11-06, reported not rescaled), when \a numElectrons is known (> 0).
//
template <class T> class Vee_Fit
    : public virtual tDynamic_HT<T>
    , private        tDynamic_HT_Imp<T>
    , private        BasisSet::FoldBorrower   // reads its blocks' lent D until the Hartree step (ruling (b) 2026-12-19; FoldBorrowerAudit)
    , public         VeeFitCorners<T, Vee_Fit<T>>
    , public virtual tGeometryGradient_HT<T>            // its force (§13.2; lane B 2026-11-09): Imp/Vee_Fit_Forces.C
    , public virtual tStatic_PC<T>                      // the per-block pullback client DM_Pullback walks
    , public         RealPullbackBase<T,Vee_Fit<T>>     // ... and on `<dcmplx>` the real TRIM block's
    , public virtual tStrainGradient_HT<T>              // its virial (CellHalf_Design §5; lane H 2026-11-10): Imp/Vee_Fit_Virials.C
    , public virtual tStatic_VC<T>                      // the per-block virial client DM_Virial walks
    , public         RealVirialBase<T,Vee_Fit<T>>       // ... and on `<dcmplx>` the real TRIM block's
    , public virtual DensityMatrixRequirement           // the analytic (ij|δ) fitter needs D (a SAD seed goes through the bootstrap)
    , public virtual tHT_RangeAuditor<T>                // the quotient range audit at the refreshed density (v2 §3, user ruling 2026-11-27)
    , public         RealRangeAuditorBase<T,Vee_Fit<T>> // ... and on `<dcmplx>` the real TRIM block's
{
public:
    //! \brief THE QUOTIENT RANGE AUDIT AT A DENSITY (v2 §3): the quotients of the blocks the last refresh BUILT (a pure read at the fit's
    //! \c DensityID) against \f$[-B,B]\f$, \f$B\f$ the fitter's \c RepulsionBound of the field \c Repulsion contracts (the user's 2026-11-27
    //! framing ruling: the bound is the Coulomb-fit face's own).  G = 0 is dropped from the periodic field (its mean is the alignment), so
    //! its sign is open and the range is symmetric.  A fit whose realization gives no bound (a delta fit) answers no range, said why.
    virtual TermRangeAudit AuditRange(const tobs_t<T>* bs, const Spin& s, const mat_t<T>& v, const rvec_t& l) const override
    {return AuditBlock<T>(bs, s, v, l);}
    template <class U> TermRangeAudit AuditBlock(const tobs_t<U>* bs, const Spin&, const mat_t<U>& v, const rvec_t& l) const
    {
        TermRangeAudit r;
        if (this->itsFitID.IsNone()) { r.why="density-dependent: no density fitted yet (the audit at the seed asks after the first Fock build)"; return r; }
        const std::optional<double> B=itsFit->RepulsionBound();
        if (!B) { r.why="density-dependent: the fit's realization gives no bound on its Coulomb field (a delta fit's point weights)"; return r; }
        const hmat_t<U> M=static_cast<const ChargeDensity::tDynamic_CC<U>&>(*this).GetMatrix(bs, Spin::None, this->itsFitID).Ref();
        return AuditAlong<U>(M, -*B, *B, v, l);
    }
    // The virial (CellHalf_Design §5): the fitter's FIT side (MakeHartreeVirial) plus every block's ORBITAL side (MakeRepulsionVirial).
    virtual std::string MissingdE_dε(const tbs_t<T>* bs, const Structure* st) const override;
    virtual void        AddVirial(rmat3_t& V, const tDM_CD<T>* D, const Structure* st) const override;
    virtual rmat3_t    Virial(const tobs_t<T>* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override
    {return VirialBlock<T>(bs, s, w, st);}
    //! ONE virial body for both block scalars, as PullbackBlock.  Public for the mixin.
    template <class U> rmat3_t VirialBlock(const tobs_t<U>* bs, const Spin&, const BasisSet::PairWeights& w, const Structure* st) const;
    // The force (GeometryOptimizationPlan §13.2; lane B): Imp/Vee_Fit_Forces.C.
    virtual std::string MissingdE_dR(const tbs_t<T>* bs, const Structure* st) const override;
    virtual void        AddForces(rvec3vec_t& F, const tDM_CD<T>* D, const Structure* st) const override;
    virtual rvec3vec_t  Pullback(const tobs_t<T>* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override
    {return PullbackBlock<T>(bs, s, w, st);}
    //! ONE pullback body for both block scalars (the native block, and on `<dcmplx>` the real TRIM block): the fitter's.  Public for the mixin.
    template <class U> rvec3vec_t PullbackBlock(const tobs_t<U>* bs, const Spin&, const BasisSet::PairWeights& w, const Structure* st) const;
    //! The whole density's orbital side at once (user ruling 2026-11-22 "yes"): the fitter's \c MakeRepulsionPullbackBlocks /
    //! \c MakeRepulsionVirialBlocks, which fold the k-blocks of one lattice basis into one jet walk; on a molecule the fitter's pullback
    //! face folds the SALC blocks of one raw basis (the δ fitter, D-IRREPFOLD-SALC).  A molecule has no virial: the per-block default.
    virtual rvec3vec_t  PullbackBlocks(const ChargeDensity::WeightedBlocks<T>& b, const Structure* st) const override;
    virtual rmat3_t    VirialBlocks  (const ChargeDensity::WeightedBlocks<T>& b, const Structure* st) const override;
    using FitPtr = std::unique_ptr<Fitting::FirstOrderDensityFit<T>>;
    //! \a responseFit: the CD fit basis the periodic response half projects δρ on (unused, and may be null, on a molecule).
    Vee_Fit(FitPtr fit, double numElectrons, std::shared_ptr<const BasisSet::FIT_CD_ABS<T>> responseFit=nullptr);
    ~Vee_Fit();
    //! A fitter that cannot project a field (the analytic (ij|δ) one) needs a D from the first Fock on.
    virtual bool RequiresDensityMatrix() const override {return !itsFit->CanProjectField();}
    using tDynamic_HT<T>::RefreshForDensity;
    //! \copydoc tDynamic_HT::RefreshForDensity
    virtual void RefreshForDensity(const ρ* cd) const override;
    //! \copydoc HT_BlockOwner::BuildBlocks -- on the periodic instantiation I own two caches (Bloch, real TRIM) and prepare both.
    virtual void BuildBlocks(const tbs_t<T>* bs, const ρ* cd) const override
    {
        tDynamic_HT_Imp<T>::BuildBlocks(bs, cd);
        if constexpr (std::is_same_v<T,dcmplx>) Dynamic_HT_RealBlock_Imp::BuildBlocks(bs, cd);
    }
    virtual void          GetEnergy(EnergyBreakdown&,const tDM_CD<T>* cd) const override;
    virtual TermRoles     Role() const override {return TermRole::Hartree;}   //!< the fitted (or G-space) Coulomb
    virtual std::string_view Name() const override {return "Vee_Fit";}   //!< my canonical name (CLAUDE.md term naming)
    //! Hartree depends on the TOTAL density: one block for every spin channel.
    virtual Spin CacheSpin(const Spin&) const override {return Spin::None;}
    //! The ENERGY block (read only by a fitter whose energy needs Tr(DV), and by the eh_trace A/B): BUILT from the fit the energy pass
    //! refreshed, with no memo -- the energy refresh has no basis, so it builds no blocks (V1.41 stage 3).
    virtual ReadOnly<hmat_t<T>> GetEMatrix(const tobs_t<T>* bs,const Spin& s,DensityID id) const override
    {return ReadOnly<hmat_t<T>>(MakeMatrix(bs,s,id));}
    //! One block's matrix, for either block scalar \a U on this run's fit axis: the fitter's physics round.  Public for the corner.
    template <class U> hmat_t<U> MakeBlock(const tobs_t<U>* bs, const Spin&, DensityID id) const;
    //! The real corner's linearisation: δρ projects itself onto my fitter (\c PairProjectableTransition), whose \c FitResponse holds δ's
    //! fit.  Public for the corner.
    std::unique_ptr<const TermLinearisation<double>> LineariseFit() const requires std::is_same_v<T,double>;
    //! Why \c LineariseFit would refuse; empty when the fitter gives a response fit.
    std::string MissingFitResponse() const requires std::is_same_v<T,double> {return itsFit->CanFitResponse() ? "" : "this first-order density fit gives no response fit, so the term has no linear response";}
private:
    virtual hmat_t<T> MakeMatrix(const tobs_t<T>* bs,const Spin& s,DensityID id) const override {return MakeBlock<T>(bs,s,id);}
    void Fit(const ρ& cd) const;
    FitPtr itsFit;
    double itsNumElectrons;
};


// FittedVxc (the least-squares v and eps fits of the A1 / multipole cells) is RETIRED (lane S, 2026-11-15): those cells run the one XC term,
// tVxc_DFT, over the fitted-potential sampler (ChargeDensity::MakeFittedPotentialSampler / MakeMultipoleFittedPotentialSampler).

} //namespace