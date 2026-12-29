// File: BasisSet/PlaneWave/PlaneWave_IBS.C  Plane-wave irrep basis set for one k-point.
//! \file BasisSet/PlaneWave/PlaneWave_IBS.C
//! \brief Plane-wave irrep basis set for one k-point.
//! \ingroup qcPlaneWave_BS
//
// A complex (dcmplx) Orbital_1E_IBS whose functions are the normalised plane waves
// e^{i(k+G).r}/sqrt(V) for the reciprocal lattice vectors G in the cutoff set
// { G : 1/2 |k+G|^2 < Ecut }.  The wave-vector k labels the Bloch (translational)
// symmetry of the block (BlochFactory).
//
// The pure grid geometry (the {G} set, op(r), the overlap/kinetic matrices, the reusable G-space
// potential assembly) lives in the shared PW_Evaluator; this basis IS-A PW_Evaluator, and the
// evaluator-templated Lattice::Orbital_1E_IBS<E> mixin forwards op()/Gradient/GetNumFunctions/MakeOverlap/
// MakeKinetic to it (the molecular EOrbital_1E_IBS<E> pattern).  The density-driven G-space assembly
// (rho-tilde -> Hartree, the FFT XC route) + the external pseudopotential stay here: they own atom/model
// data and are orbital-only (an auxiliary fit basis does not answer them).
export module qchem.BasisSet.PlaneWave.PlaneWave_IBS;
import std.compat;
export import qchem.BasisSet.BasisCache;   // a block's constructor takes its parent's cache (IntegralCacheOwnershipPlan S3a)
export import qchem.BasisSet.Orbital_DFT_IBS;       // the abstract G-space DFT capability (+ ΔG_Map)
import qchem.BasisSet.PlaneWave.Evaluators; // PW_Evaluator (base subobject) -- NOT re-exported: the evaluator
                                                // is INTERNAL to qcPlaneWave_BS.  Clients use the abstract faces
                                                // (Orbital_DFT_IBS<dcmplx> / G_FieldEvaluator), never the concrete evaluator.
import qchem.BasisSet.Lattice_IBS;              // the G=T spec: isLattice_{1E,DFT}_Evaluator + Lattice::Orbital_{1E,DFT}_IBS<E> (mixins)
import qchem.BasisSet.Internal.IrrepBasisSetImp;   // IrrepBasisSetImp<T>: GetSymmetry/GetSymt/GetIrrep
export import qchem.ReciprocalLattice;             // ctor takes a ReciprocalLattice (carries the B cell)
export import qchem.BasisSet.Orbital_PP_IBS;             // the species-field integral service (V1.2)
export import qchem.BasisSet.AtomCentredSet;             // the +U projector functions' overlap face (HubbardProjectorPlan D2; OpenWork PW-3)
import qchem.Structure;
import qchem.Symmetry;                             // sym_t (the Bloch irrep handed to the ctor)
import qchem.Types;
import qchem.BasisSet.Fit_Types;   // FitQuadrature: the Vxc fit factory's quadrature argument (V-MESH-FACTORY §5)

export namespace qchem::BasisSet::PlaneWave
{

// The spec is checked where engine meets spec (TaxonomyPlan §1.7 / 1a0), never inside the engine.
static_assert(Lattice::isLattice_1E_Evaluator <PW_Evaluator>, "PW_Evaluator must satisfy isLattice_1E_Evaluator");
static_assert(Lattice::isLattice_DFT_Evaluator<PW_Evaluator>, "PW_Evaluator must satisfy isLattice_DFT_Evaluator");

//! \brief Plane-wave basis for a single k-point: the normalised waves
//! \f$ e^{i(k+G)\cdot r}/\sqrt V \f$ over the cutoff set \f$\{G:\tfrac12|k+G|^2<E_{cut}\}\f$.
class PlaneWave_IBS
    : public Lattice::Orbital_1E_IBS<PW_Evaluator>    // op()/Gradient/GetNumFunctions/MakeOverlap/MakeKinetic/MakeNuclear
    , public Lattice::Orbital_DFT_IBS<PW_Evaluator>   // G-space DFT: MakeRepulsion3C/MakeOverlap3C (IS-A Orbital_DFT_IBS<dcmplx>)
    , public virtual Orbital_PP_IBS<dcmplx>              // G-space species-field assembly (a local field + a projector set)
    , public virtual AtomCentredOverlapSource<dcmplx>    // <k+G | an atom-centred function> (+U pseudo-atomic projectors)
    , public         IrrepBasisSetImp<dcmplx> // supplies GetSymmetry/GetSymt/GetIrrep + itsSymmetry
    , public         PW_Evaluator                     // the shared grid engine (Cast() target for the mixins)
    , public         Symmetry::MonomialRepresentation // M_g = a phased permutation of the G list (S3; never a dense matrix)
{
public:
    // d/dR (GeometryOptimizationPlan §13.2): a plane wave does not move with the atoms, so S and K have EXACT ZERO geometry derivatives,
    // and there is no Pulay term.  An implementation, not a refusal.  The nuclear (structure-factor Hellmann-Feynman) pullback is
    // NOT zero (the operator moves); it refuses through the lattice default until it is built.
    virtual bool CanPullbackOverlap() const override {return true;}
    virtual bool CanPullbackKinetic() const override {return true;}
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeOverlapPullback(const PairWeights&, const Structure* st) const override {return Zeros(st);}
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeKineticPullback(const PairWeights&, const Structure* st) const override {return Zeros(st);}
    // THE STRAIN DERIVATIVES (doc/Records/CellHalf_Design.md §5; user ruling §6.2, 2026-11-10).  Under A → (1+ε)A the plane waves keep
    // their G INDICES (the frozen rule, CellGeometry's sizing box) and their normalisation 1/√Ω, so they stay orthonormal: S has an EXACT
    // ZERO virial.  The kinetic block K_ii = |k+G_i|² moves with q → (1+ε)^{-T}q, ∂|q|²/∂ε_ab = −2 q_a q_b (channel B, no centre).
    virtual bool CanVirialOverlap() const override {return true;}
    virtual bool CanVirialKinetic() const override {return true;}
    virtual Outcome<rmat3_t,AutoDiff::NoGradient> MakeOverlapVirial(const PairWeights&, const Structure*) const override
    {return Outcome<rmat3_t,AutoDiff::NoGradient>::Ok(rmat3_t(0,0,0, 0,0,0, 0,0,0));}
    virtual Outcome<rmat3_t,AutoDiff::NoGradient> MakeKineticVirial(const PairWeights& w, const Structure*) const override;
    //! The bare-Coulomb nuclear block is the structure-factor field f = −4πZ/|ΔG|²: its pullback is the same formula (the nuclei move).
    virtual bool CanPullbackNuclear() const override {return true;}
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeNuclearPullback(const PairWeights& w, const Structure* st) const override;
private:
    //! THE ONE BODY: F[a] = Σ_ij Re(conj(D_ij) (−iΔG_ij) V^a_ij), V^a_ij = \a perAtom(i, j, a) the atom's own matrix element, phase included.
    template <class PerAtom> rvec3vec_t StructureFactorPullback(const Structure* st, const chmat_t& D, PerAtom&& perAtom) const;
    static Outcome<rvec3vec_t,AutoDiff::NoGradient> Zeros(const Structure* st)
    {
        if (!st) throw std::invalid_argument("PlaneWave_IBS: a geometry pullback needs the structure (its atom count)");
        return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Ok(rvec3vec_t(st->GetNumAtoms(), rvec3_t(0,0,0)));
    }
protected:
    //! An op \f$g=\{W|\tau\}\f$ maps a plane wave onto ONE plane wave times a phase,
    //! \f$\phi_m(g^{-1}r)=e^{-2\pi i\,m'\cdot\tau}\phi_{m'}(r)\f$ with \f$m'=W^{-\top}m\f$.  Built at Γ only (the little-group
    //! bookkeeping at k≠Γ is not needed yet): THROWS at another k, or if \a g maps a wave out of the cutoff ball.
    virtual Monomial MakeMonomial(const Symmetry::SymOp& g) const override;
public:
    // (The old MakeOverlap overload-set merge is gone with the field bridge -- V1.1(iii): only the no-arg
    //  <i|j> build exists now, and the 1E mixin's override dominates the shared virtual base's.)

    //! \brief Primary constructor: the Bloch symmetry IS the k-label (mirrors the atom IBSs, which take
    //! an abstract \c sym_t and pry out their quantum number).  The crystal momentum is read from the
    //! irrep via Symmetry::Getk; the basis owns no copy of the BZ grid.
    //! \param cache   the parent basis's integral cache, shared by its blocks.
    //! \param recip   the reciprocal lattice (its UnitCell matrix is \f$B=2\pi A^{-\top}\f$).
    //! \param irrep   the Bloch irrep (a BlochQN); \f$k\f$ = Symmetry::Lattice_3D::Getk(irrep).
    //! \param Ecut    plane-wave energy cutoff (Hartree): keep \f$G\f$ with \f$\tfrac12|k+G|^2<E_{cut}\f$.
    PlaneWave_IBS(const std::shared_ptr<BasisCache>& cache, const ReciprocalLattice& recip, const sym_t& irrep, double Ecut);

    //! \brief Convenience constructor for tests/callers that work directly in BZ-grid indices: builds
    //! the Bloch irrep \c BlochFactory(N,kIndex) and delegates to the primary constructor above.
    //! \param cache   the parent basis's integral cache, shared by its blocks.
    //! \param recip   the reciprocal lattice.
    //! \param N       Brillouin-zone grid divisions (context for the integer k-label).
    //! \param kIndex  integer k-label; the fractional crystal momentum is \f$k = kIndex/N\f$.
    //! \param Ecut    plane-wave energy cutoff (Hartree).
    PlaneWave_IBS(const std::shared_ptr<BasisCache>& cache, const ReciprocalLattice& recip, const ivec3_t& N,
                  const ivec3_t& kIndex, double Ecut);

    // --- Orbital_DFT_IBS<dcmplx> capability: density-driven KS assembly in reciprocal space. ---
    // ENTIRELY on the evaluator now: the cached accessors Repulsion3C(c)/Overlap3C(c) come from Orbital_DFT_IBS<dcmplx>
    // (the parent's BasisCache, keyed by the fit's instance serial), their one-time builds from Lattice::Orbital_DFT_IBS forwarding to the evaluator's
    // Repulsion3CTensor()/Overlap3CTensor(), and MakeFourierDensity (the SAD seed's rho-tilde) from the
    // PW_Evaluator grid engine (G_FieldEvaluator).  This basis adds nothing here.

    // (The real-space DFT-integration oracles -- <i|f|j>, <i|V_Coul[rho]|j>, integral f -- were test-only
    //  analytic cross-checks of the FFT/Poisson machinery; no Hamiltonian term called them.  They now live in
    //  the plane-wave unit test (UnitTests/PlaneWaveDFTUT.C) as free functions over the public evaluator grid
    //  accessors -- they never belonged in the library.)

    // --- External pseudopotential assembly (owns the atom/model data). ---
    // (MakeNuclear -- the bare-Coulomb 1E block -- is now on the evaluator (NuclearMatrix), inherited via
    //  Lattice::Orbital_1E_IBS, so it is no longer declared here.)

    //! \brief Assemble any species local field \f$\langle G|V|G'\rangle=\frac1\Omega\sum_a
    //! \tilde v_{Z_a}(|\Delta G|^2)e^{-i\Delta G\cdot\tau_a}\f$, \f$\Delta G\ne 0\f$ (\f$\Delta G=0\f$ dropped),
    //! for the requested range of the field (the CP2K local-PP split rides the range, doc/GPWPlan.md 0e-PP).
    virtual chmat_t MakeSpeciesFieldMatrix(const Structure* cl, const SpeciesRadialField& f, FieldRange, const IrrepBasisSet_IDs* raster) const override;
    //! \brief Assemble the separable (Kleinman-Bylander) nonlocal potential (rank-1 per atom, projector, m).
    virtual chmat_t MakeProjectorMatrix(const Structure* cl, const SpeciesProjectorSet& v) const override;
    // d/dR (GeometryOptimizationPlan §13.2): THE STRUCTURE-FACTOR FORCE.  Every species matrix is Σ_a V^a_ij with V^a_ij ∝ e^{-iΔG_ij·τ_a}
    // (ΔG_ij = G_i − G_j) and the plane waves do not move, so ∂V_ij/∂τ_a = −iΔG_ij V^a_ij exactly: Imp/PlaneWave_IBS.C.
    virtual bool CanPullbackSpeciesField(const SpeciesRadialField&, FieldRange) const override {return true;}
    virtual bool CanPullbackProjectors  (const SpeciesProjectorSet&) const override {return true;}
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeSpeciesFieldPullback(const Structure* cl, const SpeciesRadialField& f, FieldRange, const IrrepBasisSet_IDs* raster, const PairWeights& w) const override;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeProjectorPullback(const Structure* cl, const SpeciesProjectorSet& v, const chmat_t& D) const override;
    // THE STRAIN DERIVATIVES of the two assemblies (CellHalf_Design §5): ΔG·τ is strain-invariant (fractional), so only Ω and the Cartesian
    // k+G move: ∂M/∂ε_ab = −δ_ab M + (1/Ω) Σ_a e^{−iΔG·τ_a} ∂f/∂ε_ab, with ∂f(q)/∂ε_ab = −q_a ∂f/∂q_b.  They need the model's q-slopes.
    virtual bool CanVirialSpeciesField(const SpeciesRadialField& f, FieldRange) const override {return f.CanSlopeQ();}
    virtual bool CanVirialProjectors  (const SpeciesProjectorSet& v) const override {return v.CanSlopeQ();}
    virtual Outcome<rmat3_t,AutoDiff::NoGradient> MakeSpeciesFieldVirial(const Structure* cl, const SpeciesRadialField& f, FieldRange, const IrrepBasisSet_IDs* raster, const PairWeights& w) const override;
    virtual Outcome<rmat3_t,AutoDiff::NoGradient> MakeProjectorVirial(const Structure* cl, const SpeciesProjectorSet& v, const chmat_t& D) const override;

    //! \brief \f$B_{G,a}=\langle k+G|\chi_a\rangle=\tilde\chi_a(k+G)/\sqrt\Omega\f$, the Bloch sum's Fourier transform: a
    //! set function \f$c\,r^{l+2n}e^{-\alpha r^2}Y(\hat r)\f$ about \f$C\f$ transforms in closed form,
    //! \f$\tilde\chi(q)=e^{-iq\cdot C}\,4\pi(-i)^l\,q^lY(\hat q)\,c\sqrt\pi\,n!\,L_n^{(l+1/2)}(x)e^{-x}/(2^{l+2}\alpha^{l+n+3/2})\f$,
    //! \f$x=q^2/4\alpha\f$ (the separable-PP pattern, explicit \f$Y\f$ instead of the addition theorem).
    //! \copydoc BasisSet::AtomCentredOverlapSource::MakeAtomCentredOverlap
    virtual mat_t<dcmplx> MakeAtomCentredOverlap(const AtomCentredSet& set) const override;
    //! The set's TRUE lattice-summed overlap at this \f$k\f$, by Parseval: \f$O_{ab}=\frac1\Omega\sum_G
    //! \tilde\chi_a^*(k+G)\tilde\chi_b(k+G)\f$ over a G sphere ENLARGED (doubling its cutoff) until O moves by
    //! < 1e-12 -- not \f$B^\dagger B\f$, the part this cutoff represents (the term prints that ratio as "captured").
    virtual chmat_t MakeSetOverlap(const AtomCentredSet& set) const override;

    //! \brief Create this basis's auxiliary plane-wave density-fit basis (a distinct PlaneWaveFit_IBS over
    //! the same \f$\{G\}\f$ grid): what the whole set's \c BasisSet_DFT factory hands a Hartree term, made here because the ball is this
    //! cutoff's.  \a cl is not read.
    cFIT_CD_ABS* CreateCDFitBasisSet(const Structure* cl, const FitRecipe_CD& recipe) const;
    //! \brief Create this basis's auxiliary plane-wave potential (Vxc) fit basis (the overlap-metric sibling):
    //! a distinct PlaneWaveFit_IBS the XC term obtains its scalar fitter through.
    cFIT_SF_ABS* CreateVxcFitBasisSet(const Structure* cl, const FitRecipe_Vxc& recipe) const;

    virtual std::string Name      () const override {return "PlaneWave";}
    virtual std::string BasisSetID() const override; // geometry-aware cache key (Name + k, Ecut, nG)

};

} //namespace
