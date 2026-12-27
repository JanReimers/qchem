// File: BasisSet/Gaussian/Lattice/LatticeSum1E.C  The periodic capabilities of a molecular Gaussian basis,
//! \file BasisSet/Gaussian/Lattice/LatticeSum1E.C
//! \brief The periodic capabilities of a molecular Gaussian basis, SEGREGATED BY CLIENT (ISP split, 2026-09-08).
//! \ingroup qcGaussian_BS
// SEGREGATED BY CLIENT (ISP split, 2026-09-08).
//
// A molecular Gaussian orbital basis is a set of contracted Gaussians standing at the atoms.  Placed in a
// periodic cell, the Bloch orbital is the lattice sum  chi^k_i(r) = Sum_R e^{ik.R} chi_i(r-R), and its
// one-electron matrices are the corresponding lattice sums of the ordinary (finite) two-centre integrals:
//   S_ij = Sum_R e^{ik.R} <chi_i | chi_j(.-R)> ,  and likewise <p^2> and the nuclear attraction.
//
// ---- WHY THERE ARE NOW FOUR FACES HERE AND NOT ONE ---------------------------------------------------
// USER, 2026-09-08: *"We need to refactor Gaussian::LatticeSum1E it seems to be doing too many things for
// one class."*  It held SEVENTEEN pure virtuals spanning four unrelated concerns, and the split below is
// not an aesthetic judgement -- it is what the CLIENTS actually ask for, which is the only ISP criterion
// that means anything.  Measured across the tree before splitting:
//
//   client                                      methods it uses   of 17
//   Calculation/Imp/SolidCalculation.C          MaxExponent           1     <- cast to 17 to ask ONE number
//   BasisSet/Lattice/Imp/BasisSet.C          MakeStreamFold        1     <- likewise
//   BasisSet/Lattice/.../GPW/Imp/Evaluator.C thirteen             13
//   Molecule/PG_Spherical/Imp/LatticeView.C     all (it FORWARDS)    17     <- a decorator, not a client
//
// Two clients were cross-casting to a seventeen-method interface to ask a single question.  That is the
// textbook ISP violation, and it also made the NAME wrong: a class called "LatticeSum1E" was answering
// "how sharp is your sharpest primitive", "collocate this density on a multigrid ladder", and "fold your
// pair streams under these space-group ops" -- none of which is a lattice-summed 1E integral.
//
//   GaussianSharpness      alpha_max, alpha_min.  Not periodic and not an integral: it is a property of the
//                          Gaussian basis, equally true of a molecule.  (The REL_CUTOFF stiffness it also
//                          answered is the run's GPWTolerances::relCutoffSafety since V-BS-RASTER step 2.)
//   LatticeSum1E           the analytic Bloch 1E MATRICES.  The name now means exactly what it says.
//   LatticeCollocation     the real-space GRID seam: Phi on a point set, collocate rho onto a multigrid
//                          ladder, integrate a potential back, assign pair levels for a static field.
//   StreamFoldable         the T3 route-(b) symmetry fold over the (pair, R) streams.  Both its methods
//                          already had DEFAULTS -- an optional capability bolted onto a mandatory face,
//                          which is the same smell from the other direction.
//
// \c Periodic_Gaussian_IBS aggregates all four for the two IMPLEMENTORS (PG_Cart's orbital block and the
// PG_Spherical lattice view) and for the one client that genuinely needs the wide set (GPW_Evaluator), so
// nothing that legitimately wants everything has to name four types.  Clients that want one concern name
// that concern and cross-cast to IT -- which is the whole point, and is what SolidCalculation and the
// Lattice_3D basis now do.
//
// THERE IS NO CUT IN r SPACE -- Gibbs ringing is like a wrecking ball (user pin; doc/Pins.md pin 1).  A
// lattice sum is a CONVERGENT SERIES, summed to eps by the magnitude screen; it is never truncated at a
// radius.  The ENUMERATION therefore lives HERE, per LMultiplet pair (the integrand's owner enumerates: which
// offsets matter is a function of the Gaussian tails -- data only this side owns), exactly as
// CollocateDensity/IntegratePotential already do.  No radius, no translation list, no weighted point set
// crosses any of these interfaces: the caller hands the cell geometry + a Bloch-phase ORACLE
// (cellphase_t -- "what is the weight of integer offset n") and gets the summed matrices back.  The
// Gaussian machinery -- the primitives, the M&D kernels, GaussianRF::AtCenter that places a radial at each
// image -- stays ENCAPSULATED on the molecular side (the caller never sees a radial or an exponent); GPW
// stays purely lattice-side (it owns k and the phase convention e^{2 pi i k.n}).
//
// ENGINE-NEUTRAL SEAM (the integral-engine switch point).  These faces are deliberately engine-agnostic:
// they name no integral engine, so they can be realised by ANY molecular Gaussian basis.  Today the
// McMurchie-Davidson Cartesian basis (PG_Cart::Orbital_IBS, Engine::MnD) implements them -- its AtCenter +
// analytic 2C kernels make the per-image sum exact and trivial.  The FASTER libCint engine (PG_LibCint)
// can realise the same faces -- a perf follow-up.  Because GPW consumes ONLY these abstract faces (it
// takes any Gaussian::Real_BS and cross-casts, throwing cleanly if unsupported), switching engines is then
// just the Engine argument to Gaussian::Factory where the basis is built -- NO change to GPW itself.
//
// GENERAL k: the phase e^{ik.R} enters as a per-offset complex weight through the oracle, so the sums are
// Hermitian (chmat_t) -- at Gamma every phase is 1 and the result is real (imaginary part exactly zero).
// A physically rigorous periodic nuclear attraction (Ewald, vs. this large-cell single-image limit) is a
// later increment.
export module qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;
import std.compat;
import qchem.Structure;      // Structure (the nuclear-attraction centres)
import qchem.UnitCell;       // UnitCell (the cell geometry the internal enumeration walks)
import qchem.Types;          // rvec3_t, cvec_t, chmat_t, rmat_t, ivec3_t
export import qchem.Math.SolidHarmonics;   // Math::CartGaussian
export import qchem.BasisSet.PointImages;      // PointImages: the k-independent images (MakePointImages)
export import qchem.BasisSet.PairWeights;      // the density's pair weights the derivative walks read (V-BLOCK-DENSITY-SEAL)
export import qchem.BasisSet.GridResolution;   // GaussianSharpness IS-A GridResolution (V-BS-RASTER)
export import qchem.BasisSet.Gaussian.Lattice.GPWTolerances;     // Tolerances() / BindTolerances' type
export import qchem.BasisSet.Gaussian.Lattice.LatticeScreener;   // LatticeScreener -- the collocation tolerance policy
                                                         // (re-exported: every caller of the two faces below
                                                         //  must be able to name a screener to pass in)
export import qchem.Symmetry.Lattice_3D.SpaceGroup;   // DirectOp {W|τ} (the T3 stream-fold op currency)

export namespace qchem::BasisSet::Gaussian
{

//! \brief THE T3 ROUTE-(b) STREAM FOLD of a basis's (pair, offset) collocation terms under imposed crystal ops (doc/SymmetryUpgradePlan.md
//! §6b): which pair slots are orbit representatives, their edge factors and multiplicities.  Built by \c StreamFoldable::MakeStreamFold
//! (a pure const builder), HELD by the collocation client (the Γ GPW block) and passed back on every \c CollocateDensity /
//! \c IntegratePotential call; null = a free run.  Only the basis that built it reads its fields (OOD-SOLID V-SYMOPS-ON-BASIS, lane B
//! 2026-12-03: it used to be mutable state ARMED onto the shared molecular basis, through a const_cast, and read implicitly).
//! \brief THE STATIC-EXTERNAL-FIELD ROUTING RULE (lane S 2026-12-07; it replaced an explicit per-pair level VECTOR, the user's ruling that day:
//! "I would think there should be no code path leads to diffuse pairs being cached in the finest grid").  A static G-space field of effective
//! Gaussian exponent \a beta (its spectrum decays as \f$e^{-G^2/4\beta}\f$; the erf-Coulomb local-PP long tail has \f$\beta=1/(2r_{loc}^2)\f$),
//! integrated to \f$\varepsilon=e^{-lnEps}\f$.  Unlike the per-iteration KS fields -- whose per-level band-limit is EXACT by adjoint-consistency
//! with the density collocation -- a static field's level restriction is a plain truncation error, so the level must resolve the TRUNCATION
//! SUMMAND \f$e^{-G^2(1/4p+1/4\beta)}\f$ of a Gaussian pair of exponent \f$p\f$: \f$e_{cut}\ge 2\,lnEps\,p\beta/(p+\beta)\f$ -- the HARMONIC
//! combination, which SATURATES at \f$2\,lnEps\,\beta\f$ for sharp pairs (the field's own bandwidth is the ceiling) and lets a diffuse pair fall
//! to deep coarse levels (its own spectrum kills the field's tail -- the reason the \f$\kappa\f$-rule's \f$\max(p,\beta)\f$ mis-routes THEM fine,
//! the 180 s diffuse-NaF sweep).  The pair's own quadrature requirement (the relative rule, no field floor) is kept as a lower bound.
//! (doc/GPWPlan1.md 0i increment 3 -- the custom V_loc G-ball.)  WHY A RULE, NOT A LEVEL PER FUNCTION PAIR: a contracted function pair is a
//! sum of PrimitivePairs, each with its own p; the implementer applies the rule to each one (a vector indexed by function pair could only
//! carry the contraction pair's level, which put LiCoO2's diffuse primitive pairs on the finest grid).
struct StaticFieldRoute
{
    double beta=0.0;    //!< the field's effective Gaussian exponent
    double lnEps=0.0;   //!< ln(1/eps), the truncation target
};
struct StreamFold
{
    struct OpMap     { Matrix3D<double> W; std::vector<unsigned> to; std::vector<signed char> sgn; std::vector<ivec3_t> L; };
    struct StabEntry { Matrix3D<double> W; ivec3_t d; bool neg; };            //!< offset action n -> ±(W n + d)
    //! \a zeta is the edge factor \f$\zeta=\sigma\,e^{2\pi i\,k\cdot(L_j-L_i)}\f$ (§6b/T3.4): the imposed constraint reads
    //! \f$D^k_{i'j'}=\zeta D^k_{ij}\f$ and the image fill \f$h_{i'j'}=\zeta h_{ij}\f$.  At \f$\Gamma\f$ it is the real monomial sign \f$\sigma=\pm1\f$.
    struct PairEdge  { int rep=-1; dcmplx zeta=dcmplx(1.0); bool flip=false; bool dead=false; unsigned pairMult=1; };
    std::vector<Symmetry::Lattice_3D::DirectOp> srcOps; //!< the op set it was built from
    rvec3_t                                   kF;       //!< the fractional k it was built for
    std::vector<OpMap>                        maps;     //!< accepted ops' basis actions (its ORDER: a cache-key input)
    std::vector<PairEdge>                     pairs;    //!< [i*n+j] (j>=i slots); rep==own slot marks a representative
    std::vector<std::vector<StabEntry>>       stab;     //!< rep slots: the pair-stabilizer's offset action (identity included)
    std::vector<std::map<long long,unsigned>> offMult;  //!< rep slots: offset key -> within-pair orbit multiplicity (0 = member)
    size_t Order() const {return maps.size();}          //!< the number of ops the fold uses
};

//! \brief THE SHARPNESS/RESOLUTION METADATA of a Gaussian basis -- three scalars, no integrals.
//!
//! Segregated 2026-09-08.  Nothing here is periodic and nothing here is a lattice sum: these are
//! properties of the basis itself, equally meaningful for a molecule, and they exist because a GRID has
//! to be sized from them.  `Calculation/Imp/SolidCalculation.C` asks for exactly ONE of them
//! (`MaxExponent`) and used to cross-cast to a seventeen-method interface to do it.
class GaussianSharpness
    : public virtual GridResolution
{
public:
    virtual ~GaussianSharpness() = default;
    //! \brief THE GAUSSIAN ANSWER to the grid builders' question (V-BS-RASTER), from the exponent range alone, \f$L=\ln(1/\epsilon)\f$:
    //! a pair product of exponent \f$p\f$ has spectrum \f$e^{-G^2/4p}\f$, so its amplitude falls below eps past
    //! \f$\tfrac12G^2=2pL\f$; the sharpest pair is \f$p=2\alpha_{\max}\f$ (cutoff \f$4\alpha_{\max}L\f$), the most diffuse
    //! \f$p=2\alpha_{\min}\f$ (coarse cutoff \f$4\alpha_{\min}L\f$), and \f$e^{-\alpha_{\min}r^2}<\epsilon\f$ past
    //! \f$r=\sqrt{L/\alpha_{\min}}\f$.  The LMultiplets' polynomial prefactors are ignored (a tolerance, not a bound).
    virtual Resolution MakeResolution(double eps) const override
    {
        const double L=std::log(1.0/eps);
        return {.cutoff=4.0*MaxExponent()*L, .coarseCutoff=4.0*MinExponent()*L, .radius=std::sqrt(L/MinExponent())};
    }
    //! The largest primitive Gaussian exponent \f$\alpha_{\max}\f$ in the basis -- a scalar RESOLUTION summary
    //! (NOT primitive exposure; the radials stay encapsulated).  A GPW density grid must resolve the sharpest
    //! density feature, the product of the two tightest primitives (a Gaussian of exponent \f$2\alpha_{\max}\f$),
    //! so its minimum plane-wave cutoff is \f$\propto\alpha_{\max}\f$.  This lets the grid consumer floor its own
    //! \c densityEcut from the basis instead of leaving that (basis-dependent) burden on the caller.
    virtual double MaxExponent() const = 0;

    //! The coarsest primitive Gaussian exponent \f$\alpha_{\min}\f$ -- the diffuse end (mirrors \c MaxExponent).
    //! Sets the coarsest useful GPW density-grid LEVEL for the multi-grid collocation ladder: the levels run
    //! from the fine grid (\f$\propto\alpha_{\max}\f$) down to \f$\propto\alpha_{\min}\f$.
    virtual double MinExponent() const = 0;

    //! \brief The pair-loop tolerances this basis was BUILT with (\c screenEps, \c densityEps, \c fieldSharp, \c relCutoff of the
    //! run's \c GPWTolerances; the rest of the struct is the default).  D-ENV-TOL option A (2026-10-31): bound ONCE by the builder
    //! through \c ToleranceBinding before any integral; the GPW evaluator CHECKS them against the run's, it no longer sets them.
    virtual const GPWTolerances& Tolerances() const = 0;
};

//! \brief THE BUILDER'S capability (D-ENV-TOL option A, 2026-10-31): bind the pair-loop tolerances on a basis still being BUILT.
//! Non-const, so no holder of a run's const faces can reach it -- option B (2026-10-03) had the GPW evaluator re-set them on the
//! caller's basis through a const face, which let one basis be re-tuned under another run.  Implemented by the molecular
//! Cartesian basis; a VIEW over a basis does not offer it (bind before wrapping).  \c GaussianBasisRecipe::Make is the caller.
class ToleranceBinding
{
public:
    virtual ~ToleranceBinding() = default;
    //! Drops every tolerance-dependent cache.  THROWS if the values change after collocation work was built (a basis computes
    //! at ONE setting).
    virtual void BindTolerances(const GPWTolerances& t) = 0;
    //! \brief THE LATTICE SCREEN (lane S 2026-12-14): screen this basis's images by the image-tail bound of \a cell at \a tau (the
    //! per-function bound on the images a lattice sum drops, every point and every k; \c PG_Cart_MnD::ImageTailBound), instead of
    //! the pointwise 1e-10 floor.  \a tau <= 0 keeps the floor.  The builder's, beside \c BindTolerances, before anything computes.
    virtual void BindImageScreen(const CellGeometry& cell, double tau) = 0;
};


//! \brief The periodic (lattice-summed) 1-electron capability of a molecular Gaussian basis: the general-k
//! Bloch matrices \f$M_{ij}(k)=\sum_R e^{ik\cdot R}\langle\chi_i|\,\hat O\,|\chi_j(\cdot-R)\rangle\f$.
//! The series is summed to \f$\varepsilon\f$ INTERNALLY, per LMultiplet pair (magnitude screening -- THERE IS NO
//! CUT); the caller supplies only the cell \a A and the Bloch-phase oracle \a phase.  Hermitian
//! (\c chmat_t); real at \f$\Gamma\f$ (all phases 1 \f$\Rightarrow\f$ zero imaginary part).
//!
//! \c Make prefix / not self-caching: like the other 1E builders, these are the single-shot producers behind
//! the GPW orbital IBS's 1E integrals (its cached \c Overlap()/\c Kinetic() in the parent's cache; \c MakeNuclear() uncached, the Ven term
//! holding the one copy: doc/IntegralCacheOwnershipPlan.md S4).  The \a (phase,A) arguments mark these as the lattice (periodic) forms.
class LatticeSum1E
{
public:
    virtual ~LatticeSum1E() = default;
    //! \brief The Bloch phase of an INTEGER cell offset \f$n\f$: \f$e^{ik\cdot R_n}\f$.  The k-CONVENTION stays
    //! entirely on the lattice/GPW side (the caller supplies this closure); the molecular side only ever asks
    //! "what is the phase of offset \f$n\f$" for the offsets it enumerates internally (a pre-built
    //! \c (Rs,phases) pair cannot work: the offsets are magnitude-screened per pair, never a fixed
    //! caller-visible set).  \f$\Gamma\f$ = the constant 1.
    //! CALLED ONCE PER OFFSET, NOT PER (pair, offset) (lane A 2026-11-22): the closure stays the interface, but the kernel tabulates it
    //! itself on the bounding box of the offsets its own task list (or memo) actually touches, and the sweep reads the table.  The table
    //! is \c PhaseTable in the MnD evaluator (\c PG_Cart_MnD/Evaluator.C, beside the integrate-back memo); its users are the collocation
    //! (\c CollocateDensityFolded, one table per k-term), the memo replay of \c IntegratePotential, and the folded jet walks
    //! (\c IntegratePotentialPullbackFolded / \c VirialFolded, via \c TermPhases).  The closure is an exp per call, so asking it per
    //! (pair, offset) was ~0.6 s a gather replay on NaF q9 k222.
    using cellphase_t = std::function<dcmplx(const ivec3_t& n)>;

    //! \f$S_{ij}=\sum_R e^{ik\cdot R}\langle\chi_i|\chi_j(\cdot-R)\rangle\f$ (normalised), summed to
    //! \f$\varepsilon\f$ internally per LMultiplet pair.
    //! The family of scalar functions a Gaussian basis can integrate analytically (\c Math::CartGaussian).
    using GaussianFunction=Math::CartGaussian;

    virtual chmat_t MakeOverlap(const cellphase_t& phase, const UnitCell& A) const = 0;

    //! \brief The lattice-summed overlap of every basis function with ONE Gaussian function \a g:
    //! \f$b_i=\sum_n \mathrm{phase}(n)\,\langle\chi_i|\,g(\cdot-C-R_n)\,\rangle\f$ -- the vector (\f$n\f$)
    //! analogue of the matrix \c MakeOverlap, with \a g standing in the \f$\chi_j\f$ slot; the same internal
    //! per-(\f$\chi_i\f$, \a g) magnitude-screened enumeration.  \f$\chi_i\f$ carries its usual
    //! normalisation; \a g is integrated RAW (its scale is in \c terms).
    virtual cvec_t MakeOverlap(const cellphase_t& phase, const UnitCell& A,
                               const GaussianFunction& g) const = 0;
    //! \brief The FINITE (home-term-only) overlap \f$b_i=\langle\chi_i|g\rangle\f$ -- the molecule/box limit
    //! (no lattice), used by the finite-mode KB assembly and any finite \f$\langle\chi|g\rangle\f$ consumer.
    virtual cvec_t MakeOverlap(const GaussianFunction& g) const = 0;
    //! \brief The lattice-summed overlap of TWO caller functions, \f$\sum_n\mathrm{phase}(n)\,\langle g|\,h(\cdot-R_n)\rangle\f$,
    //! both integrated RAW -- the engine's own 2-centre kernel and magnitude-screened enumeration; this basis's
    //! functions do not enter.  What an atom-centred set's own Bloch metric is made of (doc/HubbardProjectorPlan.md
    //! D3): asked of the block because the kernel is the engine's and the k convention is the lattice side's.
    virtual dcmplx MakeOverlap(const cellphase_t& phase, const UnitCell& A,
                               const GaussianFunction& g, const GaussianFunction& h) const = 0;
    //! The FINITE \f$\langle g|h\rangle\f$ (home-only mode).
    virtual double MakeOverlap(const GaussianFunction& g, const GaussianFunction& h) const = 0;
    //! \f$\langle p^2\rangle_{ij}=\sum_R e^{ik\cdot R}\langle\chi_i|-\nabla^2|\chi_j(\cdot-R)\rangle\f$ (NO 1/2 --
    //! the Hamiltonian applies it, matching \c Integrals_Kinetic).
    virtual chmat_t MakeKinetic(const cellphase_t& phase, const UnitCell& A) const = 0;

    //! \brief THE DERIVATIVES of \c MakeOverlap(phase,A) and \c MakeKinetic(phase,A), beside them (GeometryOptimizationPlan §13.2;
    //! doc/Records/CellHalf_Design.md §5; the user's 2026-11-08 / 2026-11-10 "derivative beside" rulings).  For the Hermitian adjoint
    //! \f$\bar A\f$ (this block's order) of \f$E=\mathrm{Re\,Tr}(\bar A^\dagger M)\f$, at fixed \f$\bar A\f$ and fractional k -- given as its
    //! PAIR WEIGHTS \a w, \f$w_{ij}(n)=\mathrm{Re}(\bar A_{ij}^*e^{ik\cdot R_n})\f$ or a fold's sum of them (qchem.BasisSet.PairWeights; user
    //! rulings 2026-12-19, V-BLOCK-DENSITY-SEAL: the walk reads no D and no k):
    //! \c gradient[c] = \f$\partial E/\partial R_c\f$ per site of \a st, and \c virial = \f$V_{ab}=\sum_X(\partial E/\partial X_a)X_b\f$
    //! over every UNFOLDED centre \f$X\f$ (each image of each function), i.e. \f$\partial E/\partial\varepsilon_{ab}\f$ under the
    //! homogeneous strain of cell and atoms.  ONE walk fills both: the image list and screen are the energy series' own.
    //! THROWS on a mismatched adjoint or a missing structure (a broken invariant: the term above checked its block first).
    struct GeometryPullback { rvec3vec_t gradient; rmat3d_t virial; };
    virtual GeometryPullback MakeLatticeOverlapPullback(const PairWeights& w, const UnitCell& A, const Structure* st) const = 0;
    virtual GeometryPullback MakeLatticeKineticPullback(const PairWeights& w, const UnitCell& A, const Structure* st) const = 0;
    //! \brief The overlap's VALUE at pair weights, an image sum: \f$\sum_{i\le j}(2-\delta_{ij})\sum_n w_{ij}(n)\,S_{ij}(n)\f$ over the same series
    //! \c MakeOverlap phases.  For one Bloch block's weights it is \f$\mathrm{Re\,Tr}(D^\dagger S_k)\f$ (a re-ordered sum); for a fold, the sum
    //! over the folded blocks.  CLIENT: the GPW short local PP's strain derivative (its \f$\bar v\,\mathrm{Tr}(DS)\f$ part).
    virtual double MakeLatticeOverlapTrace(const PairWeights& w, const UnitCell& A) const = 0;
    //! \f$\sum_R e^{ik\cdot R}\langle\chi_i|\sum_c -Z_c/|r-R_c|\,|\chi_j(\cdot-R)\rangle\f$ over the atoms of \a cl.
    virtual chmat_t MakeNuclear(const cellphase_t& phase, const UnitCell& A, const Structure* cl) const = 0;

    //! \brief The lattice-summed matrix of a per-atom LOCAL Gaussian(-polynomial) operator placed at every atom
    //! of \a cl: \f$\langle\chi_i^k|\sum_a g_a|\chi_j^k\rangle=\sum_R e^{ik\cdot R}\sum_a\langle\chi_i|g_a|
    //! \chi_j(\cdot-R)\rangle\f$, the analytic 3-centre (\c Overlap3C) MATRIX sibling of the 2-centre
    //! \c MakeOverlap(g) VECTOR -- \a g stands in an operator slot BETWEEN the two orbitals (a multiplicative
    //! local potential), not the \f$\chi_j\f$ slot.  \a opForZ supplies the operator's \f$\{\alpha,\text{terms}\}\f$
    //! for a nuclear species \a Z (the impl centres it at each atom).  For a COMPACT operator (Gaussian tail,
    //! e.g. the short-range local pseudopotential) an image-atom operator is negligible (\f$e^{-|cell|^2/2r^2}\f$),
    //! so only home-cell atoms are placed -- like \c MakeNuclear, but here that is exact by construction.  The
    //! \f$\chi_i,\chi_j\f$ enumeration reuses the pair magnitude screen (an operator far from a screened-in pair
    //! contributes \f$\approx0\f$ via \c Overlap3C).  Hermitian; real at \f$\Gamma\f$.
    virtual chmat_t MakeLocalGaussian(const cellphase_t& phase, const UnitCell& A, const Structure* cl,
                                      const std::function<GaussianFunction(int Z)>& opForZ) const = 0;
    //! \brief The FINITE (home-term-only) \f$\langle\chi_i|\sum_a g_a|\chi_j\rangle\f$ -- the molecule/box limit
    //! (no lattice), the sibling of the finite \c MakeOverlap(g) used by the home-only GPW mode.
    virtual chmat_t MakeLocalGaussian(const Structure* cl,
                                      const std::function<GaussianFunction(int Z)>& opForZ) const = 0;
    //! \brief THE DERIVATIVES of the lattice \c MakeOverlap(phase,A,g) vector and \c MakeLocalGaussian(phase,A,cl,opForZ) matrix, beside
    //! them (GeometryOptimizationPlan §13.2; the user's 2026-11-08 "derivative beside" ruling): the GPW PP force and virial (lane B 2026-11-19).
    //! Same contract as \c MakeLatticeOverlapPullback: \c gradient per site of \a st, \c virial over every UNFOLDED centre, at fixed adjoint
    //! and fractional k, the image lists and screens the energy's own.  For the vector, \f$E=\mathrm{Re}\sum_i\bar u_i^*\,b_i\f$ with \a g
    //! sitting on site \a gSite of \a st (every image of \a g moves with it); for the matrix, \f$E=\mathrm{Re\,Tr}(\bar A^\dagger M)\f$ with
    //! each operator image on its atom.  THROW on a mismatched adjoint, a stray centre or a missing structure.
    virtual GeometryPullback MakeLatticeOverlapPullback(const cellphase_t& phase, const UnitCell& A, const GaussianFunction& g, size_t gSite,
                                                        const cvec_t& ubar, const Structure* st) const = 0;
    //! (the matrix's adjoint as its pair weights \a w, as \c MakeLatticeOverlapPullback's)
    virtual GeometryPullback MakeLatticeLocalGaussianPullback(const PairWeights& w, const UnitCell& A, const Structure* cl,
                                                              const std::function<GaussianFunction(int Z)>& opForZ) const = 0;
    //! \brief RIGOROUS: the summed magnitude the \a K series of this basis drops over \a A at the screen \a eps (\c DroppedSeries has the
    //! derivation).  Asked at a TRIAL eps, not the bound one: the setup sizes \c screenEps with it before the run's basis is built.
    virtual DroppedSeries DroppedSeriesBound(SeriesKernel K, const UnitCell& A, double eps) const = 0;
    //! \brief Announce this basis's lattice-sum ECONOMY (console + the run report's \c grids.latticeSums):
    //! \f$\alpha_{\min/\max}\f$, the magnitude-screen \f$\varepsilon\f$ values in effect, and the
    //! worst-pair (diffuse x diffuse) reach with its \c LatticePointsInSphere count over \a A -- the numbers that
    //! JUMP when diffuse functions are added, so a runtime blow-up comes with its own explanation
    //! (doc/GPWPlan1.md).  The OWNER of the screens reports (no eps leaks through the face); default no-op
    //! for bases with no lattice economy to describe.
    virtual void EmitLatticeSumReport(const UnitCell& /*A*/) const {}
};


//! \brief THE REAL-SPACE GRID SEAM: Bloch orbitals at points, density collocation onto a multigrid
//! ladder, and the integrate-back adjoint.
//!
//! Segregated 2026-09-08 -- this is the (integration grid) x (fit basis) axis pair (doc/Pins.md pin 2),
//! not a 1E integral, and it is the same concern the Hamiltonian-side `DensitySampler` engine owns from
//! the other end (doc/CleanupCandidates.md R1.0e).  ⚠ The two are DELIBERATELY not merged yet: they are
//! opposite ends of one seam and moving both at once makes neither reviewable.
class LatticeCollocation
{
public:
    virtual ~LatticeCollocation() = default;
    //! Same Bloch-phase oracle as \c LatticeSum1E::cellphase_t (one convention, named once there).
    using cellphase_t = LatticeSum1E::cellphase_t;
    //! \brief The BLOCH ORBITALS ON A POINT SET: \f$\Phi_{qi}=\chi^k_i(r_q)=\sum_R\mathrm{phase}(R)\,
    //! \chi_i(r_q-R)\f$ -- the \f$\Phi\f$ table the atom-centred XC quadrature runs on, and the point-value
    //! sibling of the MATRIX lattice sums above (same internal, magnitude-screened offset enumeration; THERE
    //! IS NO CUT).  \a Phi is resized to (\a pts.size() x \c GetNumFunctions()).
    //!
    //! WHY THIS LIVES HERE rather than in the periodic caller (2026-08-20).  \c GPW_Evaluator::Eval used to
    //! run the image sum ITSELF, calling the basis once per lattice image per mesh point.  Two things follow
    //! from that placement, and both are defects of the SEAM, not of the caller:
    //!   1. a TRANSFORMED basis (the spherical lattice view) then applies its cart->sphere transform ONCE PER
    //!      IMAGE, where the transform is LINEAR and one per POINT would do -- \f$\sum_R\phi_R T^{\!\top}v_R
    //!      = T^{\!\top}\sum_R\phi_R v_R\f$.  The caller cannot fix this: it holds an ABSTRACT basis and
    //!      cannot know a transform is hiding inside.  Summing on THIS side of the seam, before any view
    //!      wraps it, is the only placement where the identity is available.
    //!   2. the caller's image list is necessarily GLOBAL -- sized by the most DIFFUSE function in the basis
    //!      -- so every image paid a sweep over every function, including tight ones that cannot reach.  The
    //!      per-function reach is data only this side owns, which is the same argument the file header makes
    //!      for the matrix enumerations.
    //!
    //! A POINT SET, not a point, for two reasons: the per-point OUTPUT allocation amortises into one table
    //! (the caller's per-point \c cvec_t and a transformed view's per-IMAGE temporary both disappear); and it
    //! is the seam the \f$\Phi\f$-SPARSITY increment extends (batching
    //! the mesh with a per-batch significant-function list makes every \f$\Phi\f$-shaped cost
    //! \f$O(n_{pts}n_{sig}^2)\f$ -- doc/OpenWork.md Step 3).  Callers wanting one point pass a size-1 set.
    //! The loop order is POINT-outer / offset-inner, matching what the caller did, so the untransformed
    //! (Cartesian) result is BIT-IDENTICAL to the old path; only a transformed view's result moves, by the
    //! ~1e-16 of summing before transforming instead of after.
    virtual void BlochPointValues(const rvec3vec_t& pts, const cellphase_t& phase, const UnitCell& A,
                                  mat_t<dcmplx>& Phi) const = 0;
    //! \brief ITS GRADIENT, beside it (lane S 2026-12-01; the "derivative beside" ruling of 2026-11-08): \f$G_a(q,i)=\sum_R
    //! \mathrm{phase}_R\,\partial_a\chi_i(r_q-R)\f$ over EXACTLY the images and per-function reach screens \c BlochPointValues sums, in its
    //! point-outer / offset-inner order, so \f$\nabla\Phi\f$ is the derivative of the \f$\Phi\f$ the run uses (a function the value screen
    //! drops at a point carries no gradient there either).  CLIENT: the δ fit's GGA \f$\nabla\Phi\f$ tables (\c DeltaFit_IBS).
    virtual void BlochPointGradients(const rvec3vec_t& pts, const cellphase_t& phase, const UnitCell& A,
                                     std::array<mat_t<dcmplx>,3>& G) const = 0;
    //! \brief The SAME sum before the phases: every nonzero image value \f$\chi_i(r_q-R)\f$ that \c BlochPointValues adds, in its
    //! order, so \c PointImages::Bloch at the phases of any k reproduces \c BlochPointValues at that k BIT FOR BIT.  k-independent:
    //! one record serves every k-block over this basis (the shared δ-fit \f$\Phi\f$, lane S 2026-11-19).
    virtual PointImages MakePointImages(const rvec3vec_t& pts, const UnitCell& A) const = 0;
    //! \brief How far from its centre this basis's IMAGE-TAIL screen keeps an image (the largest per-function reach), or 0 under the
    //! pointwise 1e-10 floor, whose \c sqrt(-ln 1e-10/alpha) enumerations already cover it.  CLIENT: an evaluator that lists its own
    //! images (\c GPW_Evaluator) widens its list to this, so the screen -- not the list -- decides what is summed (lane S 2026-12-14).
    virtual double ImageScreenReach() const = 0;
    //! \brief The SAME sum before the phases for \c BlochPointGradients: one k-independent record per Cartesian direction, so
    //! \c PointImages::Bloch of each at any k's phases is that direction's table BIT FOR BIT (the GGA \f$\nabla\Phi\f$ shared across k, lane S
    //! 2026-12-01).
    virtual std::array<PointImages,3> MakePointGradientImages(const rvec3vec_t& pts, const UnitCell& A) const = 0;
    //! \brief THE DERIVATIVE of a point-set quadrature over \c BlochPointValues, beside it (GeometryOptimizationPlan §13.2; the user's
    //! 2026-11-08 "derivative beside" ruling; lane B 2026-11-19): for \f$E=\sum_q c_q\,\mathrm{Re}\sum_{ij}D_{ji}\overline{\Phi_{qi}}\Phi_{qj}\f$
    //! (= Re Tr(D M), M the point-set matrix a quadrature with weights x field \a c assembles) at FIXED \a c and Hermitian \a D:
    //!   - \c gradient: per site of \a st, \f$\partial E/\partial R\f$ with the BASIS CENTRES moving (every image of each function) and the points
    //!     FIXED;
    //!   - \c moment: \f$\sum_C(\partial E/\partial C)\otimes(C-r_q)\f$ over every unfolded centre C (each image) at each point -- origin-free;
    //!   - \c perPoint: \f$\partial E/\partial r_q\f$ with the centres fixed (= \f$c_q\nabla\rho_q\f$).
    //! An atom-centred quadrature whose points ride their owners combines them: the owner gains \c perPoint, and the strain derivative of
    //! the block is \c moment \f$+\sum_q\f$ perPoint\f$_q\otimes(X_{owner}-r_q)\f$.  Contracted in place (no \f$\nabla\Phi\f$ table: rutile's would
    //! be ~1 GB), on \c BlochPointValues' own images and screens.  CLIENT: the δ XC quadrature's pullback on the Becke mesh.
    struct PointPullback { rvec3vec_t gradient; rmat3d_t moment; rvec3vec_t perPoint; };
    virtual PointPullback BlochPointPullback(const rvec3vec_t& pts, const rvec_t& c, const chmat_t& D, const cellphase_t& phase,
                                             const UnitCell& A, const Structure* st) const = 0;
    //! \brief THE k-FOLD of \c BlochPointPullback (user ruling 2026-11-22 "yes"): the SUM over several blocks of this basis, each its own
    //! (D, phase), with the functions' values and gradients at each (point, image) evaluated ONCE for all of them.  One term is
    //! \c BlochPointPullback exactly.
    virtual PointPullback BlochPointPullbackFolded(const rvec3vec_t& pts, const rvec_t& c,
                                                   const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                                   const UnitCell& A, const Structure* st) const = 0;
    //! \brief THE GGA SIBLING of \c BlochPointPullback (GGA stage 5c, lane S 2026-11-28; the molecular form is
    //! \c BasisSet::CentreAdjoint::AdjointGGA): the same three results for
    //! \f$E=\sum_q\left[c_q\,\rho(r_q)+\mathbf b_q\cdot\nabla\rho(r_q)\right]\f$, \f$\rho=\mathrm{Re}\sum_{ij}D_{ij}\overline{\Phi_{qj}}\Phi_{qi}\f$, at
    //! FIXED \a c, \a b and Hermitian \a D.  With \f$z_i=\sum_jD_{ij}\overline{\Phi_j}\f$ and \f$y_i=\sum_jD_{ij}\overline{\mathbf b\cdot\nabla\Phi_j}\f$,
    //! each (point, image k, function i) carries
    //! \f[ \mathbf g=2\,\mathrm{Re}\!\left[(c_qz_i+y_i)\,e_k\right]\nabla\chi_i+2\,\mathrm{Re}\!\left[z_i\,e_k\right](\nabla\nabla\chi_i)\,\mathbf b_q, \f]
    //! \f$e_k\f$ the image's phase, used exactly as \c BlochPointPullback's \f$w\nabla\chi_i\f$.  At \a b = 0 it is \c BlochPointPullback.
    virtual PointPullback BlochPointPullbackGGA(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b, const chmat_t& D,
                                                const cellphase_t& phase, const UnitCell& A, const Structure* st) const = 0;
    //! \brief THE k-FOLD of \c BlochPointPullbackGGA (the PBE row's "k-folded GGA pullback", lane S 2026-11-29), as \c BlochPointPullbackFolded
    //! is of \c BlochPointPullback: the SUM over several blocks of this basis, each its own (D, phase), at ONE field \a c, \a b (one spin's
    //! {v, w}), with the functions' values, gradients and Hessian products at each (point, image) evaluated ONCE for all of them.  One term
    //! is \c BlochPointPullbackGGA exactly.
    virtual PointPullback BlochPointPullbackGGAFolded(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b,
                                                      const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                                      const UnitCell& A, const Structure* st) const = 0;

    //! \brief ANALYTIC per-pair density collocation on a MULTI-GRID ladder (CP2K GPW / Quickstep): the grid
    //! density \f$\rho(r)=\sum_{ij}\sum_{R}\,\mathrm{Re}[D_{ij}e^{-ik\cdot R}]\,\chi_i(r)\chi_j(r-R)\f$ --
    //! the cell-periodic density of the Bloch orbital products \f$\chi_i^k\overline{\chi_j^k}\f$ -- with each
    //! (pair, cross-cell offset \f$R\f$) term evaluated ANALYTICALLY on its compact exp-tail box and
    //! MODULO-WRAPPED onto the grid.  The offsets are magnitude-screened (no hard \c Rcut, no Gibbs ringing);
    //! the wrap IS the image sum.  Density-matrix driven, so \f$\int\rho=\mathrm{Tr}(DS^k)\f$ (\f$S^k\f$ the
    //! screened-complete Bloch overlap).  MULTI-GRID (CP2K \c REL_CUTOFF): \a ecut_L[0] is the RESOLUTION
    //! REFERENCE (the charge-calibrated density grid); the remaining levels are conventionally coarser in
    //! descending order, and the ladder MAY append one FINER completion rung at
    //! \c GPWTolerances::relCutoffSafety \f$\cdot\f$\a ecut_L[0] (level selection is order-free; doc/GPWPlan.md 0b') --
    //! \a N_L[L] the level's grid divisions of cell \a A (raster \f$r=A(idx/N)\f$), \a ecut_L[L] its cutoff;
    //! each pair is collocated on the COARSEST level that still resolves its product exponent
    //! \f$\alpha_i+\alpha_j\f$ (the internal assignment -- primitives stay encapsulated), so diffuse pairs live
    //! on small coarse grids: \f$O(n^2N_{pts}^{fine})\to O(\sum_L\mathrm{pairs}(L)N_{pts}(L))\f$.  Returns one
    //! grid density per level (the caller FFTs each and combines \f$\tilde\rho\f$ nested in G-space).  Because
    //! the collocation is analytic (never a sampled orbital), a diffuse pair on its matched coarse grid is
    //! accurate -- the sampling multigrid's fatal aliasing is absent by construction.  \f$K=1\f$ = single grid.
    //! \a relFieldSharp: the RELATIVE rule's field-sharpness floor \f$\beta\f$ (Ha-exponent units) -- the
    //! collocated field's own core exponent the pair->level assignment must resolve.  <0 (default) = the
    //! historical rule \f$\beta=\tfrac23\alpha_{\max}\f$ (\f$V_{xc}\sim\rho^{1/3}\f$; GPW_FIELDSHARP
    //! overrides the 2/3); 0 = pair-only routing (the raster serves the SMOOTHING Hartree solve only --
    //! RasterFields::HartreeOnly, the Becke-XC partner); >0 = an explicit floor.
    //! \a screener: the TOLERANCE POLICY that sizes every collocation box and kills a (pair, offset) term
    //! whole -- \c DAwareScreener (this tree's default) or \c GeometryOnlyScreener (CP2K's rule).  Chosen
    //! once, at a high level, and passed down; the walk never branches on which rule answers
    //! (doc/OldPlans/ScreeningPlan.md).  ⚠ It MUST be the same screener the paired \c IntegratePotential gets, or
    //! the two directions truncate differently and stop being adjoints.
    virtual std::vector<rvec_t> CollocateDensity(const chmat_t& D, const cellphase_t& phase, const UnitCell& A,
                                                 const std::vector<ivec3_t>& N_L,
                                                 const std::vector<double>& ecut_L,
                                                 const LatticeScreener& screener,
                                                 double relFieldSharp=-1.0,
                                                 const StreamFold* fold=nullptr) const = 0;   //!< the client's stream fold (null = a free run)
    //! \brief The SAME collocation for the SUM of several Bloch blocks of this basis, in ONE box walk (the k-FOLD, lane A 2026-11-22):
    //! \f$\sum_b\rho[D^b,k_b]\f$, with the blocks' coefficients summed per (pair, offset) into the real-space density matrix
    //! \f$P_{ij}(R)=\sum_b\mathrm{Re}[D^b_{ij}e^{-ik_b\cdot R}]\f$ before the walk, so its cost is one block's whatever the k mesh.
    //! \a terms: each block's D (BZ weight included) and its offset phase.  One term IS \c CollocateDensity, bit for bit.
    virtual std::vector<rvec_t> CollocateDensityFolded(const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms, const UnitCell& A,
                                                       const std::vector<ivec3_t>& N_L,
                                                       const std::vector<double>& ecut_L,
                                                       const LatticeScreener& screener,
                                                       double relFieldSharp=-1.0,
                                                       const StreamFold* fold=nullptr) const = 0;   //!< as on CollocateDensity

    //! \brief The collocation ADJOINT (integrate-back): the KS block \f$h_{ij}=\langle\chi_i^k|V|\chi_j^k\rangle
    //! =\sum_R e^{ik\cdot R}\,w_L\sum_{\text{box}}\chi_i(r)\chi_j(r-R)V(r)\f$, per (pair, offset) on the SAME
    //! compact exp-tail box + modulo-wrap + level assignment as \c CollocateDensity -- so it is the EXACT
    //! adjoint (variational: \f$\int\rho V=\mathrm{Tr}(Dh)\f$ to machine precision).  \a V_L[L] is the real-space
    //! potential on level \f$L\f$'s grid (the caller restricts \f$\tilde V\f$ to each level's \f$\{G\}\f$ --
    //! a SPECTRAL low-pass, no ringing); \f$w_L=\Omega/N_{pts}(L)\f$ is internal.  Only \f$V\f$ is sampled
    //! (weighted by the analytic Gaussians), never the sharp orbital product -> accurate on the matched coarse
    //! grid.  Hermitian; real at \f$\Gamma\f$.
    //! \a relCutoffScale STIFFENS the pair->level requirement for SHARP fields (default 1 = the smooth-field
    //! calibration).  The energy error of a (pair x field) product decays with the SUM of both spectra: for the
    //! smooth \f$V_H/V_{xc}\f$ the field decays like the density, but the LOCAL PSEUDOPOTENTIAL is spectrally
    //! BROAD, so its integrate-back must place each pair on a finer level (~6x) -- while the ultra-diffuse
    //! pairs still fall to deep coarse levels (their own spectra kill the field's tail).
    //! \a screener: the TOLERANCE POLICY, as on \c CollocateDensity -- and it MUST be the same screener
    //! that collocated \a screenD, or the two directions truncate differently and stop being adjoints.
    //! \a screenD: OPTIONAL density-magnitude screen -- the WEIGHTS the \a screener rules on (the policy is
    //! \a screener's, the numbers are this one's).  When the caller supplies the density matrix whose field
    //! \a V_L is being integrated, each (pair, image) term is kept exactly when \c CollocateDensity of that
    //! density keeps it, so the collocate/integrate ADJOINT is exact on the shared truncated operator and the
    //! sweep only touches terms the density resolves (the CP2K eps/|coef| radii).  \c nullptr = NO weight
    //! information, which the walk presents to the screener as a unit weight -- i.e. every rule then answers
    //! with its floor, which is what the STATIC sharp-field sweeps (local PP, \a staticField) have
    //! always done.  Density language only: this face already speaks \c chmat_t densities.
    //!
    //! ⚠ THE TWO DIRECTIONS DO NOT SCREEN ON THE SAME QUANTITY, and that is deliberate (doc/OldPlans/ScreeningPlan.md
    //! §2, kept as-is 2026-09-04).  Collocating, the weight is the SIGNED
    //! \f$c_{ij}=\mathrm{fold}\cdot\mathrm{Re}[D_{ij}e^{-ikR}]\f$, because there it IS the scatter weight.
    //! Gathering, it is the MAGNITUDE \f$\mathrm{fold}\cdot|D_{ij}|\f$, because this direction's term is
    //! \f$e^{ikR}B_{ij}\f$ -- whose size is \f$|B|\f$ however the phase is oriented -- and screening it on a
    //! real part is the 4.1 Ha shifted-MP defect (at quarter-integer \f$k\f$ every odd-offset term was
    //! discarded and \f$H\f$ came out exactly real).  \f$|D|\ge|\mathrm{Re}[De^{-ikR}]|\f$, so the gather's
    //! tolerance is the TIGHTER one and its kept set is a SUPERSET of the scatter's: at general \f$k\f$ the
    //! "identical active set" above is exact only up to that asymmetry.  Unifying the two is a separate,
    //! gated change -- it moves numbers -- and is NOT what the screener seam did.
    //! \a absRelCutoff selects the pair->level assignment rule: \c 0 (default) = the RELATIVE smooth-field
    //! rule (\c GPWTolerances::relCutoffSafety \f$\cdot e_{cut}^{ref}(\alpha_i+\alpha_j)/2\alpha_{\max}\f$ -- MUST match
    //! \c CollocateDensity's assignment so collocate/integrate stay exact adjoints); \f$>0\f$ = the ABSOLUTE
    //! rule \f$e_{cut}\ge\f$ \a absRelCutoff \f$\cdot(\alpha_i+\alpha_j)\f$ (Ha per unit pair exponent --
    //! CP2K's \c gaussian_gridlevel \c REL_CUTOFF, its keyword is Ry = 2x this).  The absolute rule bounds
    //! every pair's spectral tail by \f$e^{-\kappa/2}\f$ INDEPENDENT of the field's sharpness, which is what
    //! makes a STATIC sharp field (the local PP) integrable to fixed precision with no cancellation partner
    //! (doc/GPWPlan.md 0e-PP): \f$\kappa=30\f$ Ha \f$\Rightarrow e^{-15}\f$.
    //! \a fieldSharpness (\f$\beta\f$, Ha-exponent units) is the COLLOCATED field's own spectral sharpness,
    //! added to the pair exponents in the absolute rule (\f$e_{cut}\ge\kappa(\alpha_i+\alpha_j+\beta)\f$).  For
    //! the erf-softened Coulomb local-PP long tail \f$\beta=1/(2r_{loc}^2)\f$; it lifts a DIFFUSE pair against a
    //! SHARP PP well off the coarse levels that cannot resolve the well (doc/GPWPlan1.md 4b).  0 for smooth fields.
    //! \a relFieldSharp: the RELATIVE rule's \f$\beta\f$ floor, as on CollocateDensity (must MATCH the
    //! collocation's value so collocate/integrate stay exact adjoints on the same level assignment).
    //! \a staticField: OPTIONAL static-external-field routing (\c StaticFieldRoute: the field's \f$\beta\f$, which this face otherwise
    //! never sees), overriding the internal rule for every PrimitivePair.  With it the stream cache is bypassed (its streams were built at
    //! the internal rule's levels); the phase-independent memo still applies.
    virtual chmat_t IntegratePotential(const std::vector<rvec_t>& V_L, const cellphase_t& phase, const UnitCell& A,
                                       const std::vector<ivec3_t>& N_L,
                                       const std::vector<double>& ecut_L,
                                       const LatticeScreener& screener, double absRelCutoff=0.0,
                                       const chmat_t* screenD=nullptr, double fieldSharpness=0.0,
                                       double relFieldSharp=-1.0,
                                       const StaticFieldRoute* staticField=nullptr,
                                       const StreamFold* fold=nullptr) const = 0;   //!< the client's stream fold (null = a free run; static sweeps ignore it)
    //! \brief THE DERIVATIVE of \c IntegratePotential beside it (GeometryOptimizationPlan §13.2; the user's 2026-11-08 pre-approval):
    //! \f$G_A=\partial_{R_A}\mathrm{Re}\,\mathrm{Tr}(D\,h[V])\f$ at FIXED level fields \a V_L and FIXED Hermitian \a D, for the KS gather's
    //! call (no D screen, the relative rule, \a relFieldSharp), one entry per site of \a st, both the bra's atom and the ket image's moving.
    //! So for a field V = δE/δρ held on the levels, the term's force is \f$-G\f$ summed over the blocks.  The jet twin of the reference box
    //! walk on the SAME task list and screens (never the stream fold).  CLIENT: the GPW 3-centre tensors' \c applyAdjointPullback.
    //! \a staticField: the static-field routing of that gather (\c IntegratePotential's), so the pullback walks the levels that gather used
    //! (the long-range local PP's custom ladder; lane B 2026-11-19); null = the relative rule.
    virtual rvec3vec_t IntegratePotentialPullback(const std::vector<rvec_t>& V_L, const chmat_t& D, const cellphase_t& phase,
                                                  const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                  const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                                  double relFieldSharp, const Structure* st,
                                                  const StaticFieldRoute* staticField=nullptr) const = 0;
    //! \brief THE STRAIN DERIVATIVE of \c IntegratePotential beside its pullback (doc/Records/CellHalf_Design.md §5; lane H 2026-11-11):
    //! \f$V_{ab}=\partial\,\mathrm{Re}\,\mathrm{Tr}(D\,h[V])/\partial\varepsilon_{ab}\f$ at FIXED level fields \a V_L (per raster index) and FIXED
    //! Hermitian \a D, the centres, images and raster strained together: the moment of the jets plus the raster weight's dilation.  The
    //! jet twin of the reference box walk on the SAME task list and screens, as the pullback.  CLIENT: the GPW 3-centre tensors'
    //! \c applyAdjointVirial (the orbital side of a fitted term's virial).  \a staticField: as the pullback's.
    virtual rmat3d_t IntegratePotentialVirial(const std::vector<rvec_t>& V_L, const chmat_t& D, const cellphase_t& phase,
                                              const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                              const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                              double relFieldSharp, const StaticFieldRoute* staticField=nullptr) const = 0;
    //! \brief THE k-FOLDS of the two above (user ruling 2026-11-22 "yes"): the SUM over several blocks of this basis, each its own
    //! (D, phase), in ONE jet walk (the k-dependence is only in the pair's weight).  One term is the single-block call exactly.
    virtual rvec3vec_t IntegratePotentialPullbackFolded(const std::vector<rvec_t>& V_L, const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                                        const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                        const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                                        double relFieldSharp, const Structure* st,
                                                        const StaticFieldRoute* staticField=nullptr) const = 0;
    virtual rmat3d_t IntegratePotentialVirialFolded(const std::vector<rvec_t>& V_L, const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                                    const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                    const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                                    double relFieldSharp, const StaticFieldRoute* staticField=nullptr) const = 0;
    //! \brief The two above on the density's PAIR WEIGHTS \a w (V-BLOCK-DENSITY-SEAL, user rulings 2026-12-19): one block's
    //! \f$\mathrm{Re}[\bar D_{ij}e^{ik\cdot R_n}]\f$ or a fold's sum, so the walk reads no D and no k.  CLIENT: the static terms' walks (the
    //! long-range local PP); the (D, phase) forms above stay for the readers that still hold a lent D (the Hartree fold, the XC raster).
    virtual rvec3vec_t IntegratePotentialPullback(const std::vector<rvec_t>& V_L, const PairWeights& w,
                                                  const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                  const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                                  double relFieldSharp, const Structure* st,
                                                  const StaticFieldRoute* staticField=nullptr) const = 0;
    virtual rmat3d_t IntegratePotentialVirial(const std::vector<rvec_t>& V_L, const PairWeights& w,
                                              const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                              const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                              double relFieldSharp, const StaticFieldRoute* staticField=nullptr) const = 0;
    //! \brief The gather's VALUE at pair weights, an image sum: \f$\sum_{i\le j}(2-\delta_{ij})\,(\Omega/N_l)\sum_n w_{ij}(n)\,B_{ij}(n)\f$, the
    //! \f$B_{ij}(n)\f$ the very numbers the static-field gather (\c IntegratePotential, no D screen, no stream fold) phases into h.  For one
    //! Bloch block it is \f$\mathrm{Re\,Tr}(D^\dagger h[V])\f$ (a re-ordered sum); for a fold, the sum over the folded blocks of ONE gather.
    //! CLIENT: the GPW long-range local PP's pullback and virial (its field-derivative gathers).
    virtual double IntegratePotentialTrace(const std::vector<rvec_t>& V_L, const PairWeights& w,
                                           const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                           const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                           double relFieldSharp, const StaticFieldRoute* staticField=nullptr) const = 0;

    //! \brief The DENSITY route's per-pair level assignment: the level \c CollocateDensity and the KS \c IntegratePotential (the relative
    //! rule, no \a absRelCutoff, no \a staticField) send function pair \f$(i,j)\f$ to at \a ecut_L and \a relFieldSharp, row-major
    //! \f$[i\cdot n+j]\f$, BOTH triangles filled.  A query, never a write: the collocation's own rule, answered.
    //! WHY ON THE FACE (lane A 2026-11-26; controller approval of the user's ruling "Auto, with B as the fallback"): the uniform XC's
    //! \c XCRungFeed::PairsOnL0 route collocates ONLY the completion rung's pairs a second time, onto L0's raster, by masking \f$D\f$ to
    //! them -- and which pairs those are is this rule, kept inside the implementer until now.  A per-level memo cannot stand in for it:
    //! the collocation cannot be asked for some levels only.  CLIENT: \c GPW_Evaluator's raw XC closures.
    virtual std::vector<size_t> DensityPairLevels(const std::vector<double>& ecut_L, double relFieldSharp) const = 0;
};


//! \brief THE TRANSITION COLLOCATION (doc/LinearResponsePlan.md §3d B1) -- a capability of its own, cross-cast to.
//!
//! The Bloch-q transition density \f$\delta\rho(r)=\sum_{ij}\delta D_{ij}\chi_i^{k+q}(r)\overline{\chi_j^k(r)}\f$ of
//! one (k+q, k) block pair of the SAME lattice basis, and its exact adjoint.  Its own face (not new clauses on
//! \c LatticeCollocation) because it has its own client -- the linear response -- and every implementor of the
//! ground-state seam need not have it.
//!
//! THREE CONTRACTS, each forced by the response and each different from the ground-state seam:
//!  - the output is the PERIODIC PART \f$u=e^{-iq\cdot r}\delta\rho\f$ per ladder level, so FFT(u) is
//!    \f$\delta\rho(G+q)\f$ keyed by G;
//!  - the screen is GEOMETRY-ONLY -- no screener argument, no δD weight: the operator must be LINEAR, and the
//!    D-aware screen's absolute tolerance made the kernel scale-dependent (§3e);
//!  - NOTHING is folded or star-averaged, whatever symmetry the run imposed: a perturbation breaks the group.
//! \a q is fractional (reciprocal coordinates); the caller takes it from a \c MeshShift, which only the k-mesh
//! can build, so an off-mesh q is not expressible upstream.
class TransitionCollocation
{
public:
    virtual ~TransitionCollocation() = default;
    using cellphase_t = LatticeSum1E::cellphase_t;
    //! \f$u_L(r)\f$ on each ladder level.  \a dD is bra (k+q) rows x ket (k) columns, NOT Hermitian; \a ketPhase is
    //! the ket block's \f$e^{ik\cdot R_n}\f$.  At q = 0 with a Hermitian dD it is \c CollocateDensity's ρ (under
    //! a geometry-only screen).
    virtual std::vector<cvec_t> CollocateTransition(const mat_t<dcmplx>& dD, const cellphase_t& ketPhase, const rvec3_t& q,
                                                    const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                    const std::vector<double>& ecut_L, double relFieldSharp=-1.0) const = 0;
    //! The EXACT adjoint: \f$h_{ij}=\langle\chi_i^{k+q}|e^{iq\cdot r}v(r)|\chi_j^k\rangle\f$ for a periodic \a v_L on
    //! each level (bra x ket).  \f$\sum_{ij}\overline{\delta D_{ij}}h_{ij}=\sum_L w_L\sum_g\overline{u_L}v_L\f$ to rounding.
    virtual mat_t<dcmplx> IntegrateTransition(const std::vector<cvec_t>& v_L, const cellphase_t& ketPhase, const rvec3_t& q,
                                              const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                              const std::vector<double>& ecut_L, double relFieldSharp=-1.0) const = 0;
};


//! \brief THE T3 ROUTE-(b) STREAM FOLD capability (doc/SymmetryUpgradePlan.md §6b) -- OPTIONAL.
//!
//! Segregated 2026-09-08: both methods already carried DEFAULTS, i.e. an optional capability bolted onto
//! a face every implementor had to satisfy.  Its one client (`BasisSet/Lattice/Imp/BasisSet.C`) builds
//! the fold for the Γ block and never touches an integral, so it names THIS and cross-casts to it.
class StreamFoldable
{
public:
    virtual ~StreamFoldable() = default;
    //! \brief T3 route (b) STREAM FOLD (doc/SymmetryUpgradePlan.md §6b): fold the \f$(pair, R)\f$
    //! collocation/integrate-back terms under the IMPOSED crystal ops \f$\{W|\tau\}\f$.  With a non-empty
    //! fold, \c CollocateDensity scatters only orbit-REPRESENTATIVE terms, each weighted by its orbit
    //! multiplicity -- the returned per-level densities are the REDUCED pre-projection fields whose
    //! group-average (the caller's existing \c SymmetrizeGMap / \c SymmetrizeRaster sites) equals the full
    //! collocation of a group-symmetric \f$D\f$; and \c IntegratePotential gathers representative pairs
    //! only, filling the partner matrix elements by the representation transform
    //! \f$h_{i'j'}=\sigma\,h_{ij}\f$ (exact for a group-symmetric \f$V\f$ -- symmetrize \f$V\f$ FIRST, then
    //! call: that pairing is the exact derivative of \f$E[P\rho]\f$, the §6b adjoint).  IMPOSES §3: exact
    //! iff \f$D\f$ (and hence \f$V\f$) actually has the group -- policy-gated by the caller, never default.
    //! GENERAL k (T3.4): \a kFrac is the block's fractional crystal momentum; \a ops must be (a subset of)
    //! the LITTLE GROUP of \a kFrac (\c SpaceGroup::LittleGroupDirectOps -- the star bookkeeping stays with
    //! the group), and the implementation drops any op that moves \f$k\f$.  For little-group ops the replay
    //! multiplicities stay plain integers; \f$k\f$ enters only the edge factors
    //! \f$\zeta=\sigma\,e^{2\pi ik\cdot(L_j-L_i)}\f$ (the dead-pair rule and the \f$h_{i'j'}=\zeta h_{ij}\f$
    //! image fill).  Ops whose Cartesian action is not a signed axis permutation, or that fail to map the
    //! basis onto itself, are DROPPED (folding merely reduced, never wrong).  Empty \a ops clears the fold
    //! (a free run: null).
    //! \return the fold, or null when no op survives (no reduction).  A PURE builder (V-SYMOPS-ON-BASIS): nothing on the basis changes;
    //! the client holds the fold and passes it to every \c CollocateDensity / \c IntegratePotential call.  Its \c Order() is a CACHE-KEY
    //! input for the client: a folded and an unfolded block collocate DIFFERENT tensors (reduced vs full), so a content-keyed framework
    //! cache must include it (the GPW \c IDFragment does).
    //! A \c Make, not a \c Get (the Get/Make rule): it COMPUTES, O(ops x pairs), and returns by value.  WHY THE CLIENT HOLDS THE FOLD
    //! instead of asking the basis on each call: (1) the fold belongs to the BLOCK (its k, its imposition), not to the molecular basis,
    //! which k-blocks, the raster pilot's reference and the Contraction-conditioning pass all share -- held on the basis, one block's fold
    //! leaked into every other user (the A/B replay bug); (2) building it is the cost, collocating with it is the loop -- a per-call
    //! ask would rebuild it every SCF iteration or need a cache keyed on (ops, k), a hidden key; (3) the holder's identity carries it
    //! (\c IDFragment), so a folded and a free block of one basis can never share a cached closure.
    virtual std::shared_ptr<const StreamFold> MakeStreamFold(const std::vector<Symmetry::Lattice_3D::DirectOp>& ops, const UnitCell& A,
                                                             const rvec3_t& kFrac=rvec3_t(0,0,0)) const = 0;
};


//! \brief The FULL periodic capability of a molecular Gaussian basis -- all four faces above.
//!
//! What the two IMPLEMENTORS realise (`PG_Cart::Orbital_IBS`, the `PG_Spherical` lattice view) and what
//! the one client that genuinely uses the wide set (`GPW_Evaluator`) holds.  Virtual bases, per the
//! project's diamond idiom -- a basis is all four things at once, and every one of them is data-free.
//!
//! ⚠ **Do not reach for this in a new client.**  Name the ONE face you need and cross-cast to it; that is
//! what the split is for, and an aggregate is only honest while it is what implementors declare.
class Periodic_Gaussian_IBS
    : public virtual GaussianSharpness
    , public virtual LatticeSum1E
    , public virtual LatticeCollocation
    , public virtual StreamFoldable
{
public:
    virtual ~Periodic_Gaussian_IBS() = default;
};

} //namespace
