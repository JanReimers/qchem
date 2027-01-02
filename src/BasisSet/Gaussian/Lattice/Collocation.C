// File: BasisSet/Gaussian/Lattice/Collocation.C  The density of a Gaussian basis on the rasters of a crystal, and its adjoint.
//
// The design: doc/Records/IntegralEngineDesign.md, section 8, step 5.
module;
#include <cassert>
#include "forward.H"    // CollocationRouteTests: the kernel A/B tests' friend (itsRoute)
//! \brief qchem.BasisSet.Gaussian.Lattice.Collocation: the density of a Gaussian basis on the rasters of a crystal, and the matrix of a
//! potential given on them.
//! \ingroup qcGaussian_BS
//!
//! \par Usage
//! \include BasisSet/Gaussian/examples/Collocation.C
export module qchem.BasisSet.Gaussian.Lattice.Collocation;
import std.compat;
import qchem.Parallel;                                                // InnerThreads (QCHEM_OPENMP_THREADS) + LazyLock
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.PGData;      // the functions as flat arrays
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;  // the radials, GaussProduct
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;// Polarization
import qchem.IntPow;                                             // uintpow (the monomial power tables of the box walk)
import qchem.BasisSet.Gaussian.Lattice.GPWTolerances;               // the pair-loop tolerances (D-ENV step 5)
import qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;                       // StreamFold, LatticeScreener, StaticFieldRoute
import qchem.BasisSet.Gaussian.Lattice.ImageWalk;                  // ForEachImage
import qchem.BasisSet.PairWeights;   // the density's pair weights the derivative walks read (V-BLOCK-DENSITY-SEAL, user 2026-12-19)
export import qchem.Symmetry.SymOp;                                // the ops a stream fold is built from
import qchem.Structure;
import qchem.UnitCell;                                             // ToCartesian/ToFractional: grid<->cell
import qchem.Types;
import qchem.Blaze;

export namespace qchem::BasisSet::Gaussian
{

//! \brief The pair loops of GPW over one Cartesian basis block: the density on the rasters, the matrix of a potential back from them, and the
//! derivatives of both.  They integrate on rasters, so no integral engine is involved.
//!
//! It reads the functions from the block's \c PGData, which it holds by REFERENCE: a member of the block, built after its data.
//! What depends on the geometry alone (the task list, the groups) is built once.
class Collocation
{
    using GaussianRF  =Evaluators::PG_Cart_MnD::GaussianRF;
    using Polarization=Evaluators::PG_Cart_MnD::Polarization;
    using GaussProduct=Evaluators::PG_Cart_MnD::GaussProduct;
    using PGData      =Evaluators::PG_Cart_MnD::PGData;
    const PGData&                         itsData;
    const std::vector<const GaussianRF*>& radials;
    const std::vector<Polarization>&      pols;
    const rvec_t&                         ns;
public:
    explicit Collocation(const PGData& functions [[clang::lifetimebound]])
        : itsData(functions), radials(functions.radials), pols(functions.pols), ns(functions.ns) {}
    Collocation(const Collocation&) = delete;   // the references are to the block's own data
    Collocation& operator=(const Collocation&) = delete;

    size_t size() const {return itsData.size();}
    auto indices(size_t start=0) const {return std::views::iota(start,size());}
    //! The contractions, each a run of consecutive functions, and the sets of contractions on one centre and one exponent list.
    const std::vector<LMultiplet>&          LMultiplets () const {return itsData.Functions().LMultiplets();}
    const std::vector<std::vector<size_t>>& ExponentSets() const {return itsData.SetTable().Members();}

    // The tolerances arrive through \c BindTolerances, from the facade's options by way of the basis's builder, never through the environment.
    // A collocated density and an analytic lattice sum are not converged by one tolerance, so densityEps is separate from screenEps.
    double kScreenEps () const {return ScreenEps(itsPGTol);}
    //! \brief The collocation tolerance FLOOR: what sizes the (LMultiplet pair, offset) task list, and the
    //! lower bound no screener may answer below (asserted at both walks).
    double kDensityEps() const {return DensityEps(itsPGTol);}
    //! \brief The pair-loop tolerances: bound by the basis's builder before any work (\c GaussianBasisRecipe::Make, through
    //! \c ToleranceBinding), and only read after; the GPW evaluator checks them against the run's.  Binding drops what depends on them (the
    //! task list, its threaded order, the integrate-back memo).  Nothing happens for equal tolerances.  THROWS if they change after
    //! collocation work has been built.
    const GPWTolerances& Tolerances() const [[clang::lifetimebound]] {return itsPGTol;}
    void BindTolerances(const GPWTolerances& t);
    // THE SCREEN IS NOT DECIDED HERE: it arrives as a LatticeScreener on the two directions below, and neither walk asks which rule
    // answered (DAwareScreener: eps/|c_ij| per term; GeometryOnlyScreener: CP2K's flat eps; the choice is RunPolicy::DAwareScreen).
    // The two directions hand it DIFFERENT weights (signed c_ij collocating, |D_ij| gathering), so at general k the gather keeps a strict
    // SUPERSET of the scatter's terms.  Deliberate: see LatticeSum1E::IntegratePotential.

    //! The lattice-sum ECONOMY report (LatticeSum1E face; doc there).  Reach numbers use the SAME formulas
    //! as the screens: a single orbital's tail reach is sqrt(-ln eps/alpha), a pair's conservative reach is
    //! the sum -- worst pair = diffuse x diffuse = 2*sqrt(-ln eps/alpha_min).  The LatticePointsInSphere count over
    //! that reach is the per-pair image-enumeration size a grad student sees JUMP when diffuse functions
    //! arrive; the screens then prune it per term (kept counts = the [collocation] task-list readout).
    void EmitLatticeSumReport(const UnitCell& A) const;
    //! The Bloch phase of an integer cell offset (== Gaussian::LatticeSum1E::cellphase_t -- the same
    //! std::function type; the k-CONVENTION stays with the lattice-side caller, Gamma = the constant 1).
    using cellphase_t = std::function<dcmplx(const ivec3_t& n)>;
    //! \brief One LMultiplet pair's PAIR WEIGHTS, filled once per image as an image-sum trace asks for them (each pair's offsets repeat across
    //! its LMultiplet pair, so a fill serves them all).  For one call; holds \a w by reference.
    class ChunkWeights
    {
    public:
        explicit ChunkWeights(const PairWeights& w) : itsW(w) {}
        void Begin(size_t i0, size_t ni, size_t j0, size_t nj) {itsI0=i0; itsNi=ni; itsJ0=j0; itsNj=nj; itsTables.clear();}
        double At(const ivec3_t& n, size_t a, size_t b)
        {
            auto [it,fresh]=itsTables.try_emplace(OffKey(n));
            if (fresh) { it->second.resize(itsNi*itsNj); itsW.Fill(itsI0, itsNi, itsJ0, itsNj, n, it->second.data()); }
            return it->second[a*itsNj+b];
        }
    private:
        const PairWeights& itsW;
        size_t itsI0=0, itsNi=0, itsJ0=0, itsNj=0;
        std::unordered_map<long long, std::vector<double>> itsTables;   //!< keyed by the image's packed integer offset (OffKey)
    };
    // Gaussian::LatticeSum1E: the finest exponent over every component's radial primitives -- the density
    // grid's resolution driver (see LatticeSum1E::MaxExponent).  Walks the owned radials; no primitive escapes.
    double MaxExponent() const;

    // Gaussian::LatticeSum1E: the COARSEST primitive exponent -- the diffuse end of the basis, mirroring
    // MaxExponent.  It sets the coarsest useful GPW density grid LEVEL (a product of two alpha_min primitives
    // has exponent 2*alpha_min, resolved by a proportionally coarse cutoff), so the level ladder runs from the
    // fine grid down to ~ this.  A scalar summary; no primitive escapes.
    double MinExponent() const;

    // GPW collocate/integrate pair-loop threading.  SERIAL BY DEFAULT so the Si bit-anchors stay
    // byte-identical (the threaded path reduces cross-pair sums in a load-dependent order -> a few-ULP
    // drift, the same reason OpenBLAS is pinned to one thread in the harness).  Opt in for the slow NaF
    // production-grid runs with the env knob QCHEM_OPENMP_THREADS>1 (read once).  A per-run env knob rather than
    // OMP_NUM_THREADS because the Si anchors and a threaded NaF sweep share one UTMain binary and cannot be
    // separated by a global harness pin -- exactly the NAF_*/GPW_ILLCOND_ECUT env-knob idiom already in use.
    static int PairThreads();

    // --- ANALYTIC density collocation + integrate-back (CP2K GPW) -------------------------------------------
    // The periodic density is a product of BLOCH orbitals: rho = Sum_ij D_ij chi_i^k conj(chi_j^k), and
    // chi_i^k conj(chi_j^k) = Sum_R'' e^{-ik.R''} [ chi_i^0 . chi_j^R'' ] tiled -- so collocation loops the
    // CROSS-CELL pairs (chi_i home, chi_j in cell R'', phase from the caller), each collocated ANALYTICALLY on
    // its compact exp-tail box and MODULO-WRAPPED onto the grid.  TWO mechanisms, both screened, NO hard cutoff:
    //  - the cross-cell offset R (ForImageOffsets): MAGNITUDE-screened (include (i,j,R) only where chi_i and
    //    chi_j^R still overlap, reach_i+reach_j from the diffuse ends) -- like the 1E lattice sums, NOT a fixed
    //    Rcut, so no Gibbs ringing (screening drops only sub-eps pairs);
    //  - the modulo wrap (ForPairBox): tiles each compact box onto the periodic grid (an atom near the boundary
    //    wraps), and the box ends where the product Gaussian < kScreenEps (a smooth tail -> no ringing).
    // Reuses the PUBLIC Gaussian data (exponents/coeffs/center + pol + norm); the product exponent/center size
    // the box (contracted radials: sized by the most-diffuse primitive pair, value is the full product).

    // Enumerate the screened cross-cell offsets R for the ordered pair (i,j): chi_i (home, at R_i) vs chi_j at
    // R_j+R.  Included when the Gaussian product's prefactor can be above eps.
    // The callback receives the INTEGER cell index n (for the caller-supplied Bloch phase e^{ik.R_n} -- the
    // k-convention stays lattice-side) plus its Cartesian translation Roff.
    template <class F>
    void ForImageOffsets(size_t i, size_t j, const UnitCell& A, F&& cb) const
    {
        const rvec3_t Ri=radials[i]->GetCenter(), Rj=radials[j]->GetCenter();
        double aMinI=radials[i]->GetExponents()[0]; for (double e:radials[i]->GetExponents()) aMinI=std::min(aMinI,e);
        double aMinJ=radials[j]->GetExponents()[0]; for (double e:radials[j]->GetExponents()) aMinJ=std::min(aMinJ,e);
        // Screen on the product PREFACTOR exp(-aMinI aMinJ/(aMinI+aMinJ) |Delta|^2) < eps: the pair overlap
        // decays with the centre separation |Delta|=|R_i-(R_j+Roff)|, so include Roff only within this radius.
        const double rr=std::sqrt(-std::log(kScreenEps())*(1.0/aMinI+1.0/aMinJ));
        Gaussian::ForEachImage(A, Ri-Rj, rr, cb);
    }
    // The pair's TIGHTEST product resolution: per-component tightest primitive (contracted radials carry a range).
    double MaxExponent(size_t i) const;
    //! \brief The pair's ROUTING DEGREE: the polynomial degree \c SpectralReach reads for functions \a i and \a j (an l > 0 pair's spectral
    //! tail falls as G^L e^{-G^2/4p}, not e^{-G^2/4p}).  Each side is the largest total Cartesian degree on its function's EXPONENTSET, not
    //! its own l: a set pair walks ONE cube for every member (\c SetPairTaskGroups), so its level is a set-pair property, set by its
    //! highest-degree member (a lower-l member rides that level, conservative).
    int PairDegree(size_t i, size_t j) const {const std::vector<int>& d=RoutingDegrees(); return d[i]+d[j];}
    //! Per function, the largest total Cartesian degree on its ExponentSet (lazy; geometry-fixed; a pure function of the basis).
    const std::vector<int>& RoutingDegrees() const;
    // REL_CUTOFF pair->level assignment (CP2K gaussian_gridlevel): the COARSEST level (largest l) whose cutoff
    // still resolves the pair's TIGHTEST product term alpha_i+alpha_j, req = s x the fine grid's own relative
    // resolution ecut_fine (alpha_i+alpha_j)/(2 alpha_max).  The stiffness s is the run's GPWTolerances::relCutoffSafety
    // (bound with the other pair-loop tolerances; its measurement record is at kRelCutoffSafety), the SAME value the ladder's
    // completion rung reads.  For an uncontracted basis this IS the per-primitive-product assignment.
    double kRelSafety() const {return itsPGTol.relCutoffSafety;}
    //! \a absRelCutoff = 0: the RELATIVE smooth-field rule (below) -- the density-side calibration, shared by
    //! collocation and the per-iteration integrate-back so the two stay exact adjoints.  \a absRelCutoff > 0:
    //! the ABSOLUTE rule req = absRelCutoff*(alpha_i+alpha_j) (Ha per unit pair exponent -- CP2K's
    //! gaussian_gridlevel REL_CUTOFF; its Ry keyword is 2x this).  The absolute rule bounds the pair's own
    //! spectral tail at its level by e^{-absRelCutoff/2} UNIFORMLY (e^{-15} at 30 Ha), independent of the
    //! FIELD's sharpness -- the property that makes the static local-PP sweep standalone-exact
    //! (doc/GPWPlan.md 0e-PP; the old relCutoffScale multiplier of the relative rule is retired).
    size_t PairLevel(size_t i, size_t j, const std::vector<double>& ecut_L, double absRelCutoff,
                     double fieldSharpness=0.0, double relFieldSharp=-1.0) const;
    //! \brief The body of \c PairLevel for a product exponent \a p: what an LMultiplet pair gets at p = its most compact primitives' sum, and
    //! what the collocation census (\c collocate_census) asks for one PRIMITIVE pair (CP2K's per-primitive-pair grid level).
    size_t LevelForExponent(double p, int deg, const std::vector<double>& ecut_L, double absRelCutoff,
                            double fieldSharpness=0.0, double relFieldSharp=-1.0) const;
    // Lane S 2026-12-07; user that day: "I would think there should be no code path leads to diffuse pairs being cached in the finest grid".
    //! \brief WHERE ONE PRIMITIVE PAIR LIVES.  A CONTRACTED LMultiplet pair is a sum of primitive pairs, each with its own
    //! product exponent \f$p=\alpha_i+\alpha_j\f$, and the separable kernel already gives each its own box; the LEVEL of that box is the
    //! primitive pair's own (\c LevelForExponent at its p), never the LMultiplet pair's.  The LMultiplet pair's level (\c PairLevel, at its most
    //! compact primitives) is the FINEST its primitives need, so a primitive pair is never routed finer than its LMultiplet pair, and an
    //! uncontracted LMultiplet pair is one primitive pair.  Measured on LiCoO2 DZVP-MOLOPT-SR: every MOLOPT LMultiplet carries its atom's sharpest exponent, so routing by LMultiplet pair would put all 253 of them on the 60^3
    //! rung, and their diffuse primitive pairs would walk 1.29e12 box points per collocation against 7.1e10 at their own levels.
    //! The collocation, the gather, its jets and the transition twins all route through here, so they stay exact adjoints; a static-field
    //! gather (\a staticField, the local PP's harmonic rule) routes every primitive pair by ITS rule the same way.
    struct LevelRoute
    {
        const std::vector<double>* ecut=nullptr;
        double absRelCutoff=0.0, fieldSharpness=0.0, relFieldSharp=-1.0;
        const StaticFieldRoute* staticField=nullptr;   //!< a static external field's harmonic rule, else the density rule
    };
    //! The level a Gaussian pair of product exponent \a p takes under \a r: the static field's rule when it has one, else the density rule.
    size_t RouteLevel(const LevelRoute& r, double p, int deg) const;
    size_t PrimitivePairLevel(const LevelRoute& r, size_t contractionPairLevel, double ai, double aj, int deg) const;
    //! The level of contraction pair (\a i, \a j) under \a r: its most compact primitives' p, the FINEST any of its primitive pairs needs.
    size_t ContractionPairLevel(const LevelRoute& r, size_t i, size_t j) const
    { return RouteLevel(r, MaxExponent(i)+MaxExponent(j), PairDegree(i,j)); }
    //! STATIC-EXTERNAL-FIELD pair->level assignment (LatticeSum1E face; the physics doc there).  The
    //! requirement is the HARMONIC rule 2 lnEps p beta/(p+beta) -- the exact ball that bounds the
    //! truncation SUMMAND e^{-G^2(1/4p+1/4beta)} of a pair p against a static field beta by eps -- floored
    //! by the pair's OWN quadrature requirement (the density route's absolute bound \c SpectralReach at the run's
    //! pairRoutingEps; no field floor: the field term
    //! already covers sharp fields, and a static field needs no density-side low-G floor).  Selection = coarsest
    //! satisfying, else finest present (same convention as PairLevel).
    //! (\c StaticFieldRoute carries the physics doc.)  For a pair of product exponent \a p.
    size_t StaticLevelForExponent(double p, int deg, const std::vector<double>& ecut_L, const StaticFieldRoute& f) const;
    //! The density route's assignment (LatticeSum1E face): \c PairLevel at the relative rule, both triangles.
    std::vector<size_t> DensityPairLevels(const std::vector<double>& ecut_L, double relFieldSharp) const;
    // Iterate the (i, j@Roff) product's compact exp-tail box on the N-division grid of cell A, visiting each
    // screened-in, MODULO-WRAPPED grid point of chi_i(r) chi_j(r-R_j-Roff).  Shared by
    // collocation (scatter) and integrate-back (gather) -> exact adjoints (same box, chi eval, wrap).
    // THREE screens keep this fast; all are conservative (they drop only sub-eps values):
    //  (1) PREFACTOR-SHRUNK reach: the slowest product term is exp(-p|r-P|^2) x exp(-aI aJ/p |Ri-Rj|^2), so for
    //      a far cross-cell image the exp-tail radius shrinks toward zero -- a screened-in offset near the
    //      reach edge costs a near-empty box instead of the full home-pair box (the dominant win: the
    //      cross-cell offset sum used to re-pay the full box volume per offset);
    //  (2) an exact per-axis FRACTIONAL bounding box of the Cartesian reach-sphere, reach*||row(A^-1)|| (a
    //      sphere spans MORE fractional width than reach/minEdge in a skewed cell -- the old minEdge formula
    //      under-covered an FCC cell by sqrt(3)/sqrt(2), a ~1e-7 clipped charge tail);
    //  (3) an ELLIPSOID pre-screen per point on the slowest-decaying exponent, skipping the exp/poly evals on
    //      the box corners (the exp calls are the kernel's unit of cost; margin e^12 >> any poly growth here).
    //! \a epsEff: the value tolerance this COLLOCATION box must honour.  Default = kDensityEps (the
    //! collocation accuracy), NOT kScreenEps (the analytic-integral reach) -- the two are decoupled so a
    //! looser GPW_DENSITY_EPS shrinks the collocation boxes for speed WITHOUT loosening S/T/V_local (which
    //! keeps the overlap PSD).  The D-aware path passes max(kDensityEps, kDensityEps/|weight|) -- a
    //! small-weight pair keeps a smaller box (or none: the prefactor early-out below is the whole-term kill).
    //!
    //! \b LMultiplet-BLOCKED.  This is the LMultiplet-pair kernel; the
    //! single-pair \c ForPairBox below is the \f$1\times1\f$ case of it, so there is one box walk in the
    //! codebase.  EVERYTHING here is an LMultiplet property -- it reads \c radials[i0] / \c radials[j0] only: the
    //! exponents and coefficients, the centres, the product centre \f$P\f$, \a reach, the fractional
    //! half-widths, the ellipsoid pre-screen, the incremental \f$r\f$ walk and the modulo wrap.  An LMultiplet's
    //! components differ ONLY in \c pols[i] and \c ns[i].  So the walk runs once per LMultiplet pair and each
    //! surviving point hands the caller the two per-component FACTOR arrays
    //! \f$f^I_a=n_{i_0+a}\,\mathrm{pol}_{i_0+a}(d_I)\,\mathrm{rad}_I\f$ and \f$f^J_b\f$ likewise: a
    //! \f$d\times d\f$ LMultiplet pair then evaluates 2 contracted radials + 12 polynomials per point instead of
    //! 72 + 72.  The caller forms \f$val=f^I_a f^J_b\f$ for the component pairs it wants and applies its own
    //! \f$|val|<\varepsilon\f$ screen -- the product expression is associated exactly as the unblocked form
    //! was, so values are BIT-IDENTICAL.
    //! Fill \a pw[0..L] with \f$x^k\f$ using EXACTLY \c uintpow's associations -- including its \f$x=0\f$
    //! and \f$k=0\f$ conventions -- so indexing this table is BIT-IDENTICAL to the \c uintpow call it
    //! replaces.  \a L is bounded by \c kMaxDeg (the caller sizes \a pw).
    static void PowerTable(double x, int L, double* pw);

    //! \brief The BOX GEOMETRY of one (LMultiplet pair, cross-cell offset): everything the walk derives before
    //! it touches a grid point.  Shared with the separable-contraction kernel, so the two cannot drift apart.
    struct BoxGeom
    {
        bool     live=false;      //!< false = screen (1) killed the whole box; nothing to walk
        double   pMin=0.0;        //!< aMinI+aMinJ, the slowest-decaying product exponent
        double   pfExp=0.0;       //!< the prefactor exponent (screen 1)
        double   reach=0.0;       //!< shrunk exp-tail radius, +1 a.u. polynomial margin
        double   lnCut=0.0;       //!< screen (3) bound
        double   Rq=0.0;          //!< |r-P|^2 chord bound, widened so the bracket is a strict superset
        double   Csz=0.0;         //!< |sz|^2, the chord quadratic's leading coefficient
        rvec3_t  P{0,0,0};        //!< product centre
        rvec3_t  sx{0,0,0}, sy{0,0,0}, sz{0,0,0};   //!< the three grid step vectors
        rvec3_t  r00{0,0,0};      //!< Cartesian position of the box's first corner point
        int      hw[3]={0,0,0};   //!< half-widths in grid indices
        long     c0[3]={0,0,0};   //!< centre grid index
        double   fc[3]={0,0,0};   //!< the product centre in GRID units (fP*N) -- the non-ortho kernel's origin
    };

    //! Build \c BoxGeom for (LMultiplet i0, LMultiplet j0 imaged to \a Roff) on the \a N-division grid of cell \a A.
    BoxGeom MakeBoxGeom(size_t i0, size_t j0, const rvec3_t& Roff,
                        const UnitCell& A, const ivec3_t& N, double epsEff) const;
    //! The box of ONE Gaussian pair (exponents \a aMinI at \a Ri, \a aMinJ at \a Rj): what \c MakeBoxGeom
    //! builds from an LMultiplet pair's most diffuse primitives, and what the transition collocation builds per
    //! PRIMITIVE pair (a contracted LMultiplet pair is a sum of them, each with its own product centre -- the cube
    //! kernel's origin, so one shared box cannot serve them all).  Pure move of \c MakeBoxGeom's body.
    BoxGeom MakeBoxGeomFor(double aMinI, const rvec3_t& Ri, double aMinJ, const rvec3_t& Rj,
                           const UnitCell& A, const ivec3_t& N, double epsEff) const;

    // =========================== CP2K's COLLOCATION TASK LIST (GPWTolerances::CP2KTaskList) ===========================
    // Ports of CP2K's radius rules (cp2k src/aobasis/ao_util.F, qs_interactions.F, task_list_methods.F), used ONLY when the run asked for
    // CP2K's task list (policy.prefactorTaskList off; cp2kCompat).  Kept literal -- the single-precision exp, the doubling bracket, the
    // (0.38, 0.62) interval contraction -- so the cubes kept and their radii are CP2K's, which is the point of the comparison.

    //! CP2K \c exp_radius: the largest r with \f$|g|\,r^l e^{-\alpha r^2}\ge t\f$ (bracketed by doubling from max(sqrt(l/2alpha), rlow), then
    //! contracted to \a epsabs).  0 when even the maximum is below \a t (or g = 0); never below \a rlow.
    static double CP2K_ExpRadius(int l, double alpha, double t, double g, double epsabs=1e-12, double rlow=0.0);
    //! CP2K \c exp_radius_very_extended without a density block (\c compute_pgf_properties: cutoff 1): the radius of a primitive PAIR's
    //! product about \a P (centres \a A, \a B, product exponent \a p, prefactor \f$e^{-ab|AB|^2/p}\f$) at \a eps, its polynomial the
    //! worst binomial expansion over the l bounds (\a laMax, \a lbMax).
    static double CP2K_ExpRadiusVeryExtended(int laMax, int lbMax, const rvec3_t& A, const rvec3_t& B, const rvec3_t& P,
                                             double p, double eps, double prefactor);
    //! A primitive pair's box of radius \a radius about its product centre (CP2K's sphere; the walk keeps the points within it).  live = radius > 0.
    BoxGeom MakeBoxGeomRadius(double ai, const rvec3_t& Ri, double aj, const rvec3_t& Rj, const UnitCell& A, const ivec3_t& N, double radius) const;
    //! \brief CP2K's radii of this basis (\c init_interaction_radii_orb_basis at \c epsPgfOrb), per ExponentSet: each primitive's radius over its
    //! set's contractions and their l (\f$g\f$ = CP2K's normalised coefficient: the file's coefficient times \f$2^l(2/\pi)^{3/4}\zeta^{(2l+3)/4}\f$),
    //! the set's radius (their max), its l bounds, and the KIND radius (the max over the sets on the same centre).  Geometry-fixed; built once.
    struct CP2KRadii
    {
        std::vector<size_t> setOfLMultiplet;
        std::vector<rvec_t> rpgf;
        std::vector<double> setRadius, kindRadius;
        std::vector<int>    lMin, lMax;
    };
    const CP2KRadii& CP2KTaskListRadii() const;
    bool CP2KTaskListOn() const {return itsPGTol.cp2kTaskList.on;}
    //! What the set-pair loops carry of CP2K's task list: its radii and EPS_RHO.
    struct CP2KList { const CP2KRadii& R; double epsRho; };
    //! CP2K's cube of the primitive pair (ai at Ri of set sA, aj at Rj of set sB): radius \c CP2K_ExpRadiusVeryExtended at EPS_RHO over the
    //! two SETS' l bounds (\c compute_pgf_properties, la_max(iset) and lb_max(jset)), the prefactor \f$e^{-a_ia_j|R_i-R_j|^2/p}\f$.
    BoxGeom CP2KPairBox(const CP2KList& c, size_t sA, size_t sB, double ai, const rvec3_t& Ri, double aj, const rvec3_t& Rj,
                        const UnitCell& A, const ivec3_t& N) const;

    // =========================== THE SEPARABLE-CONTRACTION KERNEL ===========================
    // doc/CollocationRewritePlan.md step 5.  Replaces the per-point walk for one (LMultiplet pair, offset) with:
    //   1. COLLAPSE the whole LMultiplet pair into ONE Gaussian about the product centre times ONE polynomial
    //      (PairPoly) -- the density-matrix weights summed in, so there is no per-component-pair loop left;
    //   2. re-expand that polynomial in GRID-INDEX powers (GridPoly), because on a NON-ORTHO metric -- which
    //      is every production cell (doc there) -- no Cartesian coordinate is a function of one grid index;
    //   3. contract onto the cube with "Mathieu's trick": the quadratic form factors EXACTLY into three 2-D
    //      exponential tables, e^{-p|u|^2} = T12 T23 T31, so the innermost loop is lp+1 fused multiply-adds
    //      and three table lookups -- no exp, no monomial, no component loop.
    // ON BY DEFAULT since 2026-08-27 (GPW_CONTRACT_CUBE=0 opts out); ForLMultipletPairBox remains the reference
    // and src/BasisSet/Gaussian/tests/M_PG_BoxWalk.C is the oracle.

    //! \f$(u+p_a)^{n_a}(u+p_b)^{n_b}=\sum_s\alpha_s u^s\f$ -- the ONE-DIMENSIONAL re-expansion about the
    //! product centre.  Per axis, which is exactly what makes the cube a tensor contraction.
    static void Binom1D(int na, int nb, double pa, double pb, double* alpha);
    static double Choose(int n, int k) { double c=1.0; for (int t=0;t<k;t++) c*=double(n-t)/double(t+1); return c; }
    static double IntPow(double x, int n) { double r=1.0; for (int t=0;t<n;t++) r*=x; return r; }

    static constexpr int kMaxPoly=9;      //!< polynomial extent: lp = La+Lb, so L<=4 per LMultiplet
    static constexpr size_t kMaxLMultiplet=45; //!< widest Cartesian LMultiplet: (L+1)(L+2)/2 = 45 at L=8

    //! The collapsed LMultiplet pair: one Gaussian \f$e^{-p|r-P|^2}\f$ times one polynomial in \f$u=r-P\f$,
    //! with the caller's per-component weights already summed in.
    struct PairPoly
    {
        bool    live=false;
        double  p=0.0, Eij=0.0;
        rvec3_t P{0,0,0};
        rvec3_t PA{0,0,0}, PB{0,0,0};   //!< P-A and P-(B+Roff): the binomial shifts, kept so the GATHER
                                        //!< can rebuild the same per-axis coefficients without re-deriving
                                        //!< the image offset (which is not otherwise recoverable from P).
        int     lp=0;
        double  c[kMaxPoly][kMaxPoly][kMaxPoly];
    };

    //! Collapse (LMultiplet i0 x LMultiplet j0 at \a Roff) weighted by \a w (row-major nI x nJ) into a PairPoly.
    //! \note UNCONTRACTED LMultiplets only -- a contracted LMultiplet is a SUM over primitive pairs, each with its own
    //! \f$p\f$, \f$P\f$ and box, so it needs one cube per primitive pair (plan open question 2).  Returns
    //! \c live=false otherwise, and the caller falls back to the walk.
    //! \a w may be null: the GATHER direction needs only the Gaussian part (p, P, Eij, lp), since the
    //! per-component coefficients enter there on the way OUT, not on the way in.
    PairPoly MakePairPoly(size_t i0, size_t nI, size_t j0, size_t nJ, const rvec3_t& Roff,
                          const double* w) const;
    //! \c MakePairPoly for ONE PRIMITIVE pair (\a ip of LMultiplet \a i0's radial, \a jp of \a j0's) -- the
    //! contraction coefficients \f$g_{ip}g_{jp}\f$ ride in \c Eij.  The transition collocation sums a
    //! contracted LMultiplet pair over these; \c MakePairPoly is the (0,0) case of an uncontracted pair.
    PairPoly MakePrimPairPoly(size_t i0, size_t nI, size_t j0, size_t nJ, const rvec3_t& Roff,
                              const double* w, size_t ip, size_t jp) const;
    //! \brief The GAUSSIAN part of one primitive pair (\a ai at \a Ri, \a aj at \a Rj): p, P, the shifts and the BARE \f$E_{ij}\f$ (no
    //! contraction coefficient), its polynomial zeroed to degree \a lp.  What a SET-PAIR cube (\c ContractSetPair, \c GatherSetPair) shares
    //! between its members: they sit on the same two centres with the same exponents, so only their coefficients and weights differ.
    static PairPoly PrimPairGaussian(double ai, const rvec3_t& Ri, double aj, const rvec3_t& Rj, int lp);
    //! \brief Add LMultiplet pair (\a i0 x \a j0)'s component weights \a w (row-major nI x nJ), times \a g, into the polynomial of \a q (whose
    //! shifts PA, PB it reads): \f$c_s\mathrel{+}=g\sum_{ab}w_{ab}n_an_b\,\alpha^x\alpha^y\alpha^z\f$.  \a q.lp must cover the pair's degree.
    //! \c MakePrimPairPoly is this at g = 1 on a fresh polynomial; a set-pair cube calls it once per member with g = its \f$g_{ip}g_{jp}\f$.
    void AddMemberPoly(PairPoly& q, size_t i0, size_t nI, size_t j0, size_t nJ, const double* w, double g) const;

    //! A polynomial in the three GRID-INDEX offsets, degree-bounded throughout (a full-extent zero/copy
    //! here costs more than the contraction it feeds -- measured while prototyping).
    struct GridPoly
    {
        double q[kMaxPoly][kMaxPoly][kMaxPoly];
        void Zero(int deg)
        {
            for (int a=0;a<=deg;a++)
                for (int b=0;a+b<=deg;b++)
                    for (int c=0;a+b+c<=deg;c++) q[a][b][c]=0.0;
        }
        void MulLinear(const double L[3], int deg)
        {
            double n[kMaxPoly][kMaxPoly][kMaxPoly];
            for (int a=0;a<=deg+1;a++)
                for (int b=0;a+b<=deg+1;b++)
                    for (int c=0;a+b+c<=deg+1;c++) n[a][b][c]=0.0;
            for (int a=0;a<=deg;a++)
                for (int b=0;a+b<=deg;b++)
                    for (int c=0;a+b+c<=deg;c++)
                    {
                        const double v=q[a][b][c];
                        if (v==0.0) continue;
                        n[a+1][b][c]+=v*L[0]; n[a][b+1][c]+=v*L[1]; n[a][b][c+1]+=v*L[2];
                    }
            for (int a=0;a<=deg+1;a++)
                for (int b=0;a+b<=deg+1;b++)
                    for (int c=0;a+b+c<=deg+1;c++) q[a][b][c]=n[a][b][c];
        }
    };

    //! Re-expand the PairPoly's Cartesian polynomial in powers of the grid-index offsets.
    static GridPoly ToGridPoly(const PairPoly& q, const BoxGeom& g);

    //! \brief Scatter the collapsed LMultiplet pair onto \a dst over its cube.  The NON-ORTHO kernel: three 2-D
    //! exponential tables (Mathieu) and a grid-index polynomial, innermost loop \c lp+1 FMAs.
    //! \brief One row of a 2-D Mathieu table by RECURRENCE: \c out[t] = \f$e^{base+t\,step}\f$.
    //!
    //! CP2K builds these tables this way too.  Built entry by entry, the three \f$O(n^2)\f$ exponential planes are **84% of the contraction kernel** —
    //! \f$3n^2\f$ scalar `std::exp` calls at ~16 ns each — against 16% for the \f$O(n^3)\f$ point loop.
    //! The exponent is LINEAR in the inner index of each table (only the cross term \f$2e_ae_bh_{ab}\f$
    //! moves), so a row is one seed and \f$n\f$ multiplies: **2 exps per row instead of \f$n\f$.**
    //!
    //! ⚠ SEEDED AT THE LARGEST ENTRY AND WALKED DOWNWARD, ALWAYS.  This is the underflow rule, and the
    //! whole reason the direction is branched on rather than fixed: a
    //! recurrence seeded in the TAIL can start at (or below) the underflow floor and stay identically zero
    //! through entries where the value is significant.  Seeded at the peak, each step only shrinks — an
    //! entry that underflows to 0 is one that `std::exp` would have returned 0 for anyway.
    //! ⚠ And the decrement is \c exp(-step), never \c 1/exp(step): for a steep row \c exp(step) overflows
    //! to infinity and its reciprocal is 0, which would zero the entire row after its seed.
    static void ExpRow(double base, double step, int n, double* out);
    //! Build the Mathieu tables by \c ExpRow instead of \f$3n^2\f$ \c std::exp calls.  **DEFAULT ON**
    //! (\c CollocationRoute::expRecurrence false opts out, a unit test's route); CP2K does the same.
    //!
    //! ⚠ IT IS NOT BIT-IDENTICAL — a product of \f$n\f$ rounded factors is not the rounded product — so it
    //! is the default on measurement only:
    //!   - against a NAIVE EXACT reference the contraction goes 1e-15 → **7e-15 relative, FLAT in box size**
    //!     (it is \f$n\varepsilon\f$, and \f$n\f$ is bounded by the box) — still **4× better than the
    //!     WALK's 3e-14**, so the contraction remains the most accurate of the three routes;
    //!   - and all three benchmark anchors are unchanged **to all 10 printed s.f.** — Si Γ −7.115067844,
    //!     NaF SR2 Γ −24.4303364755, MnO AFM-II −61.40297551.
    //! ⇒ It is anchor-moving in principle and moved nothing anybody pins.  Keep the A/B (a unit test's route, bound per basis): it is
    //! the first thing to try if a system ever disagrees.
    bool UseExpRecurrence() const { return itsRoute.expRecurrence; }

    //! \brief Build the three 2-D Mathieu tables and the \f$e_1\f$ power table for one cube.
    //! ONE definition, shared by \c ContractCubeN and \c GatherCubeN — they held two verbatim copies, and a
    //! second copy of a rule is the defect class that has already cost this tree twice (the integrate-back
    //! \c Re[] screen, the memo logic).  The two directions MUST see identical tables or they stop being
    //! adjoints, which is now true by construction rather than by inspection.
    void BuildCubeTables(const BoxGeom& g, double p, int lp, const int n[3], const double h[3][3],
                         rvec_t& T12, rvec_t& T23, rvec_t& T31, rvec_t& E1) const;
    //! \brief The \f$l_p\f$-SPECIALIZED body.  \a LP is \c q.lp, and every loop bound that was a runtime
    //! `q.lp` is now a compile-time constant: the innermost accumulation unrolls, \c ci[] can live in
    //! registers across the point loop, and the fold arrays shrink from \c kMaxPoly to what is used.
    //! ⚠ BIT-IDENTICAL BY CONSTRUCTION — a pure substitution of one constant for one variable.  The terms
    //! and their summation ORDER are untouched (C++ may not reassociate floating point), which is what lets
    //! this land outside an anchor re-bank.  Dropping the \c E1 table for Horner would NOT be, and is a
    //! separate increment (doc/CollocationRewritePlan.md §3c-bis).
    template <int LP>
    void ContractCubeN(const BoxGeom& g, const PairPoly& q, const ivec3_t& N, rvec_t& dst) const
    {
        const int n[3]={2*g.hw[0]+1, 2*g.hw[1]+1, 2*g.hw[2]+1};
        const GridPoly Q=ToGridPoly(q,g);
        // the metric h_ab = s_a . s_b, and e_a = index_a - fc[a]
        const rvec3_t sv[3]={g.sx,g.sy,g.sz};
        double h[3][3];
        for (int a=0;a<3;a++)
            for (int b=0;b<3;b++) h[a][b]=sv[a].x*sv[b].x+sv[a].y*sv[b].y+sv[a].z*sv[b].z;
        auto eOf=[&](int a, int t){ return double(g.c0[a]-g.hw[a]+t)-g.fc[a]; };
        static thread_local rvec_t T12,T23,T31,E1;              // per-thread scratch, resized and fully rewritten per cube (CLAUDE.md, mutable statics)
        BuildCubeTables(g,q.p,LP,n,h,T12,T23,T31,E1);            // ONE definition -- see BuildCubeTables
        // ⚠ THE O(n^2) COST IS THE PER-LINE WORK, NOT THE TABLES -- measured, and it refuted a fit
        // (M_PG_BoxWalk.WhereTheContractionSpendsItsTime, 2026-08-28).  A raster-scaling fit attributed 56%
        // of the kernel to an O(N^2) term and the obvious suspect was the three exponential tables; calling
        // BuildCubeTables directly says they are **7%**.  What is really O(n^2) is THIS: the (j,k) line
        // setup, run n1*n2 ~ 1849 times per task -- the e2 fold, a sqrt, and the modulo wraps.  Two cheap
        // consequences, both bit-identical:
        //   (1) WRAP TABLES.  The wrapped raster index of an axis depends only on that axis's index, so it
        //       is O(n) to tabulate and O(n^2) to recompute.  The per-line integer modulos (a hardware
        //       divide each -- the same instruction the 2026-08-26 box-walk work took off the inner path)
        //       become loads from an n-element table built once per task.
        //   (2) CHORD BEFORE FOLD.  ~21% of (j,k) lines miss the sphere entirely (pi/4 of a square), and
        //       the e2 fold used to run BEFORE the test that discovers it.  Test first, fold only if the
        //       line has points.
        static thread_local std::vector<size_t> wrapX, wrapY, wrapZ;   // per-thread scratch, rewritten per box
        auto wrapAxis=[&](int a, long N_a, std::vector<size_t>& w)
        {
            w.resize(size_t(n[a]));
            for (int t=0;t<n[a];t++) w[size_t(t)]=size_t((((g.c0[a]-g.hw[a]+t)%N_a)+N_a)%N_a);
        };
        wrapAxis(0,N.x,wrapX); wrapAxis(1,N.y,wrapY); wrapAxis(2,N.z,wrapZ);
        double cij[LP+1][LP+1], ci[LP+1];
                // ⚠ HOISTED, and the reason is worth stating (user, 2026-08-28: *"the quadratic looks
                // like something that does not depend on rho(r), and therefore does not change with
                // iterations"*).  Almost right: h_ab and the e's ARE pure geometry, and the ONE
                // D-dependent term is Rq, whose eps comes from the D-aware tolerance -- so the sphere's
                // RADIUS breathes with the density and nothing else does.  Caching the geometry half is
                // O(n^2) PER TASK, i.e. the value-cache trade step 7 deleted 4 GB of.  What IS free is
                // this: several of these terms do not vary with j at all, and were being recomputed on
                // every one of ~1849 lines -- including a floating-point DIVIDE for a task-invariant
                // constant.  All three hoists are bit-identical (same expressions, same association,
                // evaluated once instead of many times).
        const double inv=0.5/h[0][0];                      // task-invariant: a DIVIDE, not a per-line one
        for (int k=0;k<n[2];k++)
        {
            const double e3=eOf(2,k);
            const double b3=h[2][0]*e3;                    // per-PLANE halves of B2 and C2
            const double c3=h[2][2]*e3*e3;
            for (int a=0;a<=LP;a++)                        // fold e3 once per plane
                for (int b=0;a+b<=LP;b++)
                {
                    double v=0.0, e=1.0;
                    for (int c=0;a+b+c<=LP;c++) { v+=Q.q[a][b][c]*e; e*=e3; }
                    cij[a][b]=v;
                }
            const size_t mk=wrapZ[size_t(k)];
            for (int j=0;j<n[1];j++)
            {
                const double e2=eOf(1,j);
                // the chord in e1: h00 e1^2 + 2 e1 (h01 e2 + h20 e3) + (h11 e2^2 + h22 e3^2 + 2 h12 e2 e3) <= Rq
                const double B2=2.0*(h[0][1]*e2+b3);
                const double C2=h[1][1]*e2*e2+c3+2.0*h[1][2]*e2*e3-g.Rq;
                const double D2=B2*B2-4.0*h[0][0]*C2;
                if (D2<0.0) continue;                        // the line misses the sphere
                const double sq=std::sqrt(D2);
                // THE EXACT CHORD.  A point t is kept iff the quadratic is <=0 there, i.e. iff
                // ceil(root1) <= t <= floor(root2) -- so those ARE the bounds.  A first cut used
                // floor(root1)-1 .. ceil(root2)+1, which keeps up to three extra points at each end; for
                // one pair those all carry the SAME SIGN, so they do not cancel in an integral.  Measured:
                // the integrated per-pair difference was ~30x the pointwise one and accumulated over ~400
                // pairs into 6.2e-6 Ha on NaF.  The +-kChordFuzz guard (1e-9 of an index) keeps a point
                // that sits on the boundary rather than dropping it to a rounding difference.
                constexpr double kChordFuzz=1e-9;
                long ia=long(std::ceil ((-B2-sq)*inv+g.fc[0]-kChordFuzz))-(g.c0[0]-g.hw[0]);
                long ib=long(std::floor((-B2+sq)*inv+g.fc[0]+kChordFuzz))-(g.c0[0]-g.hw[0]);
                if (ia<0) ia=0;
                if (ib>n[0]-1) ib=n[0]-1;
                if (ia>ib) continue;
                for (int a=0;a<=LP;a++)                    // fold e2 -- ONLY for a line with points
                {
                    double v=0.0, e=1.0;
                    for (int b=0;a+b<=LP;b++) { v+=cij[a][b]*e; e*=e2; }
                    ci[a]=v;
                }
                const double t23=T23[size_t(j)*n[2]+k];
                const size_t my=wrapY[size_t(j)];
                size_t mi=wrapX[size_t(ia)];
                for (long ii=ia; ii<=ib; ii++, mi=(mi+1==size_t(N.x)?0:mi+1))
                {
                    double v=0.0;
                    for (int a=0;a<=LP;a++) v+=ci[a]*E1[size_t(a)*n[0]+ii];   // <- lp+1 FMAs
                    dst[(mi*size_t(N.y)+my)*size_t(N.z)+mk]
                        += q.Eij*v*T12[size_t(ii)*n[1]+j]*t23*T31[size_t(k)*n[0]+ii];
                }
            }
        }
    }
    //! \brief The GATHER: the exact TRANSPOSE of ContractCube.  Accumulates the grid-index MOMENTS
    //! \f$W_{abc}=\sum_g V(g)\,e_1^ae_2^be_3^c\,e^{-p|u|^2}\f$ over the same cube, same tables, same chord.
    //! Because it is the transpose of the scatter -- not merely "the same physics backwards" -- the
    //! collocate/integrate pair stays an EXACT ADJOINT, which is what makes the GPW energy variational.
    //! The \f$l_p\f$-specialized gather body; see \c ContractCubeN for why it is bit-identical.
    template <int LP>
    void GatherCubeN(const BoxGeom& g, const PairPoly& q, const ivec3_t& N, const rvec_t& V,
                     GridPoly& W) const
    {
        const int n[3]={2*g.hw[0]+1, 2*g.hw[1]+1, 2*g.hw[2]+1};
        const rvec3_t sv[3]={g.sx,g.sy,g.sz};
        double h[3][3];
        for (int a=0;a<3;a++)
            for (int b=0;b<3;b++) h[a][b]=sv[a].x*sv[b].x+sv[a].y*sv[b].y+sv[a].z*sv[b].z;
        auto eOf=[&](int a, int t){ return double(g.c0[a]-g.hw[a]+t)-g.fc[a]; };
        static thread_local rvec_t T12,T23,T31,E1;              // per-thread scratch, resized and fully rewritten per cube (CLAUDE.md, mutable statics)
        BuildCubeTables(g,q.p,LP,n,h,T12,T23,T31,E1);            // ONE definition -- see BuildCubeTables
        W.Zero(LP);
        const double inv=0.5/h[0][0];                      // hoisted -- see ContractCubeN
        // Wrap tables, exactly as in ContractCubeN (see the note there): the per-line integer modulos are
        // O(n^2) hardware divides for an O(n) fact.  The gather already tests the chord before its fold.
        static thread_local std::vector<size_t> wrapX, wrapY, wrapZ;   // per-thread scratch, rewritten per box
        auto wrapAxis=[&](int a, long N_a, std::vector<size_t>& w)
        {
            w.resize(size_t(n[a]));
            for (int t=0;t<n[a];t++) w[size_t(t)]=size_t((((g.c0[a]-g.hw[a]+t)%N_a)+N_a)%N_a);
        };
        wrapAxis(0,N.x,wrapX); wrapAxis(1,N.y,wrapY); wrapAxis(2,N.z,wrapZ);
        double cij[LP+1][LP+1], ci[LP+1];
        for (int k=0;k<n[2];k++)
        {
            const double e3=eOf(2,k);
            for (int a=0;a<=LP;a++) for (int b=0;a+b<=LP;b++) cij[a][b]=0.0;
            const size_t mk=wrapZ[size_t(k)];
            const double b3=h[2][0]*e3, c3=h[2][2]*e3*e3;   // per-PLANE halves of B2 and C2
            for (int j=0;j<n[1];j++)
            {
                const double e2=eOf(1,j);
                const double B2=2.0*(h[0][1]*e2+b3);
                const double C2=h[1][1]*e2*e2+c3+2.0*h[1][2]*e2*e3-g.Rq;
                const double D2=B2*B2-4.0*h[0][0]*C2;
                if (D2<0.0) continue;
                const double sq=std::sqrt(D2);
                // THE EXACT CHORD.  A point t is kept iff the quadratic is <=0 there, i.e. iff
                // ceil(root1) <= t <= floor(root2) -- so those ARE the bounds.  A first cut used
                // floor(root1)-1 .. ceil(root2)+1, which keeps up to three extra points at each end; for
                // one pair those all carry the SAME SIGN, so they do not cancel in an integral.  Measured:
                // the integrated per-pair difference was ~30x the pointwise one and accumulated over ~400
                // pairs into 6.2e-6 Ha on NaF.  The +-kChordFuzz guard (1e-9 of an index) keeps a point
                // that sits on the boundary rather than dropping it to a rounding difference.
                constexpr double kChordFuzz=1e-9;
                long ia=long(std::ceil ((-B2-sq)*inv+g.fc[0]-kChordFuzz))-(g.c0[0]-g.hw[0]);
                long ib=long(std::floor((-B2+sq)*inv+g.fc[0]+kChordFuzz))-(g.c0[0]-g.hw[0]);
                if (ia<0) ia=0;
                if (ib>n[0]-1) ib=n[0]-1;
                if (ia>ib) continue;
                for (int a=0;a<=LP;a++) ci[a]=0.0;
                const double t23=T23[size_t(j)*n[2]+k];
                const size_t my=wrapY[size_t(j)];
                size_t mi=wrapX[size_t(ia)];
                for (long ii=ia; ii<=ib; ii++, mi=(mi+1==size_t(N.x)?0:mi+1))
                {
                    const double gv=V[(mi*size_t(N.y)+my)*size_t(N.z)+mk]
                                    *T12[size_t(ii)*n[1]+j]*t23*T31[size_t(k)*n[0]+ii];
                    for (int a=0;a<=LP;a++) ci[a]+=gv*E1[size_t(a)*n[0]+ii];   // <- lp+1 FMAs
                }
                for (int a=0;a<=LP;a++)                    // unfold e2, once per line
                {
                    double e=1.0;
                    for (int b=0;a+b<=LP;b++) { cij[a][b]+=ci[a]*e; e*=e2; }
                }
            }
            for (int a=0;a<=LP;a++)                        // unfold e3, once per plane
                for (int b=0;a+b<=LP;b++)
                {
                    double e=1.0;
                    for (int c=0;a+b+c<=LP;c++) { W.q[a][b][c]+=cij[a][b]*e; e*=e3; }
                }
        }
    }

    //! \brief THE \f$l_p\f$ DISPATCH (doc/CollocationRewritePlan.md §3c-bis, stage 1).  One arm per
    //! degree, so the grid loops run with \f$l_p\f$ known at compile time — CP2K dispatches its collocation
    //! the same way (`grid_cpu_collocate.c`, `always_inline` low-\f$l_p\f$ variants).
    //!
    //! ⚠ WHAT THIS CAN AND CANNOT BUY, measured before it was built
    //! (`M_PG_BoxWalk.WhereTheContractionSpendsItsTime`): with the box held fixed,
    //! \f$\text{contract}(l_p)=116.7+9.7(l_p{+}1)\f$ µs, so the \f$l_p\f$-DEPENDENT work this
    //! specializes is **20% of the kernel at \f$l_p{=}2\f$ and 29% at \f$l_p{=}4\f$**.  The other
    //! ~63% is the three 2-D exponential tables — \f$3n^2\f$ scalar `std::exp` calls — and no amount of
    //! unrolling touches them.  Do not quote this dispatch as "the collocation got faster"; quote the two
    //! ledger buckets.
    //!
    //! The switch is TOTAL: \c MakePairPoly declines \f$l_p\ge\f$ \c kMaxPoly and returns \c live=false,
    //! so a caller that reached here has \f$0\le l_p<9\f$.
    void ContractCube(const BoxGeom& g, const PairPoly& q, const ivec3_t& N, rvec_t& dst) const;
    //! The gather's dispatch; the two MUST stay in step or they stop being adjoints.
    void GatherCube(const BoxGeom& g, const PairPoly& q, const ivec3_t& N, const rvec_t& V,
                    GridPoly& W) const;

    //! \brief Turn the grid-index moments \a W into the per-component-pair integrals
    //! \f$b_{ab}=\sum_g V\chi_i\chi_j\f$ (row-major nI x nJ into \a bOut).  This is the transpose of the
    //! collapse: each Cartesian monomial's grid-index polynomial is contracted against \a W, then the same
    //! per-axis binomials that BUILT the coefficient tensor read it back out.
    //! The Cartesian moments \f$M_{s}=E_{ij}\langle u^s,W\rangle\f$ (\f$u=r-P\f$) of the grid-index moments \a W, to total degree \a deg:
    //! what \c MomentsToPairs reads its pair integrals out of, and the jet readouts (\c CubeJets) their shifted ones.  ONE definition.
    using MomentCube=double[kMaxPoly][kMaxPoly][kMaxPoly];
    void MomentTable(const BoxGeom& g, const PairPoly& q, const GridPoly& W, int deg, MomentCube& M) const;
    void MomentsToPairs(const BoxGeom& g, const PairPoly& q, const GridPoly& W,
                        size_t i0, size_t nI, size_t j0, size_t nJ, double* bOut) const;
    //! The per-component-pair readout of \c MomentsToPairs from a built moment table \a M, each times \a scale (\a bOut row-major nI x nJ,
    //! overwritten).  A set-pair gather builds \a M ONCE per primitive pair and reads every member out of it, \a scale its
    //! \f$g_{ip}g_{jp}\f$ and level weight.  At \a scale = 1 it is \c MomentsToPairs' readout bit for bit.
    void PairsFromMoments(const MomentCube& M, const PairPoly& q, size_t i0, size_t nI, size_t j0, size_t nJ, double scale, double* bOut) const;

    //! The collocation census's tally (doc at \c CollocateCensusOn).
    struct LevelCensus
    {
        struct Bin { size_t cubes=0; double points=0.0; };
        explicit LevelCensus(size_t K) : walked(K), contractionRouted(K), setPairs(K) {}
        size_t tasks=0, dead=0, walks=0, finerThanOwn=0;
        std::vector<Bin> walked, contractionRouted, setPairs;              // per level: cubes and their bounding-box points
        std::map<int,size_t> lpCubes, lpSetCubes;                    // cubes by polynomial degree l_i+l_j (set cubes: the set's max)
        std::unordered_map<size_t,int> setKeys;                      // distinct set-pair cube -> its max lp
        std::unordered_map<size_t,std::pair<size_t,double>> setBox;  // distinct set-pair cube -> (walked level, its box points)
        std::unordered_map<size_t,int> twinKeys;                     // the same, its Hermitian twin merged: (a at A, b at B+R) == (b at B, a at A-R)
        std::mutex m;
        //! Count one walked cube of \a pts box points at level \a L; \a finer says L is finer than the cube's own level.
        void Walked(size_t L, bool finer, double pts)
        {
            std::lock_guard<std::mutex> lock(m);
            walked[L].cubes++; walked[L].points+=pts;
            if (finer) finerThanOwn++;
        }
    };
    static double BoxPoints(const BoxGeom& g)
    { return double(2*g.hw[0]+1)*double(2*g.hw[1]+1)*double(2*g.hw[2]+1); }
    // CH4 in a 15 bohr box spent > 35 min in one gather under the walk (2026-11-01).
    //! \brief A CONTRACTED LMultiplet pair (LMultiplet \a i0 x LMultiplet \a j0 at \a Roff) collocated through the separable
    //! kernel: the SUM over its primitive pairs, each with its OWN product centre and its OWN box
    //! (\c MakeBoxGeomFor at the primitive exponents, screened at \a eps).  The walk it replaces sized ONE box
    //! from the LMultiplet pair's most diffuse primitives and evaluated every primitive at every point of it -- on a
    //! MOLOPT basis (7 shared exponents down to 0.02) a 7x7 exp product over a box the size of the cell's
    //! periodic images.  The transition collocation (\c ForTransitionBoxes) sums primitive pairs the same way.  Returns false -- nothing written -- only when the pair is
    //! beyond the tensor extent (lp >= \c kMaxPoly), and the caller walks.
    //! Each primitive pair on its OWN level (\c PrimitivePairLevel; \a contractionPairLevel the LMultiplet pair's), \a dst holding every level.
    bool ContractPrimitivePairs(size_t i0, size_t nI, size_t j0, size_t nJ, const rvec3_t& Roff, const UnitCell& A,
                                const std::vector<ivec3_t>& N_L, const LevelRoute& route, size_t contractionPairLevel, double eps, const double* w,
                                std::vector<rvec_t>& dst, LevelCensus* census=nullptr) const;
    //! The quadrature weight of level \a L RELATIVE to the LMultiplet pair's level \a contractionPairLevel: the gathers scale a whole LMultiplet pair by
    //! \f$\Omega/N_{L_{\rm pair}}\f$ after the offset sum, so a primitive pair gathered on its own level carries \f$N_{L_{\rm pair}}/N_L\f$.
    //! THROWS when the caller's field is missing a level a primitive pair routes to.
    static double LevelWeightRatio(const std::vector<size_t>& sizes, size_t L, size_t contractionPairLevel);
    template <class Vec>
    static std::vector<size_t> LevelSizes(const std::vector<Vec>& V_L)
    { std::vector<size_t> n; n.reserve(V_L.size()); for (const Vec& v : V_L) n.push_back(v.size()); return n; }
    //! The GATHER twin of \c ContractPrimitivePairs -- the same primitive-pair boxes, so the two stay exact
    //! adjoints: \a bOut (row-major nI x nJ) = the per-component-pair integrals summed over primitive pairs.
    //! Each primitive pair on its OWN level (\c PrimitivePairLevel), \a bOut in the LMultiplet pair level's weight (\c LevelWeightRatio).
    bool GatherPrimitivePairs(size_t i0, size_t nI, size_t j0, size_t nJ, const rvec3_t& Roff, const UnitCell& A,
                              const std::vector<ivec3_t>& N_L, const LevelRoute& route, size_t contractionPairLevel, double eps,
                              const std::vector<rvec_t>& V_L, const std::vector<size_t>& sizes, double* bOut,
                              LevelCensus* census=nullptr) const;
    bool IsContracted(size_t i0, size_t j0) const
    { return radials[i0]->GetExponents().size()!=1 || radials[j0]->GetExponents().size()!=1; }
    //! One Cartesian pair integral read out of the moments \a M: \f$\int V\,(r-A)^{p_i}(r-B)^{p_j}e^{\ldots}\f$ for the powers \a pi, \a pj
    //! (unnormalized, \c MomentsToPairs' inner sum); 0 when a power is negative (a jet's n x^{n-1} term at n = 0).
    double ShiftedPair(const MomentCube& M, const PairPoly& q, const int pi[3], const int pj[3]) const;
    //! \brief THE CONTRACTED-CUBE JETS (the fast path of the jet walk): for the kept component pairs (\a ia, \a jb) of
    //! LMultiplet pair (\a i0, \a j0) at \a Roff, accumulate into \a acc what \c WalkLMultipletPairBox's jet arm feeds the pullback and the virial:
    //! a Cartesian Gaussian's gradient is \f$\partial_x[x^n\ldots e^{-\alpha r^2}]=n\,x^{n-1}\ldots-2\alpha\,x^{n+1}\ldots\f$, the SAME
    //! Gaussian, so each jet is two polarization-shifted pair integrals of the cube's moments (degree l_p+1), and the virial's moment
    //! \f$d_b\partial_a\chi\f$ one shift more (l_p+2).  Layout per kept pair: \a virial false, 6 = \f$\sum V\partial\chi_i\chi_j\f$ (3) then
    //! \f$\sum V\chi_i\partial\chi_j\f$ (3); true, 10 = the moment, row-major (a,b), then \f$\sum V\chi_i\chi_j\f$.  Per PRIMITIVE pair on a
    //! contracted LMultiplet pair, each on its own box (\c GatherPrimitivePairs' boxes), else one box (\c MakeBoxGeom): the production gather's
    //! truncation.  Returns false -- nothing written -- when l_p plus the shift is beyond the tensor extent (the caller walks).
    bool CubeJets(size_t i0, size_t j0, const rvec3_t& Roff, const UnitCell& A, const std::vector<ivec3_t>& N_L, const LevelRoute& route,
                  size_t contractionPairLevel, double eps, const std::vector<rvec_t>& V_L, const std::vector<size_t>& sizes,
                  const std::vector<size_t>& ia, const std::vector<size_t>& jb, bool virial, double* acc,
                  LevelCensus* census=nullptr) const;


    //! The COLLOCATION KERNEL, both directions at once (they must agree or the adjoint breaks).  ON by default: the separable contraction is
    //! 3.6-5.0x faster than the walk and more accurate (it has no per-component screen).  \c CollocationRoute::contractCube false, a unit
    //! test's route, goes back to \c ForLMultipletPairBox, the REFERENCE the unit tests check the kernel against.
    bool UseContractCube() const { return itsRoute.contractCube; }

    //! \brief Walk the raster box of one pair of LMultiplets, handing each point's component values to \a f.
    //! \param i0 first function of the bra LMultiplet.
    //! \param nI its number of components.
    //! \param j0 first function of the ket LMultiplet.
    //! \param nJ its number of components.
    //! \param Roff the lattice translation of the ket's image.
    //! \param A the cell the raster divides.
    //! \param N the raster's divisions.
    //! \param f called \c f(rasterIndex, fI, fJ) at each point surviving the ellipsoid pre-screen.
    //! \param epsEff the screening floor; negative = the density's (\c kDensityEps).
    template <class F>
    void ForLMultipletPairBox(size_t i0, size_t nI, size_t j0, size_t nJ, const rvec3_t& Roff,
                         const UnitCell& A, const ivec3_t& N, F&& f, double epsEff=-1.0) const   // epsEff<0: the floor kDensityEps()
    {   WalkLMultipletPairBox<false>(i0,nI,j0,nJ,Roff,A,N,std::forward<F>(f),epsEff); }
    //! The components and their r-GRADIENTS at one walk point (\c ForLMultipletPairBoxJets): \c f[a] and \c g[c][a] = \f$\partial_c\f$ of it, and
    //! the point's displacement \c d from the function's (imaged) centre, which a strain derivative weights the gradient by.
    struct PointJets { const double* f; const double* g[3]; rvec3_t d; };   //!< \c d: the point's displacement from the function's centre (r − R)
    //! \brief THE JET TWIN of \c ForLMultipletPairBox: the SAME box, chord, screens,
    //! wrap and points, delivering each component's value AND its gradient in r, \c f(rasterIndex, jetsI, jetsJ).  One walk body
    //! (\c WalkLMultipletPairBox) serves both, so the twin cannot drift from the reference: its values are BIT-IDENTICAL to the walk's.
    //! The gradient of a Cartesian Gaussian in closed form, per axis:
    //! \f$\partial_x[x^n y^l z^m R(r^2)]=n x^{n-1}y^l z^m R+x^{n+1}y^l z^m\,2R'\f$, \f$2R'=\sum_p g_p(-2\alpha_p)e^{-\alpha_p r^2}\f$.
    //! CLIENT: \c IntegratePotentialPullback (the derivative of the gather at fixed field).
    template <class F>
    void ForLMultipletPairBoxJets(size_t i0, size_t nI, size_t j0, size_t nJ, const rvec3_t& Roff,
                             const UnitCell& A, const ivec3_t& N, F&& f, double epsEff) const
    {   WalkLMultipletPairBox<true>(i0,nI,j0,nJ,Roff,A,N,std::forward<F>(f),epsEff); }
    //! \brief THE REFERENCE WALK, ROUTED: each PrimitivePair of contraction pair (\a i0, \a j0) walked on ITS OWN level (\c PrimitivePairLevel), exactly as the
    //! separable kernel routes it, so the reference and the fast path agree by construction.  The walk is what runs when the kernel declines
    //! (lp beyond \c kMaxPoly: g LMultiplets in a jet) and under a test's \c CollocationRoute::contractCube false.  \c f(level, rasterIndex, I, J)
    //! with \c I, \c J the walk's per-point values (or jets); \a census tallies each box.  An uncontracted pair is one primitive pair.
    template <bool kJets, class F>
    void ForPrimitivePairBoxes(size_t i0, size_t nI, size_t j0, size_t nJ, const rvec3_t& Roff, const UnitCell& A,
                               const std::vector<ivec3_t>& N_L, const LevelRoute& route, size_t contractionPairLevel, double epsEff,
                               F&& f, LevelCensus* census=nullptr) const
    {
        if (epsEff<0.0) epsEff=kDensityEps();
        const rvec_t ei=radials[i0]->GetExponents(), ej=radials[j0]->GetExponents();
        const bool whole = ei.size()==1 && ej.size()==1;
        const rvec3_t Ri=radials[i0]->GetCenter(), Rj=radials[j0]->GetCenter()+Roff;
        for (size_t ip=0;ip<ei.size();ip++)
            for (size_t jp=0;jp<ej.size();jp++)
            {
                const size_t L = whole ? contractionPairLevel : PrimitivePairLevel(route, contractionPairLevel, ei[ip], ej[jp], PairDegree(i0,j0));
                if (census)
                {
                    const BoxGeom g=MakeBoxGeomFor(ei[ip],Ri,ej[jp],Rj,A,N_L[L],epsEff);
                    const size_t own=RouteLevel(route, ei[ip]+ej[jp], PairDegree(i0,j0));
                    if (g.live) census->Walked(L, (*route.ecut)[L]>(*route.ecut)[own], BoxPoints(g));
                }
                WalkLMultipletPairBox<kJets>(i0,nI,j0,nJ,Roff,A,N_L[L],
                                        [&](size_t idx, const auto& I, const auto& J){ f(L,idx,I,J); }, epsEff,
                                        whole ? -1 : int(ip), whole ? -1 : int(jp));
            }
    }
    //! The ONE walk body: \a kJets adds the gradients, and nothing else changes (the non-jet arm is the historical walk, unchanged).
    //! \a ipOnly / \a jpOnly >= 0: walk ONE primitive of each contraction (\c ForPrimitivePairBoxes, which routes it to its own level);
    //! -1 = the whole contraction, the historical walk.
    template <bool kJets, class F>
    void WalkLMultipletPairBox(size_t i0, size_t nI, size_t j0, size_t nJ, const rvec3_t& Roff,
                          const UnitCell& A, const ivec3_t& N, F&& f, double epsEff, int ipOnly=-1, int jpOnly=-1) const
    {
        const size_t i=i0, j=j0;                             // the LMultiplet's representative (radials are shared)
        rvec_t ei=radials[i]->GetExponents(), gi=radials[i]->GetCoeffs();
        rvec_t ej=radials[j]->GetExponents(), gj=radials[j]->GetCoeffs();
        if (ipOnly>=0) { const double e=ei[ipOnly], g=gi[ipOnly]; ei=rvec_t(1,e); gi=rvec_t(1,g); }
        if (jpOnly>=0) { const double e=ej[jpOnly], g=gj[jpOnly]; ej=rvec_t(1,e); gj=rvec_t(1,g); }
        const rvec3_t Ri=radials[i]->GetCenter(), Rj=radials[j]->GetCenter()+Roff;   // chi_j imaged to cell Roff
        double aMinI=ei[0]; for (double e:ei) aMinI=std::min(aMinI,e);
        double aMinJ=ej[0]; for (double e:ej) aMinJ=std::min(aMinJ,e);
        // The box geometry lives in MakeBoxGeomFor, so the separable-contraction kernel shares it rather than re-deriving it (see BoxGeom).
        // On the whole contraction this is MakeBoxGeom's call exactly (same exponents, same centres) -> bit-identical.
        if (epsEff<0.0) epsEff=kDensityEps();
        const BoxGeom bg=MakeBoxGeomFor(aMinI,Ri,aMinJ,Rj,A,N,epsEff);
        if (!bg.live) return;                                // screen (1): the whole box is below eps
        const rvec3_t P=bg.P;
        const int hwx=bg.hw[0], hwy=bg.hw[1], hwz=bg.hw[2];
        const long cx=bg.c0[0], cy=bg.c0[1], cz=bg.c0[2];
        // Screen (3) is the REACH SPHERE the box is already the BOUNDING BOX OF -- capped by the historical
        // fixed log margin lnE+12 (2026-08-26).  The old bound was lnE+12 alone, and for a DIFFUSE pair that
        // exceeds the box entirely (pMin=0.3 gives r_screen=10.8 au against reach=9.76): the screen never
        // fired, so the CORNERS of the bounding box -- ~48% of its points, every one with an exponential
        // envelope already below epsEff -- paid the full exp/poly evaluation, and the consumer's own
        // |val|<eps test then threw the results away.  Screening on the sphere makes the kept set ISOTROPIC
        // instead of a rectangular hull (which was an artifact of the walk order, not of any tolerance).
        //
        // THE MARGIN IS NOT LOST, it is the one the box already grants: pMin*reach^2+pf expands to
        // lnE + 2 sqrt(pMin (lnE-pf)) + pMin, i.e. reach's +1 a.u. polynomial margin re-expressed in logs
        // (+5.5 at pMin=0.3), and the min() keeps the old +12 wherever it is the tighter of the two (sharp
        // pairs).  So this drops ONLY terms the axis-wise box truncation was already dropping at the same
        // radius.  Measured: Si and NaF total energies unchanged to every printed digit on BOTH the cached
        // and the uncached path (NaF to 12 s.f.), against a cached-vs-uncached spread of 1.25e-6 that this
        // sits far beneath; 771/771.  GPW_SPHERE_SCREEN=0 restores the rectangular hull for A/B.
        const double lnCut=bg.lnCut;                         // screen (3), see BoxGeom
        const rvec3_t sx=bg.sx, sy=bg.sy, sz=bg.sz;          // the constant per-index lattice steps
        const rvec3_t r00=bg.r00;                            // the box's first corner
        const double Rq=bg.Rq, Csz=bg.Csz;                   // the chord bound and its leading coefficient
        // The per-component factor arrays, allocated ONCE per box (kMaxLMultiplet bounds a Cartesian LMultiplet:
        // (L+1)(L+2)/2 = 45 at L=8, well past any basis seen here).
        assert(nI<=kMaxLMultiplet && nJ<=kMaxLMultiplet && "ForLMultipletPairBox: LMultiplet wider than kMaxLMultiplet components");
        double fI[kMaxLMultiplet], fJ[kMaxLMultiplet];
        // MONOMIAL POWER TABLES (2026-08-26).  The point body used to evaluate pols[i](d) per component --
        // three intpow/uintpow calls each -- and BOTH Polarization::operator() and uintpow are out-of-line
        // CROSS-DSO calls from here (perf on the uncached Si kernel: Polarization 12.1% + 1.7% @plt,
        // uintpow 6.1% + 1.2% @plt = ~21% of the walk spent producing x^n y^l z^m).  But an LMultiplet's
        // components are the monomials of ONE degree over the SAME displacement, so the per-axis powers
        // x^0..x^{Lx} are SHARED across them: build the three tables once per point and index them.
        // PowerTable reproduces uintpow's exact associations, so every fI/fJ is BIT-IDENTICAL.
        static constexpr int kMaxDeg=8;                     // (L+1)(L+2)/2 = 45 = kMaxLMultiplet at L=8
        int pnI[kMaxLMultiplet], plI[kMaxLMultiplet], pmI[kMaxLMultiplet], pnJ[kMaxLMultiplet], plJ[kMaxLMultiplet], pmJ[kMaxLMultiplet];
        int LxI=0,LyI=0,LzI=0, LxJ=0,LyJ=0,LzJ=0;
        for (size_t a=0;a<nI;a++)
        {
            const Polarization& p=pols[i0+a];
            pnI[a]=p.n; plI[a]=p.l; pmI[a]=p.m;
            LxI=std::max(LxI,p.n); LyI=std::max(LyI,p.l); LzI=std::max(LzI,p.m);
        }
        for (size_t b=0;b<nJ;b++)
        {
            const Polarization& p=pols[j0+b];
            pnJ[b]=p.n; plJ[b]=p.l; pmJ[b]=p.m;
            LxJ=std::max(LxJ,p.n); LyJ=std::max(LyJ,p.l); LzJ=std::max(LzJ,p.m);
        }
        assert(LxI<=kMaxDeg && LyI<=kMaxDeg && LzI<=kMaxDeg && LxJ<=kMaxDeg && LyJ<=kMaxDeg && LzJ<=kMaxDeg
               && "ForLMultipletPairBox: monomial degree beyond kMaxDeg");
        // +2: the jet arm reads x^{n+1} (the non-jet arm fills and reads only 0..L, as it always did).
        double pxI[kMaxDeg+2], pyI[kMaxDeg+2], pzI[kMaxDeg+2], pxJ[kMaxDeg+2], pyJ[kMaxDeg+2], pzJ[kMaxDeg+2];
        [[maybe_unused]] double gIx[kMaxLMultiplet], gIy[kMaxLMultiplet], gIz[kMaxLMultiplet], gJx[kMaxLMultiplet], gJy[kMaxLMultiplet], gJz[kMaxLMultiplet];   // the jet arm's
        // INCREMENTAL MODULO WRAP (2026-08-26).  The wrap used to cost SIX integer divisions per point
        // (((g%N)+N)%N on each axis) even though the grid index advances by exactly ONE per loop step.
        // Starting from an in-range residue and bumping it by 1 with a compare reproduces the same
        // residue for ANY number of wraps, so mx/my hoist to their own loops (their residue is constant
        // across the inner ones) and the row offset (mx*N.y+my)*N.z hoists with them -- the innermost
        // body keeps one compare.  Integer arithmetic: identical indices, not merely equivalent ones.
        auto wrap0=[](long g, int n){ return size_t(((g%n)+n)%n); };   // once per axis per loop, not per point
        rvec3_t rx=r00;
        size_t mx=wrap0(cx-hwx,N.x);
        for (int dx=-hwx; dx<=hwx; dx++, rx=rx+sx, mx=(mx+1==size_t(N.x)?0:mx+1))
        {
            rvec3_t ry=rx;
            size_t my=wrap0(cy-hwy,N.y);
            const size_t planeBase=mx*size_t(N.y);
            for (int dy=-hwy; dy<=hwy; dy++, ry=ry+sy, my=(my+1==size_t(N.y)?0:my+1))
            {
                // Solve this line's chord: t^2 Csz + t bq + cq <= 0, t = dz+hwz in [0, 2hwz].
                const rvec3_t g0=ry-P;
                const double bq=2.0*(g0.x*sz.x+g0.y*sz.y+g0.z*sz.z);
                const double cq=(g0.x*g0.x+g0.y*g0.y+g0.z*g0.z)-Rq;
                const double Dq=bq*bq-4.0*Csz*cq;
                if (Dq<0.0) continue;                                  // the line misses the sphere entirely
                const double sq=std::sqrt(Dq), inv=0.5/Csz;
                int t0=int(std::floor((-bq-sq)*inv))-1;                // widened by a point at each end
                int t1=int(std::ceil ((-bq+sq)*inv))+1;
                if (t0<0) t0=0;
                if (t1>2*hwz) t1=2*hwz;
                if (t0>t1) continue;
                rvec3_t r=ry;
                size_t mz=wrap0(cz-hwz,N.z);
                const size_t rowBase=(planeBase+my)*size_t(N.z);
                // Walk the HEAD the cheap way.  r is still ACCUMULATED point by point (never jumped to
                // ry + t0*sz, which would round differently and, being a z-only shortcut, would make the
                // walk anisotropic -- the defect that sank the exp recurrence, doc/OpenWork.md).  So every
                // point the body sees carries exactly the r it carried before.
                for (int t=0;t<t0;t++) { r=r+sz; mz=(mz+1==size_t(N.z)?0:mz+1); }
                for (int dz=-hwz+t0; dz<=-hwz+t1; dz++, r=r+sz, mz=(mz+1==size_t(N.z)?0:mz+1))
                {
                    const rvec3_t di=r-Ri, dj=r-Rj;
                    const double ri2=di.x*di.x+di.y*di.y+di.z*di.z, rj2=dj.x*dj.x+dj.y*dj.y+dj.z*dj.z;
                    if (aMinI*ri2+aMinJ*rj2 > lnCut) continue;   // slowest term < eps*e^-12 -> skip exp/poly evals
                    if constexpr (!kJets)
                    {
                    double radI=0.0; for (size_t p=0;p<ei.size();p++) radI+=gi[p]*std::exp(-ei[p]*ri2);
                    double radJ=0.0; for (size_t q=0;q<ej.size();q++) radJ+=gj[q]*std::exp(-ej[q]*rj2);
                    // Associated exactly as the unblocked (ni*pols[i](di)*radI)*(nj*pols[j](dj)*radJ) was.
                    PowerTable(di.x,LxI,pxI); PowerTable(di.y,LyI,pyI); PowerTable(di.z,LzI,pzI);
                    PowerTable(dj.x,LxJ,pxJ); PowerTable(dj.y,LyJ,pyJ); PowerTable(dj.z,LzJ,pzJ);
                    for (size_t a=0;a<nI;a++) fI[a]=ns[i0+a]*((pxI[pnI[a]]*pyI[plI[a]])*pzI[pmI[a]])*radI;
                    for (size_t b=0;b<nJ;b++) fJ[b]=ns[j0+b]*((pxJ[pnJ[b]]*pyJ[plJ[b]])*pzJ[pmJ[b]])*radJ;
                    assert(mz==size_t((((cz+dz)%N.z)+N.z)%N.z) && "incremental z wrap drifted from the modulo");
                    f(rowBase+mz, fI, fJ);
                    }
                    else
                    {
                    double radI=0.0, rdI=0.0;   // R and 2R' (the radial's r^2-derivative, doubled)
                    for (size_t p=0;p<ei.size();p++) { const double e=gi[p]*std::exp(-ei[p]*ri2); radI+=e; rdI-=2.0*ei[p]*e; }
                    double radJ=0.0, rdJ=0.0;
                    for (size_t q=0;q<ej.size();q++) { const double e=gj[q]*std::exp(-ej[q]*rj2); radJ+=e; rdJ-=2.0*ej[q]*e; }
                    PowerTable(di.x,LxI+1,pxI); PowerTable(di.y,LyI+1,pyI); PowerTable(di.z,LzI+1,pzI);
                    PowerTable(dj.x,LxJ+1,pxJ); PowerTable(dj.y,LyJ+1,pyJ); PowerTable(dj.z,LzJ+1,pzJ);
                    // d/dx [x^n y^l z^m R] = n x^{n-1} y^l z^m R + x^{n+1} y^l z^m 2R'
                    auto jet=[](int n, const double* p, double R, double Rd)
                    { return (n>0 ? double(n)*p[n-1]*R : 0.0) + p[n+1]*Rd; };
                    for (size_t a=0;a<nI;a++)
                    {
                        const double c=ns[i0+a], X=pxI[pnI[a]], Y=pyI[plI[a]], Z=pzI[pmI[a]];
                        fI [a]=c*((X*Y)*Z)*radI;
                        gIx[a]=c*jet(pnI[a],pxI,radI,rdI)*Y*Z;
                        gIy[a]=c*X*jet(plI[a],pyI,radI,rdI)*Z;
                        gIz[a]=c*X*Y*jet(pmI[a],pzI,radI,rdI);
                    }
                    for (size_t b=0;b<nJ;b++)
                    {
                        const double c=ns[j0+b], X=pxJ[pnJ[b]], Y=pyJ[plJ[b]], Z=pzJ[pmJ[b]];
                        fJ [b]=c*((X*Y)*Z)*radJ;
                        gJx[b]=c*jet(pnJ[b],pxJ,radJ,rdJ)*Y*Z;
                        gJy[b]=c*X*jet(plJ[b],pyJ,radJ,rdJ)*Z;
                        gJz[b]=c*X*Y*jet(pmJ[b],pzJ,radJ,rdJ);
                    }
                    f(rowBase+mz, PointJets{fI,{gIx,gIy,gIz},di}, PointJets{fJ,{gJx,gJy,gJz},dj});
                    }
                }
            }
        }
    }
    //! \brief The LMultiplet pair's product PREFACTOR exponent at cross-cell offset \a Roff:
    //! \f$\mathrm{pf}=\tfrac{\alpha^I_{\min}\alpha^J_{\min}}{\alpha^I_{\min}+\alpha^J_{\min}}|R_i-R_j-R_{off}|^2\f$,
    //! screen (1) of \c ForLMultipletPairBox.  \f$e^{-\mathrm{pf}}\f$ bounds EVERY value in the box, so a
    //! consumer whose tolerance is \f$\varepsilon\f$ can drop the whole (pair, offset) term when
    //! \f$\mathrm{pf}\ge-\ln\varepsilon\f$ -- without walking anything.
    //!
    //! WHY IT IS EXPOSED (stage B): \c pf is an LMultiplet property but the D-aware tolerance
    //! \f$\varepsilon_{ij}=\varepsilon/|c_{ij}|\f$ is PER COMPONENT PAIR, so a blocked walk that only
    //! consulted its union tolerance would silently WALK terms the unblocked per-component box killed
    //! outright -- which is what turned the LMultiplet hoist into a wash on the D-aware SCF path (measured:
    //! 1.03-1.08x before this, against 2.13x on the uniform-tolerance local-PP sweep).  Pre-filtering the
    //! component pairs on their OWN tolerance restores the kill exactly, and shrinks the union box to the
    //! survivors as a bonus.
    double PairPrefactorExp(size_t i0, size_t j0, const rvec3_t& Roff) const;
    //! The SINGLE-PAIR box (the \f$1\times1\f$ case of \c ForLMultipletPairBox): calls
    //! \c f(rasterIndex, \f$\chi_i(r)\chi_j(r-R_j-R_{off})\f$) at each screened-in, wrapped grid point.
    //! Kept as the name every single-pair consumer speaks; the walk itself is not duplicated.
    template <class F>
    void ForPairBox(size_t i, size_t j, const rvec3_t& Roff, const UnitCell& A, const ivec3_t& N, F&& f,
                    double epsEff=-1.0) const   // epsEff<0: the floor kDensityEps()
    {
        if (epsEff<0.0) epsEff=kDensityEps();
        ForLMultipletPairBox(i,1,j,1,Roff,A,N,
                        [&](size_t idx, const double* fI, const double* fJ)
                        {
                            const double val=fI[0]*fJ[0];
                            if (std::fabs(val)<epsEff) return;
                            f(idx,val);
                        }, epsEff);
    }
    // --- THE BOX TASK LIST for the analytic collocation / integrate-back -----------------------------------
    // doc/CollocationRewritePlan.md 3c.  A TASK is one (LMultiplet pair, cross-cell offset): the unit of work that
    // the box walk and the separable-contraction kernel both consume.  Enumerating and screening them is pure
    // GEOMETRY -- identical across SCF iterations, across k-blocks and across the two directions -- so it is
    // derived ONCE per basis instance (the cell and the centres ARE this basis's own data) and only the
    // ARITHMETIC repeats.
    //
    // THIS REPLACED A 4 GB VALUE CACHE (2026-08-27, plan step 7).  The old design stored the per-point pair
    // VALUES, O(n^3) per (pair, offset) -- 3.9 GB on the MnO magnetic cell -- because the on-the-fly walk was
    // ~100x off CP2K's and re-evaluating every iteration was unaffordable.  Once the separable contraction
    // landed the same 3.9 GB bought only ~1.1x on the run (2.9x on the two box-walk buckets, which are now
    // ~58% of it), so the trade stopped being defensible: measured on the MnO acceptance probe, peak RSS
    // 3915 -> 155 MB against ~1.1x CPU.  The task list is the O(1)-per-task residue of that cache -- ~40 B
    // against ~100 kB per task -- and it is what makes "re-evaluate every iteration" a DESIGN rather than a
    // regression.
    //
    // THE LIST IS NOT WHERE THE TIME WAS, and that is measured, not assumed
    // (M_PG_BoxWalk.OffsetEnumerationIsNotTheCost): enumerating + screening all 4482 tasks of an MnO-shaped
    // fixture costs 2.26 ms against 2294 ms to walk them -- 0.10% of the pass.  So this hoists the geometry
    // for the reasons above and for the longest-first parallel order below, NOT to save the enumeration.
    //
    // D NEVER ENTERS IT (plan 2a).  The list is screened at the bare tolerance kDensityEps; a per-iteration
    // density weight can only RAISE a pair's tolerance (eps_ij = eps/|c_ij| >= eps), hence only ever REMOVE
    // tasks, never add one.  The static list is therefore a strict SUPERSET, and the D-aware screen stays an
    // O(1) per-task predicate outside the walk.  The T3 fold is likewise a per-iteration filter, so the list
    // is fold-independent and survives every fold change.
    struct BoxTask
    {
        ivec3_t n{0,0,0};      //!< the integer cell offset (the caller's Bloch-phase key)
        rvec3_t Roff{0,0,0};   //!< its Cartesian translation
        double  pf=0.0;        //!< PairPrefactorExp: screen (1), an LMultiplet-pair property of this offset
    };
    struct LMultipletPairTasks { std::vector<BoxTask> tasks; };
    //! The tasks of every LMultiplet pair, indexed exactly as the (a<=b) LMultiplet-pair loops enumerate them.  Built
    //! lazily on first use and never invalidated -- \a A and the centres are this basis instance's own data,
    //! the same assumption the integrate-back memo makes.
    const std::vector<LMultipletPairTasks>& BoxTasks(const UnitCell& A) const;
    //! The LMultiplet-pair visiting order for the THREADED loops: LONGEST FIRST, so a \c schedule(dynamic) loop
    //! cannot end on its biggest chunk (plan 3c reason 2).  The task COUNT is the proxy -- boxes within one
    //! LMultiplet pair differ only by the offset's prefactor, so the count tracks the work.
    //! \note The SERIAL loops keep the natural order: reordering changes the cross-pair grid reduction, and
    //! serial is the bit-anchor path.  A threaded run already reorders that reduction by construction.
    const std::vector<size_t>& BoxTaskOrder(const UnitCell& A) const;
    //! \brief THE SET-PAIR TASK GROUPS, CP2K's set-pair task list.  The LMultiplet
    //! pairs of the (a<=b) enumeration (\c BoxTasks' index), grouped by their pair of \c ExponentSets.  Every member of a group has the same
    //! exponents on the same two centres, hence the SAME box tasks (\c BoxTasks reads only the exponents and the centres; checked here, and
    //! a mismatch THROWS), the same contraction-pair level and the same primitive pairs.  So the collocation and the gather walk ONE cube per
    //! (group, offset, primitive pair) for every member at once, instead of one per member: on a MOLOPT basis every contraction and every l
    //! of an atom shares its set, so a set pair carries up to (contractions x l's)² LMultiplet pairs.  \c members: LMultiplet-pair indices, ascending;
    //! \c order: the groups longest first (the threaded loops, as \c BoxTaskOrder).  Geometry-fixed: built once.
    struct SetPairGroups { std::vector<std::vector<size_t>> members; std::vector<size_t> order; };
    const SetPairGroups& SetPairTaskGroups(const UnitCell& A) const;
    // --- T3 route (b) STREAM FOLD (doc/SymmetryUpgradePlan.md §6b) -----------------------------------------
    // Fold the (pair i<=j, offset n) collocation terms under the imposed crystal ops {W|tau}.  Pure
    // geometry-fixed bookkeeping, derived once like the box task list: per accepted op, the basis map
    // i -> (i', s_i, L_i) (partner function + Cartesian-monomial sign + integer cell offset of the image
    // centre); per canonical pair slot, either REPRESENTATIVE (with the pair-stabilizer's action on its
    // offset list) or IMAGE (edge to its rep: sigma = s_i s_j, Hermitian flip).  A triple maps as
    //     g.(i,j,n) = (i', j', W n + L_j - L_i),   sign sigma = s_i s_j,
    // canonicalized through the Hermitian twin (i,j,n)~(j,i,-n); on the DIAGONAL the twin acts within the
    // pair ((i,i,n) and (i,i,-n) have the SAME wrapped product field -- an integer-cell translate), carried
    // as an extra offset involution.  For a group-symmetric D (D_{i'j'} = sigma D_ij -- what §3 imposition
    // asserts) the signs cancel between weight and stream, so REDUCED replay scatters each representative
    // triple with its plain orbit multiplicity (pairMult x offset within-multiplicity) and the caller's
    // dense group-average (SymmetrizeGMap / SymmetrizeRaster -- exact at ANY raster N: integer W = exact
    // voxel map, tau rides the FFT shift) reproduces the full collocation.  NO sparse stream is ever
    // index-permuted, hence NO §5 raster-commensurability precondition (the §6b verdict).  Integrate-back
    // gathers representative pairs only (within-multiplicity weights) and fills partners by the
    // representation transform h_{i'j'} = sigma h_ij -- exact for a group-symmetric V, and the exact
    // adjoint of the reduced scatter (symmetrize V first; §6b item 5).  A pair fixed by an op with
    // sigma = -1 carries D_ij = 0 under the imposed group: DEAD (skipped; h = 0 is its projected value).
    // GENERAL k (T3.4): the fold takes the block's kFrac and folds under the LITTLE GROUP of k only
    // (guarded here).  For little-group ops
    // e^{2πik·Wn} == e^{2πik·n} (mod 1), so the replay multiplicities stay plain integers; k enters only
    // the edge factor zeta = sigma e^{2πik·(L_j-L_i)} -- the dead rule (non-flip self-edge with zeta != 1)
    // and the h image fill h_{i'j'} = zeta h_ij.  Flip (Hermitian-twin) self-edges at k != Γ pin only the
    // PHASE of D_ij (conj(D) = zeta D): never dead, conservatively not folded under.
    // The fold record lives on the face (OOD-SOLID V-SYMOPS-ON-BASIS): this class builds it and reads it, the client holds it.
    using StreamFold = Gaussian::StreamFold;
    using OpMap      = StreamFold::OpMap;
    using StabEntry  = StreamFold::StabEntry;
    using PairEdge   = StreamFold::PairEdge;
    static long long OffKey(const ivec3_t& v)
    {   return ((long long)(v.x+(1<<20))<<42) | ((long long)(v.y+(1<<20))<<21) | (long long)(v.z+(1<<20)); }
    static ivec3_t IntApply(const Matrix3D<double>& W, const ivec3_t& v);     // exact integer action (W integer-valued)
    //! Decompose the op's CARTESIAN action \f$R=A\,W\,A^{-1}\f$ as a signed axis permutation
    //! \f$(R^\top u)_a = s_a\,u_{q_a}\f$.  False when \f$R\f$ genuinely mixes axes (non-cubic lattices) --
    //! the op is then dropped from the fold (folding merely reduced; general LMultiplet-mixing is a later
    //! increment, doc/SymmetryUpgradePlan.md §6b item 2).
    bool CartSignedPerm(const UnitCell& A, const Matrix3D<double>& W, int q[3], int s[3]) const;
    //! Realises \c Gaussian::StreamFoldable::MakeStreamFold (forwarded by the host IBS): BUILD the stream fold for a block at fractional
    //! crystal momentum \a kFrac (default \f$\Gamma\f$) and return it; null when \a ops is empty or none survives.  A pure builder: the
    //! client holds the fold and passes it to every collocation call.
    //! T3.4: ops must lie in the LITTLE GROUP of \a kFrac (they keep it, up to a reciprocal lattice vector); a
    //! non-little-group op is DROPPED here (belt + braces -- it relates different k-blocks, not terms
    //! within this one).  For little-group ops the replay weights keep their plain integer
    //! multiplicities (the \f$e^{2\pi ik\cdot Wn}\equiv e^{2\pi ik\cdot n}\f$ cancellation); \a kFrac
    //! enters only the edge factors \f$\zeta\f$ (dead rule + h image fill).
    std::shared_ptr<const StreamFold> MakeStreamFold(const std::vector<Symmetry::SymOp>& ops, const UnitCell& A,
                                                     const rvec3_t& kFrac=rvec3_t(0,0,0)) const;

    //! PROJECT, DON'T SAMPLE (T3.5, doc/SymmetryUpgradePlan.md §6b): the ORBIT AVERAGE of \a D over each
    //! pair orbit, indexed by canonical slot \f$[i\,n+j]\f$ and filled at REPRESENTATIVE slots only (the
    //! only ones the reduced replay reads).  Empty when no fold is armed.
    //!
    //! The reduced replay reads ONE D element per orbit.  Reading the representative's own value SAMPLES
    //! the orbit, which is a projection only if \f$D\f$ already obeys \f$D_{i'j'}=\zeta D_{ij}\f$ -- i.e.
    //! it asserts a symmetric iterate, which a DEGENERATE OPEN SHELL at integer fill breaks permanently.
    //! Averaging instead makes the reduced path read
    //! \f$\bar D=P D\f$, and because collocation is LINEAR and EQUIVARIANT
    //! (\f$\rho[g\cdot D]=g\cdot\rho[D]\f$) the caller's dense star-average then gives
    //! \f$P\,\rho_{\rm red}[D]=\rho[P D]=P\,\rho_{\rm full}[D]\f$ -- EXACTLY the unfolded imposed run's
    //! density, for ANY iterate.  So the fold stops imposing more than \c imposeSymmetry already does and
    //! becomes a pure cost decision.  A DEAD pair projects to zero (skipped: its \f$\bar D\f$ IS zero).
    //! Edge algebra: a member slot \f$s\f$ carries \f$D_s=\zeta D_{\rm rep}\f$, or
    //! \f$D_s=\overline{\zeta D_{\rm rep}}\f$ across the Hermitian twin (\c flip), so it contributes
    //! \f$\bar\zeta D_s\f$ resp. \f$\bar\zeta\,\overline{D_s}\f$ to the representative's mean.
    std::vector<dcmplx> FoldProjectedD(const chmat_t& D, const StreamFold* sf) const;

    //! The SCREEN's orbit-consistent value: \f$\max_s|{\rm scr}_s|\f$ over each pair orbit, at representative
    //! slots (empty when no fold is armed).  NOT \c FoldProjectedD -- the integrate-back's \a screenD is the
    //! collocation memo's \c Dscr, a matrix of MAGNITUDES (the elementwise max of \f$|D|\f$ over the spin
    //! channels), not a density matrix.  Signed averaging is meaningless on it and actively harmful: an
    //! orbit whose edges carry mixed \f$\sigma=\pm1\f$ cancels to ~0, the D-aware screen then kills terms
    //! that carry real weight, and H comes out wrong (measured on the imposed O2-in-box triplet:
    //! a 2.3 Ha variational collapse).  A screen must be orbit-INVARIANT so every member is truncated the
    //! same way, and the only safe invariant reduction of a magnitude is the MAXIMUM -- it can only keep
    //! terms, never drop one a member would have kept (the no-cut discipline).
    std::vector<double> FoldScreenMax(const chmat_t& scr, const StreamFold* sf) const;
    //! A screen magnitude that never screens a NaN out: a NaN |D| keeps the term, so H is the unscreened one and the
    //! NaN stays in D, where the energy and the SCF gates read it.  A huge FINITE value, not +inf: a zero bound times it is still 0 (a term
    //! that is exactly zero stays dead), where inf x 0 would be NaN again; /16 leaves room for the off-diagonal x2 and the fold's weights.
    static double ScreenMagnitude(double x) {return std::isnan(x) ? std::numeric_limits<double>::max()/16.0 : x;}

    //! Announce the T3 pair-term fold in the shared [fold] format -- ALWAYS, including when it is off,
    //! because a disarmed run looks identical to an armed one on the console otherwise.  Emitted once, from
    //! the first collocation of a run (it used to ride the stream-cache build, which no longer exists).
    void ReportPairFold(const StreamFold* sf) const;

    // Collocate the grid density onto the multi-grid ladder (Gaussian::LatticeSum1E::CollocateDensity).  The
    // cell-periodic density of the Bloch orbital products chi_i^k conj(chi_j^k) is, per (pair, cross-cell
    // offset R):  rho(r) = Sum_ij Sum_R Re[D_ij e^{-ik.R}] chi_i(r) chi_j(r-R)   (chi real Gaussians; the
    // modulo wrap carries the cell tiling).  The offset phase is the CONJUGATE e^{-ik.R} -- the density
    // convention (rho = Sum D_ij chi_i^k conj(chi_j^k); the ket slot conjugated, doc/GPWPlan.md complex-k fix);
    // summing the full n^2 with the Re[] weight is exact (the (j,i,-R) partner term supplies the conjugate).
    // Each pair scatters on ITS level (PairLevel); Integral of the total = Tr(D S^k) to screening tolerance.
    std::vector<rvec_t> CollocateDensity(const chmat_t& D, const cellphase_t& phase, const UnitCell& A,
                                         const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                         const LatticeScreener& screener,
                                         double relFieldSharp=-1.0, const StreamFold* fold=nullptr) const;
    //! \brief THE COLLOCATION CENSUS (diagnostic \c collocate_census).
    //! Counts what ONE collocation walks, to set it beside CP2K's task list: tasks visited and screened, and the separable-kernel CUBES
    //! (one per primitive pair of a contracted LMultiplet pair, one per uncontracted LMultiplet pair) with their bounding-box points.  Three views:
    //!   - WALKED: each cube at the level the kernel put it on, tallied by the kernel itself (\c ContractPrimitivePairs), beside the
    //!     level its own exponent asks for (\c LevelForExponent); \c finerThanOwn counts the cubes walked on a finer level than that,
    //!     zero on every path;
    //!   - LMultiplet-pair-ROUTED: the same cubes at their LMultiplet pair's level, for comparison;
    //!   - SET PAIRS: the DISTINCT (centre, image centre, exponent pair) cubes.  LMultiplets on one atom sharing an exponent set (every MOLOPT
    //!     basis) give the same key: CP2K's task, where one cube carries every LMultiplet of the set.
    //! Changes no number: it re-builds box geometry beside the walk and only counts.
    static bool CollocateCensusOn();   // read per collocation (not cached), so a test's Diagnostics::Scoped reaches it
    static size_t CensusHash(size_t h, double v);
    //! Tally one live (LMultiplet pair, offset) task's LMultiplet-pair-ROUTED and SET-PAIR views (the WALKED view is the kernel's own tally).
    void CensusTask(LevelCensus& cc, size_t i0, size_t j0, const rvec3_t& Roff, const UnitCell& A,
                    const std::vector<ivec3_t>& N_L, const LevelRoute& route, size_t L, double eps) const;
    //! A GATHER's census (\c collocate_census): its cubes and walks per level and how many sat finer than their own level, under \a key.
    void ReportGatherCensus(const LevelCensus& cc, const std::vector<ivec3_t>& N_L, const char* key) const;
    void ReportCollocationCensus(LevelCensus& cc, const std::vector<ivec3_t>& N_L) const;
    //! \brief THE k-FOLDED COLLOCATION: the SUM of several Bloch blocks' densities of
    //! THIS lattice basis, \f$\rho=\sum_b\sum_{ij}\sum_R\mathrm{Re}[D^b_{ij}e^{-ik_b\cdot R}]\chi_i\chi_j(\cdot-R)\f$, in ONE box walk.
    //! The product \f$\chi_i\chi_j(\cdot-R)\f$ on a box is k-independent; only its coefficient depends on the block, so the blocks are
    //! summed into the real-space density matrix \f$P_{ij}(R)=\sum_b\mathrm{Re}[D^b_{ij}e^{-ik_b\cdot R}]\f$ PER TASK and scattered once
    //! (CP2K's route: one collocation per SCF step whatever the k mesh).  The screener rules on \f$|P_{ij}(R)|\f$, so the terms it drops
    //! differ from the per-block route's at the screening tolerance.  ONE term is the single-block collocation, bit for bit.
    //! \a terms: each block's D (its BZ weight already in it) and its offset phase; every D on this basis's functions.
    std::vector<rvec_t> CollocateDensityFolded(const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms, const UnitCell& A,
                                               const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                               const LatticeScreener& screener,
                                               double relFieldSharp=-1.0, const StreamFold* fold=nullptr) const;
    //! The scatter's and gather's fixed work unit: box tasks [t0, t1) of set-pair group \a group (see CollocateDensityFolded).
    struct ScatterUnit { size_t group, t0, t1; };
    //! PARTITION CONSTANTS: they fix the summation order, never a number's accuracy.  32 box tasks a unit
    //! keeps the per-unit member preparation (O(components^2)) small beside the unit's cubes and splits a typical group (GPW_UT's two-Si
    //! cell: ~56 tasks a pair) into several units; 32 scatter bins load-balance 8-16 threads (two to four bins each) at 32 accumulator
    //! copies of the level grids (1.4 MB each on LiCoO2 k222 DZVP).  The gather needs no bins: each unit keeps its own partial sums.
    static constexpr size_t kScatterTasksPerUnit=32, kScatterBins=32;
    static std::vector<ScatterUnit> ScatterUnits(const SetPairGroups& spg, const std::vector<LMultipletPairTasks>& tl);
    //! Run \a f(c) for every bin c in [0, n): bins to threads dynamically (each bin on one thread), in order when serial.  The FIRST
    //! worker exception is rethrown after the region (an exception escaping an OpenMP construct is std::terminate).
    template <class F> static void RunBins(size_t n, F&& f);
    //! \brief A k-phase TABULATED on a bounding box of lattice offsets.  The phase is a std::function (an exp per call), and a
    //! sweep asks it for the same few thousand offsets over and over (every task of every LMultiplet pair; every pair of a memo replay), and under
    //! the k-fold once per block.  Same values, same order of use: a sweep through the table is bit-identical to calling the phase.
    struct PhaseTable
    {
        ivec3_t lo{0,0,0}; int ny=0, nz=0;
        std::vector<dcmplx> v;
        PhaseTable(const cellphase_t& phase, const ivec3_t& nLo, const ivec3_t& nHi, bool conjugate) : lo(nLo)
        {
            const int nx=nHi.x-nLo.x+1; ny=nHi.y-nLo.y+1; nz=nHi.z-nLo.z+1;
            if (nx<=0 || ny<=0 || nz<=0) { ny=nz=0; return; }
            v.resize(size_t(nx)*ny*nz);
            for (int a=0;a<nx;a++) for (int b=0;b<ny;b++) for (int c=0;c<nz;c++)
            {
                const dcmplx p=phase(ivec3_t(nLo.x+a, nLo.y+b, nLo.z+c));
                v[(size_t(a)*ny+b)*nz+c]= conjugate ? std::conj(p) : p;
            }
        }
        dcmplx operator()(const ivec3_t& n) const {return v[(size_t(n.x-lo.x)*ny+(n.y-lo.y))*nz+(n.z-lo.z)];}
    };
    //! Widen [\a lo, \a hi] to cover \a n (\a any false: start the box at \a n).
    static void Cover(ivec3_t& lo, ivec3_t& hi, const ivec3_t& n, bool& any);
    // --- Phase-independent integrate-back memo ---------------------------------------------------------------
    // h_ij(k) = w_l Sum_n e^{+ik.R_n} B_ij(n), with B_ij(n) = Sum_box chi_i chi_j^n V.  The expensive per-offset
    // reductions B are k-INDEPENDENT (the Bloch phase enters only the final contraction), and the SAME field V
    // is integrated repeatedly: the static local PP by EVERY k-block (once per SCF each), and the per-iteration
    // KS fields once per k-block within an iteration.  So memoize {B_ij(n)} keyed on the EXACT (ladder shape,
    // scale, V_L): the first caller pays the sweep, every other k-block only contracts phases (2026-07-15
    // multi-k profile: the per-k MakeLocalPP sweep alone was ~10% of the anchor).  Like the box task list, the
    // cell A is assumed fixed per basis instance (the centres ARE this basis's data) and is not in the key.
    // Field equality is EXACT per-element (never blaze relaxed equal); contraction order == the direct
    // evaluation's offset order, so a memo hit is BIT-IDENTICAL to recomputation.
    struct PairB         { size_t level=0; std::vector<std::pair<ivec3_t,double>> nb; };  // (offset, B_ij(n))
    struct IntegrateMemo
    {
        std::vector<ivec3_t> N_L; std::vector<double> ecut_L;   // the ladder shape (snapshot key)
        double absRelCutoff=0.0;                                //   + the assignment rule key (0=relative, >0=absolute Ha/exponent)
        double relFieldSharp=-1.0;                              //   + the relative rule's beta floor (level-assignment identity)
        std::vector<rvec_t>  V_L;                               //   + the integrated field itself (exact)
        std::vector<PairB>   B;                                 // indexed [i*n+j], j>=i only
        ivec3_t nLo{0,0,0}, nHi{-1,-1,-1};                      // the offsets' bounding box (a hit tabulates phase(n) on it once)
    };
    static constexpr size_t kMaxIntegrateMemos=4;               // static PP + the iteration's KS fields
    bool SameShape(const IntegrateMemo& m, const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                   double absRelCutoff, double relFieldSharp) const;
    static bool SameField(const std::vector<rvec_t>& a, const std::vector<rvec_t>& b);
    // --- INTEGRATE-BACK CALL CENSUS (GPW_INTEGRATE_CENSUS=1) ----------------------------------------------
    // An INSTRUMENT, not a feature: off by default, costs one hash of the field per call when on.  It exists
    // because the collocation side's call count turned out to hide a 3.7x (the depth-1 CollocMemo, 2026-08-28)
    // and the same question is open here -- the per-iteration KS path passes `screenD`, and screened calls
    // bypass IntegrateMemo BY DESIGN (the active set moves with D while the memo is keyed on V alone), so
    // nothing has ever counted how many of those fields are actually distinct.
    //
    // THREE OUTCOMES, and they call for different fixes:
    //   NEW                      -- genuinely distinct work; the count is the physics.
    //   REPEAT (V and screen)    -- straight redundancy; a (V, screen)-keyed memo would replay it exactly.
    //   REPEAT (V only)          -- the SAME field re-integrated under a WIDENED screen.  Not replayable as
    //                              is, but it says the screen is what defeats the memo, which is a different
    //                              and more interesting problem than "the caller asks twice".
    static bool IntegrateCensus();
    //! FNV-1a over the raw bit patterns.  A diagnostic: a collision mislabels one line of a report and
    //! changes no result, which is why this is not the exact compare IntegrateMemo::SameField uses.
    static size_t BitHash(size_t h, double v);
    static size_t FieldHash(const std::vector<rvec_t>& V_L);
    size_t ScreenHash(const chmat_t* screenD) const;
    //! Classify this call against the recent history and charge the matching ledger bucket (the ledger's
    //! [xN] IS the census).  Keeps the last 32 (field, screen) hashes -- more than an SCF iteration's worth.
    void CensusIntegrateCall(const std::vector<rvec_t>& V_L, const chmat_t* screenD) const;
    // Integrate-back (the collocation ADJOINT): h_ij = <chi_i^k|V|chi_j^k> = Sum_R e^{+ik.R} w_l Sum_box
    // chi_i chi_j^R V, over the SAME screened offsets + compact boxes + wrap + level assignment as collocation
    // -> exact adjoint (Integral rho.V == Tr(D h) to machine precision, variational).  The offset phase here is
    // the DIRECT e^{+ik.R} (the Bloch law on the ket image; conjugate of the density side's weight -- the same
    // +/- pairing as the KB projector's conj(phase), doc/GPWPlan.md complex-k fix).  Hermitian; real at Gamma.
    // Only V is sampled (weighted by the analytic Gaussians), never the sharp orbital product.
    //! \a screenD: OPTIONAL density-magnitude screen (the density-aware active set).  When supplied, each
    //! (pair, offset) is kept exactly when the DENSITY-side collocation of \a screenD keeps it
    //! (|weight|*max|value| >= kDensityEps, the identical criterion) -- so within an SCF iteration the
    //! collocate/integrate ADJOINT is machine-exact on the shared truncated operator, and the sweep only
    //! touches terms the density can resolve.  Screened calls bypass the memo (they are cheap by
    //! construction, and the active set changes with D while the memo is keyed on V alone).
    chmat_t IntegratePotential(const std::vector<rvec_t>& V_L, const cellphase_t& phase, const UnitCell& A,
                               const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                               const LatticeScreener& screener,   // the tolerance POLICY (doc/OldPlans/ScreeningPlan.md)
                               double absRelCutoff=0.0, const chmat_t* screenD=nullptr,
                               double fieldSharpness=0.0,         // beta_loc: the sharp field's own exponent (local-PP)
                               double relFieldSharp=-1.0,         // the relative rule's beta floor (must match collocation)
                               const StaticFieldRoute* staticField=nullptr,          // explicit assignment (static fields)
                               const StreamFold* fold=nullptr,                        // the client's stream fold (null = free)
                               std::shared_ptr<const IntegrateMemo>* memoOut=nullptr) const;   // IntegratePotentialTrace: the memo, not h

    //! \brief THE GATHER'S VALUE AT PAIR WEIGHTS (LatticeCollocation::IntegratePotentialTrace): the static-field gather's memo, its \f$B_{ij}(n)\f$, contracted with \f$w_{ij}(n)\f$ in place of the phase.  The same call
    //! as \c IntegratePotential at a unit phase (so a memo hit skips the gather, and a miss builds the memo the next block's gather replays).
    double IntegratePotentialTrace(const std::vector<rvec_t>& V_L, const PairWeights& w, const UnitCell& A,
                                   const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                   const LatticeScreener& screener, double relFieldSharp, const StaticFieldRoute* staticField=nullptr) const;
    //! \brief The (D, phase) terms of a fold as PAIR WEIGHTS: \f$w_{ij}(n)=\sum_t\mathrm{Re}[\bar D^t_{ij}\varphi_t(n)]\f$,
    //! summed in term order from 0, the arithmetic the folded gathers formed inline (each phase asked once per fill, the value its
    //! \c PhaseTable held).  CLIENT: the gathers' (D, phase) entry points, which the Hartree fold and the XC raster still call with a lent D.
    class PhasedTermWeights : public PairWeights
    {
    public:
        explicit PhasedTermWeights(const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms) : itsTerms(terms) {}
        size_t NumFunctions() const override {return itsTerms.front().first->rows();}
        void Fill(size_t i0, size_t ni, size_t j0, size_t nj, const ivec3_t& n, double* W) const override
        {
            const size_t nT=itsTerms.size();
            std::array<dcmplx,kMaxInline> inl;             // a k mesh's blocks fit inline; a bigger fold allocates
            std::vector<dcmplx> big(nT>kMaxInline ? nT : 0);
            dcmplx* ph= nT>kMaxInline ? big.data() : inl.data();
            for (size_t t=0;t<nT;t++) ph[t]=(*itsTerms[t].second)(n);
            for (size_t p=0;p<ni;p++)
                for (size_t q=0;q<nj;q++)
                {
                    double re=0.0;
                    for (size_t t=0;t<nT;t++) re+=std::real(std::conj(dcmplx((*itsTerms[t].first)(i0+p,j0+q)))*ph[t]);
                    W[p*nj+q]=re;
                }
        }
        void Fill(size_t, size_t, size_t, size_t, dcmplx*) const override
        {throw std::logic_error("PhasedTermWeights: a Gaussian gather asks real weights only");}
        FoldBlockD Lend() const override
        {throw std::logic_error("PhasedTermWeights: the gather's own (D, phase) terms are not a density's block to lend");}
    private:
        static constexpr size_t kMaxInline=64;
        const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& itsTerms;
    };
    //! THROWS on an empty list of terms, or a matrix that is not of this basis's size.
    void CheckTerms(const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms, const char* who) const;
    //! \brief THE PULLBACK OF THE GATHER: \f$G_A=\partial_{R_A}\,\mathrm{Re}\,\mathrm{Tr}(D\,h[V])\f$ at FIXED level fields \a V_L and FIXED \a D,
    //! with \f$h\f$ = \c IntegratePotential(V_L, ...) as the KS gather calls it (no D screen, the relative rule, \a relFieldSharp).  Per
    //! (pair i<=j, offset n) the weight is \f$c_{ij}w\,\mathrm{Re}[\bar D_{ij}e^{ik\cdot R_n}]\f$ (\f$c\f$ = 1 on the diagonal, 2 off it)
    //! and the integrand \f$\sum_g V(g)\,\partial_R[\chi_i(r_g-R_i)\chi_j(r_g-R_j-R_n)]\f$: the image moves with its atom, so the i side
    //! gives \f$-\nabla\chi_i\,\chi_j\f$ to \f$\chi_i\f$'s atom and the j side \f$-\chi_i\nabla\chi_j\f$ to \f$\chi_j\f$'s.
    //!
    //! THE SAME DISCRETE SUM: the SAME task list, level per LMultiplet pair, screener plan and union tolerance as \c IntegratePotential, walked by
    //! the jet twin of the reference box walk.  So it is the derivative of the discretized gather (the screens' truncation radii are step
    //! functions of R, dropped: an eps-level term), and of the production contracted-cube gather to the walk-vs-cube agreement (1e-10
    //! relative, M_TransitionCollocation.WalkAndContractionRoutesAgree).  NEVER FOLDED: the stream fold is an energy-side symmetry economy
    //! and a force along a symmetry-breaking direction must not lean on it, so every pair is walked (the full sum the fold stands for).
    //! Returns one entry per site of \a st; each function's centre must sit on one of them.  THROWS on a mis-sized D or a stray centre.
    rvec3vec_t IntegratePotentialPullback(const std::vector<rvec_t>& V_L, const chmat_t& D, const cellphase_t& phase, const UnitCell& A,
                                          const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                          const LatticeScreener& screener, double relFieldSharp, const Structure* st,
                                          const StaticFieldRoute* staticField=nullptr) const;
    //! \brief THE k-FOLD of \c IntegratePotentialPullback: the SUM over several blocks of this basis, each
    //! its own (D, phase), in ONE jet walk -- the pair's weight is \f$\sum_b\mathrm{Re}[\bar D^b_{ij}e^{ik_b\cdot R}]\f$, the walk k-free.  One
    //! term is \c IntegratePotentialPullback bit for bit.
    rvec3vec_t IntegratePotentialPullbackFolded(const std::vector<rvec_t>& V_L, const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                                const UnitCell& A, const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                                const LatticeScreener& screener, double relFieldSharp, const Structure* st,
                                                const StaticFieldRoute* staticField=nullptr) const;
    //! \brief THE GATHER PULLBACK ON PAIR WEIGHTS: the walk of
    //! \c IntegratePotentialPullbackFolded with the pair's weight \f$w_{ij}(n)\f$ asked of the density's \a w (one block's
    //! \f$\mathrm{Re}[\bar D_{ij}e^{ik\cdot R_n}]\f$, or a fold's sum), per LMultiplet pair and task: the walk is k-free and D-free.
    rvec3vec_t IntegratePotentialPullback(const std::vector<rvec_t>& V_L, const PairWeights& wts,
                                          const UnitCell& A, const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                          const LatticeScreener& screener, double relFieldSharp, const Structure* st,
                                          const StaticFieldRoute* staticField=nullptr) const;

    //! \brief THE STRAIN DERIVATIVE OF THE GATHER, beside its pullback (doc/Records/CellHalf_Design.md §5): \f$V_{ab}=\partial\,\mathrm{Re}\,\mathrm{Tr}(D\,h[V])/\partial\varepsilon_{ab}\f$ under \f$r\to(1+\varepsilon)r\f$ (the centres, the
    //! image offsets and the raster points all strained, the Gaussians' shapes kept) at FIXED level fields \a V_L per raster INDEX and FIXED
    //! \a D: the ORBITAL side of \c PairProjection::applyAdjointVirial (only the pair counts move).  Two pieces:
    //!   - the moment: \f$\sum c\sum_g V(g)\,[d_{i,b}\partial_a\chi_i\,\chi_j+\chi_i\,d_{j,b}\partial_a\chi_j]\f$, each function's argument
    //!     \f$d=r-R\f$ scaling with the strain (\c PointJets::d);
    //!   - the dilation: \f$\delta_{ab}\,\mathrm{Re}\,\mathrm{Tr}(D\,h[V])\f$, the raster weight \f$\Omega/N\f$ growing with the volume.
    //! The SAME discrete sum as \c IntegratePotentialPullback (task list, levels, screens, unit weight, the jet walk; never folded), so it is
    //! the derivative of the discretized gather, the screens' radii dropped as there.  THROWS on a mis-sized D.
    rmat3_t IntegratePotentialVirial(const std::vector<rvec_t>& V_L, const chmat_t& D, const cellphase_t& phase, const UnitCell& A,
                                      const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                      const LatticeScreener& screener, double relFieldSharp,
                                      const StaticFieldRoute* staticField=nullptr) const;
    //! \brief THE k-FOLD of \c IntegratePotentialVirial, as \c IntegratePotentialPullbackFolded is of the pullback: one jet walk for the sum
    //! over several (D, phase) blocks.  One term is \c IntegratePotentialVirial bit for bit.
    rmat3_t IntegratePotentialVirialFolded(const std::vector<rvec_t>& V_L, const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                            const UnitCell& A, const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                            const LatticeScreener& screener, double relFieldSharp,
                                            const StaticFieldRoute* staticField=nullptr) const;
    //! \brief THE GATHER VIRIAL ON PAIR WEIGHTS, the twin of the pullback's.
    rmat3_t IntegratePotentialVirial(const std::vector<rvec_t>& V_L, const PairWeights& wts,
                                      const UnitCell& A, const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                      const LatticeScreener& screener, double relFieldSharp,
                                      const StaticFieldRoute* staticField=nullptr) const;

    // =========================== THE TRANSITION COLLOCATION (LinearResponsePlan §3d B1) ===========================
    // The Bloch-q transition density  δρ(r) = Σ_ij δD_ij χ_i^{k+q}(r) conj(χ_j^k(r))  and its adjoint, on the same
    // multigrid ladder, task list and separable cube as the ground state.  THREE differences, each forced:
    //  1. the PERIODIC PART u = e^{-iq.r} δρ is collocated: per (pair i j, offset n) the ground-state box times the
    //     plane wave e^{-iq.s} at the UNWRAPPED box point s, which is SEPARABLE on the grid indices
    //     (q.s = 2π Σ_a q_a (c0_a-hw_a+t_a)/N_a) -- three 1-D phase tables per task.  The modulo wrap then carries
    //     the Bloch-q tiling, because the phase is read before the wrap.
    //  2. δD is NOT Hermitian, so the (j,i,-n) term folds into the (i,j,n) box with its own weight:
    //     c = δD_ij e^{-ik.R_n} + δD_ji e^{+i(k+q).R_n}  (the partner box is the same product translated by R_n,
    //     times e^{iq.R_n}).  At q = 0, Hermitian δD: 2 Re[δD_ij e^{-ik.R_n}], the ground state's weight.
    //  3. the screen is GEOMETRY-ONLY by construction (the collocation floor, no δD weight): the response operator
    //     must be LINEAR, and the D-aware screen's absolute tolerance made it scale-dependent (§3e).
    // Contracted LMultiplets are expanded into PRIMITIVE pairs, each exact on the separable cube -- no walk fallback,
    // which could not carry the unwrapped phase.  NEVER folded or star-averaged: a perturbation breaks the group.
    static constexpr double kTwoPi=6.283185307179586476925286766559;
    struct QPhase { std::vector<dcmplx> x, y, z; };
    //! e^{-iq.s} per axis over the box's unwrapped grid indices (\a sign = -1 scatter, +1 gather).
    static QPhase MakeQPhase(const BoxGeom& g, const rvec3_t& q, const ivec3_t& N, double sign);
    //! The SCATTER: the ground state's ContractCubeN with a complex polynomial (\a qr + i \a qi, same Gaussian)
    //! and the plane wave.  Mirrors ContractCubeN line for line -- the adjoint gate holds the two directions.
    template <int LP>
    void ContractCubeTransitionN(const BoxGeom& g, const PairPoly& qr, const PairPoly& qi, const QPhase& P,
                                 const ivec3_t& N, cvec_t& dst) const;
    //! The GATHER: the transpose -- complex grid-index moments W = Σ_g V(g) e^{+iq.s} e1^a e2^b e3^c e^{-p|u|^2},
    //! returned as their real and imaginary GridPolys (MomentsToPairs is linear, so it reads each).
    template <int LP>
    void GatherCubeTransitionN(const BoxGeom& g, const PairPoly& q, const QPhase& P, const ivec3_t& N,
                               const cvec_t& V, GridPoly& Wr, GridPoly& Wi) const;
    void ContractCubeTransition(const BoxGeom& g, const PairPoly& qr, const PairPoly& qi, const QPhase& P,
                                const ivec3_t& N, cvec_t& dst) const;
    void GatherCubeTransition(const BoxGeom& g, const PairPoly& q, const QPhase& P, const ivec3_t& N,
                              const cvec_t& V, GridPoly& Wr, GridPoly& Wi) const;
    //! One LMultiplet pair's (tasks x primitive pairs), the ONE loop both directions share: \a body(task, box, poly
    //! of the Gaussian only, ip, jp) for every live primitive-pair box.  An LMultiplet beyond the tensor extent THROWS
    //! (a silently skipped pair is a wrong number).
    template <class Body>
    void ForTransitionBoxes(size_t sp, const std::vector<std::pair<size_t,size_t>>& sprs, const UnitCell& A,
                            const std::vector<ivec3_t>& N_L, const LevelRoute& route, size_t contractionPairLevel, Body&& body) const;
    //! \copydoc TransitionCollocation::CollocateTransition
    std::vector<cvec_t> CollocateTransition(const mat_t<dcmplx>& dD, const cellphase_t& ketPhase, const rvec3_t& q,
                                            const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                            const std::vector<double>& ecut_L, double relFieldSharp=-1.0) const;
    //! \copydoc TransitionCollocation::IntegrateTransition
    mat_t<dcmplx> IntegrateTransition(const std::vector<cvec_t>& v_L, const cellphase_t& ketPhase, const rvec3_t& q,
                               const UnitCell& A, const std::vector<ivec3_t>& N_L,
                               const std::vector<double>& ecut_L, double relFieldSharp=-1.0) const;

private:
    GPWTolerances                      itsPGTol;           //!< the pair-loop tolerances (BindTolerances, by the builder); defaults = historical
    //! \brief The routing reach per unit pair exponent, \c SpectralReach(1, L, PairRoutingEps(itsPGTol)) for L = 0..kMaxDeg: the reach is
    //! LINEAR in p, so the hot routing loops multiply instead of re-solving the degree-L root (~150 ns) per primitive pair.  A pure function
    //! of the bound tolerances, refilled by \c BindTolerances; a degree past the table solves directly.
    struct ReachPerExponent
    {
        static constexpr int kMaxDeg=16;
        std::array<double,kMaxDeg+1> t{};
        double eps=0.0;
        explicit ReachPerExponent(const GPWTolerances& tol) : eps(PairRoutingEps(tol)) { for (int L=0; L<=kMaxDeg; L++) t[L]=SpectralReach(1.0, L, eps); }
        double operator()(double p, int deg) const { return deg<=kMaxDeg ? p*t[deg] : SpectralReach(p, deg, eps); }
    };
    ReachPerExponent                   itsRouteReach{itsPGTol};   //!< from itsPGTol (declared just above: initialised first)
    // User 2026-11-23: a basis describes functions through op(r)/grad(r), its integral tables and symmetry; a kernel setter is none of these.
    //! \brief The collocation KERNEL: two exact algorithms for the SAME integral tables (the separable cube or the reference box walk; the
    //! exp recurrence or a direct exp), so the choice is this class's own implementation detail -- and
    //! not a run input.  PRIVATE, with no public setter, and
    //! fixed because the box tasks and the integrate-back memos are built with it -- a second kernel in one memo would mix the two.  The
    //! kernel A/B tests set it through their friend (\c CollocationRouteTests, src/forward.H) on a fresh basis, before any work.
    CollocationRoute                   itsRoute;
    friend class ::CollocationRouteTests;
    qchem::LazyLock                    itsBoxTasksLock;   //!< outer-loop workers share the lazies
    mutable std::vector<std::pair<size_t,size_t>> itsFieldHistory;  //!< GPW_INTEGRATE_CENSUS (field, screen) hashes
    mutable std::vector<LMultipletPairTasks> itsBoxTasks;      //!< the (LMultiplet pair, offset) geometry, derived once
    mutable std::vector<size_t>        itsBoxTaskOrder;  //!< its longest-first permutation (threaded loops)
    mutable std::vector<int>           itsRoutingDegrees;   //!< per function, its ExponentSet's largest degree (lazy; geometry-fixed; under its lock)
    qchem::LazyLock                    itsRoutingDegreesLock;
    mutable SetPairGroups              itsSetPairGroups; //!< the set-pair task groups (lazy; geometry-fixed; under itsSetPairLock)
    mutable CP2KRadii                  itsCP2KRadii;     //!< CP2K's radii (lazy; geometry-fixed; under itsCP2KRadiiLock; CP2K task list only)
    qchem::LazyLock                    itsCP2KRadiiLock;
    qchem::LazyLock                    itsSetPairLock;
    mutable bool                       itsFoldReported=false;  //!< the [fold] line is emitted once per basis (a diagnostic: the console order)
    mutable std::vector<std::shared_ptr<const IntegrateMemo>> itsIntegrateMemos;  //!< phase-independent B_ij(n) per exact field (LRU)
    qchem::LazyLock                    itsIntegrateMemosLock;   //!< the LRU is read and published from concurrent Fock blocks
};

} //namespace
