// File: BasisSet/Gaussian/Evaluators/PG_Cart_MnD/Evaluator.C
//! \file BasisSet/Gaussian/Evaluators/PG_Cart_MnD/Evaluator.C
//! \brief First concrete molecular evaluator (Goal B): the NON-RELATIVISTIC, CARTESIAN polarized-Gaussian basis integrated by
//! McMurchie-Davidson (hence PG_Cart_MnD::NR_Evaluator).
//! \ingroup qcGaussian_BS
//
// First concrete molecular evaluator (Goal B): the NON-RELATIVISTIC, CARTESIAN polarized-Gaussian basis
// integrated by McMurchie-Davidson (hence PG_Cart_MnD::NR_Evaluator).  IS-A PolarizedGaussian PGData --
// the flattened (radial x polarization) component set -- and is meant to be a base subobject of the PG
// IrrepBasisSet (the atom evaluators relate to their IBS the same way).  The inline 1E kernels are thin
// wrappers over GaussianRF::Integrate, the very primitives that M_PG_Oracle validates to machine
// precision, with the per-component normalization n_i*n_j folded in as PolarizedGaussian's MakeIntegrals.
//
// Satisfies is1E_Evaluator, isDFT_Evaluator and isHF_Evaluator (checked below).  The VectorFunction
// grid-eval (operator()(r), needed before isOpr can fold into isDFT) comes in a later increment.
//
// Sibling evaluators anticipated: PG_Spherical_MnD, PG_Cart_PRISM, ... each a new Evaluator over (mostly)
// the same shared PGData -- which is why PGData is kept separate, not absorbed here.
module;
#include <cassert>
#include "forward.H"    // CollocationRouteTests: the kernel A/B tests' friend (itsRoute)
// GPW pair-loop parallelism (opt-in via QCHEM_OPENMP_THREADS).  Gated on QCHEM_OPENMP -- our OWN macro (defined
// by CMake when the OpenMP flags are applied) rather than _OPENMP, because this LLVM toolchain ships no
// libomp and the libgomp fallback (-fopenmp=libgomp) honours the pragmas but does NOT define _OPENMP.  The
// private-buffer + critical-reduce pattern below needs no <omp.h> (no omp_*() calls), only the pragmas.
export module qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD;
import std.compat;
import qchem.Constants;   // π
import qchem.Factorials;   // DoubleFactorial
import qchem.NanMax;   // NanMax: the D-aware screen must not drop a NaN |D| (D-NAN-SWALLOW-PROD)
import qchem.Diagnostics;                     // the ONE diagnostics registry (D-ENV)
import qchem.BasisSet.Gaussian.Evaluators;                             // Evaluator + concepts
import qchem.Parallel;                                                // InnerThreads (QCHEM_OPENMP_THREADS) + LazyLock
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.PGData;      // PGData
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;  // GaussianRF named kernels
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;// Polarization
import qchem.Math.SolidHarmonics;                                         // Monomial
import qchem.IntPow;                                             // uintpow (the monomial power tables of the collocation box walk)
import qchem.BasisSet.Gaussian.Lattice.GPWTolerances;               // the pair-loop tolerances (D-ENV step 5)
import qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;                       // GaussianFunction (the <chi_i|g> seam type)
import qchem.BasisSet.PairWeights;   // the density's pair weights the derivative walks read (V-BLOCK-DENSITY-SEAL, user 2026-12-19)
export import qchem.Symmetry.SymOp;                                // the ops a stream fold is built from
import qchem.Structure;
import qchem.UnitCell;                                             // UnitCell (ToCartesian/ToFractional: grid<->cell for collocation)
import qchem.Types;
import qchem.Blaze;                                                // rsmat_t (the lattice-sum matrices)
import qchem.Reporting;                                            // fold the task-list geometry into grids.boxTasks
import qchem.BasisSet.FoldReport;                                  // EmitFold: the pair terms announce their fold
import qchem.Timing;      // the timing ledger
import qchem.LatticePoints;   // LatticePointsInSphere (V-STRUCTURE-ISP F2: images off the cell)
import qchem.BasisSet.Internal.PrimitiveStore;   // S5: the store the kernels take (an Internal module: imported directly, never re-exported)
import qchem.BasisSet.Gaussian.Evaluators.Internal.MnD;   // RNLM: PointCoulombPass's per-worker scratch (same family; never re-exported)

export namespace qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD
{

class NR_Evaluator : public virtual Evaluator, public PGData
{
public:
    // The evaluator OWNS its data (IS-A PGData) rather than viewing one: it is a base subobject of the PG
    // IrrepBasisSet, exactly as the atom evaluators are bases of their IBS.  The default constructor builds
    // an empty PGData; the host IBS fills it via PGData::Init.  The structure is NOT evaluator state -- it is
    // passed per call to the Nuclear kernel.
    NR_Evaluator() = default;
    //! Over a Cartesian list, for an integral engine: PGData::Init(list, store).
    NR_Evaluator(const FunctionList& list, std::shared_ptr<const PrimitiveStore> store) {PGData::Init(list, std::move(store));}

    // --- cold-path Evaluator interface ---
    virtual size_t        size    () const {return PGData::size();}
    virtual rvec_t        Norm    () const {return ns;}
    virtual std::string   Name    () const {return "PolarizedGaussian";}

    // --- 1E inline kernels (hot loops) ---
    // Grad2 is the FULL Cartesian \f$\langle p^2\rangle=\langle-\nabla^2\rangle\f$ block: NO 1/2 (that is
    // the Hamiltonian's), NO centrifugal term (atom-only).  Nuclear is the multi-centre attraction.
    double Norm   (size_t i)          const {return ns[i];}
    // Lookups over this block's (and its parent's other blocks') own primitives land in the parent's store, Primitives() (S5).
    double Overlap(size_t i,size_t j) const {return radials[i]->Overlap2C(Primitives(), *radials[j], pols[i], pols[j]) * ns[i]*ns[j];}
    double Grad2  (size_t i,size_t j) const {return radials[i]->Grad2    (Primitives(), *radials[j], pols[i], pols[j]) * ns[i]*ns[j];}
    double Nuclear(size_t i,size_t j,const Structure* cl=0) const
    {
        return radials[i]->Nuclear(Primitives(), *radials[j], pols[i], pols[j], cl) * ns[i]*ns[j];
    }

    // --- Periodic (lattice-summed) 1E matrices at general k -- the GPW seam ------------------------------
    // Sum_R e^{ik.R} <chi_i | O | chi_j(.-R)>, Hermitian (real at Gamma where every phase is 1).  Rs are the
    // Cartesian lattice translations (MUST include {0}) and phases[r]=e^{ik.Rs[r]} the matching per-image
    // Bloch weight (origin phase 1); chi_j(.-R) is radials[j] placed at its centre + R via GaussianRF::
    // AtCenter.  The R=0 term is the finite kernel above, so Rs={0}/phase 1 reproduces Overlap/Grad2/Nuclear
    // exactly -- the SAME analytic M&D kernels, only the second centre shifted per image.  For an inversion-
    // symmetric Rs the sum is Hermitian, so we fill the upper triangle (the (i,j) Bloch element) and let
    // chmat_t mirror the lower as its conjugate; the diagonal is real by that same symmetry.  These realise
    // Gaussian::LatticeSum1E (on the host IBS).  (Rs,phases) is a {R}+{e^{ik.R}} weighted point set -- FUTURE:
    // one const cMesh& (Mesh<dcmplx>) once qcMesh grows complex weights (see LatticeSum1E.C header).
    // MAGNITUDE SCREENING (CP2K's EPS_PGF_ORB) replaces a fixed geometric |R|<=Rcut cutoff.  Per component the
    // reach r_i = sqrt(-ln(eps)/alpha_min_i) is where its MOST DIFFUSE primitive falls below eps; a pair
    // (i home, j at c_j+R) whose centres are farther than r_i+r_j apart has a Gaussian PRODUCT -- hence every
    // 1E integrand (overlap, <p^2>, and the nuclear product.(1/r)) -- below eps, so its lattice term is dropped.
    // This (a) keeps the sum SPARSE (a generous enumeration Rcut costs ~nothing -- tight functions reach nothing)
    // and (b) keeps S POSITIVE-DEFINITE at any enumerated reach: it drops ONLY sub-eps terms, so ||S-S_exact||<eps
    // (<< lambda_min) and S_exact (the full Bloch Gram) is PSD -- no Gibbs from a sharp cutoff chopping a still-
    // significant diffuse tail (the old Rcut=2a / SR-basis crutch).  reach_i+reach_j is CONSERVATIVE (>= the exact
    // pair threshold sqrt(-ln eps.(1/ai+1/aj))), so no significant term is ever dropped.  eps=1e-10 (numerically
    // exact for GPW tolerances).  NOTE: the enumerated Rs must still REACH far enough (screening only removes, it
    // cannot add a far term the caller never enumerated) -- so pass a generous Rcut and let the screen prune it.
    // Magnitude screen (CP2K EPS_PGF_ORB analog), the collocation floor, the field sharpness and the forced pair->level
    // kappa are INSTANCE state (\c GPWTolerances, D-ENV step 5 option B): the facade's options are the one source of truth and
    // reach this evaluator through \c BindTolerances (the builder's, D-ENV-TOL option A), never through the environment.  Defaults = the historical values
    // (screenEps 1e-10 numerically exact for GPW; densityEps 1e-10, DECOUPLED from it -- a collocated density and an
    // analytic lattice sum are not converged by one tolerance; fieldSharp 2/3; relCutoff 0 = the evaluator's own rule).
    double kScreenEps () const {return ScreenEps(itsPGTol);}
    //! \brief The collocation tolerance FLOOR: what sizes the (LMultiplet pair, offset) task list, and the
    //! lower bound no screener may answer below (asserted at both walks).
    double kDensityEps() const {return DensityEps(itsPGTol);}
    //! \brief The pair-loop tolerances, BOUND by the basis's builder (D-ENV-TOL option A, 2026-10-31: \c GaussianBasisRecipe::Make,
    //! through \c ToleranceBinding, before any integral) and only READ after -- the GPW evaluator checks them against the run's.
    //! (Option B, 2026-10-03, had the evaluator set them on the caller's basis through a const face.)  Binding drops every cache
    //! whose content depends on a tolerance -- the (LMultiplet pair, offset) task list, its threaded order, the integrate-back memo; the
    //! geometry-only caches (LMultiplet partition, reaches) stay.  Idempotent for an equal tolerance; THROWS if the values change after
    //! collocation work has been built (see the guard).
    const GPWTolerances& Tolerances() const [[clang::lifetimebound]] {return itsPGTol;}
    void BindTolerances(const GPWTolerances& t)
    {
        if (ScreenEps(t)==ScreenEps(itsPGTol) && t.fieldSharp==itsPGTol.fieldSharp
         && t.relCutoff==itsPGTol.relCutoff && DensityEps(t)==DensityEps(itsPGTol) && t.relCutoffSafety==itsPGTol.relCutoffSafety
         && t.pairRoutingEps==itsPGTol.pairRoutingEps && t.cp2kTaskList==itsPGTol.cp2kTaskList) return;
        // GUARD: two GPW_Evaluators sharing this basis with DIFFERENT tolerances would silently invalidate each other's caches.
        // A built task list / memo means integrals were already computed at the old values: that is a broken invariant, not an input.
        if (!itsBoxTasks.empty() || !itsIntegrateMemos.empty())
            throw std::runtime_error("NR_Evaluator::BindTolerances: tolerances changed after this basis computed collocation work "
                                     "(old: "+itsPGTol.Describe()+" ; new: "+t.Describe()+") -- one molecular basis cannot serve two tolerance settings");
        itsPGTol=t; itsRouteReach=ReachPerExponent(itsPGTol);
        itsBoxTasks.clear(); itsBoxTaskOrder.clear(); itsSetPairGroups={}; itsCP2KRadii={}; itsIntegrateMemos.clear(); itsFieldHistory.clear(); itsSeries.clear(); itsReach.clear();
    }
    //! \brief ⛔ THE TOLERANCE POLICY IS NOT DECIDED HERE ANY MORE (doc/OldPlans/ScreeningPlan.md, 2026-09-04).
    //!
    //! It arrives as a \c LatticeScreener on the two collocation faces below, and neither walk asks which
    //! rule answered -- that is the dependency inversion the seam exists to install, replacing a \c bool
    //! (\c GPW_DAWARE_SCREEN) consulted inside the innermost geometry code.  The rule that used to live
    //! here is now \c DAwareScreener: what lands on the grid is \f$c_{ij}\chi_i\chi_j\f$ and the accuracy
    //! target is ABSOLUTE on the density, so a box honours \f$\varepsilon/|c_{ij}|\f$ -- a small-|c| term
    //! keeps a SMALLER box (radius with \f$\sqrt{\ln}\f$, work with its cube) and a term whose whole box
    //! is sub-tolerance is skipped.  Only sub-eps density with smooth exponential tails is dropped: a
    //! magnitude screen, no Gibbs.  \c GeometryOnlyScreener is CP2K's flat-\f$\varepsilon\f$ alternative.
    //! Which one a run gets is \c qchem::RunPolicy::DAwareScreen, resolved with the other declared CP2K
    //! deviations -- CP2K screens on geometry alone.
    //! \note The two directions hand the screener DIFFERENT weights (signed \f$c_{ij}\f$ collocating,
    //! \f$|D_{ij}|\f$ gathering), so at general \f$k\f$ the gather's kept set is a strict SUPERSET of the
    //! scatter's rather than identical to it.  Deliberate, and the reason is the 4.1 Ha shifted-MP defect
    //! -- see \c LatticeSum1E::IntegratePotential, which carries the full note.

    //! The lattice-sum ECONOMY report (LatticeSum1E face; doc there).  Reach numbers use the SAME formulas
    //! as the screens: a single orbital's tail reach is sqrt(-ln eps/alpha), a pair's conservative reach is
    //! the sum -- worst pair = diffuse x diffuse = 2*sqrt(-ln eps/alpha_min).  The LatticePointsInSphere count over
    //! that reach is the per-pair image-enumeration size a grad student sees JUMP when diffuse functions
    //! arrive; the screens then prune it per term (kept counts = the [collocation] task-list readout).
    void EmitLatticeSumReport(const UnitCell& A) const
    {
        const double aMin=MinExponent(), aMax=MaxExponent();
        const double reachS =2.0*std::sqrt(-std::log(kScreenEps ())/aMin);   // analytic 1E/V_local enumeration
        const double reachD =2.0*std::sqrt(-std::log(kDensityEps())/aMin);   // collocation offset enumeration
        const long   cellsS =(long)LatticePointsInSphere(A, reachS).size();
        const long   cellsD =(long)LatticePointsInSphere(A, reachD).size();
        std::cout<<"[lattice sums] alpha_min="<<aMin<<" alpha_max="<<aMax
                 <<"  analytic 1E/V_local: eps="<<kScreenEps()<<" (screenEps) pair reach="<<reachS
                 <<" au = "<<cellsS<<" cells;  collocation offsets: eps="<<kDensityEps()
                 <<" (densityEps) pair reach="<<reachD<<" au = "<<cellsD
                 <<" cells (kept counts on the [collocation] line)"<<std::endl;
        // Cursor-relative: the caller (EmitGpwGrids, inside the point's `grids` section) set the context (CleanCode D-EMITAT-BOOL).
        qchem::report::Set("latticeSums", {
            {"alphaMin",aMin}, {"alphaMax",aMax},
            {"screenEps",kScreenEps()},  {"pairReach1E",reachS},   {"cells1E",cellsS},
            {"densityEps",kDensityEps()},{"pairReachColl",reachD}, {"cellsColl",cellsD}});
    }
    //! The Bloch phase of an integer cell offset (== Gaussian::LatticeSum1E::cellphase_t -- the same
    //! std::function type; the k-CONVENTION stays with the lattice-side caller, Gamma = the constant 1).
    using cellphase_t = std::function<dcmplx(const ivec3_t& n)>;
    //! The 1E series whose image list is screened on its own kernel's bound (ForSeriesImages; the screen's doc at KernelBound).
    using SeriesKernel = Gaussian::SeriesKernel;
    // The series is summed to eps INTERNALLY per LMultiplet pair (ForImageOffsets -- the SAME exact-threshold
    // magnitude screen the collocation kernels use): THERE IS NO CUT in r SPACE (doc/Pins.md pin 1).  The caller supplies only the phase oracle + the cell; no radius or translation list exists.
    // Hermitian: fill the upper triangle (the (i,j) Bloch element); the (i,i) enumeration is inversion-
    // symmetric so the diagonal is real (projected explicitly against roundoff).
    // THE PER-k ROUTE: the definition, kept as the reference the R-resolved route is gated against (UTGaussian_BS
    // LatticeSeries.*).  Production phases the cached series below instead.
    template <class Kernel, class Images> chmat_t LatticeSumPerK(const cellphase_t& phase, const UnitCell& A, Kernel K, Images images) const
    {
        chmat_t S(size());
        const bool trace=(qchem::Diagnostics::Enabled("rss_trace"));
        // GEOMETRY-CACHE BOUND (the full-SR OOM, doc/GPWPlan.md): AtCenter mints a fresh clone per (pair, offset) -- a diffuse basis'
        // ~2k images/pair -- so each image term looks up in a SCRATCH PrimitiveStore that dies with the term (S5; it replaces the
        // size-0 GeometryCacheBudget): resident is one term's entries, and the parent's store never sees an image's serial.
        for (auto i:indices())
        {
            for (auto j:indices(i))
            {
                const rvec3_t cj=radials[j]->GetCenter();
                dcmplx s(0.0);
                images(i,j,A,[&](const ivec3_t& n, const rvec3_t& Roff)
                                { const PrimitiveStore scratch; s += phase(n) * K(i, j, radials[j]->AtCenter(cj+Roff), scratch); });
                s *= ns[i]*ns[j];
                S(i,j) = (i==j) ? dcmplx(std::real(s),0.0) : s;   // Hermitian diagonal real; (j,i) auto-set to conj
            }
            if (trace)
            {
                std::ifstream f("/proc/self/statm"); size_t vm=0, rs=0; f>>vm>>rs;
                std::cerr<<"[rss row] i="<<i<<" rss="<<(rs*4096/1048576)<<" MB"<<std::endl;
            }
        }
        return S;
    }
    // ---- THE R-RESOLVED ROUTE (short-PP lever 2, lane A 2026-11-07; OpenWork §4) ---------------------------------------------
    // The kernel K_ij(n) = <chi_i|O|chi_j(.-R_n)> does not depend on k: only the phase does.  The per-k route recomputed it for every
    // k block (the q3 aug Li pilot: 72 IBZ blocks x 6 s for the short PP alone).  So the series {(n, K_ij(n))} is built ONCE per
    // (operator, cell, structure) -- a pure function of fixed inputs, cached for the life of the basis (CLAUDE.md lazy rule) -- and
    // each k only sums phase(n) K_ij(n).  Phase() repeats LatticeSumPerK's arithmetic term for term (the same enumeration order,
    // s += phase(n)*K, then s *= ns_i ns_j), so the two routes agree BIT FOR BIT.  Memory: one (n, K) per screened (pair, offset).
    struct LatticeSeries
    {
        struct Term { ivec3_t n; double K; };
        std::vector<size_t> start;   //!< per (i, j in indices(i)) pair, in LatticeSumPerK's order: its first term; one past the end last
        std::vector<Term>   terms;
    };
    // THREADED over ROWS i (lane S 2026-12-19, OpenWork §4 G9 census: the first S/T/V build was 11 s serial on LiCoO2 k222 DZVP): row i's
    // pairs (i, j >= i) fill their own term lists in image order, and the rows are concatenated in order afterwards -- the serial layout,
    // bit for bit, at any thread count.
    template <class Kernel, class Images> LatticeSeries MakeLatticeSeries(const UnitCell& A, Kernel K, Images images) const
    {
        const size_t n=size();
        std::vector<std::vector<std::vector<LatticeSeries::Term>>> rows(n);   // rows[i][j-i]: pair (i, j)'s terms
        RunBins(n, [&](size_t i)
        {
            rows[i].resize(n-i);
            for (size_t j=i;j<n;j++)   // as LatticeSumPerK: each image term looks up in its own scratch store
            {
                const rvec3_t cj=radials[j]->GetCenter();
                auto& t=rows[i][j-i];
                images(i,j,A,[&](const ivec3_t& nimg, const rvec3_t& Roff)
                                { const PrimitiveStore scratch; t.push_back({nimg, K(i, j, radials[j]->AtCenter(cj+Roff), scratch)}); });
            }
        });
        LatticeSeries S;
        S.start.reserve(n*(n+1)/2+1);
        for (const auto& row : rows) for (const auto& t : row) { S.start.push_back(S.terms.size()); S.terms.insert(S.terms.end(), t.begin(), t.end()); }
        S.start.push_back(S.terms.size());
        return S;
    }
    chmat_t Phase(const LatticeSeries& S, const cellphase_t& phase) const
    {
        chmat_t M(size());
        size_t p=0;
        for (auto i:indices())
            for (auto j:indices(i))
            {
                dcmplx s(0.0);
                for (size_t t=S.start[p]; t<S.start[p+1]; ++t) s += phase(S.terms[t].n) * S.terms[t].K;
                s *= ns[i]*ns[j];
                M(i,j) = (i==j) ? dcmplx(std::real(s),0.0) : s;
                ++p;
            }
        return M;
    }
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
    //! \brief A lattice series' value at pair weights: \f$\sum_{i\le j}(2-\delta_{ij})\,n_in_j\sum_n w_{ij}(n)K_{ij}(n)\f$, \c Phase's sum with the
    //! weight in place of the phase.  For one Bloch block's weights, \f$w_{ij}(n)=\mathrm{Re}[\bar D_{ij}\varphi(n)]\f$, it is
    //! \f$\mathrm{Re\,Tr}(D^\dagger M_k)\f$ of the matrix \c Phase builds (re-ordered).  THROWS on weights for another basis.
    double Trace(const LatticeSeries& S, const PairWeights& w, const char* who) const
    {
        const size_t n=size();
        if (w.NumFunctions()!=n)
            throw std::invalid_argument(std::string(who)+": pair weights on "+std::to_string(w.NumFunctions())+" functions for "+std::to_string(n));
        std::vector<size_t> row(n);   // the series index of pair (i, i): Phase's (i, j>=i) order
        for (size_t i=0, p=0; i<n; i++) { row[i]=p; p+=n-i; }
        ChunkWeights cw(w);
        double tr=0.0;
        for (const LMultiplet& si : LMultiplets())
            for (const LMultiplet& sj : LMultiplets())
            {
                if (sj.end<=si.begin) continue;   // the upper triangle only
                cw.Begin(si.begin, si.end-si.begin, sj.begin, sj.end-sj.begin);
                for (size_t i=si.begin;i<si.end;i++)
                    for (size_t j=std::max(i,sj.begin);j<sj.end;j++)
                    {
                        const size_t p=row[i]+(j-i);
                        double s=0.0;
                        for (size_t t=S.start[p]; t<S.start[p+1]; ++t) s+=cw.At(S.terms[t].n, i-si.begin, j-sj.begin)*S.terms[t].K;
                        tr+=(i==j ? 1.0 : 2.0)*ns[i]*ns[j]*s;
                    }
            }
        return tr;
    }
    // The memo key is CONTENT, never a pointer: the cell's three lattice vectors, the sites (Z, R), and for a local operator the
    // Gaussian each site's Z maps to.  (screenEps is bound once per basis; BindTolerances drops the memo.)
    static std::string KeyOf(double x) {return std::format("{:.17g},",x);}
    static std::string CellKey(const UnitCell& A)
    {
        std::string k="cell=";
        for (const rvec3_t& e : {rvec3_t(1,0,0),rvec3_t(0,1,0),rvec3_t(0,0,1)})
        {   const rvec3_t a=A.ToCartesian(e); k+=KeyOf(a.x)+KeyOf(a.y)+KeyOf(a.z); }
        return k;
    }
    static std::string SitesKey(const Structure* cl)
    {
        std::string k="|sites=";
        for (const Site& a : cl->Sites()) k+=std::to_string(a.Z)+":"+KeyOf(a.R.x)+KeyOf(a.R.y)+KeyOf(a.R.z);
        return k;
    }
    //! \a make builds the series on a miss only (a hit costs no operator or image setup).
    template <class Make> const LatticeSeries& GetLatticeSeries(const std::string& key, Make make) const
    {
        std::lock_guard<std::mutex> lock(itsSeriesLock.m);   // concurrent k blocks wait for the one build they all need
        auto it=itsSeries.find(key);
        if (it==itsSeries.end()) it=itsSeries.emplace(key, std::make_shared<const LatticeSeries>(make())).first;
        return *it->second;
    }

    // The image kernels: \a ps is the image term's scratch store (cj is an AtCenter clone, owned by no basis set).
    auto OverlapKernel() const {return [this](size_t i,size_t j,const GaussianRF& cj,const PrimitiveStore& ps){return radials[i]->Overlap2C(ps,cj,pols[i],pols[j]);};}
    auto KineticKernel() const {return [this](size_t i,size_t j,const GaussianRF& cj,const PrimitiveStore& ps){return radials[i]->Grad2   (ps,cj,pols[i],pols[j]);};}
    auto NuclearKernel(const Structure* cl) const
    {   return [this,cl](size_t i,size_t j,const GaussianRF& cj,const PrimitiveStore& ps){return radials[i]->Nuclear(ps,cj,pols[i],pols[j],cl);}; }
    // The image lists: S and T each on their OWN kernel's bound (ForSeriesImages, below); the nuclear and local-Gaussian series still on
    // the pair prefactor (ForImageOffsets) -- the nuclear kernel's 1/r has no bound written yet, and the local Gaussian's double sum
    // (pair images x operator images) leaves ~1e3 screenEps per element under ANY per-term screen (OpenWork row, lane B 2026-11-10).
    auto PairImages() const {return [this](size_t i,size_t j,const UnitCell& A,const auto& cb){ForImageOffsets(i,j,A,cb);};}
    auto KernelImages(SeriesKernel K) const {return [this,K](size_t i,size_t j,const UnitCell& A,const auto& cb){ForSeriesImages(K,i,j,A,cb);};}
    chmat_t MakeOverlap(const cellphase_t& phase, const UnitCell& A) const
    {   return Phase(OverlapSeries(A), phase); }
    //! The overlap's value at pair weights over the same series (LatticeSum1E::MakeLatticeOverlapTrace).
    double LatticeOverlapTrace(const PairWeights& w, const UnitCell& A) const {return Trace(OverlapSeries(A), w, "LatticeOverlapTrace");}
    const LatticeSeries& OverlapSeries(const UnitCell& A) const
    {   return GetLatticeSeries("S|"+CellKey(A), [&]{return MakeLatticeSeries(A,OverlapKernel(),KernelImages(SeriesKernel::Overlap));}); }
    chmat_t MakeKinetic(const cellphase_t& phase, const UnitCell& A) const
    {   return Phase(GetLatticeSeries("T|"+CellKey(A), [&]{return MakeLatticeSeries(A,KineticKernel(),KernelImages(SeriesKernel::Kinetic));}), phase); }
    chmat_t MakeNuclear(const cellphase_t& phase, const UnitCell& A, const Structure* cl) const
    {   return Phase(GetLatticeSeries("V|"+CellKey(A)+SitesKey(cl), [&]{return MakeLatticeSeries(A,NuclearKernel(cl),PairImages());}), phase); }
    // The per-k reference routes (UTGaussian_BS LatticeSeries.*: the gate that the series equals them).
    chmat_t MakeOverlapPerK(const cellphase_t& phase, const UnitCell& A) const
    {   return LatticeSumPerK(phase,A,OverlapKernel(),KernelImages(SeriesKernel::Overlap)); }
    chmat_t MakeKineticPerK(const cellphase_t& phase, const UnitCell& A) const
    {   return LatticeSumPerK(phase,A,KineticKernel(),KernelImages(SeriesKernel::Kinetic)); }
    chmat_t MakeNuclearPerK(const cellphase_t& phase, const UnitCell& A, const Structure* cl) const
    {   return LatticeSumPerK(phase,A,NuclearKernel(cl),PairImages()); }

    // The 3-centre kernel of the periodic local Gaussian operator (the screen is described in MakeLocalGaussian).  Holds \a ops by
    // reference: the series it feeds is built before the caller's ops go out of scope.
    template <class OpTerms> auto LocalGaussianKernel(const OpTerms& ops) const   // OpTerms = std::vector<OpTerm> (declared below)
    {
        const double lne=-std::log(kScreenEps());
        return [this,&ops,lne](size_t i,size_t j,const GaussianRF& cj,const PrimitiveStore& ps)
        {
            const rvec3_t Ri=radials[i]->GetCenter(), Rj=cj.GetCenter();   // chi_i home, chi_j imaged
            const double ai=MinExponent(i), aj=MinExponent(j);            // AtCenter preserves exponents
            const rvec3_t AB=Ri-Rj; const double AB2=AB*AB;
            double s=0.0;
            for (const auto& ot : ops)
            {
                const rvec3_t Rc=ot.gr->GetCenter();
                const double c=ot.gr->GetExponents()[0];                  // op is uncontracted (single g.alpha)
                const rvec3_t AC=Ri-Rc, BC=Rj-Rc;
                if ((ai*aj*AB2 + ai*c*(AC*AC) + aj*c*(BC*BC))/(ai+aj+c) > lne) continue;  // prefactor < eps: skip
                s += ot.c * ot.gr->Overlap3C(ps, *radials[i], cj, pols[i], pols[j], ot.pol);
            }
            return s;
        };
    }
    // Gaussian::LatticeSum1E: the analytic 3-centre (Overlap3C) MATRIX of a per-atom LOCAL Gaussian operator --
    // <chi_i^k | Sum_a g_a | chi_j^k>, the local pseudopotential's short-range assembly (doc/GPWPlan.md 0e-PP).
    // Each atom's operator g_a = opForZ(Z_a) sits in the OPERATOR (C) slot of Overlap3C, between chi_i and the
    // lattice-imaged chi_j; a compact operator's image atoms are negligible so only home-cell atoms are placed.
    // The LatticeSum's chi_i-chi_j magnitude screen suffices: a screened-in pair whose product is disjoint from
    // g_a gives Overlap3C ~ 0 (the integrand needs all three overlapping), and a screened-OUT pair (chi_i,chi_j
    // disjoint) has product ~ 0 everywhere, so no significant 3-centre term is dropped.
    chmat_t MakeLocalGaussian(const cellphase_t& phase, const UnitCell& A, const Structure* cl,
                              const std::function<Gaussian::LatticeSum1E::GaussianFunction(int)>& opForZ) const
    {
        // 3-CENTRE MAGNITUDE SCREEN (the localized-PP anchor).  The chi_i-chi_j pair screen (ForImageOffsets)
        // enumerates every image a DIFFUSE pair reaches -- but the local PP g is LOCALIZED at its atom, so a
        // (chi_i, chi_j image) product disjoint from g contributes ~0.  Screen each op by the EXACT 3-Gaussian
        // leading magnitude exp(-(ab|AB|^2 + ac|AC|^2 + bc|BC|^2)/(a+b+c)) (M&D's Eabc), using each radial's
        // MOST DIFFUSE primitive (a=MinExponent -> largest reach -> conservative: drops only sub-eps terms), and
        // SKIP the expensive Overlap3C when it is below eps.  This is the 3-centre analogue of the pair reach
        // sqrt(-ln eps (1/a_i+1/a_j)): a diffuse orbital no longer forces a huge operator sum, because g anchors
        // the product to its atom.  (3-centre kernel in each image term's scratch store: each surviving triple's Hermite3 block is
        // built, used, and dropped with the term -- O(1) resident.)
        std::string key="G|"+CellKey(A)+SitesKey(cl)+"|op=";
        for (const Site& a : cl->Sites())
        {
            const auto g=opForZ(a.Z); key+=std::to_string(a.Z)+":"+KeyOf(g.alpha);
            for (const auto& t : g.terms) key+=std::to_string(t.p.n)+std::to_string(t.p.l)+std::to_string(t.p.m)+"*"+KeyOf(t.c);
        }
        return Phase(GetLatticeSeries(key, [&]
        {
            const std::vector<OpTerm> ops=BuildOpTerms(cl,opForZ,&A);   // periodic: operator over its screened images
            return MakeLocalGaussianSeries(A, ops);
        }), phase);
    }
    //! \brief THE LOCAL-GAUSSIAN SERIES, BLOCKED BY EXPONENTSET PAIR (lane S 2026-12-07, OpenWork §4 "local-PP SHORT"): the series
    //! \c MakeLatticeSeries(A, LocalGaussianKernel(ops), PairImages()) builds, the same terms in the same layout, from ONE
    //! \c GaussianRF::Overlap3CSetBlock per (ExponentSet pair, image, operator image) instead of one \c Overlap3C per (function pair, image,
    //! operator monomial).  Measured on LiCoO2 DZVP-MOLOPT-SR before: the per-function kernel spent 38% building Hermite3 and 10.5% in the
    //! Cache3 map lookup, the same block for every component pair of a contraction pair and every monomial of the operator.  The image list
    //! is the per-function one (\c ForImageOffsets reads only the radials' exponents and centres, which an ExponentSet shares), and the
    //! 3-centre screen is the kernel's (each set's most diffuse exponent).  Equal to the per-function series to summation-order roundoff
    //! (\c M_PrimitiveLevels gate; the per-k route keeps the per-function kernel as the reference).
    template <class OpTerms> LatticeSeries MakeLocalGaussianSeries(const UnitCell& A, const OpTerms& ops) const   // OpTerms = std::vector<OpTerm> (declared below)
    {
        const double lne=-std::log(kScreenEps());
        const std::vector<LMultiplet>& sh=LMultiplets();
        const std::vector<std::vector<size_t>>& X=ExponentSets();
        const size_t n=size();
        // the canonical pair index of LatticeSumPerK's (i, j >= i) order
        std::vector<size_t> rowStart(n,0);
        for (size_t i=1;i<n;i++) rowStart[i]=rowStart[i-1]+(n-(i-1));
        auto pairIndex=[&](size_t i, size_t j){ return rowStart[i]+(j-i); };
        std::vector<std::vector<LatticeSeries::Term>> perPair(n*(n+1)/2);
        // the operator images, each a run of consecutive terms on one radial
        struct OpGroup { const GaussianRF* gr; std::vector<Polarization> p; std::vector<double> w; };
        std::vector<OpGroup> og;
        for (const auto& ot : ops)
        {
            if (og.empty() || og.back().gr!=ot.gr.get()) og.push_back({ot.gr.get(),{},{}});
            og.back().p.push_back(ot.pol); og.back().w.push_back(ot.c);
        }
        struct SetSlot { std::vector<const GaussianRF*> r; std::vector<const Polarization*> p; std::vector<size_t> n, f0; size_t N=0, fMin=0, fMax=0; };
        auto slot=[&](size_t x)
        {
            SetSlot S;
            for (size_t s : X[x])
            {
                S.r.push_back(radials[sh[s].begin]); S.p.push_back(&pols[sh[s].begin]);
                S.n.push_back(sh[s].end-sh[s].begin); S.f0.push_back(sh[s].begin); S.N+=S.n.back();
            }
            S.fMin=sh[X[x].front()].begin; S.fMax=sh[X[x].back()].end-1;
            return S;
        };
        const bool census=CollocateCensusOn();
        std::atomic<size_t> visits{0}, builds{0}, triples{0};   // census (diagnostic): (set pair, image, operator image) visits, Hermite3 builds, primitive triples
        std::vector<SetSlot> slots; slots.reserve(X.size());
        for (size_t x=0;x<X.size();x++) slots.push_back(slot(x));
        // Every ORDERED set pair that holds a function pair j >= i (i in xa, j in xb); the scatter keeps exactly those, so each series
        // term is the per-function kernel's own (pair, image, operator images).  Sets that are contiguous function ranges in order (every
        // MOLOPT and segmented file) visit each set pair once; interleaved ones (a site's s and p on shared exponents with another set
        // between them) are visited in both orders, each keeping its own half.
        // THREADED over the ordered set pairs (lane S 2026-12-19, OpenWork §4 G9 census: the first build was 34 s serial on LiCoO2 k222 DZVP).
        // A function pair (i, j) has exactly ONE ordered set pair (i's set, j's set), so each set pair writes only its own pairs' term lists,
        // in image order: the serial series, bit for bit, at any thread count.
        const size_t nX=X.size();
        RunBins(nX*nX, [&](size_t xab)
            {
                const size_t xa=xab/nX, xb=xab%nX;
                const SetSlot &Sa=slots[xa], &Sb=slots[xb];
                if (Sb.fMax<Sa.fMin) return;   // no j >= i in this orientation
                std::vector<double> blk;
                const size_t i0=Sa.f0[0], j0=Sb.f0[0];
                const GaussianRF& ra=*radials[i0];
                const rvec3_t Ri=ra.GetCenter(), cj=radials[j0]->GetCenter();
                const double ai=MinExponent(i0), aj=MinExponent(j0);
                blk.assign(Sa.N*Sb.N, 0.0);
                ForImageOffsets(i0,j0,A,[&](const ivec3_t& nimg, const rvec3_t& Roff)
                {
                    const rvec3_t Rj=cj+Roff;
                    std::vector<GaussianRF> imaged; imaged.reserve(Sb.r.size());
                    std::vector<const GaussianRF*> rb;
                    for (const GaussianRF* r : Sb.r) imaged.push_back(r->AtCenter(Rj));
                    for (const GaussianRF& r : imaged) rb.push_back(&r);
                    std::fill(blk.begin(), blk.end(), 0.0);
                    const rvec3_t AB=Ri-Rj; const double AB2=AB*AB;
                    for (const OpGroup& g : og)
                    {
                        const rvec3_t Rc=g.gr->GetCenter();
                        const double c=g.gr->GetExponents()[0];
                        const rvec3_t AC=Ri-Rc, BC=Rj-Rc;
                        if ((ai*aj*AB2 + ai*c*(AC*AC) + aj*c*(BC*BC))/(ai+aj+c) > lne) continue;  // LocalGaussianKernel's screen
                        const size_t built=GaussianRF::Overlap3CSetBlock(Sa.r.data(), Sa.p.data(), Sa.n.data(), Sa.r.size(),
                                                                         rb.data(), Sb.p.data(), Sb.n.data(), rb.size(),
                                                                         *g.gr, g.p.data(), g.w.data(), g.p.size(), blk.data());
                        if (census)
                        {
                            ++visits; builds+=built;
                            triples+=ra.GetExponents().size()*Sb.r[0]->GetExponents().size()*g.gr->GetExponents().size();
                        }
                    }
                    // scatter into the per-function-pair series (j >= i only: a same-set pair's other orientation is its own term)
                    size_t fa=0;
                    for (size_t ia=0;ia<Sa.r.size();ia++)
                        for (size_t a=0;a<Sa.n[ia];a++,fa++)
                        {
                            const size_t i=Sa.f0[ia]+a;
                            size_t fb=0;
                            for (size_t ib=0;ib<Sb.r.size();ib++)
                                for (size_t b=0;b<Sb.n[ib];b++,fb++)
                                {
                                    const size_t j=Sb.f0[ib]+b;
                                    if (j<i) continue;
                                    perPair[pairIndex(i,j)].push_back({nimg, blk[fa*Sb.N+fb]});
                                }
                        }
                });
            });
        LatticeSeries S;
        S.start.reserve(perPair.size()+1);
        for (const auto& v : perPair) { S.start.push_back(S.terms.size()); S.terms.insert(S.terms.end(), v.begin(), v.end()); }
        S.start.push_back(S.terms.size());
        if (census)
        {
            std::cout<<"[local-Gaussian census] "<<X.size()<<" ExponentSets over "<<sh.size()<<" contractions; "<<visits.load()
                     <<" (set pair, image, operator image) visits; "<<builds.load()<<" Hermite3 builds for "<<triples.load()<<" primitive triples; "
                     <<S.terms.size()<<" series terms"<<std::endl;
            if (qchem::report::Depth()>0)
                qchem::report::Set("localGaussianCensus", qchem::report::json{{"exponentSets",(long)X.size()},{"contractions",(long)sh.size()},
                    {"visits",(long)visits.load()},{"hermite3Builds",(long)builds.load()},{"primitiveTriples",(long)triples.load()},{"terms",(long)S.terms.size()}});
        }
        return S;
    }
    chmat_t MakeLocalGaussianPerK(const cellphase_t& phase, const UnitCell& A, const Structure* cl,
                                  const std::function<Gaussian::LatticeSum1E::GaussianFunction(int)>& opForZ) const
    {
        const std::vector<OpTerm> ops=BuildOpTerms(cl,opForZ,&A);
        return LatticeSumPerK(phase,A,LocalGaussianKernel(ops),PairImages());
    }
    // The FINITE (home-term-only) <chi_i | Sum_a g_a | chi_j>: the molecule/box limit (no lattice), real symmetric.
    chmat_t MakeLocalGaussian(const Structure* cl,
                              const std::function<Gaussian::LatticeSum1E::GaussianFunction(int)>& opForZ) const
    {
        const std::vector<OpTerm> ops=BuildOpTerms(cl,opForZ,nullptr);   // finite: home atoms only
        const double lne=-std::log(kScreenEps());   // SAME 3-centre screen as the periodic form (finite==lattice)
        const PrimitiveStore scratch;               // the operator's radials are this fill's own: their entries die with it (S5)
        chmat_t S(size());
        for (auto i:indices()) for (auto j:indices(i))
        {
            const rvec3_t Ri=radials[i]->GetCenter(), Rj=radials[j]->GetCenter();
            const double ai=MinExponent(i), aj=MinExponent(j);
            const rvec3_t AB=Ri-Rj; const double AB2=AB*AB;
            double s=0.0;
            for (const auto& ot : ops)
            {
                const rvec3_t Rc=ot.gr->GetCenter();
                const double c=ot.gr->GetExponents()[0];
                const rvec3_t AC=Ri-Rc, BC=Rj-Rc;
                if ((ai*aj*AB2 + ai*c*(AC*AC) + aj*c*(BC*BC))/(ai+aj+c) > lne) continue;  // prefactor < eps: skip
                s += ot.c * ot.gr->Overlap3C(scratch, *radials[i], *radials[j], pols[i], pols[j], ot.pol);
            }
            S(i,j)=dcmplx(s*ns[i]*ns[j], 0.0);   // finite: real symmetric (upper triangle; chmat_t mirrors)
        }
        return S;
    }

    // Gaussian::LatticeSum1E: the lattice-summed overlap of every basis function with ONE caller-supplied
    // Cartesian-Gaussian function g -- b_i = Sum_n phase(n) <chi_i | g(.-C-R_n)>.  g stands in the chi_j
    // slot of the 2-centre kernel: each monomial term is a Polarization on an uncontracted GaussianRF, so
    // the sum reuses the analytic M&D Overlap2C verbatim.  The offsets are enumerated INTERNALLY per
    // (chi_i, g) out to GaussReach: the overlap KernelBound with g in the chi_j slot (its polynomial included; lane B
    // 2026-11-10 -- the old prefactor reach sqrt(-ln eps (1/alpha_min_i + 1/alpha_g)) dropped overlap terms up to 4e-8);
    // chi_i carries ns[i], g is integrated RAW.
    cvec_t MakeOverlap(const cellphase_t& phase, const UnitCell& A,
                       const Gaussian::LatticeSum1E::GaussianFunction& g) const
    {
        const int Lg=GaussDegree(g);
        cvec_t b(size(), dcmplx(0.0));
        double rr=0.0;   // (each image term below looks up in its own scratch store: g's clones stay O(1), see LatticeSumPerK)
        for (auto i:indices())
        {
            if (i==0 || radials[i]!=radials[i-1]) rr=GaussReach(i,g);   // one reach per LMultiplet
            const rvec3_t ci=radials[i]->GetCenter();
            const rvec3_t dig=ci-g.center;
            dcmplx s(0.0);
            for (const auto& n : LatticePointsInSphere(A, rr+norm(dig)))      // exact bound (keep test centred at dig)
            {
                const rvec3_t Roff=A.ToCartesian(rvec3_t(double(n.x),double(n.y),double(n.z)));
                const rvec3_t d=dig-Roff;
                if (d.x*d.x+d.y*d.y+d.z*d.z > rr*rr) continue;       // product < eps -> series converged here
                const PrimitiveStore scratch;
                s += phase(n)*GaussOverlapTerm(i, g, g.center+Roff, Lg, scratch);
            }
            b[i]=ns[i]*s;
        }
        return b;
    }
    // The FINITE (home-term-only) <chi_i|g>: the molecule/box limit -- no lattice.
    cvec_t MakeOverlap(const Gaussian::LatticeSum1E::GaussianFunction& g) const
    {
        const int Lg=GaussDegree(g);
        cvec_t b(size(), dcmplx(0.0));
        const PrimitiveStore scratch;   // g is this call's own function: its entries die with the call
        for (auto i:indices()) b[i]=ns[i]*GaussOverlapTerm(i, g, g.center, Lg, scratch);
        return b;
    }
    // Gaussian::LatticeSum1E: the lattice-summed <g|h(.-R_n)> of two CALLER functions -- the same kernel
    // (each monomial a Polarization on an uncontracted GaussianRF) and the same exact pair threshold as
    // MakeOverlap(g), with g in the chi_i slot.  The basis's own functions do not enter.
    dcmplx MakeOverlap(const cellphase_t& phase, const UnitCell& A,
                       const Gaussian::LatticeSum1E::GaussianFunction& g, const Gaussian::LatticeSum1E::GaussianFunction& h) const
    {
        // The reach: the overlap bound of the two raw polynomial Gaussians (KernelBound's axis bound, coefficients |c_g c_h|).
        auto f=[&](double r)
        {
            const double mu=g.alpha*h.alpha/(g.alpha+h.alpha);
            double v=0.0;
            for (const auto& tg : g.terms)
                for (const auto& th : h.terms)
                    v+=std::abs(tg.c*th.c)*AxisBound(tg.p.n,th.p.n,g.alpha,h.alpha,r)*AxisBound(tg.p.l,th.p.l,g.alpha,h.alpha,r)
                                          *AxisBound(tg.p.m,th.p.m,g.alpha,h.alpha,r);
            return v*std::exp(-mu*r*r);
        };
        const double rr=ReachOf(f, std::sqrt(double(GaussDegree(g)+GaussDegree(h)+2)*(g.alpha+h.alpha)/(2.0*g.alpha*h.alpha)), kScreenEps());
        const rvec3_t dgh=g.center-h.center;
        dcmplx s(0.0);
        for (const auto& n : LatticePointsInSphere(A, rr+norm(dgh)))
        {
            const rvec3_t Roff=A.ToCartesian(rvec3_t(double(n.x),double(n.y),double(n.z)));
            const rvec3_t d=dgh-Roff;
            if (d.x*d.x+d.y*d.y+d.z*d.z > rr*rr) continue;
            s += phase(n)*GaussPairTerm(g, h, h.center+Roff);
        }
        return s;
    }
    double MakeOverlap(const Gaussian::LatticeSum1E::GaussianFunction& g, const Gaussian::LatticeSum1E::GaussianFunction& h) const
    {
        return GaussPairTerm(g, h, h.center);
    }
    //! One raw \f$\langle g|h\,\text{at}\,c\rangle\f$.
    static double GaussPairTerm(const Gaussian::LatticeSum1E::GaussianFunction& g,
                                const Gaussian::LatticeSum1E::GaussianFunction& h, const rvec3_t& c)
    {
        GaussianRF rg(g.alpha, g.center, GaussDegree(g)), rh(h.alpha, c, GaussDegree(h));
        const PrimitiveStore scratch;   // two temporaries: nothing outlives the call
        double s=0.0;
        for (const auto& tg : g.terms)
            for (const auto& th : h.terms) s += tg.c*th.c*rg.Overlap2C(scratch, rh, Polarization(tg.p), Polarization(th.p));
        return s;
    }
    //! The reach of the series sum_n <chi_i|g(.-R_n)> for the LMultiplet of i: past it |ns_c <chi_c|g>| < screenEps for every
    //! component c of the LMultiplet (the overlap KernelBound with the raw g in the chi_j slot, summed over g's terms).
    double GaussReach(size_t i, const Gaussian::LatticeSum1E::GaussianFunction& g) const
    {
        const auto [b,e]=LMultipletRange(i);
        const rvec_t ea=radials[i]->GetExponents(); const rvec_t& ca=radials[i]->GetCoeffs();
        auto f=[&](double r)
        {
            double m=0.0;
            for (size_t c=b;c<e;c++)
            {
                double s=0.0;
                for (size_t p=0;p<ea.size();p++)
                {
                    double v=0.0;
                    for (const auto& t : g.terms)
                        v+=std::abs(t.c)*AxisBound(pols[c].n,t.p.n,ea[p],g.alpha,r)*AxisBound(pols[c].l,t.p.l,ea[p],g.alpha,r)
                                        *AxisBound(pols[c].m,t.p.m,ea[p],g.alpha,r);
                    s+=std::abs(ca[p])*v*std::exp(-ea[p]*g.alpha/(ea[p]+g.alpha)*r*r);
                }
                m=std::max(m,ns[c]*s);
            }
            return m;
        };
        int L=0; for (size_t c=b;c<e;c++) L=std::max(L,pols[c].GetTotalL());
        const double a=MinExponent(i), mu=a*g.alpha/(a+g.alpha);
        return ReachOf(f, std::sqrt(double(L+GaussDegree(g)+2)/(2.0*mu)), kScreenEps());
    }
    //! g's max polynomial degree (Hermite table sizing) and one raw \f$\langle\chi_i|g\,\text{at}\,c\rangle\f$
    //! term -- shared by the periodic and finite \c MakeOverlap(g) forms.
    static int GaussDegree(const Gaussian::LatticeSum1E::GaussianFunction& g)
    {
        int Lg=0;
        for (const auto& t : g.terms) Lg=std::max(Lg, t.p.n+t.p.l+t.p.m);
        return Lg;
    }
    // The three kernels of an analytic species field (isPP_Evaluator).  g is integrated RAW.
    double OverlapWith(size_t i, const Math::CartGaussian& g) const
    {
        const PrimitiveStore scratch;
        return ns[i]*GaussOverlapTerm(i, g, g.center, GaussDegree(g), scratch);
    }
    double OperatorThreeC(size_t i, size_t j, const Math::CartGaussian& g) const
    {
        GaussianRF gr(g.alpha, g.center, GaussDegree(g));
        const PrimitiveStore scratch;   // gr is a temporary of this call
        double s=0.0;
        for (const auto& t : g.terms) s += t.c*gr.Overlap3C(scratch, *radials[i], *radials[j], pols[i], pols[j], Polarization(t.p));
        return s*ns[i]*ns[j];
    }
    double RepulsionThreeC(size_t i, size_t j, const rvec3_t& c, double alpha) const
    {
        GaussianRF gr(alpha, c, 0);
        const PrimitiveStore scratch;   // gr is a temporary of this call
        return ns[i]*ns[j]*gr.Repulsion3C(scratch, *radials[i], *radials[j], pols[i], pols[j], Polarization(Math::Monomial{0,0,0}));
    }
    double GaussOverlapTerm(size_t i, const Gaussian::LatticeSum1E::GaussianFunction& g,
                            const rvec3_t& c, int Lg, const PrimitiveStore& ps) const   //!< \a ps: the caller's scratch (g is not this block's)
    {
        GaussianRF gr(g.alpha, c, Lg);
        double sr=0.0;
        for (const auto& t : g.terms)
            sr += t.c * radials[i]->Overlap2C(ps, gr, pols[i], Polarization(t.p));
        return sr;
    }

    // Gaussian::LatticeSum1E: the finest exponent over every component's radial primitives -- the density
    // grid's resolution driver (see LatticeSum1E::MaxExponent).  Walks the owned radials; no primitive escapes.
    double MaxExponent() const
    {
        double amax=0.0;
        for (auto i:indices()) for (double e : radials[i]->GetExponents()) if (e>amax) amax=e;
        return amax;
    }

    // Gaussian::LatticeSum1E: the COARSEST primitive exponent -- the diffuse end of the basis, mirroring
    // MaxExponent.  It sets the coarsest useful GPW density grid LEVEL (a product of two alpha_min primitives
    // has exponent 2*alpha_min, resolved by a proportionally coarse cutoff), so the level ladder runs from the
    // fine grid down to ~ this.  A scalar summary; no primitive escapes.
    double MinExponent() const
    {
        double amin=radials[0]->GetExponents()[0];
        for (auto i:indices()) for (double e : radials[i]->GetExponents()) if (e<amin) amin=e;
        return amin;
    }

    // GPW collocate/integrate pair-loop threading.  SERIAL BY DEFAULT so the Si bit-anchors stay
    // byte-identical (the threaded path reduces cross-pair sums in a load-dependent order -> a few-ULP
    // drift, the same reason OpenBLAS is pinned to one thread in the harness).  Opt in for the slow NaF
    // production-grid runs with the env knob QCHEM_OPENMP_THREADS>1 (read once).  A per-run env knob rather than
    // OMP_NUM_THREADS because the Si anchors and a threaded NaF sweep share one UTMain binary and cannot be
    // separated by a global harness pin -- exactly the NAF_*/GPW_ILLCOND_ECUT env-knob idiom already in use.
    static int PairThreads()
    {
#ifdef QCHEM_OPENMP
        return qchem::InnerThreads();      // QCHEM_OPENMP_THREADS (qchem.Parallel), or 1 inside an OUTER-loop item (KAxisPlan P1)
#else
        return 1;
#endif
    }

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

    //! \brief An LMultiplet: the contiguous run of basis-function indices \f$[begin,end)\f$ sharing one contracted
    //! radial.  \c PGData::Init flattens the basis \c Block by \c Block (one \c GaussianRF + its
    //! polarizations), so an LMultiplet IS a contiguous run over which \c radials[i] is the same object -- the
    //! same fact the pointwise sweep's LMultiplet hoist uses (PG_Cart::IrrepBasisSet::operator()).
    struct LMultiplet { size_t begin=0, end=0; };
    //! The LMultiplet partition of the function index range, built once (geometry-fixed) by scanning \c radials
    //! for runs of the same object.  NOT a pointer-keyed container -- an adjacency scan over a flat vector.
    const std::vector<LMultiplet>& LMultiplets() const
    {
        std::lock_guard<std::mutex> lock(itsLMultipletsLock.m);   // lazy, and k-block workers may arrive first (KAxisPlan P1)
        if (!itsLMultiplets.empty() || size()==0) return itsLMultiplets;
        const GaussianRF* last=nullptr;
        for (size_t i=0;i<size();i++)
        {
            if (radials[i]!=last) { itsLMultiplets.push_back({i,i}); last=radials[i]; }
            itsLMultiplets.back().end=i+1;
        }
        return itsLMultiplets;
    }

    // Enumerate the screened cross-cell offsets R for the ordered pair (i,j): chi_i (home, at R_i) vs chi_j at
    // R_j+R.  Included when the centres are within reach_i+reach_j (reach = sqrt(-ln eps / alpha_min)); this is
    // the SAME magnitude screen the 1E lattice sums use (consistency = correctness for H psi = eps S psi).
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
        // The enumeration sphere is centred at Roff=0 but the KEEP test at dij, so the exact bound is
        // rr+|dij| (triangle inequality) -- NOT rr+maxCellEdge, whose "|dij| <= cell edge" assumption FAILS
        // for oblique cells / far in-cell pairs (the MnO rhombohedral AFM-II cell: |dij| up to ~2.1x the
        // edge, whole image layers silently missed, indefinite Bloch overlap lambda_min ~ -0.2).
        const double rr=std::sqrt(-std::log(kScreenEps())*(1.0/aMinI+1.0/aMinJ));
        const rvec3_t dij=Ri-Rj;
        for (const auto& n : LatticePointsInSphere(A, rr+norm(dij)))
        {
            const rvec3_t Roff=A.ToCartesian(rvec3_t(double(n.x),double(n.y),double(n.z)));
            const rvec3_t d=dij-Roff;                                 // R_i - (R_j + Roff): the centre separation
            if (d.x*d.x+d.y*d.y+d.z*d.z <= rr*rr) cb(n, Roff);
        }
    }
    //! The site of \a st each function sits on (its centre equals the site's position to 1e-10 bohr).  THROWS on a stray centre.
    std::vector<size_t> ComponentSites(const Structure* st, const char* who) const
    {
        std::vector<rvec3_t> R; st->ForEachSite([&](int, const rvec3_t& r, bool){ R.push_back(r); });
        std::vector<size_t> atom(size());
        for (size_t i=0;i<size();i++)
        {
            const rvec3_t c=radials[i]->GetCenter();
            size_t best=R.size(); double d2=0.0;
            for (size_t a=0;a<R.size();a++) { const rvec3_t d=R[a]-c; const double e=d*d; if (best==R.size() || e<d2) {best=a; d2=e;} }
            if (best==R.size() || d2>1e-20)
                throw std::logic_error(std::string(who)+": function "+std::to_string(i)+" sits on no site of the structure");
            atom[i]=best;
        }
        return atom;
    }
    //! \brief THE LATTICE S / T GEOMETRY PULLBACK (LatticeSum1E's doc; GeometryOptimizationPlan §13.2): the gradient and the image virial
    //! of \f$E=\mathrm{Re\,Tr}(\bar A^\dagger M)\f$, M = \c MakeOverlap(phase,A) (\a K Overlap) or \c MakeKinetic(phase,A) (\a K Kinetic).
    //!
    //! The series is \f$M_{ij}=n_in_j\sum_n \varphi(n)K_{ij}(n)\f$, \f$K_{ij}(n)=\langle i|O|j(\cdot-R_n)\rangle\f$, i on site a at
    //! \f$R_i\f$, j on site b at \f$R_j\f$.  Over the FULL Hermitian matrix \f$E=\sum_{ij}\mathrm{Re}(\bar A_{ij}^*M_{ij})\f$ (the series
    //! fills the upper triangle; the lower is its conjugate, the ordered pair (j,i) walking −n over its own list).  Per ordered LMultiplet pair
    //! and image, \f$w=\partial_B\sum_{pq}W_{pq}K_{pq}\f$ with \f$W_{pq}=\mathrm{Re}(\bar A_{pq}^*\varphi(n))\,n_pn_q\f$ and B the ket
    //! centre \f$R_j+R_n\f$ is Enzyme's reverse mode over THIS kernel (\c GaussianRF::KetGradient), the same formula the energy sums.
    //! K depends on \f$R_i-B\f$ alone, so \f$\partial/\partial R_a=-w\f$: \f$g_a\mathrel{-}=w\f$, \f$g_b\mathrel{+}=w\f$, and the virial over the
    //! two unfolded centres is \f$-w\otimes R_i+w\otimes(R_j+R_n)=-w\otimes d\f$, \f$d=R_i-R_j-R_n\f$ (no origin; \f$\sum g=0\f$ term by term).
    //! The images are the energy series' own list (\c ForSeriesImages: one list serves an LMultiplet pair, its radials shared), never a second
    //! screen (doc/Pins.md pin 1).  Gated by tests/M_LatticePullback.C against the central difference of the energy path.
    //! THROWS on a missing structure, a mis-sized adjoint or a stray centre.
    //! THE DENSITY ENTERS AS PAIR WEIGHTS (V-BLOCK-DENSITY-SEAL, user rulings 2026-12-19): \a w gives \f$\mathrm{Re}(\bar A_{pq}^*\varphi(n))\f$
    //! for a Bloch block (its fold phase), the sum over the blocks of a fold; the walk never sees a D or a k.
    Gaussian::LatticeSum1E::GeometryPullback LatticeOneElectronPullback(SeriesKernel K, const PairWeights& w,
                                                                        const UnitCell& A, const Structure* st) const
    {
        const char* what = K==SeriesKernel::Overlap ? "the lattice overlap pullback" : "the lattice kinetic pullback";
        CheckPullbackArgs(what, w.NumFunctions(), st);
        Gaussian::LatticeSum1E::GeometryPullback r{rvec3vec_t(st->GetNumAtoms(), rvec3_t(0,0,0)), rmat3_t(0,0,0, 0,0,0, 0,0,0)};
        double V[3][3]={{0,0,0},{0,0,0},{0,0,0}};
        OneElectronPullbackWalk(TwoCentreOf(K), ComponentSites(st, what),
            [&](size_t i0, size_t j0, const auto& cb){ ForSeriesImages(K, i0, j0, A, cb); }, w, r.gradient, V);
        r.virial=rmat3_t(V[0][0],V[0][1],V[0][2], V[1][0],V[1][1],V[1][2], V[2][0],V[2][1],V[2][2]);
        return r;
    }
    //! \brief THE MOLECULAR S / T GEOMETRY PULLBACK: per atom, \f$\sum_{ij}A_{ij}\,\partial M_{ij}/\partial R_{atom}\f$, M = the overlap
    //! (\a K Overlap) or the \f$\langle p^2\rangle\f$ block (\a K Kinetic) of this molecular block, over the full symmetric adjoint \a A.
    //! The lattice walk at its one image, n = 0 with phase 1 (\c OneElectronPullbackWalk): Enzyme over the MnD kernel
    //! (\c GaussianRF::KetGradient), so the force differentiates the formula the energy sums.  CLIENT: Gaussian::EOrbital_1E_IBS (PG_Cart).
    //! THROWS on a missing structure, a mis-sized adjoint or a stray centre.
    rvec3vec_t MolecularOneElectronPullback(SeriesKernel K, const PairWeights& w, const Structure* st) const
    {
        const char* what = K==SeriesKernel::Overlap ? "the overlap pullback" : "the kinetic pullback";
        CheckPullbackArgs(what, w.NumFunctions(), st);
        rvec3vec_t g(st->GetNumAtoms(), rvec3_t(0,0,0));
        OneElectronPullbackWalk(TwoCentreOf(K), ComponentSites(st, what),
            [](size_t, size_t, const auto& cb){ cb(ivec3_t(0,0,0), rvec3_t(0,0,0)); }, w, g, nullptr);
        return g;
    }
    //! \brief THE MOLECULAR NUCLEAR-ATTRACTION GEOMETRY PULLBACK, every centre moving: per site, \f$\sum_{ij}A_{ij}\,\partial V_{ij}/\partial R\f$,
    //! V = \c Nuclear(i,j,st) of this block (the attraction of every site of \a st, charge Z), over the full symmetric adjoint \a A.  Per
    //! ORDERED LMultiplet pair, Enzyme over the MnD kernel (\c GaussianRF::NuclearGradient: the bra, the ket and every nucleus in one reverse
    //! pass), so the force differentiates the formula the energy sums.  CLIENT: Gaussian::EOrbital_1E_IBS (PG_Cart).  THROWS on a missing
    //! structure, a mis-sized adjoint or a stray centre.
    rvec3vec_t MolecularNuclearPullback(const PairWeights& w, const Structure* st) const
    {
        const char* what="the nuclear pullback";
        CheckPullbackArgs(what, w.NumFunctions(), st);
        const std::vector<size_t> atom=ComponentSites(st, what);
        std::vector<rvec3_t> C; std::vector<double> Z;
        for (const Site& s : st->Sites()) { C.push_back(s.R); Z.push_back(double(s.Z)); }
        rvec3vec_t g(st->GetNumAtoms(), rvec3_t(0,0,0));
        std::vector<double> W; std::vector<rvec3_t> gC;
        for (const LMultiplet& si : LMultiplets())
            for (const LMultiplet& sj : LMultiplets())
            {
                const size_t i0=si.begin, j0=sj.begin, ni=si.end-si.begin, nj=sj.end-sj.begin;
                W.assign(ni*nj, 0.0);
                w.Fill(i0, ni, j0, nj, ivec3_t(0,0,0), W.data());   // the density's weights (V-BLOCK-DENSITY-SEAL)
                for (size_t p=0;p<ni;p++)
                    for (size_t q=0;q<nj;q++)
                        W[p*nj+q]=W[p*nj+q]*ns[i0+p]*ns[j0+q];
                rvec3_t gA, gB;
                radials[i0]->NuclearGradient(*radials[j0], &pols[i0], ni, &pols[j0], nj, W.data(), C, Z, gA, gB, gC);
                g[atom[i0]]+=gA;
                g[atom[j0]]+=gB;
                for (size_t k=0;k<gC.size();k++) g[k]+=gC[k];
            }
        return g;
    }
    //! \brief THE PP PULLBACKS (the molecular closed-form species fields; GeometryOptimizationPlan §13.2), Enzyme over the MnD kernels.
    //! Each returns, per site of \a st, the derivative w.r.t. that site of every centre involved (the basis functions' and the field
    //! Gaussian's, which sits on site \a gAtom).  CLIENT: Gaussian::EOrbital_PP_IBS (PG_Cart).  THROW on a stray centre or a mis-sized input.
    //!
    //! \f$\sum_i w_i\,\partial\langle i|g\rangle/\partial R\f$, \f$\langle i|g\rangle\f$ = \c OverlapWith (the KB projectors).  Per LMultiplet, the ket is
    //! g's radial at g's centre (\c GaussianRF::KetGradient), the bra derivative its negative.
    rvec3vec_t OverlapWithPullback(const Math::CartGaussian& g, size_t gAtom, const rvec_t& w, const Structure* st) const
    {
        const char* what="the projector pullback";
        CheckPullbackArgs(what, w.size(), st);
        const std::vector<size_t> atom=ComponentSites(st, what);
        const GaussianRF gr(g.alpha, g.center, GaussDegree(g));   // as GaussOverlapTerm
        std::vector<Polarization> pt; std::vector<double> ct;
        for (const auto& t : g.terms) { pt.push_back(Polarization(t.p)); ct.push_back(t.c); }
        rvec3vec_t F(st->GetNumAtoms(), rvec3_t(0,0,0));
        std::vector<double> W;
        for (const LMultiplet& si : LMultiplets())
        {
            const size_t i0=si.begin, ni=si.end-si.begin;
            W.assign(ni*pt.size(), 0.0);
            for (size_t p=0;p<ni;p++) for (size_t u=0;u<pt.size();u++) W[p*pt.size()+u]=w[i0+p]*ns[i0+p]*ct[u];
            const rvec3_t gk=radials[i0]->KetGradient(GaussianRF::TwoCentre::Overlap, gr, g.center, &pols[i0], ni, pt.data(), pt.size(), W.data());
            F[atom[i0]]-=gk;
            F[gAtom]+=gk;
        }
        return F;
    }
    //! \f$\sum_{ij}D_{ij}\,\partial\langle i|g|j\rangle/\partial R\f$, \f$\langle i|g|j\rangle\f$ = \c OperatorThreeC (the local field's short part).
    rvec3vec_t OperatorThreeCPullback(const Math::CartGaussian& g, size_t gAtom, const rmat_t& D, const Structure* st) const
    {
        const GaussianRF gr(g.alpha, g.center, GaussDegree(g));   // as OperatorThreeC
        std::vector<Polarization> pt; std::vector<double> ct;
        for (const auto& t : g.terms) { pt.push_back(Polarization(t.p)); ct.push_back(t.c); }
        return ThreeCentrePullback(GaussianRF::ThreeCentre::Overlap, gr, pt, ct, gAtom, D, st, "the local-field (short) pullback");
    }
    //! \brief THE LATTICE OVERLAP-WITH-g PULLBACK (LatticeSum1E's doc; the GPW KB force, lane B 2026-11-19): the gradient and the image
    //! virial of \f$E=\mathrm{Re}\sum_i\bar u_i^*b_i\f$, \f$b\f$ = \c MakeOverlap(phase,A,g), g on site \a gSite of \a st.  The SAME walk as
    //! the energy -- per LMultiplet, its reach (\c GaussReach), the images n of g at \f$C+R_n\f$ -- and per (LMultiplet, image) one Enzyme pass over
    //! the kernel (\c GaussianRF::KetGradient, g's radial in the ket at \f$C+R_n\f$) with \f$W_{pu}=\mathrm{Re}(\bar u_P^*\varphi(n))\,n_Pc_u\f$:
    //! the ket's share goes to g's site, its negative to the LMultiplet's, and the virial over the two unfolded centres is
    //! \f$w\otimes(C+R_n-R_i)\f$.  THROWS on a stray centre, a mis-sized \a ubar or a missing structure.
    Gaussian::LatticeSum1E::GeometryPullback LatticeOverlapWithPullback(const cellphase_t& phase, const UnitCell& A,
                                                                        const Gaussian::LatticeSum1E::GaussianFunction& g, size_t gSite,
                                                                        const cvec_t& ubar, const Structure* st) const
    {
        const char* what="the lattice projector pullback";
        CheckPullbackArgs(what, ubar.size(), st);
        if (gSite>=st->GetNumAtoms()) throw std::invalid_argument(std::string(what)+": g's site is not in the structure");
        const std::vector<size_t> atom=ComponentSites(st, what);
        const int Lg=GaussDegree(g);
        const GaussianRF gr(g.alpha, g.center, Lg);   // as GaussOverlapTerm (KetGradient places it at B)
        std::vector<Polarization> pt; std::vector<double> ct;
        for (const auto& t : g.terms) { pt.push_back(Polarization(t.p)); ct.push_back(t.c); }
        Gaussian::LatticeSum1E::GeometryPullback r{rvec3vec_t(st->GetNumAtoms(), rvec3_t(0,0,0)), rmat3_t(0,0,0, 0,0,0, 0,0,0)};
        double V[3][3]={{0,0,0},{0,0,0},{0,0,0}};
        std::vector<double> W;
        for (const LMultiplet& si : LMultiplets())
        {
            const size_t i0=si.begin, ni=si.end-si.begin;
            const double rr=GaussReach(i0, g);                 // MakeOverlap's per-LMultiplet reach and keep test
            const rvec3_t ci=radials[i0]->GetCenter(), dig=ci-g.center;
            W.assign(ni*pt.size(), 0.0);
            for (const auto& n : LatticePointsInSphere(A, rr+norm(dig)))
            {
                const rvec3_t Roff=A.ToCartesian(rvec3_t(double(n.x),double(n.y),double(n.z)));
                const rvec3_t d=dig-Roff;
                if (d.x*d.x+d.y*d.y+d.z*d.z > rr*rr) continue;
                const dcmplx ph=phase(n);
                for (size_t p=0;p<ni;p++)
                {
                    const double wp=std::real(std::conj(dcmplx(ubar[i0+p]))*ph)*ns[i0+p];
                    for (size_t u=0;u<pt.size();u++) W[p*pt.size()+u]=wp*ct[u];
                }
                const rvec3_t gk=radials[i0]->KetGradient(GaussianRF::TwoCentre::Overlap, gr, g.center+Roff, &pols[i0], ni, pt.data(), pt.size(), W.data());
                r.gradient[atom[i0]]-=gk;
                r.gradient[gSite]   +=gk;
                const rvec3_t x=g.center+Roff-ci;
                const double ww[3]={gk.x,gk.y,gk.z}, xx[3]={x.x,x.y,x.z};
                for (int a=0;a<3;a++) for (int b=0;b<3;b++) V[a][b]+=ww[a]*xx[b];
            }
        }
        r.virial=rmat3_t(V[0][0],V[0][1],V[0][2], V[1][0],V[1][1],V[1][2], V[2][0],V[2][1],V[2][2]);
        return r;
    }
    //! \brief THE LATTICE LOCAL-GAUSSIAN PULLBACK (LatticeSum1E's doc; the GPW short-PP force, lane B 2026-11-19): the gradient and the image
    //! virial of \f$E=\mathrm{Re\,Tr}(\bar A^\dagger M)\f$, M = \c MakeLocalGaussian(phase,A,cl,opForZ).  The energy's series is
    //! \f$M_{ij}=n_in_j\sum_n\varphi(n)\sum_o c_o\langle i|g_o|j(\cdot-R_n)\rangle\f$ over j >= i, the pair images (\c ForImageOffsets), the
    //! operator images (\c BuildOpTerms) and the 3-centre prefactor screen; this walks the SAME terms per LMultiplet pair (an LMultiplet with itself
    //! takes its components' j >= i) and image, and per operator image ONE Enzyme pass (\c GaussianRF::ThreeCentreGradient over its
    //! polynomial) with \f$W_{pq}=c_{ij}\mathrm{Re}(\bar A_{ij}^*\varphi(n))\,n_in_j\f$, \f$c\f$ = 1 on the diagonal and 2 off it.  The bra's,
    //! the ket image's and the operator image's shares go to their sites; the virial is \f$\sum_X g_X\otimes X\f$ over the three unfolded
    //! centres.  THROWS on a stray centre, a mis-sized adjoint or a missing structure.
    Gaussian::LatticeSum1E::GeometryPullback LatticeLocalGaussianPullback(const PairWeights& wts, const UnitCell& A,
                                                                          const Structure* cl,
                                                                          const std::function<Gaussian::LatticeSum1E::GaussianFunction(int)>& opForZ) const
    {
        const char* what="the lattice local-Gaussian pullback";
        CheckPullbackArgs(what, wts.NumFunctions(), cl);
        const std::vector<size_t> atom=ComponentSites(cl, what);
        const std::vector<OpTerm> ops=BuildOpTerms(cl,opForZ,&A);   // as MakeLocalGaussian: the operator over its screened images
        struct Group { const GaussianRF* gr; size_t site; std::vector<Polarization> pt; std::vector<double> ct; };
        std::vector<Group> groups;                                  // one per operator image: its polynomial on its shared radial
        for (const auto& ot : ops)
        {
            if (groups.empty() || groups.back().gr!=ot.gr.get()) groups.push_back({ot.gr.get(), ot.site, {}, {}});
            groups.back().pt.push_back(ot.pol); groups.back().ct.push_back(ot.c);
        }
        const double lne=-std::log(kScreenEps());
        Gaussian::LatticeSum1E::GeometryPullback r{rvec3vec_t(cl->GetNumAtoms(), rvec3_t(0,0,0)), rmat3_t(0,0,0, 0,0,0, 0,0,0)};
        double V[3][3]={{0,0,0},{0,0,0},{0,0,0}};
        auto addV=[&](const rvec3_t& g, const rvec3_t& X)
        {
            const double gg[3]={g.x,g.y,g.z}, xx[3]={X.x,X.y,X.z};
            for (int a=0;a<3;a++) for (int b=0;b<3;b++) V[a][b]+=gg[a]*xx[b];
        };
        const std::vector<LMultiplet>& lMultiplets=LMultiplets();
        std::vector<double> W, Wd;
        for (size_t s=0;s<lMultiplets.size();s++)
            for (size_t t=s;t<lMultiplets.size();t++)
            {
                const LMultiplet& si=lMultiplets[s]; const LMultiplet& sj=lMultiplets[t];
                const size_t i0=si.begin, j0=sj.begin, ni=si.end-si.begin, nj=sj.end-sj.begin;
                const rvec3_t Ri=radials[i0]->GetCenter(), Rj=radials[j0]->GetCenter();
                const double ai=MinExponent(i0), aj=MinExponent(j0);
                W.assign(ni*nj, 0.0);
                Wd.assign(ni*nj, 0.0);
                ForImageOffsets(i0, j0, A, [&](const ivec3_t& n, const rvec3_t& Roff)
                {
                    wts.Fill(i0, ni, j0, nj, n, Wd.data());   // the density's weights (V-BLOCK-DENSITY-SEAL)
                    bool any=false;
                    for (size_t p=0;p<ni;p++)
                        for (size_t q=0;q<nj;q++)
                        {
                            const size_t i=i0+p, j=j0+q;
                            double w=0.0;
                            if (j>=i) w=(i==j ? 1.0 : 2.0)*Wd[p*nj+q]*ns[i]*ns[j];
                            W[p*nj+q]=w; any|=(w!=0.0);
                        }
                    if (!any) return;
                    const GaussianRF cj=radials[j0]->AtCenter(Rj+Roff);
                    const rvec3_t AB=Ri-(Rj+Roff); const double AB2=AB*AB;
                    for (const Group& gp : groups)
                    {
                        const rvec3_t Rc=gp.gr->GetCenter();
                        const double c=gp.gr->GetExponents()[0];
                        const rvec3_t AC=Ri-Rc, BC=(Rj+Roff)-Rc;
                        if ((ai*aj*AB2 + ai*c*(AC*AC) + aj*c*(BC*BC))/(ai+aj+c) > lne) continue;   // the energy kernel's screen
                        rvec3_t gA, gB, gC;
                        gp.gr->ThreeCentreGradient(GaussianRF::ThreeCentre::Overlap, *radials[i0], cj, &pols[i0], ni, &pols[j0], nj,
                                                   gp.pt.data(), gp.ct.data(), gp.pt.size(), W.data(), gA, gB, gC);
                        r.gradient[atom[i0]]+=gA;
                        r.gradient[atom[j0]]+=gB;
                        r.gradient[gp.site] +=gC;
                        addV(gA, Ri); addV(gB, Rj+Roff); addV(gC, Rc);
                    }
                });
            }
        r.virial=rmat3_t(V[0][0],V[0][1],V[0][2], V[1][0],V[1][1],V[1][2], V[2][0],V[2][1],V[2][2]);
        return r;
    }
    //! \f$\sum_{ij}D_{ij}\,\partial(ij|e^{-\alpha|r-R_{gAtom}|^2})/\partial R\f$ = \c RepulsionThreeC (the local field's long part).
    rvec3vec_t GaussianRepulsionPullback(size_t gAtom, double alpha, const rmat_t& D, const Structure* st) const
    {
        if (!st || gAtom>=st->GetNumAtoms()) throw std::invalid_argument("GaussianRepulsionPullback: the Gaussian's site is not in the structure");
        const GaussianRF gr(alpha, st->Sites()[gAtom].R, 0);   // as RepulsionThreeC
        return ThreeCentrePullback(GaussianRF::ThreeCentre::Repulsion, gr, {Polarization(0,0,0)}, {1.0}, gAtom, D, st, "the local-field (long) pullback");
    }
    //! \brief THE DUNLAP 3-CENTRE GEOMETRY PULLBACK, every centre moving: per site, \f$\sum_{ijk}D_{ij}a_k\,\partial(ij|k)/\partial R\f$ with
    //! (ij|k) = \c RepulsionThreeC(i, *this, j, fit, k), over the full \a D.  A fit LMultiplet's components share one radial, so the LMultiplet's
    //! whole share \f$\sum_{k\in s}a_kn_k(ij|k)\f$ is ONE 3-centre repulsion against the polynomial \f$\sum_k a_kn_k\,p_k\f$ on that radial:
    //! one Enzyme pass per fit LMultiplet and ordered LMultiplet pair of this block (\c GaussianRF::ThreeCentreGradient, the twin of Repulsion3C that the
    //! PP's local field uses), so the force differentiates the formula the energy sums.  CLIENT: Gaussian::Orbital_DFT_IBS (PG_Cart).
    //! THROWS on a missing structure, a mis-sized \a D or \a a, or a stray centre.
    rvec3vec_t RepulsionThreeCPullback(const NR_Evaluator& fit, const rmat_t& D, const rvec_t& a, const Structure* st) const
    {
        const char* what="the Coulomb-fit 3-centre pullback";
        CheckPullbackArgs(what, D.rows(), st);
        if (D.columns()!=size() || a.size()!=fit.size())
            throw std::invalid_argument(std::string(what)+": D is "+std::to_string(D.rows())+"x"+std::to_string(D.columns())+" and a has "
                                        +std::to_string(a.size())+", for "+std::to_string(size())+" orbital and "+std::to_string(fit.size())+" fit functions");
        const std::vector<size_t> atom=ComponentSites(st, what), fitAtom=fit.ComponentSites(st, what);
        rvec3vec_t F(st->GetNumAtoms(), rvec3_t(0,0,0));
        std::vector<double> ct;
        for (const LMultiplet& s : fit.LMultiplets())
        {
            ct.resize(s.end-s.begin);
            for (size_t k=s.begin;k<s.end;k++) ct[k-s.begin]=a[k]*fit.ns[k];
            ThreeCentreAccumulate(GaussianRF::ThreeCentre::Repulsion, *fit.radials[s.begin], &fit.pols[s.begin], ct.data(), ct.size(),
                                  fitAtom[s.begin], D, atom, F);
        }
        return F;
    }
    //! \brief THE COULOMB METRIC'S GEOMETRY PULLBACK (the Dunlap force's 2-centre piece): per site, \f$\sum_{kl}A_{kl}\,\partial(k|l)/\partial R\f$,
    //! (k|l) = this (fit) block's \c Repulsion2C with its norms, over the full symmetric \a A.  The molecular walk at its one image over
    //! \c GaussianRF::TwoCentre::Repulsion (Enzyme over the cache-free twin of PrimGaussian::Repulsion2C).  CLIENT: PG_Cart::EFit_IBS.
    //! THROWS on a missing structure, a mis-sized adjoint or a stray centre.
    rvec3vec_t RepulsionTwoCPullback(const rsmat_t& A, const Structure* st) const
    {
        const char* what="the Coulomb-metric pullback";
        CheckPullbackArgs(what, A.rows(), st);
        rvec3vec_t g(st->GetNumAtoms(), rvec3_t(0,0,0));
        OneElectronPullbackWalk(GaussianRF::TwoCentre::Repulsion, ComponentSites(st, what),
            [](size_t, size_t, const auto& cb){ cb(ivec3_t(0,0,0), rvec3_t(0,0,0)); },
            DensePairWeights<double>(A), g, nullptr);   // a fit block is its own parent: its weights are A
        return g;
    }
    //! \brief THE HF ERI4 GEOMETRY PULLBACK, every centre moving: per site, the derivative of
    //! \f$f=\sum D^a_{ij}D^b_{kl}\,(ij|kl)\f$ (Coulomb) or \f$\sum D^a_{ij}D^b_{kl}\,(ik|jl)\f$ (\a exchange), i, j on this block, k, l on
    //! \a other, (ab|cd) = \c FourC with its four norms, over the full symmetric \a Da, \a Db.  One Enzyme pass per LMultiplet quartet
    //! (\c GaussianRF::FourCentreGradient, the cache-free twin of Repulsion4C), so the force differentiates the formula the energy sums.
    //! The index symmetries with symmetric densities halve the walk: Coulomb visits i0 <= j0 and k0 <= l0, an off-diagonal pair counted
    //! twice ((ij|kl) = (ji|kl) = (ij|lk)); exchange visits the LMultiplet pair (i0,k0) <= (j0,l0), an off-diagonal one counted twice
    //! ((ik|jl) = (jl|ik)).  The value f is the J / K contraction \c AccumulateDirect / \c AccumulateExchange give.
    //! CLIENT: Gaussian::Orbital_ERI4_IBS (PG_Cart).  THROWS on a missing structure, a mis-sized density or a stray centre.
    rvec3vec_t ERI4Pullback(const NR_Evaluator& other, const rsmat_t& Da, const rsmat_t& Db, bool exchange, const Structure* st) const
    {
        const char* what = exchange ? "the HF exchange pullback" : "the HF Coulomb pullback";
        CheckPullbackArgs(what, Da.rows(), st);
        if (Db.rows()!=other.size())
            throw std::invalid_argument(std::string(what)+": the partner density is "+std::to_string(Db.rows())+" square for "
                                        +std::to_string(other.size())+" functions");
        const std::vector<size_t> atomA=ComponentSites(st, what), atomB=other.ComponentSites(st, what);
        const std::vector<LMultiplet>& SA=LMultiplets();
        const std::vector<LMultiplet>& SB=other.LMultiplets();
        rvec3vec_t F(st->GetNumAtoms(), rvec3_t(0,0,0));
        std::vector<double> W;
        // One quartet: slots 0..3 on the evaluators e[], LMultiplets sh[], sites at[]; W = factor * weight(P,Q,R,S) * the four norms.
        auto quartet=[&](const NR_Evaluator* const e[4], const LMultiplet* const sh[4], const std::vector<size_t>* const at[4], double factor, auto weight)
        {
            const size_t o0=sh[0]->begin, o1=sh[1]->begin, o2=sh[2]->begin, o3=sh[3]->begin;
            const size_t n0=sh[0]->end-o0, n1=sh[1]->end-o1, n2=sh[2]->end-o2, n3=sh[3]->end-o3;
            W.assign(n0*n1*n2*n3, 0.0);
            for (size_t a=0;a<n0;a++) for (size_t b=0;b<n1;b++) for (size_t c=0;c<n2;c++) for (size_t d=0;d<n3;d++)
                W[((a*n1+b)*n2+c)*n3+d]=factor*weight(o0+a,o1+b,o2+c,o3+d)*e[0]->ns[o0+a]*e[1]->ns[o1+b]*e[2]->ns[o2+c]*e[3]->ns[o3+d];
            rvec3_t g0, g1, g2, g3;
            e[3]->radials[o3]->FourCentreGradient(*e[0]->radials[o0], *e[1]->radials[o1], *e[2]->radials[o2], &e[0]->pols[o0], n0,
                                                  &e[1]->pols[o1], n1, &e[2]->pols[o2], n2, &e[3]->pols[o3], n3, W.data(), g0, g1, g2, g3);
            F[(*at[0])[o0]]+=g0; F[(*at[1])[o1]]+=g1; F[(*at[2])[o2]]+=g2; F[(*at[3])[o3]]+=g3;
        };
        // THE SELF PAIR (the same block, the same density OBJECT: a pair sweep's diagonal, the whole-system route's one call): f is then
        // Σ w(P,Q,R,S) (PQ|RS) with one D, and (PQ|RS) is invariant under its 8 index permutations, so f is unchanged when w is replaced by
        // its average over them: Coulomb D_PQ D_RS (already invariant), exchange ½(D_PR D_QS + D_PS D_QR).  The walk then keeps one
        // LMultiplet quartet per orbit -- i <= j, k <= l, the pair (i,j) <= the pair (k,l) -- weighted by the orbit's size: the 8-fold walk,
        // half the Coulomb quartets of the 4-fold walk below and a quarter of the exchange quartets of the 2-fold one (lane B 2026-12-16,
        // OpenWork §4 "HF force").  A different density object with equal values takes the general walk: correct, only slower.
        if (&other==this && &Da==&Db)
        {
            const NR_Evaluator* const e[4]={this, this, this, this};
            const std::vector<size_t>* const at[4]={&atomA, &atomA, &atomA, &atomA};
            const rsmat_t& D=Da;
            const size_t n=SA.size();
            for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
                for (size_t k=i;k<n;k++) for (size_t l=k;l<n;l++)
                {
                    const size_t ij=i*n+j, kl=k*n+l;
                    if (kl<ij) continue;
                    const LMultiplet* const sh[4]={&SA[i], &SA[j], &SA[k], &SA[l]};
                    const double orbit=(i<j ? 2.0 : 1.0)*(k<l ? 2.0 : 1.0)*(ij<kl ? 2.0 : 1.0);
                    if (!exchange) quartet(e, sh, at, orbit, [&D](size_t P, size_t Q, size_t R, size_t S){ return double(D(P,Q))*double(D(R,S)); });
                    else           quartet(e, sh, at, orbit, [&D](size_t P, size_t Q, size_t R, size_t S)
                                           { return 0.5*(double(D(P,R))*double(D(Q,S))+double(D(P,S))*double(D(Q,R))); });
                }
        }
        else if (!exchange)
        {
            const NR_Evaluator* const e[4]={this, this, &other, &other};
            const std::vector<size_t>* const at[4]={&atomA, &atomA, &atomB, &atomB};
            for (size_t i=0;i<SA.size();i++) for (size_t j=i;j<SA.size();j++)
                for (size_t k=0;k<SB.size();k++) for (size_t l=k;l<SB.size();l++)
                {
                    const LMultiplet* const sh[4]={&SA[i], &SA[j], &SB[k], &SB[l]};
                    quartet(e, sh, at, (i<j ? 2.0 : 1.0)*(k<l ? 2.0 : 1.0),
                            [&](size_t P, size_t Q, size_t R, size_t S){ return double(Da(P,Q))*double(Db(R,S)); });
                }
        }
        else
        {
            const NR_Evaluator* const e[4]={this, &other, this, &other};
            const std::vector<size_t>* const at[4]={&atomA, &atomB, &atomA, &atomB};
            const size_t nB=SB.size();
            for (size_t i=0;i<SA.size();i++) for (size_t k=0;k<nB;k++)
                for (size_t j=0;j<SA.size();j++) for (size_t l=0;l<nB;l++)
                {
                    const size_t P=i*nB+k, Q=j*nB+l;   // the LMultiplet pairs (i,k) and (j,l)
                    if (Q<P) continue;
                    const LMultiplet* const sh[4]={&SA[i], &SB[k], &SA[j], &SB[l]};
                    quartet(e, sh, at, P<Q ? 2.0 : 1.0,
                            [&](size_t I, size_t K, size_t J, size_t L){ return double(Da(I,J))*double(Db(K,L)); });
                }
        }
        return F;
    }
private:
    static GaussianRF::TwoCentre TwoCentreOf(SeriesKernel K)
    {
        return K==SeriesKernel::Overlap ? GaussianRF::TwoCentre::Overlap : GaussianRF::TwoCentre::Grad2;
    }
    void CheckPullbackArgs(const char* what, size_t adjointRows, const Structure* st) const
    {
        if (!st) throw std::invalid_argument(std::string(what)+": needs the structure (the sites the functions sit on)");
        if (adjointRows!=size()) throw std::invalid_argument(std::string(what)+": the adjoint is "+std::to_string(adjointRows)+
                                                             " square for "+std::to_string(size())+" functions");
    }
    rvec3vec_t ThreeCentrePullback(GaussianRF::ThreeCentre K, const GaussianRF& gr, const std::vector<Polarization>& pt, const std::vector<double>& ct,
                                   size_t gAtom, const rmat_t& D, const Structure* st, const char* what) const
    {
        CheckPullbackArgs(what, D.rows(), st);
        if (D.columns()!=size()) throw std::invalid_argument(std::string(what)+": D is not square");
        rvec3vec_t F(st->GetNumAtoms(), rvec3_t(0,0,0));
        ThreeCentreAccumulate(K, gr, pt.data(), ct.data(), pt.size(), gAtom, D, ComponentSites(st, what), F);
        return F;
    }
    //! Per ORDERED LMultiplet pair (i0, j0) of this block, \f$W_{pq}=D_{PQ}n_Pn_Q\f$ and one \c GaussianRF::ThreeCentreGradient against the
    //! polynomial \f$\sum_t c_t\,p_t\f$ on the radial \a gr (centre C on site \a gAtom): \a F gains the bra's, the ket's and C's shares.
    void ThreeCentreAccumulate(GaussianRF::ThreeCentre K, const GaussianRF& gr, const Polarization* pt, const double* ct, size_t nt, size_t gAtom,
                               const rmat_t& D, const std::vector<size_t>& atom, rvec3vec_t& F) const
    {
        std::vector<double> W;
        for (const LMultiplet& si : LMultiplets())
            for (const LMultiplet& sj : LMultiplets())
            {
                const size_t i0=si.begin, j0=sj.begin, ni=si.end-si.begin, nj=sj.end-sj.begin;
                W.assign(ni*nj, 0.0);
                for (size_t p=0;p<ni;p++) for (size_t q=0;q<nj;q++) W[p*nj+q]=D(i0+p,j0+q)*ns[i0+p]*ns[j0+q];
                rvec3_t gA, gB, gC;
                gr.ThreeCentreGradient(K, *radials[i0], *radials[j0], &pols[i0], ni, &pols[j0], nj, pt, ct, nt, W.data(), gA, gB, gC);
                F[atom[i0]]+=gA;
                F[atom[j0]]+=gB;
                F[gAtom]+=gC;
            }
    }
    //! The one walk both pullbacks share: per ORDERED LMultiplet pair (i0, j0) and image (n, R_n) of \a images, the weights
    //! \f$W_{pq}=w_{PQ}(n)\,n_Pn_Q\f$ (\a weight, the density's pair weights), \f$w=\partial_B\sum_{pq}W_{pq}K_{pq}\f$ at the ket centre \f$B=R_j+R_n\f$ (Enzyme,
    //! \c GaussianRF::KetGradient), then \f$g_a\mathrel{-}=w\f$, \f$g_b\mathrel{+}=w\f$ and, when \a V is given, \f$V\mathrel{-}=w\otimes d\f$ with
    //! \f$d=R_i-R_j-R_n\f$ (LatticeOneElectronPullback's doc has the derivation).
    template <class Images>
    void OneElectronPullbackWalk(GaussianRF::TwoCentre kernel, const std::vector<size_t>& atom, Images images, const PairWeights& weight,
                                 rvec3vec_t& g, double (*V)[3]) const
    {
        std::vector<double> W;
        for (const LMultiplet& si : LMultiplets())
            for (const LMultiplet& sj : LMultiplets())
            {
                const size_t i0=si.begin, j0=sj.begin, ni=si.end-si.begin, nj=sj.end-sj.begin;
                const size_t a=atom[i0], b=atom[j0];
                const rvec3_t Ri=radials[i0]->GetCenter(), Rj=radials[j0]->GetCenter();
                W.assign(ni*nj, 0.0);
                images(i0, j0, [&](const ivec3_t& n, const rvec3_t& Roff)
                {
                    weight.Fill(i0, ni, j0, nj, n, W.data());   // the density's weights (V-BLOCK-DENSITY-SEAL)
                    for (size_t p=0;p<ni;p++)
                        for (size_t q=0;q<nj;q++)
                            W[p*nj+q]=W[p*nj+q]*ns[i0+p]*ns[j0+q];
                    const rvec3_t w=radials[i0]->KetGradient(kernel, *radials[j0], Rj+Roff, &pols[i0], ni, &pols[j0], nj, W.data());
                    g[a]-=w;
                    g[b]+=w;
                    if (V)
                    {
                        const rvec3_t d=Ri-Rj-Roff;
                        const double ww[3]={w.x,w.y,w.z}, dd[3]={d.x,d.y,d.z};
                        for (int u=0;u<3;u++) for (int v=0;v<3;v++) V[u][v]-=ww[u]*dd[v];
                    }
                });
            }
    }
public:

    // ---- THE PER-KERNEL 1E SERIES SCREEN (lane B 2026-11-10; doc/Pins.md pin 1) ---------------------------------------------------------
    // Pin 1: the magnitude screen is the only truncation, and it must answer for the QUANTITY SUMMED.  ForImageOffsets screens on the pair
    // PREFACTOR exp(-mu d^2) of the most diffuse primitives: right for a collocation box, but blind to the polynomial in d a 1E kernel
    // carries -- the overlap of l > 0 components, and the kinetic <grad chi_i|grad chi_j>, which carries ~4 mu^2 d^2 more.  At screenEps
    // 1e-10 it dropped kinetic terms up to 1.9e-6 Ha (overlap 4e-8) on MnO, an energy bias up to 1e-5 Ha.  So the overlap and kinetic
    // series are screened on a RIGOROUS bound of their own kernel (no calibration: the bound is the screen), with ONE image list per LMultiplet
    // pair and kernel, shared by every component of the pair (the pullback walks LMultiplet pairs).  The bound, one Cartesian axis at a time:
    //
    //   x_A = x - A, x_B = x - B, D = A - B, p = a + b, mu = ab/p, u = x - P:  x_A = u - (b/p) D, x_B = u + (a/p) D, and
    //   e^{-a x_A^2 - b x_B^2} = e^{-mu D^2} e^{-p u^2}.  So, with M_k(p) = int |u|^k e^{-p u^2} du = Gamma((k+1)/2) p^{-(k+1)/2},
    //     |int x_A^l x_B^m e^{-a x_A^2 - b x_B^2} dx|  <=  e^{-mu D^2} I_lm(|D|),
    //     I_lm(r) = sum_{s<=l, t<=m} C(l,s) C(m,t) (b r/p)^{l-s} (a r/p)^{m-t} M_{s+t}(p).
    //   |d/dx (x_A^l e^{-a x_A^2})| <= (l |x_A|^{l-1} + 2a |x_A|^{l+1}) e^{-a x_A^2}, so one axis of <grad|grad> is bounded by
    //     J_lm = l m I_{l-1,m-1} + 2a m I_{l+1,m-1} + 2b l I_{l-1,m+1} + 4ab I_{l+1,m+1}.
    //   Overlap: e^{-mu d^2} prod_c I_c;  kinetic (Grad2 = <grad|grad>, no 1/2): e^{-mu d^2} sum_c J_c prod_{c' != c} I_c'.
    // Every coefficient is >= 0 and |D_c| <= |d| = r, so the bound is a function of r alone.  It is contracted with |c_p c_q| ns_i ns_j
    // (the contraction coefficients carry the primitive norms; ns the component's) and maximised over the LMultiplet pair's components.  Each
    // primitive term P(r) e^{-mu r^2} has degree <= La + Lb + 2 and so DECREASES past r* = sqrt((La+Lb+2)/(2 mu)): the reach -- past which
    // the bound is below screenEps -- is bisected beyond the largest r*.  Held by UTGaussian_BS LatticeSeries.KernelBound* (bound >= |K|
    // image by image; screened series within a few eps of the eps -> 0 series).
private:
    //! The moments M_k(p) = int |u|^k e^{-p u^2} du = Gamma((k+1)/2) p^{-(k+1)/2} for k = 0..K, by their exact recurrence
    //! M_{k+2} = M_k (k+1)/(2p) from M_0 = sqrt(pi/p), M_1 = 1/p.  No tgamma and no pow: this bound runs inside the reach bisection, once
    //! per (term pair, axis, step), and libm's tgamma + pow there were 13% of a beta-MnO2 +U run's samples (the Lowdin projector's
    //! lattice overlaps; lane S 2026-12-11).  The values agree with the closed form to roundoff.
    static constexpr int kMaxMoment=63;
    static std::array<double,kMaxMoment+1> AbsMoments(int K, double p)
    {
        if (K>kMaxMoment)   // checked once per bound, never per moment
            throw std::out_of_range("NR_Evaluator_Cart_MnD::AbsMoments: moment order "+std::to_string(K)+" past the table's "
                                    +std::to_string(kMaxMoment));
        std::array<double,kMaxMoment+1> M;
        M[0]=std::sqrt(std::numbers::pi/p);
        if (K>=1) M[1]=1.0/p;
        for (int k=2;k<=K;k++) M[k]=M[k-2]*double(k-1)/(2.0*p);
        return M;
    }
    static double Binomial(int n, int k) {double r=1.0; for (int t=1;t<=k;t++) r=r*double(n-k+t)/double(t); return r;}
    static double IntPowD(double x, int n) {double r=1.0; for (int k=0;k<n;k++) r*=x; return r;}
    //! int (|u|+dA)^l (|u|+dB)^m (|u|+dC)^n e^{-p u^2} du: one axis of the bound on |int x_A^l x_B^m x_C^n e^{..}| when
    //! |P-A| <= dA, |P-B| <= dB, |P-C| <= dC along that axis (P the product centre).
    static double AbsAxisIntegral(int l, int m, int n, double dA, double dB, double dC, double p)
    {
        if (l<0 || m<0 || n<0) return 0.0;
        const std::array<double,kMaxMoment+1> M=AbsMoments(l+m+n, p);
        double s=0.0;
        for (int i=0;i<=l;i++)
            for (int j=0;j<=m;j++)
                for (int k=0;k<=n;k++)
                    s+=Binomial(l,i)*Binomial(m,j)*Binomial(n,k)*IntPowD(dA,l-i)*IntPowD(dB,m-j)*IntPowD(dC,n-k)*M[size_t(i+j+k)];
        return s;
    }
    static double AxisBound(int l, int m, double a, double b, double r)   //!< I_lm(r)
    {
        const double p=a+b;
        return AbsAxisIntegral(l,m,0, b/p*r, a/p*r, 0.0, p);
    }
    //! The reach of a bound f(r) that DECREASES past rStar: the r past which f < eps (bisection; rStar if f(rStar) < eps already).
    template <class F> static double ReachOf(F&& f, double rStar, double eps)
    {
        double lo=rStar, hi=rStar;
        if (f(lo)>=eps)
        {
            hi=2.0*lo;
            while (f(hi)>=eps) {lo=hi; hi*=2.0;}
            for (int it=0;it<80 && hi-lo>1e-9*hi;it++) {const double mid=0.5*(lo+hi); (f(mid)>=eps ? lo : hi)=mid;}
        }
        return hi;
    }
    static double AxisGradBound(int l, int m, double a, double b, double r)   //!< J_lm(r)
    {
        return l*m*AxisBound(l-1,m-1,a,b,r) + 2.0*a*m*AxisBound(l+1,m-1,a,b,r)
             + 2.0*b*l*AxisBound(l-1,m+1,a,b,r) + 4.0*a*b*AxisBound(l+1,m+1,a,b,r);
    }
public:
    //! A rigorous upper bound on |ns_i ns_j K_ij| for ANY image whose centre separation is r (the screen above; public for its gate).
    double KernelBound(SeriesKernel K, size_t i, size_t j, double r) const
    {
        const Polarization& pa=pols[i]; const Polarization& pb=pols[j];
        const int la[3]={pa.n,pa.l,pa.m}, lb[3]={pb.n,pb.l,pb.m};
        const rvec_t ea=radials[i]->GetExponents(), eb=radials[j]->GetExponents();
        const rvec_t& ca=radials[i]->GetCoeffs(); const rvec_t& cb=radials[j]->GetCoeffs();
        double s=0.0;
        for (size_t p=0;p<ea.size();p++)
            for (size_t q=0;q<eb.size();q++)
            {
                const double a=ea[p], b=eb[q], g=std::exp(-a*b/(a+b)*r*r);
                double I[3];
                for (int c=0;c<3;c++) I[c]=AxisBound(la[c],lb[c],a,b,r);
                double t;
                if (K==SeriesKernel::Overlap) t=I[0]*I[1]*I[2];
                else
                {
                    t=0.0;
                    for (int c=0;c<3;c++) t+=AxisGradBound(la[c],lb[c],a,b,r)*I[(c+1)%3]*I[(c+2)%3];
                }
                s+=std::abs(ca[p]*cb[q])*g*t;
            }
        return ns[i]*ns[j]*s;
    }
    //! The reach of the LMultiplet pair holding (i, j) for kernel \a K: every image whose centre separation exceeds it has
    //! |ns_i ns_j K| < screenEps for EVERY component pair of the two LMultiplets.  Content-memoized (pure in the radials, the
    //! components and screenEps), so an LMultiplet type pair is solved once per basis.
    double SeriesReach(SeriesKernel K, size_t i, size_t j) const
    {
        const double eps=kScreenEps();
        const auto [bi,ei]=LMultipletRange(i);
        const auto [bj,ej]=LMultipletRange(j);
        std::string key=(K==SeriesKernel::Overlap ? "S|" : "T|")+KeyOf(eps)+RadialKey(bi,ei)+"#"+RadialKey(bj,ej);
        {
            std::lock_guard<std::mutex> lock(itsReachLock.m);
            if (auto it=itsReach.find(key); it!=itsReach.end()) return it->second;
        }
        auto f=[&](double r)
        {
            double m=0.0;
            for (size_t ci=bi;ci<ei;ci++) for (size_t cj=bj;cj<ej;cj++) m=std::max(m,KernelBound(K,ci,cj,r));
            return m;
        };
        int L=0;
        for (size_t ci=bi;ci<ei;ci++) for (size_t cj=bj;cj<ej;cj++) L=std::max(L,pols[ci].GetTotalL()+pols[cj].GetTotalL());
        const double muMin=[&]{ double a=MinExponent(i), b=MinExponent(j); return a*b/(a+b); }();
        const double hi=ReachOf(f, std::sqrt(double(L+2)/(2.0*muMin)), eps);   // r*: past it every primitive term decreases
        std::lock_guard<std::mutex> lock(itsReachLock.m);
        itsReach.emplace(key,hi);
        return hi;
    }
    //! The images of the ordered pair (i, j) the \a K series sums: centre separation within SeriesReach (the enumeration as
    //! ForImageOffsets: sphere centred at Roff = 0, keep test at d_ij, bound rr + |d_ij|).  The energy series and its pullback
    //! (LatticeOneElectronPullback, below) walk this ONE list.
    template <class F>
    void ForSeriesImages(SeriesKernel K, size_t i, size_t j, const UnitCell& A, F&& cb) const
    {
        const double rr=SeriesReach(K,i,j);
        const rvec3_t dij=radials[i]->GetCenter()-radials[j]->GetCenter();
        for (const auto& n : LatticePointsInSphere(A, rr+norm(dij)))
        {
            const rvec3_t Roff=A.ToCartesian(rvec3_t(double(n.x),double(n.y),double(n.z)));
            const rvec3_t d=dij-Roff;
            if (d.x*d.x+d.y*d.y+d.z*d.z <= rr*rr) cb(n, Roff);
        }
    }
    //! \c KernelBound of every component pair of the LMultiplets [bi,ei) x [bj,ej) at one separation, into \a out (row-major), the primitives'
    //! axis bounds shared between the components.  Equal to KernelBound to roundoff.
    void LMultipletKernelBounds(SeriesKernel K, size_t bi, size_t ei, size_t bj, size_t ej, double r, std::vector<double>& out) const
    {
        out.assign((ei-bi)*(ej-bj), 0.0);
        const int la=pols[bi].GetTotalL()+1, lb=pols[bj].GetTotalL()+1;   // an LMultiplet's components share one total degree
        const rvec_t ea=radials[bi]->GetExponents(), eb=radials[bj]->GetExponents();
        const rvec_t& ca=radials[bi]->GetCoeffs(); const rvec_t& cb=radials[bj]->GetCoeffs();
        std::vector<double> I(size_t(la*lb)), J(size_t(la*lb));
        for (size_t p=0;p<ea.size();p++)
            for (size_t q=0;q<eb.size();q++)
            {
                const double a=ea[p], b=eb[q], w=std::abs(ca[p]*cb[q])*std::exp(-a*b/(a+b)*r*r);
                for (int l=0;l<la;l++)
                    for (int m=0;m<lb;m++)
                    {
                        I[size_t(l*lb+m)]=AxisBound(l,m,a,b,r);
                        if (K==SeriesKernel::Kinetic) J[size_t(l*lb+m)]=AxisGradBound(l,m,a,b,r);
                    }
                size_t n=0;
                for (size_t i=bi;i<ei;i++)
                    for (size_t j=bj;j<ej;j++,n++)
                    {
                        const size_t x=size_t(pols[i].n*lb+pols[j].n), y=size_t(pols[i].l*lb+pols[j].l), z=size_t(pols[i].m*lb+pols[j].m);
                        out[n]+=w*ns[i]*ns[j]*(K==SeriesKernel::Overlap ? I[x]*I[y]*I[z] : J[x]*I[y]*I[z]+I[x]*J[y]*I[z]+I[x]*I[y]*J[z]);
                    }
            }
    }
    //! \brief RIGOROUS: the summed kernel bound of the images the \a K series drops at \a eps (derivation at \c DroppedSeries).  The bound falls
    //! monotonically past the reach, so the dropped images are counted in radial bins and each bin is charged at its INNER edge: still an upper
    //! bound, at most \f$e^{0.2}\f$ loose, and one table per LMultiplet type pair serves every pair of sites.
    DroppedSeries DroppedSeriesBound(SeriesKernel K, const UnitCell& A, double eps) const
    {
        struct Table { double reach=0.0, h=0.0; size_t nComp=0; std::vector<double> b; double End() const {return reach+h*double(b.size()/nComp);} };
        struct Pair  { size_t bi, ei, bj, ej; const Table* t; };
        std::map<std::string,Table> tables;   // content-keyed (RadialKey); node-stable, so a Pair may point into it
        std::vector<Pair> pairs;
        double rMax=0.0;
        for (size_t bi=0,ei=0;bi<size();bi=ei)
        {
            ei=LMultipletRange(bi).second;
            const std::string ki=RadialKey(bi,ei);
            for (size_t bj=bi,ej=0;bj<size();bj=ej)   // B is symmetric
            {
                ej=LMultipletRange(bj).second;
                const auto [it,isNew]=tables.try_emplace(ki+"#"+RadialKey(bj,ej));
                Table& t=it->second;
                if (isNew)
                {
                    std::vector<double> c;
                    auto f=[&](double r){ LMultipletKernelBounds(K,bi,ei,bj,ej,r,c); return *std::max_element(c.begin(),c.end()); };
                    const double a=MinExponent(bi), b=MinExponent(bj), mu=a*b/(a+b);
                    // The series' own reach (SeriesReach), a hair shorter: an image on the edge counts as dropped.
                    t.reach=ReachOf(f, std::sqrt(double(pols[bi].GetTotalL()+pols[bj].GetTotalL()+2)/(2.0*mu)), eps)*(1.0-1e-7);
                    t.h=0.1/(mu*t.reach);   // e^{-mu r^2} falls by about e^{-0.2} across a bin at the reach
                    t.nComp=(ei-bi)*(ej-bj);
                    for (double r=t.reach; f(r)>=1e-8*eps; r+=t.h) t.b.insert(t.b.end(), c.begin(), c.end());
                    if (t.b.empty()) t.b.assign(t.nComp,0.0);
                }
                rMax=std::max(rMax,t.End());
                pairs.push_back({bi,ei,bj,ej,&t});
            }
        }
        std::map<std::array<double,3>,std::vector<double>> separations;   // per centre difference (by value), every image's |d| <= rMax, sorted
        const double half = K==SeriesKernel::Kinetic ? 0.5 : 1.0;         // Grad2 carries no 1/2
        std::vector<double> row(size(),0.0), count;
        DroppedSeries out;
        for (const Pair& p : pairs)
        {
            const rvec3_t dij=radials[p.bi]->GetCenter()-radials[p.bj]->GetCenter();
            const auto [it,isNew]=separations.try_emplace({dij.x,dij.y,dij.z});
            std::vector<double>& ds=it->second;
            if (isNew)
            {
                for (const auto& c : LatticePointsInSphere(A, rMax+norm(dij)))
                    if (const double r=norm(dij-A.ToCartesian(rvec3_t(double(c.x),double(c.y),double(c.z)))); r<=rMax) ds.push_back(r);
                std::sort(ds.begin(), ds.end());
            }
            const Table& t=*p.t;
            const size_t nBins=t.b.size()/t.nComp;
            count.assign(nBins,0.0);
            for (auto r=std::lower_bound(ds.begin(),ds.end(),t.reach); r!=ds.end(); ++r)
            {
                const size_t k=size_t((*r-t.reach)/t.h);
                if (k>=nBins) break;
                count[k]+=1.0;
            }
            size_t n=0;
            for (size_t i=p.bi;i<p.ei;i++)
                for (size_t j=p.bj;j<p.ej;j++,n++)
                {
                    double B=0.0;
                    for (size_t k=0;k<nBins;k++) B+=count[k]*t.b[k*t.nComp+n];
                    B*=half;
                    out.element=std::max(out.element,B);
                    row[i]+=B;
                    if (p.bi!=p.bj) row[j]+=B;
                }
        }
        for (double x : row) out.norm=std::max(out.norm,x);
        return out;
    }
private:
    //! The contiguous component run sharing radials[i] (an LMultiplet; PGData::Init flattens block by block).
    std::pair<size_t,size_t> LMultipletRange(size_t i) const
    {
        size_t b=i, e=i+1;
        while (b>0 && radials[b-1]==radials[i]) b--;
        while (e<size() && radials[e]==radials[i]) e++;
        return {b,e};
    }
    //! Content key of an LMultiplet (exact exponents, coefficients, components): never a pointer.
    std::string RadialKey(size_t b, size_t e) const
    {
        std::string k;
        const rvec_t ex=radials[b]->GetExponents(); const rvec_t& co=radials[b]->GetCoeffs();
        for (size_t p=0;p<ex.size();p++) k+=KeyOf(ex[p])+KeyOf(co[p]);
        for (size_t c=b;c<e;c++) k+=std::to_string(pols[c].n)+std::to_string(pols[c].l)+std::to_string(pols[c].m)+";";
        return k;
    }
public:
    // The pair's TIGHTEST product resolution: per-component tightest primitive (contracted radials carry a range).
    double MaxExponent(size_t i) const
    {
        double a=radials[i]->GetExponents()[0];
        for (double e:radials[i]->GetExponents()) a=std::max(a,e);
        return a;
    }
    //! \brief The pair's ROUTING DEGREE: the polynomial degree \c SpectralReach reads for functions \a i and \a j (an l > 0 pair's spectral
    //! tail falls as G^L e^{-G^2/4p}, not e^{-G^2/4p}).  Each side is the largest total Cartesian degree on its function's EXPONENTSET, not
    //! its own l: a set pair walks ONE cube for every member (\c SetPairTaskGroups), so its level is a set-pair property, set by its
    //! highest-degree member (a lower-l member rides that level, conservative).
    int PairDegree(size_t i, size_t j) const {const std::vector<int>& d=RoutingDegrees(); return d[i]+d[j];}
    //! Per function, the largest total Cartesian degree on its ExponentSet (lazy; geometry-fixed; a pure function of the basis).
    const std::vector<int>& RoutingDegrees() const
    {
        const std::vector<LMultiplet>& lm=LMultiplets();             // each lazy takes its OWN lock: before ours
        const std::vector<std::vector<size_t>>& X=ExponentSets();
        std::lock_guard<std::mutex> lock(itsRoutingDegreesLock.m);
        if (!itsRoutingDegrees.empty() || size()==0) return itsRoutingDegrees;
        std::vector<int> d(size(), 0);
        for (const std::vector<size_t>& set : X)
        {
            int top=0;
            for (size_t m : set) top=std::max(top, pols[lm[m].begin].GetTotalL());
            for (size_t m : set) for (size_t f=lm[m].begin; f<lm[m].end; f++) d[f]=top;
        }
        itsRoutingDegrees=std::move(d);
        return itsRoutingDegrees;
    }
    // The radial's MOST DIFFUSE primitive (smallest exponent = longest reach): the conservative exponent for a
    // magnitude screen (screening on it drops only sub-eps terms).  Used by the 3-centre local-PP screen.
    double MinExponent(size_t i) const
    {
        double a=radials[i]->GetExponents()[0];
        for (double e:radials[i]->GetExponents()) a=std::min(a,e);
        return a;
    }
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
                     double fieldSharpness=0.0, double relFieldSharp=-1.0) const
    {
        // ecut_L[0] is the RESOLUTION REFERENCE (the charge-calibrated density grid); appending a finer completion rung (doc/GPWPlan
        // 0b') must not stiffen any pair's requirement.  Selection is order-free: the COARSEST level satisfying req, else the FINEST
        // present (the completion rung when the ladder is complete; the reference grid when it is not).
        // GRID-MATCHING OVERRIDE (doc/GPWPlan §0e; verification instrument): relCutoff > 0 forces CP2K's absolute kappa rule for EVERY
        // assignment (density side included); a positive absRelCutoff is the local-PP sweep's own kappa.
        return LevelForExponent(MaxExponent(i)+MaxExponent(j), PairDegree(i,j), ecut_L, absRelCutoff, fieldSharpness, relFieldSharp);
    }
    //! \brief The body of \c PairLevel for a product exponent \a p: what an LMultiplet pair gets at p = its most compact primitives' sum, and
    //! what the collocation census (\c collocate_census) asks for one PRIMITIVE pair (CP2K's per-primitive-pair grid level).
    size_t LevelForExponent(double p, int deg, const std::vector<double>& ecut_L, double absRelCutoff,
                            double fieldSharpness=0.0, double relFieldSharp=-1.0) const
    {
        const double kappa = itsPGTol.relCutoff>0.0 ? itsPGTol.relCutoff : absRelCutoff;
        // THE PAIR'S OWN BOUND (GPWTolerances SpectralReach, its derivation there): the cutoff that keeps this pair's spectral tail
        // below pairRoutingEps, absolute in p.  It replaced the relative s ecut_0 p/(2 alpha_max) on 2026-11-24, which went lean
        // whenever the reference was coarse against alpha_max (NaF's seed stage, TiO2's mid pairs: e^{-1/4} .. e^{-8} tails).
        //
        // THE FIELD FLOOR (doc/GPWPlan1.md 4b), a separate piece: the gathered integrand is chi_i V chi_j, so the grid must also resolve
        // the FIELD.  V_H is smooth, but V_xc ~ rho^{1/3} carries the core sharpness ~ (2/3) alpha_max (\c GPWTolerances::fieldSharp).  When
        // V_xc rides the raster (RasterFields::HartreeXC, relFieldSharp < 0) the floor seats every pair at the resolution that field
        // needs, s ecut_0 beta/(2 alpha_max) -- i.e. on the reference or finer.  relFieldSharp >= 0 is the caller's explicit beta;
        // 0 (RasterFields::HartreeOnly, the Becke-XC partner: the raster serves only the smoothing Poisson solve) is no floor at all.
        // MAX not ADD: a diffuse pair times a sharp field is as sharp as the FIELD alone.
        const double floor = RoutingFieldFloor(ecut_L[0], RoutingFieldBeta(relFieldSharp, itsPGTol.fieldSharp, MaxExponent()), MaxExponent(),
                                               kRelSafety());
        const double req = kappa>0.0
            ? kappa*std::max(p, fieldSharpness)
            : std::max(itsRouteReach(p, deg), floor);   // = SpectralReach(p, deg, PairRoutingEps(itsPGTol))
        size_t L=0;
        for (size_t l=1; l<ecut_L.size(); l++) if (ecut_L[l]>ecut_L[L]) L=l;          // fallback: finest present
        bool sat=false;
        for (size_t l=0; l<ecut_L.size(); l++)
            if (ecut_L[l]>=req && (!sat || ecut_L[l]<ecut_L[L])) { L=l; sat=true; }   // coarsest satisfying
        return L;
    }
    //! \brief WHERE ONE PRIMITIVE PAIR LIVES (lane S 2026-12-07; user ruling the same day: "I would think there should be no code path
    //! leads to diffuse pairs being cached in the finest grid").  A CONTRACTED LMultiplet pair is a sum of primitive pairs, each with its own
    //! product exponent \f$p=\alpha_i+\alpha_j\f$, and the separable kernel already gives each its own box; the LEVEL of that box is the
    //! primitive pair's own (\c LevelForExponent at its p), never the LMultiplet pair's.  The LMultiplet pair's level (\c PairLevel, at its most
    //! compact primitives) is the FINEST its primitives need, so a primitive pair is never routed finer than its LMultiplet pair, and an
    //! uncontracted LMultiplet pair (one primitive pair) routes exactly as before.  Measured on LiCoO2 DZVP-MOLOPT-SR (OpenWork §4, the
    //! collocation row): every MOLOPT LMultiplet carries its atom's sharpest exponent, so every one of the 253 LMultiplet pairs routed to the 60^3
    //! rung and its diffuse primitive pairs walked 1.29e12 box points per collocation against 7.1e10 at their own levels.
    //! The collocation, the gather, its jets and the transition twins all route through here, so they stay exact adjoints; a static-field
    //! gather (\a staticField, the local PP's harmonic rule) routes every primitive pair by ITS rule the same way.
    struct LevelRoute
    {
        const std::vector<double>* ecut=nullptr;
        double absRelCutoff=0.0, fieldSharpness=0.0, relFieldSharp=-1.0;
        const StaticFieldRoute* staticField=nullptr;   //!< a static external field's harmonic rule, else the density rule
    };
    //! The level a Gaussian pair of product exponent \a p takes under \a r: the static field's rule when it has one, else the density rule.
    size_t RouteLevel(const LevelRoute& r, double p, int deg) const
    {
        return r.staticField ? StaticLevelForExponent(p, deg, *r.ecut, *r.staticField)
                             : LevelForExponent(p, deg, *r.ecut, r.absRelCutoff, r.fieldSharpness, r.relFieldSharp);
    }
    size_t PrimitivePairLevel(const LevelRoute& r, size_t contractionPairLevel, double ai, double aj, int deg) const
    {
        const size_t L=RouteLevel(r, ai+aj, deg);
        assert((*r.ecut)[L]<=(*r.ecut)[contractionPairLevel] && "a primitive pair must never need a finer level than its contraction pair");
        return L;
    }
    //! The level of contraction pair (\a i, \a j) under \a r: its most compact primitives' p, the FINEST any of its primitive pairs needs.
    size_t ContractionPairLevel(const LevelRoute& r, size_t i, size_t j) const
    { return RouteLevel(r, MaxExponent(i)+MaxExponent(j), PairDegree(i,j)); }
    //! STATIC-EXTERNAL-FIELD pair->level assignment (LatticeSum1E face; the physics doc there).  The
    //! requirement is the HARMONIC rule 2 lnEps p beta/(p+beta) -- the exact ball that bounds the
    //! truncation SUMMAND e^{-G^2(1/4p+1/4beta)} of a pair p against a static field beta by eps -- floored
    //! by the pair's OWN quadrature requirement (the density route's absolute bound \c SpectralReach at the run's
    //! pairRoutingEps, since 2026-12-11 -- it was the relative s ecut_0 p/(2 alpha_max); no field floor: the field term
    //! already covers sharp fields, and a static field needs no density-side low-G floor).  Selection = coarsest
    //! satisfying, else finest present (same convention as PairLevel).
    //! (\c StaticFieldRoute carries the physics doc.)  For a pair of product exponent \a p.
    size_t StaticLevelForExponent(double p, int deg, const std::vector<double>& ecut_L, const StaticFieldRoute& f) const
    {
        assert(f.beta>0.0 && f.lnEps>0.0);
        size_t Lf=0;                                                       // finest present (the fallback)
        for (size_t l=1; l<ecut_L.size(); l++) if (ecut_L[l]>ecut_L[Lf]) Lf=l;
        // The static-field truncation is the pair against the field's Gaussian: its summand is the pair's degree-deg polynomial times
        // e^{-G^2(1/4p+1/4beta)}, i.e. the SPECTRAL REACH of the harmonic exponent p beta/(p+beta) at e^{-lnEps} (deg 0: 2 lnEps p beta/(p+beta)).
        const double req=std::max(itsRouteReach(p, deg),                                             // the pair's own quadrature (SpectralReach)
                                  SpectralReach(p*f.beta/(p+f.beta), deg, std::exp(-f.lnEps)));    // static-field truncation
        size_t L=Lf;
        bool sat=false;
        for (size_t l=0; l<ecut_L.size(); l++)
            if (ecut_L[l]>=req && (!sat || ecut_L[l]<ecut_L[L])) { L=l; sat=true; }
        return L;
    }
    //! The density route's assignment (LatticeSum1E face): \c PairLevel at the relative rule, both triangles.
    std::vector<size_t> DensityPairLevels(const std::vector<double>& ecut_L, double relFieldSharp) const
    {
        const size_t n=size();
        std::vector<size_t> lv(n*n, 0);
        for (auto i:indices()) for (auto j:indices(i)) lv[i*n+j]=lv[j*n+i]=PairLevel(i,j,ecut_L,0.0,0.0,relFieldSharp);
        return lv;
    }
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
    //! \b LMultiplet-BLOCKED (2026-08-19, doc/GPWPlan1.md "Round 4").  This is the LMultiplet-pair kernel; the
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
    static void PowerTable(double x, int L, double* pw)
    {
        pw[0]=1.0;
        if (L<1) return;
        if (x==0.0) { for (int k=1;k<=L;k++) pw[k]=0.0; return; }   // uintpow's x==0 early-out (+0.0, never -0.0)
        pw[1]=x;
        if (L>=2) pw[2]=x*x;
        if (L>=3) pw[3]=x*x*x;
        if (L>=4) pw[4]=(x*x)*(x*x);
        for (int k=5;k<=L;k++) pw[k]=uintpow(x,(unsigned)k);        // the binary-powering tail, unchanged
    }

    //! \brief The BOX GEOMETRY of one (LMultiplet pair, cross-cell offset): everything the walk derives before
    //! it touches a grid point.  Extracted 2026-08-27 so the walk and the separable-contraction kernel
    //! (doc/CollocationRewritePlan.md step 5) CANNOT DRIFT APART -- they are the same geometry by
    //! construction, not by two copies of the same twenty lines.  Pure move: every expression and its
    //! evaluation order is unchanged, so \c ForLMultipletPairBox stays bit-identical.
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
                        const UnitCell& A, const ivec3_t& N, double epsEff) const
    {
        const rvec_t ei=radials[i0]->GetExponents();
        const rvec_t ej=radials[j0]->GetExponents();
        double aMinI=ei[0]; for (double e:ei) aMinI=std::min(aMinI,e);
        double aMinJ=ej[0]; for (double e:ej) aMinJ=std::min(aMinJ,e);
        return MakeBoxGeomFor(aMinI, radials[i0]->GetCenter(), aMinJ, radials[j0]->GetCenter()+Roff, A, N, epsEff);
    }
    //! The box of ONE Gaussian pair (exponents \a aMinI at \a Ri, \a aMinJ at \a Rj): what \c MakeBoxGeom
    //! builds from an LMultiplet pair's most diffuse primitives, and what the transition collocation builds per
    //! PRIMITIVE pair (a contracted LMultiplet pair is a sum of them, each with its own product centre -- the cube
    //! kernel's origin, so one shared box cannot serve them all).  Pure move of \c MakeBoxGeom's body.
    BoxGeom MakeBoxGeomFor(double aMinI, const rvec3_t& Ri, double aMinJ, const rvec3_t& Rj,
                           const UnitCell& A, const ivec3_t& N, double epsEff) const
    {
        BoxGeom g;
        g.pMin=aMinI+aMinJ;
        g.P=(aMinI*Ri+aMinJ*Rj)/g.pMin;
        const double lnE=-std::log(epsEff);
        const rvec3_t dij=Ri-Rj;
        g.pfExp=(aMinI*aMinJ/g.pMin)*(dij.x*dij.x+dij.y*dij.y+dij.z*dij.z);
        if (g.pfExp>=lnE) return g;                          // live stays false
        g.reach=std::sqrt((lnE-g.pfExp)/g.pMin)+1.0;
        const rvec3_t fP=A.ToFractional(g.P);
        const rvec3_t fex=A.ToFractional(rvec3_t(1,0,0)), fey=A.ToFractional(rvec3_t(0,1,0)), fez=A.ToFractional(rvec3_t(0,0,1));
        const double rbx=std::sqrt(fex.x*fex.x+fey.x*fey.x+fez.x*fez.x);
        const double rby=std::sqrt(fex.y*fex.y+fey.y*fey.y+fez.y*fez.y);
        const double rbz=std::sqrt(fex.z*fex.z+fey.z*fey.z+fez.z*fez.z);
        g.hw[0]=int(std::ceil(g.reach*rbx*N.x))+1;
        g.hw[1]=int(std::ceil(g.reach*rby*N.y))+1;
        g.hw[2]=int(std::ceil(g.reach*rbz*N.z))+1;
        g.c0[0]=std::lround(fP.x*N.x); g.c0[1]=std::lround(fP.y*N.y); g.c0[2]=std::lround(fP.z*N.z);
        g.fc[0]=fP.x*N.x;              g.fc[1]=fP.y*N.y;              g.fc[2]=fP.z*N.z;
        g.lnCut = std::min(lnE+12.0, g.pMin*g.reach*g.reach+g.pfExp);   // the spherical log-cut (its rectangular-hull A/B, never set, went 2026-11-23)
        g.sx=A.ToCartesian(rvec3_t(1.0/N.x,0,0));
        g.sy=A.ToCartesian(rvec3_t(0,1.0/N.y,0));
        g.sz=A.ToCartesian(rvec3_t(0,0,1.0/N.z));
        g.r00=A.ToCartesian(rvec3_t(double(g.c0[0]-g.hw[0])/N.x, double(g.c0[1]-g.hw[1])/N.y,
                                    double(g.c0[2]-g.hw[2])/N.z));
        g.Rq=((g.lnCut-g.pfExp)/g.pMin)*(1.0+1e-12)+1e-12;
        g.Csz=g.sz.x*g.sz.x+g.sz.y*g.sz.y+g.sz.z*g.sz.z;
        g.live=true;
        return g;
    }

    // =========================== CP2K's COLLOCATION TASK LIST (GPWTolerances::CP2KTaskList) ===========================
    // Ports of CP2K's radius rules (cp2k src/aobasis/ao_util.F, qs_interactions.F, task_list_methods.F), used ONLY when the run asked for
    // CP2K's task list (policy.prefactorTaskList off; cp2kCompat).  Kept literal -- the single-precision exp, the doubling bracket, the
    // (0.38, 0.62) interval contraction -- so the cubes kept and their radii are CP2K's, which is the point of the comparison.

    //! CP2K \c exp_radius: the largest r with \f$|g|\,r^l e^{-\alpha r^2}\ge t\f$ (bracketed by doubling from max(sqrt(l/2alpha), rlow), then
    //! contracted to \a epsabs).  0 when even the maximum is below \a t (or g = 0); never below \a rlow.
    static double CP2K_ExpRadius(int l, double alpha, double t, double g, double epsabs=1e-12, double rlow=0.0)
    {
        const double a=std::fabs(alpha), d=std::fabs(g);
        t=std::fabs(t);
        double radius=rlow;
        if (d==0.0) return radius;
        auto val=[&](double r){ return d*double(std::exp(float(-a*r*r)))*std::pow(r,double(l)); };
        double r=std::max(std::sqrt(0.5*double(l)/a), radius);
        double g1=d;
        if (l!=0) g1=val(r);
        if (g1<t) return radius;                                   // early exit
        radius=r*2.0+1.0;
        int i=0;
        for (; i<5000; i++)
        {
            if (val(radius)<t) break;
            r=radius; radius=r*2.0+1.0;
        }
        double dr=0.0;
        for (; i<5000; i++)
        {
            const double rd=radius-r;
            if (rd<epsabs || rd==dr) return radius;
            const double s[2]={r+rd*0.38, r+rd*0.62};
            for (int j=0;j<2;j++)
            {
                if (val(s[j])<t) { radius=s[j]; break; }
                r=s[j];
            }
            dr=rd;
        }
        throw std::runtime_error("CP2K_ExpRadius: the maximum number of iterations was reached");
    }
    //! CP2K \c exp_radius_very_extended without a density block (\c compute_pgf_properties: cutoff 1): the radius of a primitive PAIR's
    //! product about \a P (centres \a A, \a B, product exponent \a p, prefactor \f$e^{-ab|AB|^2/p}\f$) at \a eps, its polynomial the
    //! worst binomial expansion over the l bounds (\a laMax, \a lbMax).
    static double CP2K_ExpRadiusVeryExtended(int laMax, int lbMax, const rvec3_t& A, const rvec3_t& B, const rvec3_t& P,
                                             double p, double eps, double prefactor)
    {
        const double radA=norm(A-P), radB=norm(B-P);
        double polycoef[2*kMaxPoly+2]={0.0};
        for (int lxa=0; lxa<=laMax; lxa++)
            for (int lxb=0; lxb<=lbMax; lxb++)
            {
                double coef[2*kMaxPoly+2]={0.0};
                double bini=1.0, s1=1.0;
                for (int i=0; i<=lxa; i++)
                {
                    double binj=1.0, s2=1.0;
                    for (int j=0; j<=lxb; j++)
                    {
                        coef[lxa+lxb-i-j]+=bini*binj*s1*s2;
                        binj=(binj*(lxb-j))/(j+1);
                        s2*=radB;
                    }
                    bini=(bini*(lxa-i))/(i+1);
                    s1*=radA;
                }
                for (int i=0; i<=lxa+lxb; i++) polycoef[i]=std::max(polycoef[i], coef[i]);
            }
        double radius=0.0;
        for (int i=0; i<=laMax+lbMax; i++)
            radius=std::max(radius, CP2K_ExpRadius(i, p, eps, polycoef[i]*prefactor, 1e-2, radius));
        return radius;
    }
    //! A primitive pair's box of radius \a radius about its product centre (CP2K's sphere; the walk keeps the points within it).  live = radius > 0.
    BoxGeom MakeBoxGeomRadius(double ai, const rvec3_t& Ri, double aj, const rvec3_t& Rj, const UnitCell& A, const ivec3_t& N, double radius) const
    {
        BoxGeom g;
        if (!(radius>0.0)) return g;
        g.pMin=ai+aj;
        g.P=(ai*Ri+aj*Rj)/g.pMin;
        const rvec3_t dij=Ri-Rj;
        g.pfExp=(ai*aj/g.pMin)*(dij.x*dij.x+dij.y*dij.y+dij.z*dij.z);
        g.reach=radius;
        const rvec3_t fP=A.ToFractional(g.P);
        const rvec3_t fex=A.ToFractional(rvec3_t(1,0,0)), fey=A.ToFractional(rvec3_t(0,1,0)), fez=A.ToFractional(rvec3_t(0,0,1));
        const double rbx=std::sqrt(fex.x*fex.x+fey.x*fey.x+fez.x*fez.x);
        const double rby=std::sqrt(fex.y*fex.y+fey.y*fey.y+fez.y*fez.y);
        const double rbz=std::sqrt(fex.z*fex.z+fey.z*fey.z+fez.z*fez.z);
        g.hw[0]=int(std::ceil(g.reach*rbx*N.x))+1;
        g.hw[1]=int(std::ceil(g.reach*rby*N.y))+1;
        g.hw[2]=int(std::ceil(g.reach*rbz*N.z))+1;
        g.c0[0]=std::lround(fP.x*N.x); g.c0[1]=std::lround(fP.y*N.y); g.c0[2]=std::lround(fP.z*N.z);
        g.fc[0]=fP.x*N.x;              g.fc[1]=fP.y*N.y;              g.fc[2]=fP.z*N.z;
        g.lnCut=g.pMin*g.reach*g.reach+g.pfExp;                    // the chord bound below is then exactly |r-P| <= radius
        g.sx=A.ToCartesian(rvec3_t(1.0/N.x,0,0));
        g.sy=A.ToCartesian(rvec3_t(0,1.0/N.y,0));
        g.sz=A.ToCartesian(rvec3_t(0,0,1.0/N.z));
        g.r00=A.ToCartesian(rvec3_t(double(g.c0[0]-g.hw[0])/N.x, double(g.c0[1]-g.hw[1])/N.y, double(g.c0[2]-g.hw[2])/N.z));
        g.Rq=((g.lnCut-g.pfExp)/g.pMin)*(1.0+1e-12)+1e-12;
        g.Csz=g.sz.x*g.sz.x+g.sz.y*g.sz.y+g.sz.z*g.sz.z;
        g.live=true;
        return g;
    }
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
    const CP2KRadii& CP2KTaskListRadii() const
    {
        const std::vector<std::vector<size_t>>& X=ExponentSets();   // each takes its own lock: before ours
        const std::vector<LMultiplet>& sh=LMultiplets();
        std::lock_guard<std::mutex> lock(itsCP2KRadiiLock.m);
        CP2KRadii& R=itsCP2KRadii;
        if (!R.rpgf.empty() || X.empty()) return R;
        const double eps=itsPGTol.cp2kTaskList.epsPgfOrb;
        const double c2p=std::pow(2.0/π,0.75);
        R.setOfLMultiplet.assign(sh.size(),0);
        for (size_t s=0;s<X.size();s++)
        {
            const rvec_t zeta=radials[sh[X[s].front()].begin]->GetExponents();
            rvec_t r(zeta.size()); for (size_t k=0;k<r.size();k++) r[k]=0.0;
            int lmin=100, lmax=0;
            for (size_t m : X[s])
            {
                R.setOfLMultiplet[m]=s;
                const GaussianRF& rf=*radials[sh[m].begin];
                const rvec_t& c=rf.GetCoeffs();
                const int L=rf.GetL();
                const double dfL=DoubleFactorial(2*L-1);
                std::set<int> ls;
                for (size_t f=sh[m].begin; f<sh[m].end; f++) ls.insert(pols[f].GetTotalL());
                for (int l : ls)
                {
                    lmin=std::min(lmin,l); lmax=std::max(lmax,l);
                    for (size_t k=0;k<zeta.size();k++)
                    {
                        const double Ncp2k=c2p*std::pow(2.0,l)*std::pow(zeta[k],0.25*(2*l+3));
                        const double Nours=c2p*std::pow(2.0,L)*std::pow(zeta[k],0.25*(2*L+3))/std::sqrt(dfL);
                        // the file's coefficient: our folded one over our primitive norm; a one-primitive radial is built unnormalised (coefficient 1)
                        const double cFile = zeta.size()==1 ? c[k] : c[k]/Nours;
                        r[k]=std::max(r[k], CP2K_ExpRadius(l, zeta[k], eps, cFile*Ncp2k, 1e-12, r[k]));
                    }
                }
            }
            double sr=0.0; for (size_t k=0;k<r.size();k++) sr=std::max(sr,r[k]);
            R.rpgf.push_back(r); R.setRadius.push_back(sr); R.lMin.push_back(lmin); R.lMax.push_back(lmax);
        }
        R.kindRadius.assign(X.size(),0.0);
        for (size_t s=0;s<X.size();s++)
            for (size_t t=0;t<X.size();t++)
            {
                const rvec3_t a=radials[sh[X[s].front()].begin]->GetCenter(), b=radials[sh[X[t].front()].begin]->GetCenter();
                if (a.x==b.x && a.y==b.y && a.z==b.z) R.kindRadius[s]=std::max(R.kindRadius[s], R.setRadius[t]);
            }
        return R;
    }
    bool CP2KTaskListOn() const {return itsPGTol.cp2kTaskList.on;}
    //! What the set-pair loops carry of CP2K's task list: its radii and EPS_RHO.
    struct CP2KList { const CP2KRadii& R; double epsRho; };
    //! CP2K's cube of the primitive pair (ai at Ri of set sA, aj at Rj of set sB): radius \c CP2K_ExpRadiusVeryExtended at EPS_RHO over the
    //! two SETS' l bounds (\c compute_pgf_properties, la_max(iset) and lb_max(jset)), the prefactor \f$e^{-a_ia_j|R_i-R_j|^2/p}\f$.
    BoxGeom CP2KPairBox(const CP2KList& c, size_t sA, size_t sB, double ai, const rvec3_t& Ri, double aj, const rvec3_t& Rj,
                        const UnitCell& A, const ivec3_t& N) const
    {
        const double p=ai+aj;
        const rvec3_t P=(ai*Ri+aj*Rj)/p, dij=Ri-Rj;
        const double pf=std::exp(-ai*aj/p*(dij.x*dij.x+dij.y*dij.y+dij.z*dij.z));
        const double radius=CP2K_ExpRadiusVeryExtended(c.R.lMax[sA], c.R.lMax[sB], Ri, Rj, P, p, c.epsRho, pf);
        return MakeBoxGeomRadius(ai, Ri, aj, Rj, A, N, radius);
    }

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
    static void Binom1D(int na, int nb, double pa, double pb, double* alpha)
    {
        for (int t=0;t<=na+nb;t++) alpha[t]=0.0;
        for (int k=0;k<=na;k++)
        {
            const double ca=Choose(na,k)*IntPow(pa,na-k);
            for (int l=0;l<=nb;l++) alpha[k+l]+=ca*Choose(nb,l)*IntPow(pb,nb-l);
        }
    }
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
                          const double* w) const
    {
        if (radials[i0]->GetExponents().size()!=1 || radials[j0]->GetExponents().size()!=1) return PairPoly{};   // contracted: not this kernel
        return MakePrimPairPoly(i0,nI,j0,nJ,Roff,w,0,0);
    }
    //! \c MakePairPoly for ONE PRIMITIVE pair (\a ip of LMultiplet \a i0's radial, \a jp of \a j0's) -- the
    //! contraction coefficients \f$g_{ip}g_{jp}\f$ ride in \c Eij.  The transition collocation sums a
    //! contracted LMultiplet pair over these; \c MakePairPoly is the (0,0) case of an uncontracted pair.
    PairPoly MakePrimPairPoly(size_t i0, size_t nI, size_t j0, size_t nJ, const rvec3_t& Roff,
                              const double* w, size_t ip, size_t jp) const
    {
        PairPoly q;
        const rvec_t ei=radials[i0]->GetExponents(), gi=radials[i0]->GetCoeffs();
        const rvec_t ej=radials[j0]->GetExponents(), gj=radials[j0]->GetCoeffs();
        int lp=0;
        for (size_t a=0;a<nI;a++) lp=std::max(lp, pols[i0+a].GetTotalL());
        int lpj=0;
        for (size_t b=0;b<nJ;b++) lpj=std::max(lpj, pols[j0+b].GetTotalL());
        q.lp=lp+lpj;
        if (q.lp>=kMaxPoly) return q;                         // beyond the tensor extent: fall back
        for (int a=0;a<=q.lp;a++)
            for (int b=0;a+b<=q.lp;b++)
                for (int cc=0;a+b+cc<=q.lp;cc++) q.c[a][b][cc]=0.0;
        // THE GAUSSIAN PRODUCT THEOREM comes from the SHARED GaussProduct, not from a second copy of the
        // same algebra here (user, 2026-08-27).  The contraction coefficients are folded in on top: Omega
        // is a PRIMITIVE-pair object and its Eij carries no g_i g_j.
        const GaussProduct gp(ei[ip], radials[i0]->GetCenter(), ej[jp], radials[j0]->GetCenter()+Roff);
        q.p=gp.p;
        q.P=gp.P;
        q.Eij=gi[ip]*gj[jp]*gp.Eij;
        q.PA=gp.PA; q.PB=gp.PB;
        q.live=true;
        if (w) AddMemberPoly(q,i0,nI,j0,nJ,w,1.0);            // else the Gaussian part only (the gather)
        return q;
    }
    //! \brief The GAUSSIAN part of one primitive pair (\a ai at \a Ri, \a aj at \a Rj): p, P, the shifts and the BARE \f$E_{ij}\f$ (no
    //! contraction coefficient), its polynomial zeroed to degree \a lp.  What a SET-PAIR cube (\c ContractSetPair, \c GatherSetPair) shares
    //! between its members: they sit on the same two centres with the same exponents, so only their coefficients and weights differ.
    static PairPoly PrimPairGaussian(double ai, const rvec3_t& Ri, double aj, const rvec3_t& Rj, int lp)
    {
        PairPoly q;
        q.lp=lp;
        for (int a=0;a<=lp;a++)
            for (int b=0;a+b<=lp;b++)
                for (int cc=0;a+b+cc<=lp;cc++) q.c[a][b][cc]=0.0;
        const GaussProduct gp(ai, Ri, aj, Rj);
        q.p=gp.p; q.P=gp.P; q.Eij=gp.Eij; q.PA=gp.PA; q.PB=gp.PB;
        q.live=true;
        return q;
    }
    //! \brief Add LMultiplet pair (\a i0 x \a j0)'s component weights \a w (row-major nI x nJ), times \a g, into the polynomial of \a q (whose
    //! shifts PA, PB it reads): \f$c_s\mathrel{+}=g\sum_{ab}w_{ab}n_an_b\,\alpha^x\alpha^y\alpha^z\f$.  \a q.lp must cover the pair's degree.
    //! \c MakePrimPairPoly is this at g = 1 on a fresh polynomial; a set-pair cube calls it once per member with g = its \f$g_{ip}g_{jp}\f$.
    void AddMemberPoly(PairPoly& q, size_t i0, size_t nI, size_t j0, size_t nJ, const double* w, double g) const
    {
        const rvec3_t PA=q.PA, PB=q.PB;
        double ax[kMaxPoly], ay[kMaxPoly], az[kMaxPoly];
        for (size_t a=0;a<nI;a++)
            for (size_t b=0;b<nJ;b++)
            {
                const double wt=w[a*nJ+b]*ns[i0+a]*ns[j0+b]*g;
                if (wt==0.0) continue;
                const Polarization& pi=pols[i0+a];
                const Polarization& pj=pols[j0+b];
                Binom1D(pi.n,pj.n,PA.x,PB.x,ax);
                Binom1D(pi.l,pj.l,PA.y,PB.y,ay);
                Binom1D(pi.m,pj.m,PA.z,PB.z,az);
                for (int sx=0;sx<=pi.n+pj.n;sx++)
                    for (int sy=0;sy<=pi.l+pj.l;sy++)
                    {
                        const double axy=wt*ax[sx]*ay[sy];
                        if (axy==0.0) continue;
                        for (int sz=0;sz<=pi.m+pj.m;sz++) q.c[sx][sy][sz]+=axy*az[sz];
                    }
            }
    }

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
    static GridPoly ToGridPoly(const PairPoly& q, const BoxGeom& g)
    {
        const double Lx[3]={g.sx.x,g.sy.x,g.sz.x};
        const double Ly[3]={g.sx.y,g.sy.y,g.sz.y};
        const double Lz[3]={g.sx.z,g.sy.z,g.sz.z};
        GridPoly out; out.Zero(q.lp);
        GridPoly t;
        for (int sx=0;sx<=q.lp;sx++)
            for (int sy=0;sy+sx<=q.lp;sy++)
                for (int sz=0;sz+sy+sx<=q.lp;sz++)
                {
                    const double cf=q.c[sx][sy][sz];
                    if (cf==0.0) continue;
                    t.Zero(sx+sy+sz); t.q[0][0][0]=cf;
                    int deg=0;
                    for (int r=0;r<sx;r++) { t.MulLinear(Lx,deg); deg++; }
                    for (int r=0;r<sy;r++) { t.MulLinear(Ly,deg); deg++; }
                    for (int r=0;r<sz;r++) { t.MulLinear(Lz,deg); deg++; }
                    for (int a=0;a<=deg;a++)
                        for (int b=0;a+b<=deg;b++)
                            for (int c=0;a+b+c<=deg;c++) out.q[a][b][c]+=t.q[a][b][c];
                }
        return out;
    }

    //! \brief Scatter the collapsed LMultiplet pair onto \a dst over its cube.  The NON-ORTHO kernel: three 2-D
    //! exponential tables (Mathieu) and a grid-index polynomial, innermost loop \c lp+1 FMAs.
    //! \brief One row of a 2-D Mathieu table by RECURRENCE: \c out[t] = \f$e^{base+t\,step}\f$.
    //!
    //! CP2K builds these tables this way and we did not (doc/CollocationRewritePlan.md §3c-bis): measured at
    //! the unit level, the three \f$O(n^2)\f$ exponential planes are **84% of the contraction kernel** —
    //! \f$3n^2\f$ scalar `std::exp` calls at ~16 ns each — against 16% for the \f$O(n^3)\f$ point loop.
    //! The exponent is LINEAR in the inner index of each table (only the cross term \f$2e_ae_bh_{ab}\f$
    //! moves), so a row is one seed and \f$n\f$ multiplies: **2 exps per row instead of \f$n\f$.**
    //!
    //! ⚠ SEEDED AT THE LARGEST ENTRY AND WALKED DOWNWARD, ALWAYS.  This is the underflow rule from the
    //! 2026-08-26 analysis, and it is the whole reason the direction is branched on rather than fixed: a
    //! recurrence seeded in the TAIL can start at (or below) the underflow floor and stay identically zero
    //! through entries where the value is significant.  Seeded at the peak, each step only shrinks — an
    //! entry that underflows to 0 is one that `std::exp` would have returned 0 for anyway.
    //! ⚠ And the decrement is \c exp(-step), never \c 1/exp(step): for a steep row \c exp(step) overflows
    //! to infinity and its reciprocal is 0, which would zero the entire row after its seed.
    static void ExpRow(double base, double step, int n, double* out)
    {
        if (step<=0.0)                                   // decreasing in t: t=0 is the largest
        {
            double v=std::exp(base); const double m=std::exp(step);
            for (int t=0;t<n;t++) { out[t]=v; v*=m; }
        }
        else                                             // increasing in t: t=n-1 is the largest
        {
            double v=std::exp(base+double(n-1)*step); const double m=std::exp(-step);
            for (int t=n-1;t>=0;t--) { out[t]=v; v*=m; }
        }
    }
    //! Build the Mathieu tables by \c ExpRow instead of \f$3n^2\f$ \c std::exp calls.  **DEFAULT ON**
    //! (\c CollocationRoute::expRecurrence false opts out, a unit test's route -- the env var is retired, D-ENV 6c); NOT a CP2K deviation — it is what CP2K does.
    //!
    //! ⚠ IT IS NOT BIT-IDENTICAL — a product of \f$n\f$ rounded factors is not the rounded product — so it
    //! was built default-OFF and defaulted ON only on measurement.  What the measurement said:
    //!   - against a NAIVE EXACT reference the contraction goes 1e-15 → **7e-15 relative, FLAT in box size**
    //!     (it is \f$n\varepsilon\f$, and \f$n\f$ is bounded by the box) — still **4× better than the
    //!     WALK's 3e-14**, so the contraction remains the most accurate of the three routes;
    //!   - `ctest -j8` is **793/793 on BOTH settings**;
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
                         rvec_t& T12, rvec_t& T23, rvec_t& T31, rvec_t& E1) const
    {
        T12.resize(size_t(n[0])*n[1]); T23.resize(size_t(n[1])*n[2]); T31.resize(size_t(n[2])*n[0]);
        E1.resize(size_t(lp+1)*n[0]);
        auto eOf=[&](int a, int t){ return double(g.c0[a]-g.hw[a]+t)-g.fc[a]; };
        if (UseExpRecurrence())
        {
            // The inner index steps e_b by exactly 1, so the exponent steps by the constant -2 p e_a h_ab.
            for (int i=0;i<n[0];i++)
            { const double e1=eOf(0,i);
              ExpRow(-p*(e1*e1*h[0][0]+2*e1*eOf(1,0)*h[0][1]), -2.0*p*e1*h[0][1], n[1], &T12[size_t(i)*n[1]]); }
            for (int j=0;j<n[1];j++)
            { const double e2=eOf(1,j);
              ExpRow(-p*(e2*e2*h[1][1]+2*e2*eOf(2,0)*h[1][2]), -2.0*p*e2*h[1][2], n[2], &T23[size_t(j)*n[2]]); }
            for (int k=0;k<n[2];k++)
            { const double e3=eOf(2,k);
              ExpRow(-p*(e3*e3*h[2][2]+2*e3*eOf(0,0)*h[2][0]), -2.0*p*e3*h[2][0], n[0], &T31[size_t(k)*n[0]]); }
        }
        else
        {
            for (int i=0;i<n[0];i++) for (int j=0;j<n[1];j++)
            { const double e1=eOf(0,i), e2=eOf(1,j); T12[size_t(i)*n[1]+j]=std::exp(-p*(e1*e1*h[0][0]+2*e1*e2*h[0][1])); }
            for (int j=0;j<n[1];j++) for (int k=0;k<n[2];k++)
            { const double e2=eOf(1,j), e3=eOf(2,k); T23[size_t(j)*n[2]+k]=std::exp(-p*(e2*e2*h[1][1]+2*e2*e3*h[1][2])); }
            for (int k=0;k<n[2];k++) for (int i=0;i<n[0];i++)
            { const double e3=eOf(2,k), e1=eOf(0,i); T31[size_t(k)*n[0]+i]=std::exp(-p*(e3*e3*h[2][2]+2*e3*e1*h[2][0])); }
        }
        for (int i=0;i<n[0];i++) { double e=1.0; const double e1=eOf(0,i);
                                   for (int a=0;a<=lp;a++) { E1[size_t(a)*n[0]+i]=e; e*=e1; } }
    }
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
    void ContractCube(const BoxGeom& g, const PairPoly& q, const ivec3_t& N, rvec_t& dst) const
    {
        switch (q.lp)
        {
            case 0: ContractCubeN<0>(g,q,N,dst); return;
            case 1: ContractCubeN<1>(g,q,N,dst); return;
            case 2: ContractCubeN<2>(g,q,N,dst); return;
            case 3: ContractCubeN<3>(g,q,N,dst); return;
            case 4: ContractCubeN<4>(g,q,N,dst); return;
            case 5: ContractCubeN<5>(g,q,N,dst); return;
            case 6: ContractCubeN<6>(g,q,N,dst); return;
            case 7: ContractCubeN<7>(g,q,N,dst); return;
            case 8: ContractCubeN<8>(g,q,N,dst); return;
        }
        assert(false && "lp outside [0,kMaxPoly) -- MakePairPoly should have declined this pair");
    }
    //! The gather's dispatch; the two MUST stay in step or they stop being adjoints.
    void GatherCube(const BoxGeom& g, const PairPoly& q, const ivec3_t& N, const rvec_t& V,
                    GridPoly& W) const
    {
        switch (q.lp)
        {
            case 0: GatherCubeN<0>(g,q,N,V,W); return;
            case 1: GatherCubeN<1>(g,q,N,V,W); return;
            case 2: GatherCubeN<2>(g,q,N,V,W); return;
            case 3: GatherCubeN<3>(g,q,N,V,W); return;
            case 4: GatherCubeN<4>(g,q,N,V,W); return;
            case 5: GatherCubeN<5>(g,q,N,V,W); return;
            case 6: GatherCubeN<6>(g,q,N,V,W); return;
            case 7: GatherCubeN<7>(g,q,N,V,W); return;
            case 8: GatherCubeN<8>(g,q,N,V,W); return;
        }
        assert(false && "lp outside [0,kMaxPoly) -- MakePairPoly should have declined this pair");
    }

    //! \brief Turn the grid-index moments \a W into the per-component-pair integrals
    //! \f$b_{ab}=\sum_g V\chi_i\chi_j\f$ (row-major nI x nJ into \a bOut).  This is the transpose of the
    //! collapse: each Cartesian monomial's grid-index polynomial is contracted against \a W, then the same
    //! per-axis binomials that BUILT the coefficient tensor read it back out.
    //! The Cartesian moments \f$M_{s}=E_{ij}\langle u^s,W\rangle\f$ (\f$u=r-P\f$) of the grid-index moments \a W, to total degree \a deg:
    //! what \c MomentsToPairs reads its pair integrals out of, and the jet readouts (\c CubeJets) their shifted ones.  ONE definition.
    using MomentCube=double[kMaxPoly][kMaxPoly][kMaxPoly];
    void MomentTable(const BoxGeom& g, const PairPoly& q, const GridPoly& W, int deg, MomentCube& M) const
    {
        const double Lx[3]={g.sx.x,g.sy.x,g.sz.x};
        const double Ly[3]={g.sx.y,g.sy.y,g.sz.y};
        const double Lz[3]={g.sx.z,g.sy.z,g.sz.z};
        // M[sx][sy][sz] = Eij * <grid-index polynomial of u^s , W>
        GridPoly t;
        for (int sx=0;sx<=deg;sx++)
            for (int sy=0;sy+sx<=deg;sy++)
                for (int sz=0;sz+sy+sx<=deg;sz++)
                {
                    t.Zero(sx+sy+sz); t.q[0][0][0]=1.0;
                    int d=0;
                    for (int r=0;r<sx;r++) { t.MulLinear(Lx,d); d++; }
                    for (int r=0;r<sy;r++) { t.MulLinear(Ly,d); d++; }
                    for (int r=0;r<sz;r++) { t.MulLinear(Lz,d); d++; }
                    double v=0.0;
                    for (int a=0;a<=d;a++)
                        for (int b=0;a+b<=d;b++)
                            for (int c=0;a+b+c<=d;c++) v+=t.q[a][b][c]*W.q[a][b][c];
                    M[sx][sy][sz]=q.Eij*v;
                }
    }
    void MomentsToPairs(const BoxGeom& g, const PairPoly& q, const GridPoly& W,
                        size_t i0, size_t nI, size_t j0, size_t nJ, double* bOut) const
    {
        static thread_local MomentCube M;   // per-thread scratch, rebuilt per cube (CLAUDE.md, mutable statics)
        MomentTable(g,q,W,q.lp,M);
        PairsFromMoments(M,q,i0,nI,j0,nJ,1.0,bOut);
    }
    //! The per-component-pair readout of \c MomentsToPairs from a built moment table \a M, each times \a scale (\a bOut row-major nI x nJ,
    //! overwritten).  A set-pair gather builds \a M ONCE per primitive pair and reads every member out of it, \a scale its
    //! \f$g_{ip}g_{jp}\f$ and level weight.  At \a scale = 1 it is \c MomentsToPairs' readout bit for bit.
    void PairsFromMoments(const MomentCube& M, const PairPoly& q, size_t i0, size_t nI, size_t j0, size_t nJ, double scale, double* bOut) const
    {
        const rvec3_t PA=q.PA, PB=q.PB;                       // carried on the PairPoly, image offset included
        double ax[kMaxPoly], ay[kMaxPoly], az[kMaxPoly];
        for (size_t a=0;a<nI;a++)
            for (size_t b=0;b<nJ;b++)
            {
                const Polarization& pi=pols[i0+a];
                const Polarization& pj=pols[j0+b];
                Binom1D(pi.n,pj.n,PA.x,PB.x,ax);
                Binom1D(pi.l,pj.l,PA.y,PB.y,ay);
                Binom1D(pi.m,pj.m,PA.z,PB.z,az);
                double v=0.0;
                for (int sx=0;sx<=pi.n+pj.n;sx++)
                    for (int sy=0;sy<=pi.l+pj.l;sy++)
                    {
                        const double axy=ax[sx]*ay[sy];
                        if (axy==0.0) continue;
                        for (int sz=0;sz<=pi.m+pj.m;sz++) v+=axy*az[sz]*M[sx][sy][sz];
                    }
                bOut[a*nJ+b]=ns[i0+a]*ns[j0+b]*v*scale;
            }
    }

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
    //! \brief A CONTRACTED LMultiplet pair (LMultiplet \a i0 x LMultiplet \a j0 at \a Roff) collocated through the separable
    //! kernel: the SUM over its primitive pairs, each with its OWN product centre and its OWN box
    //! (\c MakeBoxGeomFor at the primitive exponents, screened at \a eps).  The walk it replaces sized ONE box
    //! from the LMultiplet pair's most diffuse primitives and evaluated every primitive at every point of it -- on a
    //! MOLOPT basis (7 shared exponents down to 0.02) that is a 7x7 exp product over a box the size of the cell's
    //! periodic images, and CH4 in a 15 bohr box spent > 35 min in one gather (OpenWork §3, 2026-11-01).  The
    //! transition collocation (\c ForTransitionBoxes) has summed primitive pairs this way since R3; its q = 0
    //! gate pins it to the walk on a contracted basis.  Returns false -- nothing written -- only when the pair is
    //! beyond the tensor extent (lp >= \c kMaxPoly), and the caller walks.
    //! Each primitive pair on its OWN level (\c PrimitivePairLevel; \a contractionPairLevel the LMultiplet pair's), \a dst holding every level.
    bool ContractPrimitivePairs(size_t i0, size_t nI, size_t j0, size_t nJ, const rvec3_t& Roff, const UnitCell& A,
                                const std::vector<ivec3_t>& N_L, const LevelRoute& route, size_t contractionPairLevel, double eps, const double* w,
                                std::vector<rvec_t>& dst, LevelCensus* census=nullptr) const
    {
        if (!MakePrimPairPoly(i0,nI,j0,nJ,Roff,nullptr,0,0).live) return false;   // lp is an LMultiplet property
        const rvec_t ei=radials[i0]->GetExponents(), ej=radials[j0]->GetExponents();
        const rvec3_t Ri=radials[i0]->GetCenter(), Rj=radials[j0]->GetCenter()+Roff;
        for (size_t ip=0;ip<ei.size();ip++)
            for (size_t jp=0;jp<ej.size();jp++)
            {
                const size_t L=PrimitivePairLevel(route, contractionPairLevel, ei[ip], ej[jp], PairDegree(i0,j0));
                const BoxGeom bg=MakeBoxGeomFor(ei[ip], Ri, ej[jp], Rj, A, N_L[L], eps);
                if (!bg.live) continue;
                ContractCube(bg, MakePrimPairPoly(i0,nI,j0,nJ,Roff,w,ip,jp), N_L[L], dst[L]);
                if (census)   // the level its own exponent asks for, by the rule itself (not PrimitivePairLevel): what the cube SHOULD be on
                {
                    const size_t own=RouteLevel(route, ei[ip]+ej[jp], PairDegree(i0,j0));
                    census->Walked(L, (*route.ecut)[L]>(*route.ecut)[own], BoxPoints(bg));
                }
            }
        return true;
    }
    //! The quadrature weight of level \a L RELATIVE to the LMultiplet pair's level \a contractionPairLevel: the gathers scale a whole LMultiplet pair by
    //! \f$\Omega/N_{L_{\rm pair}}\f$ after the offset sum, so a primitive pair gathered on its own level carries \f$N_{L_{\rm pair}}/N_L\f$.
    //! THROWS when the caller's field is missing a level a primitive pair routes to.
    static double LevelWeightRatio(const std::vector<size_t>& sizes, size_t L, size_t contractionPairLevel)
    {
        if (L>=sizes.size() || sizes[L]==0)
            throw std::logic_error("GPW gather: a primitive pair routes to level "+std::to_string(L)+", which the field does not carry");
        return L==contractionPairLevel ? 1.0 : double(sizes[contractionPairLevel])/double(sizes[L]);
    }
    template <class Vec>
    static std::vector<size_t> LevelSizes(const std::vector<Vec>& V_L)
    { std::vector<size_t> n; n.reserve(V_L.size()); for (const Vec& v : V_L) n.push_back(v.size()); return n; }
    //! The GATHER twin of \c ContractPrimitivePairs -- the same primitive-pair boxes, so the two stay exact
    //! adjoints: \a bOut (row-major nI x nJ) = the per-component-pair integrals summed over primitive pairs.
    //! Each primitive pair on its OWN level (\c PrimitivePairLevel), \a bOut in the LMultiplet pair level's weight (\c LevelWeightRatio).
    bool GatherPrimitivePairs(size_t i0, size_t nI, size_t j0, size_t nJ, const rvec3_t& Roff, const UnitCell& A,
                              const std::vector<ivec3_t>& N_L, const LevelRoute& route, size_t contractionPairLevel, double eps,
                              const std::vector<rvec_t>& V_L, const std::vector<size_t>& sizes, double* bOut,
                              LevelCensus* census=nullptr) const
    {
        if (!MakePrimPairPoly(i0,nI,j0,nJ,Roff,nullptr,0,0).live) return false;
        for (size_t t=0;t<nI*nJ;t++) bOut[t]=0.0;
        const rvec_t ei=radials[i0]->GetExponents(), ej=radials[j0]->GetExponents();
        const rvec3_t Ri=radials[i0]->GetCenter(), Rj=radials[j0]->GetCenter()+Roff;
        double bp[kMaxLMultiplet*kMaxLMultiplet];
        for (size_t ip=0;ip<ei.size();ip++)
            for (size_t jp=0;jp<ej.size();jp++)
            {
                const size_t L=PrimitivePairLevel(route, contractionPairLevel, ei[ip], ej[jp], PairDegree(i0,j0));
                const BoxGeom bg=MakeBoxGeomFor(ei[ip], Ri, ej[jp], Rj, A, N_L[L], eps);
                if (!bg.live) continue;
                const double wr=LevelWeightRatio(sizes, L, contractionPairLevel);
                if (census) census->Walked(L, (*route.ecut)[L]>(*route.ecut)[RouteLevel(route,ei[ip]+ej[jp],PairDegree(i0,j0))], BoxPoints(bg));
                const PairPoly pq=MakePrimPairPoly(i0,nI,j0,nJ,Roff,nullptr,ip,jp);
                GridPoly W;
                GatherCube(bg,pq,N_L[L],V_L[L],W);
                MomentsToPairs(bg,pq,W,i0,nI,j0,nJ,bp);
                for (size_t t=0;t<nI*nJ;t++) bOut[t]+=wr*bp[t];
            }
        return true;
    }
    bool IsContracted(size_t i0, size_t j0) const
    { return radials[i0]->GetExponents().size()!=1 || radials[j0]->GetExponents().size()!=1; }
    //! One Cartesian pair integral read out of the moments \a M: \f$\int V\,(r-A)^{p_i}(r-B)^{p_j}e^{\ldots}\f$ for the powers \a pi, \a pj
    //! (unnormalized, \c MomentsToPairs' inner sum); 0 when a power is negative (a jet's n x^{n-1} term at n = 0).
    double ShiftedPair(const MomentCube& M, const PairPoly& q, const int pi[3], const int pj[3]) const
    {
        for (int x=0;x<3;x++) if (pi[x]<0 || pj[x]<0) return 0.0;
        double ax[kMaxPoly], ay[kMaxPoly], az[kMaxPoly];
        Binom1D(pi[0],pj[0],q.PA.x,q.PB.x,ax);
        Binom1D(pi[1],pj[1],q.PA.y,q.PB.y,ay);
        Binom1D(pi[2],pj[2],q.PA.z,q.PB.z,az);
        double v=0.0;
        for (int sx=0;sx<=pi[0]+pj[0];sx++)
            for (int sy=0;sy<=pi[1]+pj[1];sy++)
            {
                const double axy=ax[sx]*ay[sy];
                if (axy==0.0) continue;
                for (int sz=0;sz<=pi[2]+pj[2];sz++) v+=axy*az[sz]*M[sx][sy][sz];
            }
        return v;
    }
    //! \brief THE CONTRACTED-CUBE JETS (the fast path of the jet walk, lane H 2026-11-11): for the kept component pairs (\a ia, \a jb) of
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
                  LevelCensus* census=nullptr) const
    {
        const int extra = virial ? 2 : 1;
        int lp=0, lpj=0;
        for (size_t a=0;a<ia.size();a++) lp =std::max(lp , pols[i0+ia[a]].GetTotalL());
        for (size_t b=0;b<jb.size();b++) lpj=std::max(lpj, pols[j0+jb[b]].GetTotalL());
        if (lp+lpj+extra>=kMaxPoly) return false;
        const rvec_t ei=radials[i0]->GetExponents(), ej=radials[j0]->GetExponents();
        const rvec3_t Ri=radials[i0]->GetCenter(), Rj=radials[j0]->GetCenter()+Roff;
        const bool contracted=IsContracted(i0,j0);
        const size_t stride = virial ? 10 : 6;
        static thread_local MomentCube M;   // per-thread scratch, rebuilt per cube (CLAUDE.md, mutable statics)
        for (size_t ip=0;ip<ei.size();ip++)
            for (size_t jp=0;jp<ej.size();jp++)
            {
                const size_t L = contracted ? PrimitivePairLevel(route, contractionPairLevel, ei[ip], ej[jp], PairDegree(i0,j0)) : contractionPairLevel;
                const ivec3_t& N=N_L[L];
                const BoxGeom bg = contracted ? MakeBoxGeomFor(ei[ip], Ri, ej[jp], Rj, A, N, eps) : MakeBoxGeom(i0,j0,Roff,A,N,eps);
                if (!bg.live) continue;
                const double wr=LevelWeightRatio(sizes, L, contractionPairLevel);   // the caller's weight is the LMultiplet pair level's
                if (census) census->Walked(L, contracted && (*route.ecut)[L]>(*route.ecut)[RouteLevel(route,ei[ip]+ej[jp],PairDegree(i0,j0))], BoxPoints(bg));
                PairPoly pq=MakePrimPairPoly(i0,1,j0,1,Roff,nullptr,ip,jp);
                pq.lp=lp+lpj+extra;
                GridPoly W;
                GatherCube(bg,pq,N,V_L[L],W);
                MomentTable(bg,pq,W,pq.lp,M);
                const double aI=ei[ip], aJ=ej[jp];
                for (size_t k=0;k<ia.size();k++)
                {
                    const Polarization& Pi=pols[i0+ia[k]];
                    const Polarization& Pj=pols[j0+jb[k]];
                    const int pi[3]={Pi.n,Pi.l,Pi.m}, pj[3]={Pj.n,Pj.l,Pj.m};
                    const double nrm=wr*ns[i0+ia[k]]*ns[j0+jb[k]];
                    double* o=acc+stride*k;
                    // the i-side and j-side jets, optionally weighted by one more power along y (the strain's d_y)
                    auto jetI=[&](int x, int y)
                    {
                        int lo[3]={pi[0],pi[1],pi[2]}, hi[3]={pi[0],pi[1],pi[2]};
                        lo[x]-=1; hi[x]+=1;
                        if (y>=0) { lo[y]+=1; hi[y]+=1; }
                        return (pi[x]>0 ? double(pi[x])*ShiftedPair(M,pq,lo,pj) : 0.0) - 2.0*aI*ShiftedPair(M,pq,hi,pj);
                    };
                    auto jetJ=[&](int x, int y)
                    {
                        int lo[3]={pj[0],pj[1],pj[2]}, hi[3]={pj[0],pj[1],pj[2]};
                        lo[x]-=1; hi[x]+=1;
                        if (y>=0) { lo[y]+=1; hi[y]+=1; }
                        return (pj[x]>0 ? double(pj[x])*ShiftedPair(M,pq,pi,lo) : 0.0) - 2.0*aJ*ShiftedPair(M,pq,pi,hi);
                    };
                    if (!virial)
                        for (int x=0;x<3;x++) { o[x]+=nrm*jetI(x,-1); o[3+x]+=nrm*jetJ(x,-1); }
                    else
                    {
                        for (int x=0;x<3;x++) for (int y=0;y<3;y++) o[3*x+y]+=nrm*(jetI(x,y)+jetJ(x,y));
                        o[9]+=nrm*ShiftedPair(M,pq,pi,pj);
                    }
                }
            }
        return true;
    }


    //! The COLLOCATION KERNEL, both directions at once (they must agree or the adjoint breaks).  DEFAULT ON
    //! since 2026-08-27: the separable contraction is 3.6-5.0x faster than the walk AND measurably more
    //! accurate (it carries no per-component screen -- doc/CollocationRewritePlan.md steps 5+6), and step 7
    //! deleted the value cache that used to hide the walk's cost, so the walk is no longer an affordable
    //! default.  \c CollocationRoute::contractCube false (a unit test's route, bound per basis; the env var is retired, D-ENV 6c) is the opt-OUT, back onto \c ForLMultipletPairBox -- kept because that
    //! walk is the REFERENCE implementation the unit oracle in \c M_PG_BoxWalk.C checks the kernel against.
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
    //! \brief THE JET TWIN of \c ForLMultipletPairBox (GeometryOptimizationPlan §13.2, lane B 2026-11-09): the SAME box, chord, screens,
    //! wrap and points, delivering each component's value AND its gradient in r, \c f(rasterIndex, jetsI, jetsJ).  One walk body
    //! (\c WalkLMultipletPairBox) serves both, so the twin cannot drift from the reference: its values are BIT-IDENTICAL to the walk's.
    //! The gradient of a Cartesian Gaussian in closed form, per axis:
    //! \f$\partial_x[x^n y^l z^m R(r^2)]=n x^{n-1}y^l z^m R+x^{n+1}y^l z^m\,2R'\f$, \f$2R'=\sum_p g_p(-2\alpha_p)e^{-\alpha_p r^2}\f$.
    //! CLIENT: \c IntegratePotentialPullback (the derivative of the gather at fixed field).
    template <class F>
    void ForLMultipletPairBoxJets(size_t i0, size_t nI, size_t j0, size_t nJ, const rvec3_t& Roff,
                             const UnitCell& A, const ivec3_t& N, F&& f, double epsEff) const
    {   WalkLMultipletPairBox<true>(i0,nI,j0,nJ,Roff,A,N,std::forward<F>(f),epsEff); }
    //! \brief THE REFERENCE WALK, ROUTED (lane S 2026-12-07; user ruling that day: "no code path leads to diffuse pairs being cached in the
    //! finest grid"): each PrimitivePair of contraction pair (\a i0, \a j0) walked on ITS OWN level (\c PrimitivePairLevel), exactly as the
    //! separable kernel routes it, so the reference and the fast path agree by construction.  The walk is what runs when the kernel declines
    //! (lp beyond \c kMaxPoly: g LMultiplets in a jet) and under a test's \c CollocationRoute::contractCube false.  \c f(level, rasterIndex, I, J)
    //! with \c I, \c J the walk's per-point values (or jets); \a census tallies each box.  An uncontracted pair is one primitive pair: the
    //! historical walk, bit for bit.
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
        // (L+1)(L+2)/2 = 45 at L=8, well past any basis this evaluator sees).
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
    double PairPrefactorExp(size_t i0, size_t j0, const rvec3_t& Roff) const
    {
        const rvec_t ei=radials[i0]->GetExponents(), ej=radials[j0]->GetExponents();
        double aMinI=ei[0]; for (double e:ei) aMinI=std::min(aMinI,e);
        double aMinJ=ej[0]; for (double e:ej) aMinJ=std::min(aMinJ,e);
        const rvec3_t dij=radials[i0]->GetCenter()-(radials[j0]->GetCenter()+Roff);
        return (aMinI*aMinJ/(aMinI+aMinJ))*(dij.x*dij.x+dij.y*dij.y+dij.z*dij.z);
    }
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
    const std::vector<LMultipletPairTasks>& BoxTasks(const UnitCell& A) const
    {
        std::lock_guard<std::mutex> lock(itsBoxTasksLock.m);   // lazy (KAxisPlan P1); LMultiplets() below takes its OWN lock
        if (!itsBoxTasks.empty()) return itsBoxTasks;
        qchem::report::Timed timer("setup: box task list");
        const std::vector<LMultiplet>& lMultiplets=LMultiplets();
        const double lnE=-std::log(kDensityEps());
        // CP2K's TASK LIST (GPWTolerances::CP2KTaskList): an image of an atom pair is kept when d_AB <= the two KIND radii
        // (qs_neighbor_lists.F pair_radius_setup); the prefactor screen below is qchem's.  The radii take their own lock (not this one).
        const CP2KRadii* cp2k = CP2KTaskListOn() ? &CP2KTaskListRadii() : nullptr;
        size_t nTasks=0;
        for (size_t a=0;a<lMultiplets.size();a++)
            for (size_t b=a;b<lMultiplets.size();b++)
            {
                itsBoxTasks.emplace_back();
                std::vector<BoxTask>& t=itsBoxTasks.back().tasks;
                if (cp2k)
                {
                    const size_t i0=lMultiplets[a].begin, j0=lMultiplets[b].begin;
                    const double rk=cp2k->kindRadius[cp2k->setOfLMultiplet[a]]+cp2k->kindRadius[cp2k->setOfLMultiplet[b]];
                    const rvec3_t dij=radials[i0]->GetCenter()-radials[j0]->GetCenter();
                    for (const auto& n : LatticePointsInSphere(A, rk+norm(dij)))
                    {
                        const rvec3_t Roff=A.ToCartesian(rvec3_t(double(n.x),double(n.y),double(n.z)));
                        const rvec3_t d=dij-Roff;
                        if (d.x*d.x+d.y*d.y+d.z*d.z <= rk*rk) t.push_back({n,Roff,PairPrefactorExp(i0,j0,Roff)});
                    }
                }
                else
                ForImageOffsets(lMultiplets[a].begin,lMultiplets[b].begin,A,[&](const ivec3_t& n, const rvec3_t& Roff)
                {
                    const double pf=PairPrefactorExp(lMultiplets[a].begin,lMultiplets[b].begin,Roff);
                    if (pf<lnE) t.push_back({n,Roff,pf});   // else the whole box is sub-eps for EVERY D
                });
                nTasks+=t.size();
            }
        // PROVENANCE, unconditionally (doc/Benchmark.md's standing rule): a timing row is not reproducible
        // unless it says WHICH collocation kernel produced it.  Printed from the kernel's own side rather
        // than from the run banner, so there is no second copy of the default rule to drift (it is NOT a
        // CP2K deviation -- CP2K collocates exactly this way -- so it does not belong on that table).
        std::cout<<"[collocation] kernel="<<(UseContractCube() ? "separable contraction"
                                                              : "reference box walk (CollocationRoute::contractCube false)")
                 <<";  task list: "<<itsBoxTasks.size()<<" LMultiplet pairs, "<<nTasks<<" (pair, offset) tasks, "
                 <<(double(nTasks*sizeof(BoxTask))/1048576.0)<<" MB"<<std::endl;
        if (qchem::report::Depth() > 0)
        {
            qchem::report::json s;
            s["kernel"]     = UseContractCube() ? "contract" : "walk";
            s["shellPairs"] = (long)itsBoxTasks.size();
            s["tasks"]      = (long)nTasks;
            s["bytes"]      = (long)(nTasks*sizeof(BoxTask));
            s["eps"]        = kDensityEps();
            qchem::report::Set("boxTasks", s);   // a work statistic, one level into the scope of whoever first collocates (no root anchor)
        }
        return itsBoxTasks;
    }
    //! The LMultiplet-pair visiting order for the THREADED loops: LONGEST FIRST, so a \c schedule(dynamic) loop
    //! cannot end on its biggest chunk (plan 3c reason 2).  The task COUNT is the proxy -- boxes within one
    //! LMultiplet pair differ only by the offset's prefactor, so the count tracks the work.
    //! \note The SERIAL loops keep the natural order: reordering changes the cross-pair grid reduction, and
    //! serial is the bit-anchor path.  A threaded run already reorders that reduction by construction.
    const std::vector<size_t>& BoxTaskOrder(const UnitCell& A) const
    {
        if (!itsBoxTaskOrder.empty()) return itsBoxTaskOrder;
        const std::vector<LMultipletPairTasks>& tl=BoxTasks(A);
        itsBoxTaskOrder.resize(tl.size());
        for (size_t i=0;i<tl.size();i++) itsBoxTaskOrder[i]=i;
        std::stable_sort(itsBoxTaskOrder.begin(),itsBoxTaskOrder.end(),
                         [&tl](size_t p, size_t q){return tl[p].tasks.size()>tl[q].tasks.size();});
        return itsBoxTaskOrder;
    }
    //! \brief THE SET-PAIR TASK GROUPS (lane S 2026-12-08; the ExponentSet design note's step S3, CP2K's set-pair task list).  The LMultiplet
    //! pairs of the (a<=b) enumeration (\c BoxTasks' index), grouped by their pair of \c ExponentSets.  Every member of a group has the same
    //! exponents on the same two centres, hence the SAME box tasks (\c BoxTasks reads only the exponents and the centres; checked here, and
    //! a mismatch THROWS), the same contraction-pair level and the same primitive pairs.  So the collocation and the gather walk ONE cube per
    //! (group, offset, primitive pair) for every member at once, instead of one per member: on a MOLOPT basis every contraction and every l
    //! of an atom shares its set, so a set pair carries up to (contractions x l's)² LMultiplet pairs.  \c members: LMultiplet-pair indices, ascending;
    //! \c order: the groups longest first (the threaded loops, as \c BoxTaskOrder).  Geometry-fixed: built once.
    struct SetPairGroups { std::vector<std::vector<size_t>> members; std::vector<size_t> order; };
    const SetPairGroups& SetPairTaskGroups(const UnitCell& A) const
    {
        const std::vector<LMultipletPairTasks>& tl=BoxTasks(A);       // each lazy below takes its OWN lock: before ours
        const std::vector<std::vector<size_t>>& X=ExponentSets();
        const size_t nm=LMultiplets().size();
        std::lock_guard<std::mutex> lock(itsSetPairLock.m);
        SetPairGroups& G=itsSetPairGroups;
        if (!G.members.empty() || tl.empty()) return G;
        std::vector<size_t> setOf(nm, 0);
        for (size_t s=0;s<X.size();s++) for (size_t m : X[s]) setOf[m]=s;
        std::map<std::pair<size_t,size_t>,size_t> index;
        size_t sp=0;
        for (size_t a=0;a<nm;a++)
            for (size_t b=a;b<nm;b++,sp++)
            {
                const auto [it,fresh]=index.try_emplace({setOf[a],setOf[b]}, G.members.size());
                if (fresh) G.members.emplace_back();
                G.members[it->second].push_back(sp);
            }
        if (sp!=tl.size()) throw std::logic_error("SetPairTaskGroups: the LMultiplet-pair enumeration disagrees with the box task list");
        for (const std::vector<size_t>& g : G.members)
        {
            const std::vector<BoxTask>& t0=tl[g.front()].tasks;
            for (size_t m : g)
            {
                const std::vector<BoxTask>& t=tl[m].tasks;
                bool same=t.size()==t0.size();
                for (size_t k=0;same && k<t.size();k++) same = t[k].n.x==t0[k].n.x && t[k].n.y==t0[k].n.y && t[k].n.z==t0[k].n.z;
                if (!same) throw std::logic_error("SetPairTaskGroups: two LMultiplet pairs of one set pair have different box tasks "
                                                  "(the tasks must read only the exponents and the centres)");
            }
        }
        G.order.resize(G.members.size());
        for (size_t g=0;g<G.order.size();g++) G.order[g]=g;
        auto work=[&](size_t g){ return tl[G.members[g].front()].tasks.size()*G.members[g].size(); };
        std::stable_sort(G.order.begin(), G.order.end(), [&](size_t p, size_t q){ return work(p)>work(q); });
        return G;
    }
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
    // (guarded here; SpaceGroup::LittleGroup is the caller's source).  For little-group ops
    // e^{2πik·Wn} == e^{2πik·n} (mod 1), so the replay multiplicities stay plain integers; k enters only
    // the edge factor zeta = sigma e^{2πik·(L_j-L_i)} -- the dead rule (non-flip self-edge with zeta != 1)
    // and the h image fill h_{i'j'} = zeta h_ij.  Flip (Hermitian-twin) self-edges at k != Γ pin only the
    // PHASE of D_ij (conj(D) = zeta D): never dead, conservatively not folded under.
    // The fold record lives on the face (OOD-SOLID V-SYMOPS-ON-BASIS): this evaluator builds it and reads it, the client holds it.
    using StreamFold = Gaussian::StreamFold;
    using OpMap      = StreamFold::OpMap;
    using StabEntry  = StreamFold::StabEntry;
    using PairEdge   = StreamFold::PairEdge;
    static long long OffKey(const ivec3_t& v)
    {   return ((long long)(v.x+(1<<20))<<42) | ((long long)(v.y+(1<<20))<<21) | (long long)(v.z+(1<<20)); }
    static ivec3_t IntApply(const Matrix3D<double>& W, const ivec3_t& v)     // exact integer action (W integer-valued)
    {
        return ivec3_t(int(std::lround(W(0,0)*v.x+W(0,1)*v.y+W(0,2)*v.z)),
                       int(std::lround(W(1,0)*v.x+W(1,1)*v.y+W(1,2)*v.z)),
                       int(std::lround(W(2,0)*v.x+W(2,1)*v.y+W(2,2)*v.z)));
    }
    //! Decompose the op's CARTESIAN action \f$R=A\,W\,A^{-1}\f$ as a signed axis permutation
    //! \f$(R^\top u)_a = s_a\,u_{q_a}\f$.  False when \f$R\f$ genuinely mixes axes (non-cubic lattices) --
    //! the op is then dropped from the fold (folding merely reduced; general LMultiplet-mixing is a later
    //! increment, doc/SymmetryUpgradePlan.md §6b item 2).
    bool CartSignedPerm(const UnitCell& A, const Matrix3D<double>& W, int q[3], int s[3]) const
    {
        for (int a=0;a<3;a++)
        {
            const rvec3_t e(a==0?1.0:0.0, a==1?1.0:0.0, a==2?1.0:0.0);
            const rvec3_t col=A.ToCartesian(W*A.ToFractional(e));            // column a of R
            const double c[3]={col.x,col.y,col.z};
            int nz=-1;
            for (int b=0;b<3;b++)
                if (std::fabs(c[b])>1e-9)
                {
                    if (nz>=0 || std::fabs(std::fabs(c[b])-1.0)>1e-9) return false;
                    nz=b;
                }
            if (nz<0) return false;
            q[a]=nz; s[a]=c[nz]>0?1:-1;
        }
        return q[0]!=q[1] && q[1]!=q[2] && q[0]!=q[2];
    }
    //! Realises \c Gaussian::StreamFoldable::MakeStreamFold (forwarded by the host IBS): BUILD the stream fold for a block at fractional
    //! crystal momentum \a kFrac (default \f$\Gamma\f$) and return it; null when \a ops is empty or none survives.  A pure builder: the
    //! client holds the fold and passes it to every collocation call (V-SYMOPS-ON-BASIS).
    //! T3.4: ops must lie in the LITTLE GROUP of \a kFrac (\c SpaceGroup::LittleGroup); a
    //! non-little-group op is DROPPED here (belt + braces -- it relates different k-blocks, not terms
    //! within this one).  For little-group ops the replay weights keep their plain integer
    //! multiplicities (the \f$e^{2\pi ik\cdot Wn}\equiv e^{2\pi ik\cdot n}\f$ cancellation); \a kFrac
    //! enters only the edge factors \f$\zeta\f$ (dead rule + h image fill).
    std::shared_ptr<const StreamFold> MakeStreamFold(const std::vector<Symmetry::SymOp>& ops, const UnitCell& A,
                                                     const rvec3_t& kFrac=rvec3_t(0,0,0)) const
    {
        // PURE (V-SYMOPS-ON-BASIS): the fold is built and RETURNED; nothing here changes.  The box task list is the eps-superset of every
        // (LMultiplet pair, offset) term and the fold is a PER-ITERATION filter on top of it, so the same list serves a folded and a free block.
        if (ops.empty()) return nullptr;
        auto sf=std::make_unique<StreamFold>();
        sf->srcOps=ops;
        sf->kF=kFrac;
        const bool kZero = kFrac.x==0.0 && kFrac.y==0.0 && kFrac.z==0.0;
        const double twoPi=8.0*std::atan(1.0);
        const size_t nn=size();
        std::vector<rvec3_t> fc(nn);                                         // fractional centres
        for (auto i:indices()) fc[i]=A.ToFractional(radials[i]->GetCenter());
        auto sameRadial=[&](size_t a, size_t b)->bool
        {
            const rvec_t &ea=radials[a]->GetExponents(), &eb=radials[b]->GetExponents();
            const rvec_t &ga=radials[a]->GetCoeffs(),    &gb=radials[b]->GetCoeffs();
            if (ea.size()!=eb.size() || ga.size()!=gb.size()) return false;
            for (size_t p=0;p<ea.size();p++) if (std::fabs(ea[p]-eb[p])>1e-10*(1.0+std::fabs(ea[p]))) return false;
            for (size_t p=0;p<ga.size();p++) if (std::fabs(ga[p]-gb[p])>1e-10*(1.0+std::fabs(ga[p]))) return false;
            return true;
        };
        for (const auto& op : ops)
        {
            if (op.sigma!=Symmetry::SpinAction::None) continue;              // it relates the two spins' streams, not the terms of one
            if (!kZero)                                                      // little-group guard (T3.4):
            {                                                                //   (W^{-1})^T k must == k (mod 1)
                const rvec3_t uk=Transpose(Invert(op.W))*kFrac;
                const rvec3_t dk(uk.x-kFrac.x, uk.y-kFrac.y, uk.z-kFrac.z);
                if (std::fabs(dk.x-std::round(dk.x))>1e-9 || std::fabs(dk.y-std::round(dk.y))>1e-9
                                                          || std::fabs(dk.z-std::round(dk.z))>1e-9) continue;
            }
            int q[3], sax[3];
            if (!CartSignedPerm(A,op.W,q,sax)) continue;                     // LMultiplet-mixing op: dropped
            OpMap m; m.W=op.W; m.to.resize(nn); m.sgn.resize(nn); m.L.resize(nn);
            bool ok=true;
            for (size_t i=0;i<nn && ok;i++)
            {
                const rvec3_t ft=op.W*fc[i]+op.tau;                          // image centre (fractional)
                Polarization pm;                                             // permuted monomial + sign
                int sg=1;
                for (int a=0;a<3;a++)
                {
                    pm[q[a]]=pols[i][a];
                    if (sax[a]<0 && (pols[i][a]&1)) sg=-sg;
                }
                ok=false;
                for (size_t j=0;j<nn;j++)
                {
                    if (pols[j]!=pm) continue;
                    const rvec3_t d=ft-fc[j];
                    const double Lx=std::round(d.x), Ly=std::round(d.y), Lz=std::round(d.z);
                    if (std::fabs(d.x-Lx)>1e-6 || std::fabs(d.y-Ly)>1e-6 || std::fabs(d.z-Lz)>1e-6) continue;
                    if (!sameRadial(i,j)) continue;
                    m.to[i]=unsigned(j); m.sgn[i]=(signed char)sg; m.L[i]=ivec3_t(int(Lx),int(Ly),int(Lz));
                    ok=true; break;
                }
            }
            if (ok) sf->maps.push_back(std::move(m));                       // op maps the basis onto itself
        }
        if (sf->maps.empty()) return nullptr;
        // Pair fold: process canonical slots ascending -- the first unassigned slot of an orbit IS its rep
        // (orbits are closed under the accepted op set, one application each covers the orbit).
        sf->pairs.assign(nn*nn,{});
        sf->stab.assign(nn*nn,{});
        for (auto i:indices()) for (auto j:indices(i))
        {
            const size_t s0=i*nn+j;
            if (sf->pairs[s0].rep>=0) continue;
            sf->pairs[s0]={int(s0),dcmplx(1.0),false,false,1};
            bool dead=false;
            std::vector<size_t> members{s0};
            for (const auto& m : sf->maps)
            {
                unsigned x=m.to[i], y=m.to[j];
                const int sg=int(m.sgn[i])*int(m.sgn[j]);
                const ivec3_t d(m.L[j].x-m.L[i].x, m.L[j].y-m.L[i].y, m.L[j].z-m.L[i].z);
                // The edge factor zeta = sigma e^{2πi k.(L_j-L_i)} (§6b/T3.4): D^k_{i'j'} = zeta D^k_ij.
                const dcmplx zeta = kZero ? dcmplx(double(sg))
                                          : double(sg)*std::polar(1.0, twoPi*(kFrac.x*d.x+kFrac.y*d.y+kFrac.z*d.z));
                bool fl=false;
                if (x>y) { std::swap(x,y); fl=true; }
                const size_t s1=size_t(x)*nn+y;
                if (s1==s0)
                {
                    // SELF-EDGES.  Non-flip: D_ij = zeta D_ij, so zeta != 1 kills the pair (the Γ sigma=-1
                    // rule generalized); zeta == 1 folds its offsets.  Flip: the constraint is
                    // conj(D_ij) = zeta D_ij -- a PHASE pin, not deadness, except at Γ where D is real
                    // (then zeta=-1 does kill).  At k != Γ flip self-edges are conservatively SKIPPED
                    // (no offset folding under them -- folding merely reduced, never wrong).
                    if (!fl)
                    {
                        if (std::abs(zeta-dcmplx(1.0))>1e-9) dead=true;
                        else sf->stab[s0].push_back({m.W,d,fl});
                    }
                    else if (kZero)
                    {
                        if      (sg<0) dead=true;                           // Γ, real D: conj==id, zeta=-1 => D=0
                        else           sf->stab[s0].push_back({m.W,d,fl});
                    }
                }
                else if (sf->pairs[s1].rep<0)
                {
                    sf->pairs[s1]={int(s0),zeta,fl,false,1};
                    members.push_back(s1);
                }
                else if (sf->pairs[s1].flip==fl)
                {
                    // Two same-flavour edges to one image must agree; disagreement forces D = 0 (dead).
                    if (std::abs(sf->pairs[s1].zeta-zeta)>1e-9) dead=true;
                }
                else if (kZero && std::abs(sf->pairs[s1].zeta-zeta)>1e-9) dead=true;
                // (k != Γ, flip vs non-flip edges to the same image: a phase pin on D, never deadness.)
            }
            if (i==j)                                                       // diagonal Hermitian twin: n ~ -n
            {
                const size_t k0=sf->stab[s0].size();
                for (size_t e=0;e<k0;e++)
                {   StabEntry t=sf->stab[s0][e]; t.neg=!t.neg; sf->stab[s0].push_back(t); }
            }
            sf->pairs[s0].pairMult=unsigned(members.size());
            if (dead) for (size_t s : members) sf->pairs[s].dead=true;
        }
        // Offset fold per representative pair: the first-ENUMERATED member of each within-pair orbit is its
        // rep (deterministic -- build, replay and the on-the-fly path share the ForImageOffsets order).
        sf->offMult.assign(nn*nn,{});
        for (auto i:indices()) for (auto j:indices(i))
        {
            const size_t s0=i*nn+j;
            const PairEdge& pe=sf->pairs[s0];
            if (pe.dead || pe.rep!=int(s0)) continue;
            auto& mm=sf->offMult[s0];
            const auto& st=sf->stab[s0];
            ForImageOffsets(i,j,A,[&](const ivec3_t& nOff, const rvec3_t&)
            {
                if (mm.count(OffKey(nOff))) return;                         // folded into an earlier orbit
                std::vector<ivec3_t> orb{nOff};
                for (const auto& e : st)
                {
                    ivec3_t img=IntApply(e.W,nOff);
                    img=ivec3_t(img.x+e.d.x, img.y+e.d.y, img.z+e.d.z);
                    if (e.neg) img=ivec3_t(-img.x,-img.y,-img.z);
                    bool seen=false;
                    for (const auto& o : orb) if (o.x==img.x && o.y==img.y && o.z==img.z) { seen=true; break; }
                    if (!seen) orb.push_back(img);
                }
                mm[OffKey(nOff)]=unsigned(orb.size());
                for (size_t k=1;k<orb.size();k++) mm.emplace(OffKey(orb[k]),0u);
            });
        }
        return std::shared_ptr<const StreamFold>(std::move(sf));
    }

    //! PROJECT, DON'T SAMPLE (T3.5, doc/SymmetryUpgradePlan.md §6b): the ORBIT AVERAGE of \a D over each
    //! pair orbit, indexed by canonical slot \f$[i\,n+j]\f$ and filled at REPRESENTATIVE slots only (the
    //! only ones the reduced replay reads).  Empty when no fold is armed.
    //!
    //! The reduced replay reads ONE D element per orbit.  Reading the representative's own value SAMPLES
    //! the orbit, which is a projection only if \f$D\f$ already obeys \f$D_{i'j'}=\zeta D_{ij}\f$ -- i.e.
    //! it asserts a symmetric iterate, which a DEGENERATE OPEN SHELL at integer fill breaks permanently
    //! (the 2026-08-03 default-on retraction).  Averaging instead makes the reduced path read
    //! \f$\bar D=P D\f$, and because collocation is LINEAR and EQUIVARIANT
    //! (\f$\rho[g\cdot D]=g\cdot\rho[D]\f$) the caller's dense star-average then gives
    //! \f$P\,\rho_{\rm red}[D]=\rho[P D]=P\,\rho_{\rm full}[D]\f$ -- EXACTLY the unfolded imposed run's
    //! density, for ANY iterate.  So the fold stops imposing more than \c imposeSymmetry already does and
    //! becomes a pure cost decision.  A DEAD pair projects to zero (skipped: its \f$\bar D\f$ IS zero).
    //! Edge algebra: a member slot \f$s\f$ carries \f$D_s=\zeta D_{\rm rep}\f$, or
    //! \f$D_s=\overline{\zeta D_{\rm rep}}\f$ across the Hermitian twin (\c flip), so it contributes
    //! \f$\bar\zeta D_s\f$ resp. \f$\bar\zeta\,\overline{D_s}\f$ to the representative's mean.
    std::vector<dcmplx> FoldProjectedD(const chmat_t& D, const StreamFold* sf) const
    {
        if (!sf) return {};
        const size_t nn=size();
        std::vector<dcmplx> Dp(nn*nn, dcmplx(0.0));
        for (auto i:indices()) for (auto j:indices(i))
        {
            const PairEdge& pe=sf->pairs[i*nn+j];
            if (pe.dead) continue;
            const dcmplx d(D(i,j));
            Dp[size_t(pe.rep)] += std::conj(pe.zeta)*(pe.flip ? std::conj(d) : d);
        }
        for (auto i:indices()) for (auto j:indices(i))
        {
            const size_t s=i*nn+j;
            const PairEdge& pe=sf->pairs[s];
            if (pe.dead || pe.rep!=int(s) || pe.pairMult<2) continue;
            Dp[s]/=double(pe.pairMult);
        }
        return Dp;
    }

    //! The SCREEN's orbit-consistent value: \f$\max_s|{\rm scr}_s|\f$ over each pair orbit, at representative
    //! slots (empty when no fold is armed).  NOT \c FoldProjectedD -- the integrate-back's \a screenD is the
    //! collocation memo's \c Dscr, a matrix of MAGNITUDES (the elementwise max of \f$|D|\f$ over the spin
    //! channels), not a density matrix.  Signed averaging is meaningless on it and actively harmful: an
    //! orbit whose edges carry mixed \f$\sigma=\pm1\f$ cancels to ~0, the D-aware screen then kills terms
    //! that carry real weight, and H comes out wrong (measured 2026-08-19 on the imposed O2-in-box triplet:
    //! a 2.3 Ha variational collapse).  A screen must be orbit-INVARIANT so every member is truncated the
    //! same way, and the only safe invariant reduction of a magnitude is the MAXIMUM -- it can only keep
    //! terms, never drop one a member would have kept (the no-cut discipline).
    std::vector<double> FoldScreenMax(const chmat_t& scr, const StreamFold* sf) const
    {
        if (!sf) return {};
        const size_t nn=size();
        std::vector<double> m(nn*nn, 0.0);
        for (auto i:indices()) for (auto j:indices(i))
        {
            const PairEdge& pe=sf->pairs[i*nn+j];
            if (pe.dead) continue;
            double& dst=m[size_t(pe.rep)];
            dst=NanMax(dst, std::abs(dcmplx(scr(i,j))));   // std::max dropped a NaN member and screened the orbit on the others
        }
        for (double& x : m) x=ScreenMagnitude(x);
        return m;
    }
    //! A screen magnitude that never screens a NaN out (D-NAN-SWALLOW-PROD): a NaN |D| keeps the term, so H is the unscreened one and the
    //! NaN stays in D, where the energy and the SCF gates read it.  A huge FINITE value, not +inf: a zero bound times it is still 0 (a term
    //! that is exactly zero stays dead), where inf x 0 would be NaN again; /16 leaves room for the off-diagonal x2 and the fold's weights.
    static double ScreenMagnitude(double x) {return std::isnan(x) ? std::numeric_limits<double>::max()/16.0 : x;}

    //! Announce the T3 pair-term fold in the shared [fold] format -- ALWAYS, including when it is off,
    //! because a disarmed run looks identical to an armed one on the console otherwise.  Emitted once, from
    //! the first collocation of a run (it used to ride the stream-cache build, which no longer exists).
    void ReportPairFold(const StreamFold* sf) const
    {
        if (itsFoldReported) return;
        itsFoldReported=true;
        const size_t nn=size();
        size_t nPairs=0, nRepPairs=0;
        for (auto i:indices()) for (auto j:indices(i))
        {
            nPairs++;
            if (!sf || (!sf->pairs[i*nn+j].dead && sf->pairs[i*nn+j].rep==int(i*nn+j))) nRepPairs++;
        }
        qchem::BasisSet::EmitFold("collocation pair terms (T3)", sf ? sf->maps.size() : 0,
                                nPairs, nRepPairs,
                                sf ? std::string() : std::string("free/multi-k run, or GPW_STREAM_FOLD=0"));
    }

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
                                         double relFieldSharp=-1.0, const StreamFold* fold=nullptr) const
    {
        return CollocateDensityFolded({{&D,&phase}}, A, N_L, ecut_L, screener, relFieldSharp, fold);
    }
    //! \brief THE COLLOCATION CENSUS (diagnostic \c collocate_census, lane S 2026-12-07; OpenWork §4 "one collocation costs 26x CP2K's").
    //! Counts what ONE collocation walks, to set it beside CP2K's task list: tasks visited and screened, and the separable-kernel CUBES
    //! (one per primitive pair of a contracted LMultiplet pair, one per uncontracted LMultiplet pair) with their bounding-box points.  Three views:
    //!   - WALKED: each cube at the level the kernel put it on, tallied by the kernel itself (\c ContractPrimitivePairs), beside the
    //!     level its own exponent asks for (\c LevelForExponent); \c finerThanOwn counts the cubes walked on a finer level than that,
    //!     which the user's 2026-12-07 ruling makes zero on every path;
    //!   - LMultiplet-pair-ROUTED: the same cubes at their LMultiplet pair's level, the routing before that ruling (the before/after of the fix);
    //!   - SET PAIRS: the DISTINCT (centre, image centre, exponent pair) cubes.  LMultiplets on one atom sharing an exponent set (every MOLOPT
    //!     basis) give the same key: CP2K's task, where one cube carries every LMultiplet of the set.
    //! Changes no number: it re-builds box geometry beside the walk and only counts.
    static bool CollocateCensusOn()   // read per collocation (not cached), so a test's Diagnostics::Scoped reaches it
    { return qchem::Diagnostics::Enabled("collocate_census"); }
    static size_t CensusHash(size_t h, double v)
    {
        unsigned long long b=0; std::memcpy(&b,&v,sizeof(b));
        for (int k=0;k<8;k++) { h^=size_t((b>>(8*k))&0xff); h*=1099511628211ull; }
        return h;
    }
    //! Tally one live (LMultiplet pair, offset) task's LMultiplet-pair-ROUTED and SET-PAIR views (the WALKED view is the kernel's own tally).
    void CensusTask(LevelCensus& cc, size_t i0, size_t j0, const rvec3_t& Roff, const UnitCell& A,
                    const std::vector<ivec3_t>& N_L, const LevelRoute& route, size_t L, double eps) const
    {
        auto lTot=[&](size_t f){ const Polarization& q=pols[f]; return int(q.n+q.l+q.m); };
        const int lp=lTot(i0)+lTot(j0);
        const rvec_t ei=radials[i0]->GetExponents(), ej=radials[j0]->GetExponents();
        const rvec3_t Ri=radials[i0]->GetCenter(), Rj=radials[j0]->GetCenter()+Roff;
        const bool contracted=IsContracted(i0,j0);
        std::lock_guard<std::mutex> lock(cc.m);
        auto one=[&](double ai, double aj, size_t Lw, bool prim)
        {
            const BoxGeom g = prim ? MakeBoxGeomFor(ai,Ri,aj,Rj,A,N_L[L],eps) : MakeBoxGeom(i0,j0,Roff,A,N_L[L],eps);
            if (!g.live) return;
            cc.contractionRouted[L].cubes++; cc.contractionRouted[L].points+=BoxPoints(g); cc.lpCubes[lp]++;
            const BoxGeom gw = prim ? MakeBoxGeomFor(ai,Ri,aj,Rj,A,N_L[Lw],eps) : g;
            size_t h=1469598103934665603ull;
            for (double v : {Ri.x,Ri.y,Ri.z,Rj.x,Rj.y,Rj.z,ai,aj}) h=CensusHash(h,v);
            auto [it,fresh]=cc.setKeys.try_emplace(h,lp);
            if (!fresh) it->second=std::max(it->second,lp);
            if (fresh) cc.setBox[h]={Lw,BoxPoints(gw)};
            // TRANSLATION-FREE and SWAP-FREE key: a lattice translation of a product is the same cube on the periodic raster, and the
            // swapped pair is its translate.  Key = (home centre, exponent) of each side and the separation, ordered.
            const rvec3_t Rih=radials[i0]->GetCenter(), Rjh=radials[j0]->GetCenter(), d=Rj-Ri;
            size_t h1=1469598103934665603ull, h2=1469598103934665603ull;
            for (double v : {Rih.x,Rih.y,Rih.z,ai,Rjh.x,Rjh.y,Rjh.z,aj, d.x,d.y,d.z}) h1=CensusHash(h1,v);
            for (double v : {Rjh.x,Rjh.y,Rjh.z,aj,Rih.x,Rih.y,Rih.z,ai,-d.x,-d.y,-d.z}) h2=CensusHash(h2,v);
            auto [tw,tfresh]=cc.twinKeys.try_emplace(std::min(h1,h2),lp);
            if (!tfresh) tw->second=std::max(tw->second,lp);
        };
        if (contracted) { for (double ai : ei) for (double aj : ej) one(ai,aj,PrimitivePairLevel(route,L,ai,aj,lp),true); }
        else
        {
            double aMinI=ei[0]; for (double e:ei) aMinI=std::min(aMinI,e);
            double aMinJ=ej[0]; for (double e:ej) aMinJ=std::min(aMinJ,e);
            one(aMinI,aMinJ,L,false);
        }
    }
    //! A GATHER's census (\c collocate_census): its cubes and walks per level and how many sat finer than their own level, under \a key.
    void ReportGatherCensus(const LevelCensus& cc, const std::vector<ivec3_t>& N_L, const char* key) const
    {
        size_t c=0; double p=0.0;
        std::cout<<"[collocate census] "<<key<<": cubes walked finer than their own level "<<cc.finerThanOwn<<";";
        qchem::report::json j;
        for (size_t l=0;l<cc.walked.size();l++)
        {
            c+=cc.walked[l].cubes; p+=cc.walked[l].points;
            j["cubesByLevel"].push_back((long)cc.walked[l].cubes); j["pointsByLevel"].push_back(cc.walked[l].points);
            if (cc.walked[l].cubes) std::cout<<"  L"<<l<<"("<<N_L[l].x<<"x"<<N_L[l].y<<"x"<<N_L[l].z<<") "<<cc.walked[l].cubes<<" cubes "<<cc.walked[l].points<<" pts";
        }
        std::cout<<"  | total "<<c<<" cubes, "<<p<<" box points"<<std::endl;
        j["finerThanOwn"]=(long)cc.finerThanOwn; j["cubes"]=(long)c; j["boxPoints"]=p;
        if (qchem::report::Depth()>0) qchem::report::Set(key, j);
    }
    void ReportCollocationCensus(LevelCensus& cc, const std::vector<ivec3_t>& N_L) const
    {
        for (const auto& [h,lp] : cc.setKeys) { cc.lpSetCubes[lp]++; const auto& [Lw,pts]=cc.setBox.at(h); cc.setPairs[Lw].cubes++; cc.setPairs[Lw].points+=pts; }
        auto line=[&](const char* what, const std::vector<LevelCensus::Bin>& b)
        {
            size_t c=0; double p=0.0;
            std::cout<<"[collocate census] "<<what<<":";
            for (size_t l=0;l<b.size();l++)
            {
                c+=b[l].cubes; p+=b[l].points;
                if (b[l].cubes) std::cout<<"  L"<<l<<"("<<N_L[l].x<<"x"<<N_L[l].y<<"x"<<N_L[l].z<<") "<<b[l].cubes<<" cubes "<<b[l].points<<" pts";
            }
            std::cout<<"  | total "<<c<<" cubes, "<<p<<" box points, "<<(c ? p/double(c) : 0.0)<<" pts/cube"<<std::endl;
            qchem::report::json j; j["cubes"]=(long)c; j["boxPoints"]=p;
            for (size_t l=0;l<b.size();l++) { j["cubesByLevel"].push_back((long)b[l].cubes); j["pointsByLevel"].push_back(b[l].points); }
            return j;
        };
        std::cout<<"[collocate census] tasks "<<cc.tasks<<", screened dead "<<cc.dead<<", reference-walk fallbacks "<<cc.walks
                 <<", cubes walked finer than their own level "<<cc.finerThanOwn<<std::endl;
        qchem::report::json s;
        s["tasks"]=(long)cc.tasks; s["dead"]=(long)cc.dead; s["walks"]=(long)cc.walks; s["finerThanOwn"]=(long)cc.finerThanOwn;
        s["walked"]      =line("cubes as walked", cc.walked);
        s["contractionRouted"] =line("same cubes at their LMultiplet pair's level (the routing before 2026-12-07)", cc.contractionRouted);
        s["setPairCubes"]=line("distinct set-pair cubes (CP2K's task), walked level", cc.setPairs);
        auto lph=[&](const char* what, const std::map<int,size_t>& h)
        {
            std::cout<<"[collocate census] "<<what<<" by lp:";
            qchem::report::json j;
            for (const auto& [lp,n] : h) { std::cout<<"  "<<lp<<":"<<n; j[std::to_string(lp)]=(long)n; }
            std::cout<<std::endl; return j;
        };
        s["lpCubes"]=lph("cubes", cc.lpCubes);
        s["lpSetCubes"]=lph("set-pair cubes (max lp of the set)", cc.lpSetCubes);
        std::map<int,size_t> lpTwin; for (const auto& [h,lp] : cc.twinKeys) lpTwin[lp]++;
        s["lpTwinMergedCubes"]=lph("set-pair cubes, Hermitian twins merged (CP2K's symmetric neighbour list)", lpTwin);
        if (qchem::report::Depth()>0) qchem::report::Set("collocateCensus", s);
    }
    //! \brief THE k-FOLDED COLLOCATION (lane A 2026-11-22; user ruling "I agree A"): the SUM of several Bloch blocks' densities of
    //! THIS lattice basis, \f$\rho=\sum_b\sum_{ij}\sum_R\mathrm{Re}[D^b_{ij}e^{-ik_b\cdot R}]\chi_i\chi_j(\cdot-R)\f$, in ONE box walk.
    //! The product \f$\chi_i\chi_j(\cdot-R)\f$ on a box is k-independent; only its coefficient depends on the block, so the blocks are
    //! summed into the real-space density matrix \f$P_{ij}(R)=\sum_b\mathrm{Re}[D^b_{ij}e^{-ik_b\cdot R}]\f$ PER TASK and scattered once
    //! (CP2K's route: one collocation per SCF step whatever the k mesh).  The screener rules on \f$|P_{ij}(R)|\f$, so the terms it drops
    //! differ from the per-block route's at the screening tolerance.  ONE term is the single-block collocation, bit for bit.
    //! \a terms: each block's D (its BZ weight already in it) and its offset phase; every D on this basis's functions.
    std::vector<rvec_t> CollocateDensityFolded(const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms, const UnitCell& A,
                                               const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                               const LatticeScreener& screener,
                                               double relFieldSharp=-1.0, const StreamFold* fold=nullptr) const
    {
        if (terms.empty()) throw std::logic_error("CollocateDensityFolded: no density to collocate");
        const size_t K=N_L.size();
        assert(K>0 && ecut_L.size()==K);
        // THE SUPERSET INVARIANT (see BoxTasks): the task list is screened once at kDensityEps, and a
        // screener may only RAISE a term's tolerance from there -- which can remove tasks, never add one.
        // A screener with a lower floor would want boxes the list never enumerated.
        assert(screener.Floor()>=kDensityEps() && "the box task list is a superset only at or above its floor");
        // THE per-iteration cost bucket (doc/GPWPlan1.md "fast-recompute campaign"): every SCF step
        // evaluates every (LMultiplet pair, offset) task live -- there is no value cache any more (plan step 7).
        // The TASK LIST build nested inside charges its own setup bucket, so this one reads as the pure
        // per-iteration scatter.
        qchem::report::Timed timer("scf: collocate density (pair scatter)");
        ReportPairFold(fold);
        std::vector<rvec_t> rho(K);
        for (size_t l=0; l<K; l++) rho[l]=rvec_t(size_t(N_L[l].x)*N_L[l].y*N_L[l].z, 0.0);
        // Hermitian fold: the (j,i,-R) term contributes the SAME (idx, value, weight) as (i,j,R) -- the product
        // field is the lattice-translated twin and D_ji e^{-ik(-R)} = conj(D_ij e^{-ikR}) -- so loop j>=i and
        // double the off-diagonal weight (a 2x saving over the full n^2 loop, exact).
        const size_t nn=size();
        const StreamFold* sf=fold;                              // T3 route (b): reduced scatter (§6b), null = full
        // T3.5: the reduced scatter reads the ORBIT-PROJECTED D at each representative, never the
        // representative's own element -- see FoldProjectedD.  O(n^2) per call beside an O(pairs x points)
        // scatter, and it is what makes the folded density equal the unfolded imposed one for ANY iterate.
        std::vector<std::vector<dcmplx>> Dsym;                  // per term
        for (const auto& t : terms) Dsym.push_back(FoldProjectedD(*t.first, sf));
        const size_t nT=terms.size();
        const std::vector<LMultipletPairTasks>& tl=BoxTasks(A);
        // Each term's conjugated phase, tabulated once on the task list's offset box (PhaseTable): the walk below asks it per task.
        ivec3_t nLo{0,0,0}, nHi{-1,-1,-1}; bool anyTask=false;
        for (const LMultipletPairTasks& spt : tl) for (const BoxTask& task : spt.tasks) Cover(nLo, nHi, task.n, anyTask);
        std::vector<PhaseTable> phT; phT.reserve(nT);
        for (const auto& t : terms) phT.emplace_back(*t.second, nLo, nHi, true);
        // THE LMultiplet-BLOCKED SCATTER -- now the ONLY route.  Every component pair of ONE LMultiplet pair shares
        // its box walk: offsets, level, geometry, ellipsoid pre-screen and wrap are all LMultiplet properties.
        //
        // THE D-AWARE BOX, resolved across the LMultiplet pair (the design decision, doc/GPWPlan1.md "Round 4"):
        // per component pair the tolerance is still eps/|c_ij| (its own |D| weight), but ONE box must serve
        // the whole LMultiplet pair, so the box is sized from the UNION -- the TIGHTEST eps present, i.e. the
        // LARGEST box -- and each component pair then applies its OWN |val| < eps_ij magnitude screen.  That
        // only ever ADDS sub-eps terms and never drops one, so it keeps the no-cut discipline; the price is
        // that one large-|D| component makes its siblings pay the bigger box.  (Terms a per-component box
        // would have killed WHOLE via the prefactor early-out are instead killed point-by-point -- same
        // result, a little more work.)
        const std::vector<LMultiplet>& lMultiplets=LMultiplets();
        std::vector<std::pair<size_t,size_t>> sprs;
        for (size_t a=0;a<lMultiplets.size();a++) for (size_t b=a;b<lMultiplets.size();b++) sprs.push_back({a,b});
        const bool census=CollocateCensusOn();
        LevelCensus cc(K);                                         // diagnostic only (collocate_census)
        const LevelRoute route{&ecut_L, 0.0, 0.0, relFieldSharp, nullptr}; // each primitive pair on its own level (PrimitivePairLevel)
        // THE SET-PAIR SCATTER (lane S 2026-12-08, ExponentSet note step S3; CP2K's set-pair task list).  The unit of work is a GROUP of
        // LMultiplet pairs sharing one pair of ExponentSets (\c SetPairTaskGroups): the same box tasks, the same contraction-pair level, the
        // same primitive pairs.  Per task each member is screened exactly as a lone LMultiplet pair was (its D weights, its plan, its kept
        // component pairs); then ONE cube per primitive pair carries every member, its polynomial the members' weighted polynomials
        // summed (\c AddMemberPoly, each times its g_ip g_jp) on the BARE product Gaussian.  Its box is sized at the TIGHTEST member
        // tolerance: the union rule this loop already applied across one LMultiplet pair's component pairs, extended to the set (a member with
        // a large |D| makes its set-siblings pay its box; that only ADDS sub-eps terms, never drops one).  A member the separable kernel
        // cannot take (l_p >= kMaxPoly, or the reference-walk route) still walks alone at its own tolerance.
        struct ScatterMember   // one LMultiplet pair of the group, as the per-LMultiplet-pair scatter prepared it
        {
            const LMultiplet* si=nullptr; const LMultiplet* sj=nullptr;
            size_t sp=0, nIs=0, nJs=0;
            std::vector<size_t> want;                                   // encoded i*nn+j
            rmat_t cij, cw;                                             // the screening weight and its scatter-weight twin (see below)
            std::vector<double> wd;                                     // this task's kept weights, row-major nIs x nJs (the cube's input)
            int lp=0; bool cube=false, active=false;
            rvec_t gi, gj;                                              // the two radials' (normalization-folded) contraction coefficients
        };
        const SetPairGroups& spg=SetPairTaskGroups(A);
        const std::optional<CP2KList> cp2kList = CP2KTaskListOn() ? std::optional<CP2KList>(CP2KList{CP2KTaskListRadii(), itsPGTol.cp2kTaskList.epsRhoRspace})
                                                                   : std::nullopt;
        const CP2KList* cp2k = cp2kList ? &*cp2kList : nullptr;   // CP2K's task list (GPWTolerances::CP2KTaskList), else qchem's
        auto scatterGroup=[&](size_t g, size_t t0, size_t t1, std::vector<rvec_t>& dst)   // the group's box tasks [t0, t1)
        {
            const std::vector<size_t>& mem=spg.members[g];
            std::vector<ScatterMember> M(mem.size());
            size_t L=0, m0=mem.size();
            for (size_t k=0;k<mem.size();k++)
            {
                ScatterMember& m=M[k];
                m.sp=mem[k];
                m.si=&lMultiplets[sprs[m.sp].first]; m.sj=&lMultiplets[sprs[m.sp].second];
                const LMultiplet& si=*m.si; const LMultiplet& sj=*m.sj;
                // The component pairs of this LMultiplet pair with a live D and (under a fold) a representative edge.
                for (size_t i=si.begin;i<si.end;i++)
                    for (size_t j=std::max(i,sj.begin);j<sj.end;j++)
                    {
                        if (sf) { const PairEdge& pe=sf->pairs[i*nn+j];
                                  if (pe.dead || pe.rep!=int(i*nn+j)) continue; }
                        bool live=false;                                // a pair any term carries
                        for (size_t t=0;t<nT && !live;t++) live=(sf ? Dsym[t][i*nn+j] : dcmplx((*terms[t].first)(i,j)))!=dcmplx(0.0);
                        if (!live) continue;
                        m.want.push_back(i*nn+j);
                    }
                if (m.want.empty()) continue;
                // The level is an LMultiplet-pair property (PairLevel reads the shared radial's MaxExponent), and so a SET-pair property: the
                // members share their exponents.
                const size_t Lm=PairLevel(si.begin,sj.begin,ecut_L,0.0,0.0,relFieldSharp);
#ifndef NDEBUG
                for (size_t key : m.want)
                    assert(Lm==PairLevel(key/nn,key%nn,ecut_L,0.0,0.0,relFieldSharp)
                           && "the pair->level assignment must be an LMultiplet-pair property");
#endif
                if (m0==mem.size()) { m0=k; L=Lm; }
                else if (Lm!=L) throw std::logic_error("CollocateDensity: two LMultiplet pairs of one set pair route to different levels");
                m.nIs=si.end-si.begin; m.nJs=sj.end-sj.begin;
                m.cij=rmat_t(m.nIs,m.nJs,0.0); m.cw=rmat_t(m.nIs,m.nJs,0.0);
                m.wd.assign(m.nIs*m.nJs,0.0);
                int li=0, lj=0;
                for (size_t a=0;a<m.nIs;a++) li=std::max(li, pols[si.begin+a].GetTotalL());
                for (size_t b=0;b<m.nJs;b++) lj=std::max(lj, pols[sj.begin+b].GetTotalL());
                m.lp=li+lj;
                m.cube=UseContractCube() && m.lp<kMaxPoly;
                m.gi=radials[si.begin]->GetCoeffs(); m.gj=radials[sj.begin]->GetCoeffs();
            }
            if (m0==mem.size()) return;
            // The shared geometry: any member's radials stand for the set pair's (same centres, same exponents).
            const size_t i0=M[m0].si->begin, j0=M[m0].sj->begin;
            const rvec_t ei=radials[i0]->GetExponents(), ej=radials[j0]->GetExponents();
            const rvec3_t Ri=radials[i0]->GetCenter(), Rj0=radials[j0]->GetCenter();
            std::vector<size_t> here, iaHere, jbHere;                   // a walking member's kept pairs (see the walk below)
            std::vector<double> cwHere;
            std::vector<dcmplx> phs(nT);                                // each term's offset phase at the task, filled per task
            ScreenPlan plan;
            const size_t sA = cp2k ? cp2k->R.setOfLMultiplet[sprs[mem[m0]].first]  : 0;   // CP2K's set radii (its task list only)
            const size_t sB = cp2k ? cp2k->R.setOfLMultiplet[sprs[mem[m0]].second] : 0;
            const std::vector<BoxTask>& tasks=tl[mem[m0]].tasks;       // every member's (SetPairTaskGroups checked it)
            for (size_t it=t0; it<std::min(t1, tasks.size()); it++)    // the hoisted geometry (see BoxTasks)
            {
                const BoxTask& task=tasks[it];
                const ivec3_t& n=task.n; const rvec3_t& Roff=task.Roff;
                const double pf=task.pf;                                 // screen (1), shared by the set pair
                // ONE phase query per TASK: the offset phase is a property of n (bit-identical to asking per component pair).
                for (size_t t=0;t<nT;t++) phs[t]=phT[t](n);
                double epsSet=0.0; int lpSet=0; bool anyCube=false;
                for (ScatterMember& m : M)
                {
                    m.active=false;
                    if (m.want.empty()) continue;
                    const LMultiplet& si=*m.si; const LMultiplet& sj=*m.sj;
                    m.cij.reset(); m.cw.reset();
                    for (size_t key : m.want)
                    {
                        const size_t i=key/nn, j=key%nn;
                        double wm=1.0;
                        if (sf)
                        {
                            const auto& mm=sf->offMult[key];
                            const auto it=mm.find(OffKey(n));
                            assert(it!=mm.end());
                            if (it==mm.end() || it->second==0) continue;    // member offset: its rep carries it
                            wm=double(sf->pairs[key].pairMult)*double(it->second);
                        }
                        double c=0.0;                                       // P_ij(R): the blocks' coefficients summed
                        for (size_t t=0;t<nT;t++)
                        {
                            const dcmplx Dij = sf ? Dsym[t][key] : dcmplx((*terms[t].first)(i,j));   // T3.5: the orbit-projected D
                            c+=((i==j)?1.0:2.0)*std::real(Dij*phs[t]);
                        }
                        // MEMBER rule: the SCREEN sees |c|, never |c*wm|, so the reduced box matches every orbit member's.  The scatter
                        // still gets c*wm.  (c==0 leaves the slot at 0 = "absent", which is what every screener reads it as.)
                        m.cij(i-si.begin, j-sj.begin)=c;
                        m.cw (i-si.begin, j-sj.begin)=c*wm;
                    }
                    // ⇦ THE SEAM (doc/OldPlans/ScreeningPlan.md).  Which tolerance sizes this box, and which terms ride it, is the
                    // screener's business -- including the UNION rule.  The walk below does not know which rule answered.  CP2K's task list
                    // consults no screener: every component rides, and the cubes below are sized from geometry alone.
                    if (!cp2k) screener.Screen(n,pf,m.cij,plan);
                    const bool dead = !cp2k && plan.Dead();
                    if (census) { std::lock_guard<std::mutex> lk(cc.m); cc.tasks++; if (dead) cc.dead++; }
                    if (dead) continue;
                    const double epsUnion = cp2k ? cp2k->epsRho : plan.Tolerance();
                    auto keeps=[&](size_t a, size_t b){ return cp2k ? true : plan.Keeps(a,b); };
                    if (census) CensusTask(cc,si.begin,sj.begin,Roff,A,N_L,route,L,epsUnion);
                    if (m.cube)
                    {
                        // THE SEPARABLE-CONTRACTION ROUTE (doc/CollocationRewritePlan.md step 5): the member's kept weights ride the
                        // set-pair cube below.  No per-component |v|<eps_ij screen: the box is sized by the union, so that test never
                        // shrank the walk, it only declined to accumulate a value already computed (plan step 3).
                        std::fill(m.wd.begin(), m.wd.end(), 0.0);
                        bool kept=false;
                        for (size_t key : m.want)
                        {
                            const size_t a=key/nn-si.begin, b=key%nn-sj.begin;
                            if (!keeps(a,b)) continue;
                            m.wd[a*m.nJs+b]=m.cw(a,b); kept=true;
                        }
                        assert(kept && "a live plan must keep at least one term");
                        if (!kept) continue;
                        m.active=true;
                        epsSet = anyCube ? std::min(epsSet,epsUnion) : epsUnion;
                        lpSet=std::max(lpSet,m.lp); anyCube=true;
                        continue;
                    }
                    // THE REFERENCE WALK, this member alone at its own tolerance (l_p beyond the tensor extent, or the walk route).
                    // ⛔ NO PER-COMPONENT |v| SCREEN (2026-08-27, plan step 7): dropping it is what makes the walk and the contracted cube
                    // truncate IDENTICALLY, which keeps collocate/integrate an EXACT ADJOINT on either route; a component pair's own
                    // tolerance survives ONLY inside the screener, as the input to the union (doc/OldPlans/ScreeningPlan.md).
                    if (census) { std::lock_guard<std::mutex> lk(cc.m); cc.walks++; }
                    here.clear(); cwHere.clear(); iaHere.clear(); jbHere.clear();
                    for (size_t key : m.want)
                    {
                        const size_t a=key/nn-si.begin, b=key%nn-sj.begin;
                        if (!keeps(a,b)) continue;
                        here.push_back(key); cwHere.push_back(m.cw(a,b));
                        iaHere.push_back(a); jbHere.push_back(b);
                    }
                    assert(!here.empty() && "a live plan must keep at least one term");
                    ForPrimitivePairBoxes<false>(si.begin,m.nIs,sj.begin,m.nJs,Roff,A,N_L,route,L,epsUnion,
                                    [&](size_t Lp, size_t idx, const double* fI, const double* fJ)
                    {
                        rvec_t& rp=dst[Lp];
                        for (size_t k=0;k<here.size();k++) rp[idx]+=cwHere[k]*fI[iaHere[k]]*fJ[jbHere[k]];
                    }, census ? &cc : nullptr);
                }
                if (!anyCube) continue;
                // THE SET-PAIR CUBES: one per primitive pair, on its OWN level (PrimitivePairLevel), every active member summed in.
                const int setDeg=PairDegree(M[m0].si->begin, M[m0].sj->begin);   // a set-pair property (RoutingDegrees)
                const rvec3_t Rj=Rj0+Roff;
                const double dAB=norm(Ri-Rj);
                for (size_t ip=0;ip<ei.size();ip++)
                    for (size_t jp=0;jp<ej.size();jp++)
                    {
                        const size_t Lp=PrimitivePairLevel(route, L, ei[ip], ej[jp], setDeg);
                        BoxGeom bg;
                        if (cp2k)   // CP2K: the pair if its primitives' radii reach (task_list_inner_loop), the cube at EPS_RHO (compute_pgf_properties)
                        {
                            if (cp2k->R.rpgf[sA][ip]+cp2k->R.rpgf[sB][jp]<dAB) continue;
                            bg=CP2KPairBox(*cp2k, sA, sB, ei[ip], Ri, ej[jp], Rj, A, N_L[Lp]);
                        }
                        else bg=MakeBoxGeomFor(ei[ip], Ri, ej[jp], Rj, A, N_L[Lp], epsSet);
                        if (!bg.live) continue;
                        PairPoly q=PrimPairGaussian(ei[ip], Ri, ej[jp], Rj, lpSet);
                        for (const ScatterMember& m : M)
                            if (m.active) AddMemberPoly(q, m.si->begin, m.nIs, m.sj->begin, m.nJs, m.wd.data(), m.gi[ip]*m.gj[jp]);
                        ContractCube(bg, q, N_L[Lp], dst[Lp]);
                        if (census)   // the level its own exponent asks for, by the rule itself (not PrimitivePairLevel)
                            cc.Walked(Lp, ecut_L[Lp]>ecut_L[RouteLevel(route, ei[ip]+ej[jp], setDeg)], BoxPoints(bg));
                    }
            }
        };
        // THE FIXED PARTITION (lane S 2026-12-19, OpenWork §4 G9; it replaces the per-thread round-robin of whole set-pair groups, which
        // the census found serialising on LiCoO2 k222: a few groups, one dominant, ~4 of 12 cores).  The work unit is a CHUNK of one
        // group's box tasks (at most kScatterTasksPerUnit), the units listed in the groups' longest-first order; unit u goes to accumulator
        // BIN u % kScatterBins, a bin runs its units in list order on ONE thread (bins are handed to threads dynamically), and the bins
        // are folded into rho in INDEX order.  Neither the units nor the bins depend on the thread count, so rho is BIT-IDENTICAL at any
        // thread count, the serial run included (it walks the same bins); the price was one roundoff move against the old serial order.
        // (History: until 2026-10-30 a dynamic schedule folded per-thread accumulators in arrival order, a run-to-run change at a fixed
        // thread count; then a fixed round-robin of whole groups per thread, deterministic per count but not across counts.)
        const std::vector<ScatterUnit> units=ScatterUnits(spg, tl);
        const size_t nbin=std::min(kScatterBins, units.size());
        std::vector<std::vector<rvec_t>> bins(nbin, std::vector<rvec_t>(K));
        auto runBin=[&](size_t c)
        {
            std::vector<rvec_t>& mine=bins[c];
            for (size_t l=0;l<K;l++) mine[l]=rvec_t(rho[l].size(),0.0);
            for (size_t u=c;u<units.size();u+=nbin) scatterGroup(units[u].group, units[u].t0, units[u].t1, mine);
        };
        RunBins(nbin, runBin);
        if (census) ReportCollocationCensus(cc,N_L);
        for (size_t c=0;c<nbin;c++)
            for (size_t l=0;l<K;l++)
                for (size_t g=0, m=rho[l].size(); g<m; g++) rho[l][g]+=bins[c][l][g];
        return rho;
    }
    //! The scatter's and gather's fixed work unit: box tasks [t0, t1) of set-pair group \a group (see CollocateDensityFolded).
    struct ScatterUnit { size_t group, t0, t1; };
    //! CALIBRATION-FREE PARTITION CONSTANTS (lane S 2026-12-19): they fix the summation order, never a number's accuracy.  32 box tasks a unit
    //! keeps the per-unit member preparation (O(components^2)) small beside the unit's cubes and splits a typical group (GPW_UT's two-Si
    //! cell: ~56 tasks a pair) into several units; 32 scatter bins load-balance 8-16 threads (two to four bins each) at 32 accumulator
    //! copies of the level grids (1.4 MB each on LiCoO2 k222 DZVP).  The gather needs no bins: each unit keeps its own partial sums.
    static constexpr size_t kScatterTasksPerUnit=32, kScatterBins=32;
    static std::vector<ScatterUnit> ScatterUnits(const SetPairGroups& spg, const std::vector<LMultipletPairTasks>& tl)
    {
        std::vector<ScatterUnit> u;
        for (size_t g : spg.order)                                    // longest first, so the round-robin bins get one of each size class
        {
            const size_t nt=tl[spg.members[g].front()].tasks.size();
            for (size_t t0=0; t0<nt; t0+=kScatterTasksPerUnit) u.push_back({g, t0, std::min(nt, t0+kScatterTasksPerUnit)});
        }
        return u;
    }
    //! Run \a f(c) for every bin c in [0, n): bins to threads dynamically (each bin on one thread), in order when serial.  The FIRST
    //! worker exception is rethrown after the region (an exception escaping an OpenMP construct is std::terminate).
    template <class F> static void RunBins(size_t n, F&& f)
    {
#ifdef QCHEM_OPENMP
        if (const int nthreads=PairThreads(); nthreads>1 && n>1)
        {
            std::exception_ptr firstEx;
            #pragma omp parallel for schedule(dynamic,1) num_threads(nthreads)
            for (size_t c=0;c<n;c++)
            {
                try { f(c); }
                catch (...)
                {
                    #pragma omp critical (gpw_pair_throw)
                    if (!firstEx) firstEx=std::current_exception();
                }
            }
            if (firstEx) std::rethrow_exception(firstEx);
            return;
        }
#endif
        for (size_t c=0;c<n;c++) f(c);
    }
    //! \brief A k-phase TABULATED on a bounding box of lattice offsets (lane A 2026-11-22).  The phase is a std::function (an exp per call), and a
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
    static void Cover(ivec3_t& lo, ivec3_t& hi, const ivec3_t& n, bool& any)
    {
        if (!any) { lo=n; hi=n; any=true; return; }
        lo=ivec3_t(std::min(lo.x,n.x), std::min(lo.y,n.y), std::min(lo.z,n.z));
        hi=ivec3_t(std::max(hi.x,n.x), std::max(hi.y,n.y), std::max(hi.z,n.z));
    }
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
                   double absRelCutoff, double relFieldSharp) const
    {
        if (m.absRelCutoff!=absRelCutoff || m.relFieldSharp!=relFieldSharp
         || m.ecut_L!=ecut_L || m.N_L.size()!=N_L.size()) return false;
        for (size_t l=0;l<N_L.size();l++)
            if (m.N_L[l].x!=N_L[l].x || m.N_L[l].y!=N_L[l].y || m.N_L[l].z!=N_L[l].z) return false;
        return true;
    }
    static bool SameField(const std::vector<rvec_t>& a, const std::vector<rvec_t>& b)
    {
        if (a.size()!=b.size()) return false;
        for (size_t l=0;l<a.size();l++)
        {
            if (a[l].size()!=b[l].size()) return false;
            for (size_t k=0, m=a[l].size(); k<m; k++) if (a[l][k]!=b[l][k]) return false;   // exact, not blaze equal
        }
        return true;
    }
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
    static bool IntegrateCensus()
    { static const bool b=qchem::Diagnostics::Enabled("integrate_census"); return b; }
    //! FNV-1a over the raw bit patterns.  A diagnostic: a collision mislabels one line of a report and
    //! changes no result, which is why this is not the exact compare IntegrateMemo::SameField uses.
    static size_t BitHash(size_t h, double v)
    {
        unsigned long long b=0; std::memcpy(&b,&v,sizeof(b));
        for (int k=0;k<8;k++) { h^=size_t((b>>(8*k))&0xff); h*=1099511628211ull; }
        return h;
    }
    static size_t FieldHash(const std::vector<rvec_t>& V_L)
    {
        size_t h=1469598103934665603ull;
        for (const rvec_t& v : V_L) { h=BitHash(h,double(v.size())); for (double x : v) h=BitHash(h,x); }
        return h;
    }
    size_t ScreenHash(const chmat_t* screenD) const
    {
        if (!screenD) return 0;
        size_t h=1469598103934665603ull;
        for (size_t i=0;i<screenD->rows();i++)
            for (size_t j=i;j<screenD->columns();j++) h=BitHash(h,std::abs(dcmplx((*screenD)(i,j))));
        return h;
    }
    //! Classify this call against the recent history and charge the matching ledger bucket (the ledger's
    //! [xN] IS the census).  Keeps the last 32 (field, screen) hashes -- more than an SCF iteration's worth.
    void CensusIntegrateCall(const std::vector<rvec_t>& V_L, const chmat_t* screenD) const
    {
        const size_t fh=FieldHash(V_L), sh=ScreenHash(screenD);
        std::lock_guard<std::mutex> lock(itsIntegrateMemosLock.m);   // a diagnostic, but reached from concurrent blocks too
        bool sameBoth=false, sameField=false;
        for (const auto& [f,c] : itsFieldHistory)
            if (f==fh) { sameField=true; if (c==sh) { sameBoth=true; break; } }
        qchem::report::Timed t(sameBoth  ? "census: h field REPEAT (V and screen seen)"
                             : sameField ? "census: h field REPEAT (V only -- screen widened)"
                                         : "census: h field NEW");
        itsFieldHistory.emplace_back(fh,sh);
        if (itsFieldHistory.size()>32) itsFieldHistory.erase(itsFieldHistory.begin());
    }
    // Integrate-back (the collocation ADJOINT): h_ij = <chi_i^k|V|chi_j^k> = Sum_R e^{+ik.R} w_l Sum_box
    // chi_i chi_j^R V, over the SAME screened offsets + compact boxes + wrap + level assignment as collocation
    // -> exact adjoint (Integral rho.V == Tr(D h) to machine precision, variational).  The offset phase here is
    // the DIRECT e^{+ik.R} (the Bloch law on the ket image; conjugate of the density side's weight -- the same
    // +/- pairing as the KB projector's conj(phase), doc/GPWPlan.md complex-k fix).  Hermitian; real at Gamma.
    // Only V is sampled (weighted by the analytic Gaussians), never the sharp orbital product.
    //! \a screenD: OPTIONAL density-magnitude screen (the D-AWARE ACTIVE SET).  When supplied, each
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
                               std::shared_ptr<const IntegrateMemo>* memoOut=nullptr) const   // IntegratePotentialTrace: the memo, not h
    {
        [[maybe_unused]] const size_t K=N_L.size();   // read only by the assert (NDEBUG)
        assert(K>0 && ecut_L.size()==K && V_L.size()==K);
        assert(screener.Floor()>=kDensityEps() && "the box task list is a superset only at or above its floor");
        const size_t nn=size();
        // The collocation's sibling per-iteration bucket -- charged ONLY on the density-rule path (the KS
        // field, once per k-block per iteration).  The STATIC sharp-field sweeps (local PP, \a staticField
        // or a kappa rule) stay uncharged on purpose: they already sit inside their own named setup buckets
        // (setup: local-PP LONG/SHORT, separable PP), and an exclusive child here would hollow those out.
        std::optional<qchem::report::Timed> timer;
        if (absRelCutoff==0.0 && !staticField)
        {
            timer.emplace("scf: integrate-back (pair gather)");
            if (IntegrateCensus()) CensusIntegrateCall(V_L, screenD);
        }
        chmat_t h(size());
        // T3 route (b) (§6b): the reduced gather runs only on the per-iteration density-rule path (the
        // static sharp-field sweeps and explicit-level calls keep their own machinery, incl. T1).  It
        // bypasses the memo like the screened calls: the reduced sweep is cheap by construction.
        const StreamFold* sf = (absRelCutoff==0.0 && !staticField) ? fold : nullptr;
        const bool memoize = (screenD==nullptr && !sf);
        // T3.5: under a fold the D-aware screen must be ORBIT-INVARIANT (every member of a pair orbit
        // truncated the same way, since one representative now stands for all of them) -- the orbit MAX of
        // the screen magnitude.  See FoldScreenMax for why this is NOT the signed FoldProjectedD.
        const std::vector<double> Dscreen = (sf && screenD) ? FoldScreenMax(*screenD, sf) : std::vector<double>{};
        // Memo hit: the per-offset reductions are already computed for this exact field -- contract phases only.
        // The lookup takes the lock and HOLDS the entry (shared_ptr), so a concurrent block's eviction cannot free it
        // mid-contraction (OOD V1.41 / doc/KAxisPlan.md P2: the k-blocks of one Fock loop share this basis).
        std::shared_ptr<const IntegrateMemo> hit;
        if (memoize)
        {
            std::lock_guard<std::mutex> lock(itsIntegrateMemosLock.m);
            for (const auto& m : itsIntegrateMemos)
                if (SameShape(*m,N_L,ecut_L,absRelCutoff,relFieldSharp) && SameField(m->V_L,V_L)) {hit=m; break;}
        }
        if (memoOut && !memoize) throw std::logic_error("IntegratePotential: a memo was asked of a screened or stream-folded gather (it keeps none)");
        if (hit && memoOut) { *memoOut=hit; return chmat_t(); }   // the trace contracts the memo itself
        if (hit)
        {
            // Contract phases only.  The phase is a k-dependent std::function (an exp per call); a pair's offsets repeat across
            // every pair, so tabulate it ONCE on the offsets' bounding box (lane A 2026-11-22: per (pair, offset) it cost ~0.6 s a
            // hit on NaF q9 k222, x7 per field).  Same phase values, same summation order: still bit-identical to recomputation.
            qchem::report::Timed replay("scf: integrate-back memo replay (phase contraction)");
            const IntegrateMemo& m=*hit;
            const PhaseTable at(phase, m.nLo, m.nHi, false);
            for (auto i:indices()) for (auto j:indices(i))
            {
                const PairB& pb=m.B[i*nn+j];
                const double w=A.GetCellVolume()/double(V_L[pb.level].size());
                dcmplx s(0.0);
                for (const auto& [n,b] : pb.nb) s+=at(n)*b;
                s*=w;
                h(i,j) = (i==j) ? dcmplx(std::real(s),0.0) : s;
            }
            return h;
        }
        // Miss: evaluate every (LMultiplet pair, offset) task live, recording B for the next caller.  There is
        // no value cache any more (plan step 7) -- the TASK LIST supplies the geometry and the contraction
        // kernel supplies the arithmetic, in both directions.
        const std::vector<LMultipletPairTasks>& tl=BoxTasks(A);
        // A miss builds into a PRIVATE memo, published (under the lock, evicting the oldest) only once complete -- so no
        // reader ever sees a half-built one, and a throw mid-sweep leaves nothing behind.  Two blocks missing on the same
        // field concurrently both build it (correct, duplicated work); the SCF's Fock loop avoids that by assembling its
        // first block alone (Blocked_WF::AssembleFock).
        std::shared_ptr<IntegrateMemo> built;
        IntegrateMemo* memo=nullptr;
        auto publish=[&]()
        {
            if (!built) return;
            bool any=false;                                  // the offsets' bounding box, for the hit's phase table
            for (const PairB& pb : built->B) for (const auto& nb : pb.nb) Cover(built->nLo, built->nHi, nb.first, any);
            std::lock_guard<std::mutex> lock(itsIntegrateMemosLock.m);
            if (itsIntegrateMemos.size()>=kMaxIntegrateMemos) itsIntegrateMemos.erase(itsIntegrateMemos.begin());
            itsIntegrateMemos.push_back(std::move(built));
        };
        if (memoize)
        {
            built=std::make_shared<IntegrateMemo>();
            memo=built.get();
            memo->N_L=N_L; memo->ecut_L=ecut_L; memo->absRelCutoff=absRelCutoff;
            memo->relFieldSharp=relFieldSharp; memo->V_L=V_L;
            memo->B.resize(nn*nn);
        }
        // The LMultiplet-BLOCKED gather -- the exact mirror of `scatterGroup`, and now the ONLY route.  It serves
        // both the per-iteration density path and the STATIC SHARP-FIELD sweeps (MakeLocalPP's kappa rule,
        // the static-field V_loc ball): every pair of an LMultiplet pair shares one box walk.  The D-aware
        // box resolves as the UNION of the component pairs' tolerances, exactly as on the density side, and
        // NEITHER side applies a per-component |v| screen on top of it -- which is what keeps collocate and
        // integrate on the SAME active set, hence exact adjoints (see the note in `scatterGroup`).
        // Each pair's h(i,j) and memo slot are written by the serial per-group FOLD below (the units only fill their own partial sums).
        const std::vector<LMultiplet>& lMultiplets=LMultiplets();
        std::vector<std::pair<size_t,size_t>> sprs;
        for (size_t a=0;a<lMultiplets.size();a++) for (size_t b=a;b<lMultiplets.size();b++) sprs.push_back({a,b});
        const LevelRoute route{&ecut_L, absRelCutoff, fieldSharpness, relFieldSharp, staticField};   // as the collocation's
        const std::vector<size_t> sizes=LevelSizes(V_L);
        const bool census=CollocateCensusOn();
        LevelCensus cc(N_L.size());                                          // diagnostic only (collocate_census)
        // THE SET-PAIR GATHER, the exact mirror of the set-pair scatter (\c SetPairTaskGroups; lane S 2026-12-08): per task each member is
        // screened as a lone LMultiplet pair was, then ONE cube per primitive pair is gathered on the BARE product Gaussian (degree = the active
        // members' highest l_p) and EVERY member reads its component pairs out of the one moment table (\c PairsFromMoments, times its
        // g_ip g_jp and the level weight), at the tightest member tolerance -- the scatter's box, so the two stay exact adjoints.  On the
        // KS path (no screenD) every member presents the same unit weight, so they share one tolerance and the box is each member's own:
        // the gather pullback's per-LMultiplet-pair jet walk (\c IntegratePotentialPullbackFolded) stays the derivative of this sum.
        struct GatherMember
        {
            const LMultiplet* si=nullptr; const LMultiplet* sj=nullptr;
            size_t nIs=0, nJs=0;
            std::vector<size_t> want, slotOf;                           // encoded i*nn+j; slot -> want index
            rmat_t cij, wmB;                                            // the screening MAGNITUDE and the fold multiplicities
            std::vector<size_t> here, iaHere, jbHere;                   // this task's kept pairs (want index, component-local slots)
            std::vector<double> wmHere, bHere;
            int lp=0; bool cube=false, active=false;
            rvec_t gi, gj;
            std::vector<std::vector<std::pair<ivec3_t,double>>> nb;     // this UNIT's memo rows per wanted pair, in task order (memo only)
            std::vector<std::vector<dcmplx>> terms;                     // this UNIT's terms phase(n) wm b per wanted pair, in task order
        };
        // One work unit's result (a box-task chunk of one group; see ScatterUnit): its members' partial sums and memo rows, folded into h
        // and the memo per group in unit order after the parallel region.
        struct GatherUnit { std::vector<GatherMember> M; size_t level=0; bool live=false; };
        const SetPairGroups& spg=SetPairTaskGroups(A);
        // CP2K's task list on the KS gather only (the scatter's twin, so the two stay adjoints); a static sharp-field sweep keeps qchem's
        const bool cp2kHere = CP2KTaskListOn() && absRelCutoff==0.0 && !staticField;
        const std::optional<CP2KList> cp2kList = cp2kHere ? std::optional<CP2KList>(CP2KList{CP2KTaskListRadii(), itsPGTol.cp2kTaskList.epsRhoRspace})
                                                          : std::nullopt;
        const CP2KList* cp2k = cp2kList ? &*cp2kList : nullptr;
        auto integrateGroup=[&](size_t g, size_t t0, size_t t1, GatherUnit& U)   // the group's box tasks [t0, t1), into U
        {
            const std::vector<size_t>& mem=spg.members[g];
            std::vector<GatherMember> M(mem.size());
            size_t l=0, m0=mem.size();
            for (size_t k=0;k<mem.size();k++)
            {
                GatherMember& m=M[k];
                m.si=&lMultiplets[sprs[mem[k]].first]; m.sj=&lMultiplets[sprs[mem[k]].second];
                const LMultiplet& si=*m.si; const LMultiplet& sj=*m.sj;
                for (size_t i=si.begin;i<si.end;i++)
                    for (size_t j=std::max(i,sj.begin);j<sj.end;j++)
                    {
                        if (sf) { const PairEdge& pe=sf->pairs[i*nn+j];
                                  if (pe.dead || pe.rep!=int(i*nn+j)) continue; }
                        m.want.push_back(i*nn+j);
                    }
                if (m.want.empty()) continue;
                // The contraction pair's level (its most compact primitives) under either rule: a set-pair property (shared exponents);
                // each primitive pair then takes its own (PrimitivePairLevel), weighted to this level (LevelWeightRatio).
                const size_t i0=m.want.front()/nn, j0=m.want.front()%nn;
                const size_t lm=ContractionPairLevel(route, i0, j0);
#ifndef NDEBUG
                for (size_t key : m.want)                            // every component pair must agree on it
                    assert(lm==ContractionPairLevel(route, key/nn, key%nn) && "the pair->level assignment must be a contraction-pair property");
#endif
                if (m0==mem.size()) { m0=k; l=lm; }
                else if (lm!=l) throw std::logic_error("IntegratePotential: two LMultiplet pairs of one set pair route to different levels");
                m.nIs=si.end-si.begin; m.nJs=sj.end-sj.begin;
                m.terms.assign(m.want.size(), {});
                if (memo) m.nb.assign(m.want.size(), {});
                m.cij=rmat_t(m.nIs,m.nJs,0.0); m.wmB=rmat_t(m.nIs,m.nJs,0.0);
                m.slotOf.assign(m.nIs*m.nJs,0);
                for (size_t q=0;q<m.want.size();q++)
                    m.slotOf[(m.want[q]/nn-si.begin)*m.nJs + (m.want[q]%nn-sj.begin)]=q;
                int li=0, lj=0;
                for (size_t a=0;a<m.nIs;a++) li=std::max(li, pols[si.begin+a].GetTotalL());
                for (size_t b=0;b<m.nJs;b++) lj=std::max(lj, pols[sj.begin+b].GetTotalL());
                m.lp=li+lj;
                m.cube=UseContractCube() && m.lp<kMaxPoly;
                m.gi=radials[si.begin]->GetCoeffs(); m.gj=radials[sj.begin]->GetCoeffs();
            }
            if (m0==mem.size()) return;
            const size_t i0=M[m0].si->begin, j0=M[m0].sj->begin;
            const size_t sA = cp2k ? cp2k->R.setOfLMultiplet[sprs[mem[m0]].first]  : 0;   // CP2K's set radii (its task list only)
            const size_t sB = cp2k ? cp2k->R.setOfLMultiplet[sprs[mem[m0]].second] : 0;
            const rvec_t ei=radials[i0]->GetExponents(), ej=radials[j0]->GetExponents();
            const rvec3_t Ri=radials[i0]->GetCenter(), Rj0=radials[j0]->GetCenter();
            ScreenPlan plan;
            MomentCube Mc;
            double bAll[kMaxLMultiplet*kMaxLMultiplet];
            // A member's task result: the memo row and its phase-weighted sum (each member writes only its own pairs).
            auto finish=[&](GatherMember& m, const ivec3_t& n)
            {
                for (size_t q=0;q<m.here.size();q++)
                {
                    if (memo) m.nb[m.here[q]].emplace_back(n,m.bHere[q]);
                    m.terms[m.here[q]].push_back(phase(n)*(m.wmHere[q]*m.bHere[q]));
                }
            };
            const std::vector<BoxTask>& gtasks=tl[mem[m0]].tasks;      // every member's (SetPairTaskGroups checked it)
            for (size_t it=t0; it<std::min(t1, gtasks.size()); it++)
            {
                const BoxTask& task=gtasks[it];
                const ivec3_t& n=task.n; const rvec3_t& Roff=task.Roff;
                const double pf=task.pf;                                 // screen (1), shared by the set pair
                double epsSet=0.0; int lpSet=0; bool anyCube=false;
                for (GatherMember& m : M)
                {
                    m.active=false;
                    if (m.want.empty()) continue;
                    const LMultiplet& si=*m.si; const LMultiplet& sj=*m.sj;
                    m.cij.reset(); m.wmB.reset();
                    for (size_t k=0;k<m.want.size();k++)
                    {
                        const size_t key=m.want[k], i=key/nn, j=key%nn;
                        double wm=1.0;
                        if (sf)
                        {
                            const auto& mm=sf->offMult[key];
                            const auto it=mm.find(OffKey(n));
                            assert(it!=mm.end());
                            if (it==mm.end() || it->second==0) continue;
                            wm=double(it->second);
                        }
                        // ⛔ THE SCREEN IS THE MAGNITUDE |D_ij|, NEVER Re[D conj(phase)]: this direction's term is phase(n)*b, whose size
                        // is |b| however the phase is oriented (the 2026-08-27 shifted-MP defect: Si 2x2x2 came out 4.1 Ha high).  See
                        // LatticeSum1E::IntegratePotential's note on why the two directions hand the screener DIFFERENT weights.  NO
                        // screenD = a UNIT weight, which every rule answers at its floor (the static sharp-field sweeps, the KS gather).
                        const double Dmag = screenD ? ((i==j)?1.0:2.0)
                                                    * (Dscreen.empty() ? ScreenMagnitude(std::abs(dcmplx((*screenD)(i,j))))
                                                                       : Dscreen[key])
                                                    : 1.0;
                        m.cij(i-si.begin, j-sj.begin)=Dmag;
                        m.wmB(i-si.begin, j-sj.begin)=wm;
                    }
                    // ⇦ THE SEAM, the gather's half (doc/OldPlans/ScreeningPlan.md): the collocation's policy object.  CP2K's task list
                    // consults none (the scatter's twin).
                    if (!cp2k) screener.Screen(n,pf,m.cij,plan);
                    if (!cp2k && plan.Dead()) continue;
                    const double epsUnion = cp2k ? cp2k->epsRho : plan.Tolerance();
                    m.here.clear(); m.wmHere.clear(); m.iaHere.clear(); m.jbHere.clear();
                    for (size_t a=0;a<m.nIs;a++)
                        for (size_t b=0;b<m.nJs;b++)
                        {
                            if (!cp2k && !plan.Keeps(a,b)) continue;
                            if (cp2k && m.wmB(a,b)==0.0) continue;   // a pair the fold gives to its representative (the screener's wm==0 rule)
                            m.here.push_back(m.slotOf[a*m.nJs+b]); m.wmHere.push_back(m.wmB(a,b));
                            m.iaHere.push_back(a); m.jbHere.push_back(b);
                        }
                    if (cp2k && m.here.empty()) continue;                  // every pair of this member belongs to another's orbit (fold)
                    assert(!m.here.empty() && "a live plan must keep at least one term");
                    m.bHere.assign(m.here.size(),0.0);
                    if (m.cube)
                    {
                        m.active=true;
                        epsSet = anyCube ? std::min(epsSet,epsUnion) : epsUnion;
                        lpSet=std::max(lpSet,m.lp); anyCube=true;
                        continue;
                    }
                    // THE REFERENCE WALK, this member alone (no per-component |v| screen -- see the scatter).
                    ForPrimitivePairBoxes<false>(si.begin,m.nIs,sj.begin,m.nJs,Roff,A,N_L,route,l,epsUnion,
                                    [&](size_t Lp, size_t idx, const double* fI, const double* fJ)
                    {
                        const double Vv=V_L[Lp][idx]*LevelWeightRatio(sizes, Lp, l);   // the LMultiplet pair level's weight is applied below
                        for (size_t q=0;q<m.here.size();q++) m.bHere[q]+=fI[m.iaHere[q]]*fJ[m.jbHere[q]]*Vv;
                    }, census ? &cc : nullptr);
                    finish(m,n);
                }
                if (!anyCube) continue;
                const int setDeg=PairDegree(i0, j0);   // a set-pair property (RoutingDegrees): the scatter's, so the two stay adjoint
                // THE GATHER, the exact transpose of the scatter (doc/CollocationRewritePlan.md step 6): the same cubes, the same tables,
                // the same chord -- both directions on the SAME kernel flag, or they stop being adjoints (Si's Etot moved 2.4e-7, step 5a).
                const rvec3_t Rj=Rj0+Roff;
                const double dAB=norm(Ri-Rj);
                for (size_t ip=0;ip<ei.size();ip++)
                    for (size_t jp=0;jp<ej.size();jp++)
                    {
                        const size_t Lp=PrimitivePairLevel(route, l, ei[ip], ej[jp], setDeg);
                        BoxGeom bg;
                        if (cp2k)   // the scatter's CP2K cubes, exactly
                        {
                            if (cp2k->R.rpgf[sA][ip]+cp2k->R.rpgf[sB][jp]<dAB) continue;
                            bg=CP2KPairBox(*cp2k, sA, sB, ei[ip], Ri, ej[jp], Rj, A, N_L[Lp]);
                        }
                        else bg=MakeBoxGeomFor(ei[ip], Ri, ej[jp], Rj, A, N_L[Lp], epsSet);
                        if (!bg.live) continue;
                        const double wr=LevelWeightRatio(sizes, Lp, l);
                        if (census) cc.Walked(Lp, (*route.ecut)[Lp]>(*route.ecut)[RouteLevel(route,ei[ip]+ej[jp],setDeg)], BoxPoints(bg));
                        const PairPoly q=PrimPairGaussian(ei[ip], Ri, ej[jp], Rj, lpSet);
                        GridPoly W;
                        GatherCube(bg,q,N_L[Lp],V_L[Lp],W);
                        MomentTable(bg,q,W,lpSet,Mc);
                        for (GatherMember& m : M)
                        {
                            if (!m.active) continue;
                            PairsFromMoments(Mc,q,m.si->begin,m.nIs,m.sj->begin,m.nJs,wr*m.gi[ip]*m.gj[jp],bAll);
                            for (size_t qq=0;qq<m.here.size();qq++) m.bHere[qq]+=bAll[m.iaHere[qq]*m.nJs+m.jbHere[qq]];
                        }
                    }
                for (GatherMember& m : M) if (m.active) finish(m,n);
            }
            U.M=std::move(M); U.level=l; U.live=true;
        };
        // THE FIXED PARTITION (lane S 2026-12-19, OpenWork §4 G9; the scatter's twin, CollocateDensityFolded).  A unit is a chunk of one
        // group's box tasks; it writes only its own GatherUnit (its terms and memo rows), so the units may run on any thread in any
        // order.  The FOLD is serial and per group in unit (= task) order: h_ij = w * (the units' terms summed ONE BY ONE in task order),
        // the memo rows appended in task order -- exactly the whole-group walk's sum and rows, so h is bit-identical to it and to a memo
        // REPLAY (the same terms in the same order: a run where another block built the memo agrees bitwise, the ResponseKernel and
        // RealComplexTerms gates), at every thread count.
        const std::vector<ScatterUnit> units=ScatterUnits(spg, tl);
        std::vector<GatherUnit> res(units.size());
        RunBins(units.size(), [&](size_t u){ integrateGroup(units[u].group, units[u].t0, units[u].t1, res[u]); });
        for (size_t u0=0; u0<units.size(); )
        {
            size_t u1=u0; while (u1<units.size() && units[u1].group==units[u0].group) u1++;   // one group's units, in task order
            const GatherUnit* first=nullptr;
            for (size_t u=u0;u<u1;u++) if (res[u].live) { first=&res[u]; break; }
            if (first)
            {
                const double w=A.GetCellVolume()/double(V_L[first->level].size());
                for (size_t k=0;k<first->M.size();k++)
                {
                    const GatherMember& m0k=first->M[k];
                    for (size_t q=0;q<m0k.want.size();q++)
                    {
                        dcmplx sum(0.0);
                        for (size_t u=u0;u<u1;u++) if (res[u].live) for (const dcmplx& t : res[u].M[k].terms[q]) sum+=t;
                        const size_t key=m0k.want[q], i=key/nn, j=key%nn;
                        const dcmplx sk=sum*w;
                        h(i,j) = (i==j) ? dcmplx(std::real(sk),0.0) : sk;
                        if (memo)
                        {
                            PairB& pb=memo->B[key];
                            pb.level=first->level;
                            for (size_t u=u0;u<u1;u++) if (res[u].live) for (const auto& e : res[u].M[k].nb[q]) pb.nb.push_back(e);
                        }
                    }
                }
            }
            u0=u1;
        }
        // Reduced mode: fill the image pairs from their reps by the representation transform (Hermitian
        // flip = conjugate; at Γ everything is real).  Dead pairs get the projected value 0.
        auto fillImages=[&]()
        {
            if (!sf) return;
            for (auto i:indices()) for (auto j:indices(i))
            {
                const PairEdge& pe=sf->pairs[i*nn+j];
                if (pe.dead) { h(i,j)=dcmplx(0.0); continue; }
                if (pe.rep==int(i*nn+j)) continue;
                const size_t a=size_t(pe.rep)/nn, b=size_t(pe.rep)%nn;
                // h_{i'j'} = zeta h_{ab} (§6b/T3.4); a flipped edge stores the Hermitian twin slot, so it
                // takes the conjugate of the WHOLE product (at Γ zeta is ±1 and conj is the identity).
                dcmplx v = pe.zeta*dcmplx(h(a,b));
                if (pe.flip) v=std::conj(v);
                h(i,j) = (i==j) ? dcmplx(std::real(v),0.0) : v;
            }
        };
        fillImages();
        if (memoOut) *memoOut=built;
        publish();
        if (census) ReportGatherCensus(cc, N_L, staticField ? "staticGatherCensus" : "gatherCensus");
        return h;
    }

    //! \brief THE GATHER'S VALUE AT PAIR WEIGHTS (LatticeCollocation::IntegratePotentialTrace; V-BLOCK-DENSITY-SEAL step 2, user rulings
    //! 2026-12-19): the static-field gather's memo, its \f$B_{ij}(n)\f$, contracted with \f$w_{ij}(n)\f$ in place of the phase.  The same call
    //! as \c IntegratePotential at a unit phase (so a memo hit skips the gather, and a miss builds the memo the next block's gather replays).
    double IntegratePotentialTrace(const std::vector<rvec_t>& V_L, const PairWeights& w, const UnitCell& A,
                                   const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                   const LatticeScreener& screener, double relFieldSharp, const StaticFieldRoute* staticField=nullptr) const
    {
        const size_t nn=size();
        if (w.NumFunctions()!=nn)
            throw std::invalid_argument("IntegratePotentialTrace: pair weights on "+std::to_string(w.NumFunctions())+" functions for "+std::to_string(nn));
        std::shared_ptr<const IntegrateMemo> m;
        (void)IntegratePotential(V_L, [](const ivec3_t&){return dcmplx(1.0);}, A, N_L, ecut_L, screener, 0.0, nullptr, 0.0, relFieldSharp,
                                 staticField, nullptr, &m);
        if (!m) throw std::logic_error("IntegratePotentialTrace: the gather handed back no memo");
        ChunkWeights cw(w);
        double tr=0.0;
        for (const LMultiplet& si : LMultiplets())
            for (const LMultiplet& sj : LMultiplets())
            {
                if (sj.end<=si.begin) continue;   // the upper triangle only
                cw.Begin(si.begin, si.end-si.begin, sj.begin, sj.end-sj.begin);
                for (size_t i=si.begin;i<si.end;i++)
                    for (size_t j=std::max(i,sj.begin);j<sj.end;j++)
                    {
                        const PairB& pb=m->B[i*nn+j];
                        if (pb.nb.empty()) continue;
                        double s=0.0;
                        for (const auto& [n,b] : pb.nb) s+=cw.At(n, i-si.begin, j-sj.begin)*b;
                        tr+=(i==j ? 1.0 : 2.0)*(A.GetCellVolume()/double(V_L[pb.level].size()))*s;
                    }
            }
        return tr;
    }
    //! \brief The (D, phase) terms of a fold as PAIR WEIGHTS (V-BLOCK-DENSITY-SEAL): \f$w_{ij}(n)=\sum_t\mathrm{Re}[\bar D^t_{ij}\varphi_t(n)]\f$,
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
    //! \brief THE PULLBACK OF THE GATHER (GeometryOptimizationPlan §13.2; lane B 2026-11-09; the user's 2026-11-08 pre-approval of a
    //! derivative beside its method): \f$G_A=\partial_{R_A}\,\mathrm{Re}\,\mathrm{Tr}(D\,h[V])\f$ at FIXED level fields \a V_L and FIXED \a D,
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
    void CheckTerms(const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms, const char* who) const
    {
        if (terms.empty()) throw std::invalid_argument(std::string(who)+": no density to pull back");
        for (const auto& t : terms)
            if (t.first->rows()!=size())
                throw std::invalid_argument(std::string(who)+": D is "+std::to_string(t.first->rows())+" square for "+std::to_string(size())+" functions");
    }
    rvec3vec_t IntegratePotentialPullback(const std::vector<rvec_t>& V_L, const chmat_t& D, const cellphase_t& phase, const UnitCell& A,
                                          const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                          const LatticeScreener& screener, double relFieldSharp, const Structure* st,
                                          const StaticFieldRoute* staticField=nullptr) const
    {
        return IntegratePotentialPullbackFolded(V_L, {{&D,&phase}}, A, N_L, ecut_L, screener, relFieldSharp, st, staticField);
    }
    //! \brief THE k-FOLD of \c IntegratePotentialPullback (user ruling 2026-11-22 "yes"): the SUM over several blocks of this basis, each
    //! its own (D, phase), in ONE jet walk -- the pair's weight is \f$\sum_b\mathrm{Re}[\bar D^b_{ij}e^{ik_b\cdot R}]\f$, the walk k-free.  One
    //! term is \c IntegratePotentialPullback bit for bit.
    rvec3vec_t IntegratePotentialPullbackFolded(const std::vector<rvec_t>& V_L, const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                                const UnitCell& A, const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                                const LatticeScreener& screener, double relFieldSharp, const Structure* st,
                                                const StaticFieldRoute* staticField=nullptr) const
    {
        CheckTerms(terms, "IntegratePotentialPullback");
        return IntegratePotentialPullback(V_L, PhasedTermWeights(terms), A, N_L, ecut_L, screener, relFieldSharp, st, staticField);
    }
    //! \brief THE GATHER PULLBACK ON PAIR WEIGHTS (V-BLOCK-DENSITY-SEAL, user rulings 2026-12-19): the walk of
    //! \c IntegratePotentialPullbackFolded with the pair's weight \f$w_{ij}(n)\f$ asked of the density's \a w (one block's
    //! \f$\mathrm{Re}[\bar D_{ij}e^{ik\cdot R_n}]\f$, or a fold's sum), per LMultiplet pair and task: the walk is k-free and D-free.
    rvec3vec_t IntegratePotentialPullback(const std::vector<rvec_t>& V_L, const PairWeights& wts,
                                          const UnitCell& A, const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                          const LatticeScreener& screener, double relFieldSharp, const Structure* st,
                                          const StaticFieldRoute* staticField=nullptr) const
    {
        const size_t K=N_L.size(), nn=size();
        if (K==0 || ecut_L.size()!=K || V_L.size()!=K)
            throw std::invalid_argument("IntegratePotentialPullback: the level fields, grids and cutoffs disagree in count");
        if (wts.NumFunctions()!=nn)
            throw std::invalid_argument("IntegratePotentialPullback: D is "+std::to_string(wts.NumFunctions())+" square for "+std::to_string(nn)+" functions");
        if (!st) throw std::invalid_argument("IntegratePotentialPullback: the pullback needs the structure (the atoms the functions sit on)");
        const std::vector<size_t> atom=ComponentSites(st, "IntegratePotentialPullback");
        size_t nSites=0; st->ForEachSite([&](int, const rvec3_t&, bool){ nSites++; });   // as ComponentSites counts them
        qchem::report::Timed timer("force: gather pullback (jet walk)");
        const std::vector<LMultipletPairTasks>& tl=BoxTasks(A);
        const std::vector<LMultiplet>& lMultiplets=LMultiplets();
        std::vector<std::pair<size_t,size_t>> sprs;   // enumerated exactly as BoxTasks and IntegratePotential do
        for (size_t a=0;a<lMultiplets.size();a++) for (size_t b=a;b<lMultiplets.size();b++) sprs.push_back({a,b});
        const LevelRoute route{&ecut_L, 0.0, 0.0, relFieldSharp, staticField};   // the gather's (PrimitivePairLevel)
        const std::vector<size_t> sizes=LevelSizes(V_L);
        const bool census=CollocateCensusOn();
        LevelCensus cc(N_L.size());                                          // diagnostic only (collocate_census)
        // An LMultiplet sits on ONE site (its functions share a centre), so an LMultiplet pair's pullback is two vectors: on si's site and on sj's.
        std::vector<size_t> lMultipletSite(lMultiplets.size());
        for (size_t s=0;s<lMultiplets.size();s++)
        {
            lMultipletSite[s]=atom[lMultiplets[s].begin];
            for (size_t f=lMultiplets[s].begin; f<lMultiplets[s].end; f++)
                if (atom[f]!=lMultipletSite[s])
                    throw std::logic_error("IntegratePotentialPullback: LMultiplet "+std::to_string(s)+" spans sites "+std::to_string(lMultipletSite[s])
                                           +" and "+std::to_string(atom[f])+"; an LMultiplet's functions share one centre");
        }
        auto pullLMultiplet=[&](size_t sp, rvec3_t& Gi, rvec3_t& Gj)
        {
            const LMultiplet& si=lMultiplets[sprs[sp].first]; const LMultiplet& sj=lMultiplets[sprs[sp].second];
            const size_t nIs=si.end-si.begin, nJs=sj.end-sj.begin;
            const size_t l=ContractionPairLevel(route, si.begin, sj.begin);
            if (l>=K) throw std::invalid_argument("IntegratePotentialPullback: a pair's level is past the ladder");
            const rvec_t& V=V_L[l];
            const double  w=A.GetCellVolume()/double(V.size());
            rmat_t cij(nIs,nJs,0.0);   // the unit weight IntegratePotential presents with no screenD, on the pairs it gathers (j >= i)
            for (size_t a=0;a<nIs;a++) for (size_t b=0;b<nJs;b++) if (sj.begin+b>=si.begin+a) cij(a,b)=1.0;
            ScreenPlan plan;
            std::vector<size_t> ia, jb; std::vector<double> c, acc;
            std::vector<double> Wd(nIs*nJs);
            for (const BoxTask& task : tl[sp].tasks)
            {
                screener.Screen(task.n,task.pf,cij,plan);
                if (plan.Dead()) continue;
                ia.clear(); jb.clear(); c.clear();
                wts.Fill(si.begin, nIs, sj.begin, nJs, task.n, Wd.data());   // Σ_b Re[conj(D^b_ij) e^{ik_b.R}]: the density's weights
                for (size_t a=0;a<nIs;a++)
                    for (size_t b=0;b<nJs;b++)
                    {
                        if (cij(a,b)==0.0 || !plan.Keeps(a,b)) continue;
                        const size_t i=si.begin+a, j=sj.begin+b;
                        const double re=Wd[a*nJs+b];
                        const double cw=(i==j ? 1.0 : 2.0)*w*re;
                        if (cw==0.0) continue;
                        ia.push_back(a); jb.push_back(b); c.push_back(cw);
                    }
                if (c.empty()) continue;
                acc.assign(6*c.size(),0.0);   // per kept pair: ∇ on the i side (3), on the j side (3)
                // THE FAST PATH (the production gather's policy, UseContractCube): the contracted cube's jets; the walk is the reference
                if (!(UseContractCube() && CubeJets(si.begin,sj.begin,task.Roff,A,N_L,route,l,plan.Tolerance(),V_L,sizes,ia,jb,/*virial*/false,acc.data(),census ? &cc : nullptr)))
                ForPrimitivePairBoxes<true>(si.begin,nIs,sj.begin,nJs,task.Roff,A,N_L,route,l,plan.Tolerance(),
                                    [&](size_t Lp, size_t idx, const PointJets& I, const PointJets& J)
                {
                    const double Vv=V_L[Lp][idx]*LevelWeightRatio(sizes, Lp, l);   // c carries the contraction level's weight
                    for (size_t q=0;q<c.size();q++)
                    {
                        const double vJ=Vv*J.f[jb[q]], vI=Vv*I.f[ia[q]];
                        double* o=&acc[6*q];
                        o[0]+=vJ*I.g[0][ia[q]]; o[1]+=vJ*I.g[1][ia[q]]; o[2]+=vJ*I.g[2][ia[q]];
                        o[3]+=vI*J.g[0][jb[q]]; o[4]+=vI*J.g[1][jb[q]]; o[5]+=vI*J.g[2][jb[q]];
                    }
                }, census ? &cc : nullptr);
                for (size_t q=0;q<c.size();q++)   // ∂/∂R = -∇ on each side
                {
                    const double* o=&acc[6*q];
                    Gi-=c[q]*rvec3_t(o[0],o[1],o[2]);
                    Gj-=c[q]*rvec3_t(o[3],o[4],o[5]);
                }
            }
        };
        // ORDERED REDUCTION (OpenWork 3I, lane H 2026-12-08): each LMultiplet pair fills its OWN slot (Gi, Gj), and the slots are summed in
        // LMultiplet-pair order after the loop, threaded or not.  The old per-thread partials folded under `omp critical` summed in arrival
        // order, so a 4-thread force changed run to run (RealComplexTerms, |V_c - V_r| 1e-13 one run, 9e-16 the next).  Now the result is
        // the same bits at ANY thread count, serial included.  Two vectors per pair: the slots cost nothing beside the walk.
        std::vector<rvec3_t> Gi(sprs.size(), rvec3_t(0,0,0)), Gj(sprs.size(), rvec3_t(0,0,0));
#ifdef QCHEM_OPENMP
        if (const int nthreads=PairThreads(); nthreads>1)
        {
            const std::vector<size_t>& order=BoxTaskOrder(A);
            std::exception_ptr firstEx;
            #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
            for (size_t q=0;q<order.size();q++)
            {
                try { pullLMultiplet(order[q], Gi[order[q]], Gj[order[q]]); }
                catch (...)
                {
                    #pragma omp critical (gpw_pair_throw)
                    if (!firstEx) firstEx=std::current_exception();
                }
            }
            if (firstEx) std::rethrow_exception(firstEx);
        }
        else
#endif
        for (size_t sp=0;sp<sprs.size();sp++) pullLMultiplet(sp, Gi[sp], Gj[sp]);
        rvec3vec_t G(nSites, rvec3_t(0,0,0));
        for (size_t sp=0;sp<sprs.size();sp++)
        {
            G[lMultipletSite[sprs[sp].first ]]+=Gi[sp];
            G[lMultipletSite[sprs[sp].second]]+=Gj[sp];
        }
        if (census) ReportGatherCensus(cc, N_L, "pullbackCensus");
        return G;
    }

    //! \brief THE STRAIN DERIVATIVE OF THE GATHER, beside its pullback (doc/Records/CellHalf_Design.md §5; lane H 2026-11-11, agreed with lane
    //! B): \f$V_{ab}=\partial\,\mathrm{Re}\,\mathrm{Tr}(D\,h[V])/\partial\varepsilon_{ab}\f$ under \f$r\to(1+\varepsilon)r\f$ (the centres, the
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
                                      const StaticFieldRoute* staticField=nullptr) const
    {
        return IntegratePotentialVirialFolded(V_L, {{&D,&phase}}, A, N_L, ecut_L, screener, relFieldSharp, staticField);
    }
    //! \brief THE k-FOLD of \c IntegratePotentialVirial, as \c IntegratePotentialPullbackFolded is of the pullback: one jet walk for the sum
    //! over several (D, phase) blocks.  One term is \c IntegratePotentialVirial bit for bit.
    rmat3_t IntegratePotentialVirialFolded(const std::vector<rvec_t>& V_L, const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                            const UnitCell& A, const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                            const LatticeScreener& screener, double relFieldSharp,
                                            const StaticFieldRoute* staticField=nullptr) const
    {
        CheckTerms(terms, "IntegratePotentialVirial");
        return IntegratePotentialVirial(V_L, PhasedTermWeights(terms), A, N_L, ecut_L, screener, relFieldSharp, staticField);
    }
    //! \brief THE GATHER VIRIAL ON PAIR WEIGHTS, the twin of the pullback's (V-BLOCK-DENSITY-SEAL).
    rmat3_t IntegratePotentialVirial(const std::vector<rvec_t>& V_L, const PairWeights& wts,
                                      const UnitCell& A, const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                      const LatticeScreener& screener, double relFieldSharp,
                                      const StaticFieldRoute* staticField=nullptr) const
    {
        const size_t K=N_L.size(), nn=size();
        if (K==0 || ecut_L.size()!=K || V_L.size()!=K)
            throw std::invalid_argument("IntegratePotentialVirial: the level fields, grids and cutoffs disagree in count");
        if (wts.NumFunctions()!=nn)
            throw std::invalid_argument("IntegratePotentialVirial: D is "+std::to_string(wts.NumFunctions())+" square for "+std::to_string(nn)+" functions");
        qchem::report::Timed timer("stress: gather virial (jet walk)");
        const std::vector<LMultipletPairTasks>& tl=BoxTasks(A);
        const std::vector<LMultiplet>& lMultiplets=LMultiplets();
        std::vector<std::pair<size_t,size_t>> sprs;   // enumerated exactly as BoxTasks and IntegratePotential do
        for (size_t a=0;a<lMultiplets.size();a++) for (size_t b=a;b<lMultiplets.size();b++) sprs.push_back({a,b});
        const LevelRoute route{&ecut_L, 0.0, 0.0, relFieldSharp, staticField};   // the gather's (PrimitivePairLevel)
        const std::vector<size_t> sizes=LevelSizes(V_L);
        const bool census=CollocateCensusOn();
        LevelCensus cc(N_L.size());                                          // diagnostic only (collocate_census)
        // out[0..8]: the moment, row-major (a,b); out[9]: Re Tr(D h), the dilation's coefficient
        auto virialLMultiplet=[&](size_t sp, double* out)
        {
            const LMultiplet& si=lMultiplets[sprs[sp].first]; const LMultiplet& sj=lMultiplets[sprs[sp].second];
            const size_t nIs=si.end-si.begin, nJs=sj.end-sj.begin;
            const size_t l=ContractionPairLevel(route, si.begin, sj.begin);
            if (l>=K) throw std::invalid_argument("IntegratePotentialVirial: a pair's level is past the ladder");
            const rvec_t& V=V_L[l];
            const double  w=A.GetCellVolume()/double(V.size());
            rmat_t cij(nIs,nJs,0.0);   // the pullback's unit weight on the pairs the gather takes (j >= i)
            for (size_t a=0;a<nIs;a++) for (size_t b=0;b<nJs;b++) if (sj.begin+b>=si.begin+a) cij(a,b)=1.0;
            ScreenPlan plan;
            std::vector<size_t> ia, jb; std::vector<double> c, acc;
            std::vector<double> Wd(nIs*nJs);
            for (const BoxTask& task : tl[sp].tasks)
            {
                screener.Screen(task.n,task.pf,cij,plan);
                if (plan.Dead()) continue;
                ia.clear(); jb.clear(); c.clear();
                wts.Fill(si.begin, nIs, sj.begin, nJs, task.n, Wd.data());   // Σ_b Re[conj(D^b_ij) e^{ik_b.R}]: the density's weights
                for (size_t a=0;a<nIs;a++)
                    for (size_t b=0;b<nJs;b++)
                    {
                        if (cij(a,b)==0.0 || !plan.Keeps(a,b)) continue;
                        const size_t i=si.begin+a, j=sj.begin+b;
                        const double re=Wd[a*nJs+b];
                        const double cw=(i==j ? 1.0 : 2.0)*w*re;
                        if (cw==0.0) continue;
                        ia.push_back(a); jb.push_back(b); c.push_back(cw);
                    }
                if (c.empty()) continue;
                acc.assign(10*c.size(),0.0);
                if (!(UseContractCube() && CubeJets(si.begin,sj.begin,task.Roff,A,N_L,route,l,plan.Tolerance(),V_L,sizes,ia,jb,/*virial*/true,acc.data(),census ? &cc : nullptr)))
                ForPrimitivePairBoxes<true>(si.begin,nIs,sj.begin,nJs,task.Roff,A,N_L,route,l,plan.Tolerance(),
                                    [&](size_t Lp, size_t idx, const PointJets& I, const PointJets& J)
                {
                    const double Vv=V_L[Lp][idx]*LevelWeightRatio(sizes, Lp, l);   // c carries the contraction level's weight
                    const double dI[3]={I.d.x,I.d.y,I.d.z}, dJ[3]={J.d.x,J.d.y,J.d.z};
                    for (size_t q=0;q<c.size();q++)
                    {
                        const double vJ=Vv*J.f[jb[q]], vI=Vv*I.f[ia[q]];
                        double* o=&acc[10*q];
                        for (int x=0;x<3;x++)
                        {
                            const double gi=vJ*I.g[x][ia[q]], gj=vI*J.g[x][jb[q]];
                            for (int y=0;y<3;y++) o[3*x+y]+=gi*dI[y]+gj*dJ[y];
                        }
                        o[9]+=vJ*I.f[ia[q]];
                    }
                }, census ? &cc : nullptr);
                for (size_t q=0;q<c.size();q++) for (int k=0;k<10;k++) out[k]+=c[q]*acc[10*q+k];
            }
        };
        // ORDERED REDUCTION, as the pullback's: each LMultiplet pair fills its own 10 slots, summed in LMultiplet-pair order after the loop, so the
        // virial is the same bits at any thread count (the arrival-order fold under `omp critical` changed it run to run; OpenWork 3I).
        std::vector<double> part(10*sprs.size(), 0.0);
#ifdef QCHEM_OPENMP
        if (const int nthreads=PairThreads(); nthreads>1)
        {
            const std::vector<size_t>& order=BoxTaskOrder(A);
            std::exception_ptr firstEx;
            #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
            for (size_t q=0;q<order.size();q++)
            {
                try { virialLMultiplet(order[q], &part[10*order[q]]); }
                catch (...)
                {
                    #pragma omp critical (gpw_pair_throw)
                    if (!firstEx) firstEx=std::current_exception();
                }
            }
            if (firstEx) std::rethrow_exception(firstEx);
        }
        else
#endif
        for (size_t sp=0;sp<sprs.size();sp++) virialLMultiplet(sp, &part[10*sp]);
        double tot[10]={0,0,0,0,0,0,0,0,0,0};
        for (size_t sp=0;sp<sprs.size();sp++) for (int k=0;k<10;k++) tot[k]+=part[10*sp+k];
        rmat3_t Vab(0,0,0, 0,0,0, 0,0,0);
        for (size_t a=0;a<3;a++) for (size_t b=0;b<3;b++) Vab(a,b)=tot[3*a+b]+(a==b ? tot[9] : 0.0);
        if (census) ReportGatherCensus(cc, N_L, "virialCensus");
        return Vab;
    }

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
    static QPhase MakeQPhase(const BoxGeom& g, const rvec3_t& q, const ivec3_t& N, double sign)
    {
        QPhase P;
        const int n[3]={2*g.hw[0]+1, 2*g.hw[1]+1, 2*g.hw[2]+1};
        const double qa[3]={q.x,q.y,q.z}; const long Na[3]={N.x,N.y,N.z};
        std::vector<dcmplx>* out[3]={&P.x,&P.y,&P.z};
        for (int a=0;a<3;a++)
        {
            out[a]->resize(size_t(n[a]));
            for (int t=0;t<n[a];t++)
            {
                const double ang=sign*kTwoPi*qa[a]*double(g.c0[a]-g.hw[a]+t)/double(Na[a]);
                (*out[a])[size_t(t)]=dcmplx(std::cos(ang), std::sin(ang));
            }
        }
        return P;
    }
    //! The SCATTER: the ground state's ContractCubeN with a complex polynomial (\a qr + i \a qi, same Gaussian)
    //! and the plane wave.  Mirrors ContractCubeN line for line -- the adjoint gate holds the two directions.
    template <int LP>
    void ContractCubeTransitionN(const BoxGeom& g, const PairPoly& qr, const PairPoly& qi, const QPhase& P,
                                 const ivec3_t& N, cvec_t& dst) const
    {
        const int n[3]={2*g.hw[0]+1, 2*g.hw[1]+1, 2*g.hw[2]+1};
        const GridPoly Qr=ToGridPoly(qr,g), Qi=ToGridPoly(qi,g);
        const rvec3_t sv[3]={g.sx,g.sy,g.sz};
        double h[3][3];
        for (int a=0;a<3;a++) for (int b=0;b<3;b++) h[a][b]=sv[a].x*sv[b].x+sv[a].y*sv[b].y+sv[a].z*sv[b].z;
        auto eOf=[&](int a, int t){ return double(g.c0[a]-g.hw[a]+t)-g.fc[a]; };
        static thread_local rvec_t T12,T23,T31,E1;              // per-thread scratch, resized and fully rewritten per cube (CLAUDE.md, mutable statics)
        BuildCubeTables(g,qr.p,LP,n,h,T12,T23,T31,E1);
        static thread_local std::vector<size_t> wrapX, wrapY, wrapZ;   // per-thread scratch, rewritten per box
        auto wrapAxis=[&](int a, long N_a, std::vector<size_t>& w)
        { w.resize(size_t(n[a])); for (int t=0;t<n[a];t++) w[size_t(t)]=size_t((((g.c0[a]-g.hw[a]+t)%N_a)+N_a)%N_a); };
        wrapAxis(0,N.x,wrapX); wrapAxis(1,N.y,wrapY); wrapAxis(2,N.z,wrapZ);
        double cr[LP+1][LP+1], cim[LP+1][LP+1], ir[LP+1], ii_[LP+1];
        const double inv=0.5/h[0][0];
        for (int k=0;k<n[2];k++)
        {
            const double e3=eOf(2,k);
            const double b3=h[2][0]*e3, c3=h[2][2]*e3*e3;
            for (int a=0;a<=LP;a++)
                for (int b=0;a+b<=LP;b++)
                {
                    double vr=0.0, vi=0.0, e=1.0;
                    for (int c=0;a+b+c<=LP;c++) { vr+=Qr.q[a][b][c]*e; vi+=Qi.q[a][b][c]*e; e*=e3; }
                    cr[a][b]=vr; cim[a][b]=vi;
                }
            const size_t mk=wrapZ[size_t(k)];
            for (int j=0;j<n[1];j++)
            {
                const double e2=eOf(1,j);
                const double B2=2.0*(h[0][1]*e2+b3);
                const double C2=h[1][1]*e2*e2+c3+2.0*h[1][2]*e2*e3-g.Rq;
                const double D2=B2*B2-4.0*h[0][0]*C2;
                if (D2<0.0) continue;
                const double sq=std::sqrt(D2);
                constexpr double kChordFuzz=1e-9;          // the EXACT chord -- see ContractCubeN
                long ia=long(std::ceil ((-B2-sq)*inv+g.fc[0]-kChordFuzz))-(g.c0[0]-g.hw[0]);
                long ib=long(std::floor((-B2+sq)*inv+g.fc[0]+kChordFuzz))-(g.c0[0]-g.hw[0]);
                if (ia<0) ia=0;
                if (ib>n[0]-1) ib=n[0]-1;
                if (ia>ib) continue;
                for (int a=0;a<=LP;a++)
                {
                    double vr=0.0, vi=0.0, e=1.0;
                    for (int b=0;a+b<=LP;b++) { vr+=cr[a][b]*e; vi+=cim[a][b]*e; e*=e2; }
                    ir[a]=vr; ii_[a]=vi;
                }
                const dcmplx line=qr.Eij*T23[size_t(j)*n[2]+k]*P.y[size_t(j)]*P.z[size_t(k)];
                const size_t my=wrapY[size_t(j)];
                size_t mi=wrapX[size_t(ia)];
                for (long t=ia; t<=ib; t++, mi=(mi+1==size_t(N.x)?0:mi+1))
                {
                    double vr=0.0, vi=0.0;
                    for (int a=0;a<=LP;a++) { const double e1=E1[size_t(a)*n[0]+t]; vr+=ir[a]*e1; vi+=ii_[a]*e1; }
                    dst[(mi*size_t(N.y)+my)*size_t(N.z)+mk]
                        += dcmplx(vr,vi)*(T12[size_t(t)*n[1]+j]*T31[size_t(k)*n[0]+t])*line*P.x[size_t(t)];
                }
            }
        }
    }
    //! The GATHER: the transpose -- complex grid-index moments W = Σ_g V(g) e^{+iq.s} e1^a e2^b e3^c e^{-p|u|^2},
    //! returned as their real and imaginary GridPolys (MomentsToPairs is linear, so it reads each).
    template <int LP>
    void GatherCubeTransitionN(const BoxGeom& g, const PairPoly& q, const QPhase& P, const ivec3_t& N,
                               const cvec_t& V, GridPoly& Wr, GridPoly& Wi) const
    {
        const int n[3]={2*g.hw[0]+1, 2*g.hw[1]+1, 2*g.hw[2]+1};
        const rvec3_t sv[3]={g.sx,g.sy,g.sz};
        double h[3][3];
        for (int a=0;a<3;a++) for (int b=0;b<3;b++) h[a][b]=sv[a].x*sv[b].x+sv[a].y*sv[b].y+sv[a].z*sv[b].z;
        auto eOf=[&](int a, int t){ return double(g.c0[a]-g.hw[a]+t)-g.fc[a]; };
        static thread_local rvec_t T12,T23,T31,E1;              // per-thread scratch, resized and fully rewritten per cube (CLAUDE.md, mutable statics)
        BuildCubeTables(g,q.p,LP,n,h,T12,T23,T31,E1);
        Wr.Zero(LP); Wi.Zero(LP);
        const double inv=0.5/h[0][0];
        static thread_local std::vector<size_t> wrapX, wrapY, wrapZ;   // per-thread scratch, rewritten per box
        auto wrapAxis=[&](int a, long N_a, std::vector<size_t>& w)
        { w.resize(size_t(n[a])); for (int t=0;t<n[a];t++) w[size_t(t)]=size_t((((g.c0[a]-g.hw[a]+t)%N_a)+N_a)%N_a); };
        wrapAxis(0,N.x,wrapX); wrapAxis(1,N.y,wrapY); wrapAxis(2,N.z,wrapZ);
        dcmplx cij[LP+1][LP+1], ci[LP+1];
        for (int k=0;k<n[2];k++)
        {
            const double e3=eOf(2,k);
            for (int a=0;a<=LP;a++) for (int b=0;a+b<=LP;b++) cij[a][b]=0.0;
            const size_t mk=wrapZ[size_t(k)];
            const double b3=h[2][0]*e3, c3=h[2][2]*e3*e3;
            for (int j=0;j<n[1];j++)
            {
                const double e2=eOf(1,j);
                const double B2=2.0*(h[0][1]*e2+b3);
                const double C2=h[1][1]*e2*e2+c3+2.0*h[1][2]*e2*e3-g.Rq;
                const double D2=B2*B2-4.0*h[0][0]*C2;
                if (D2<0.0) continue;
                const double sq=std::sqrt(D2);
                constexpr double kChordFuzz=1e-9;
                long ia=long(std::ceil ((-B2-sq)*inv+g.fc[0]-kChordFuzz))-(g.c0[0]-g.hw[0]);
                long ib=long(std::floor((-B2+sq)*inv+g.fc[0]+kChordFuzz))-(g.c0[0]-g.hw[0]);
                if (ia<0) ia=0;
                if (ib>n[0]-1) ib=n[0]-1;
                if (ia>ib) continue;
                for (int a=0;a<=LP;a++) ci[a]=0.0;
                const dcmplx line=T23[size_t(j)*n[2]+k]*P.y[size_t(j)]*P.z[size_t(k)];
                const size_t my=wrapY[size_t(j)];
                size_t mi=wrapX[size_t(ia)];
                for (long t=ia; t<=ib; t++, mi=(mi+1==size_t(N.x)?0:mi+1))
                {
                    const dcmplx gv=V[(mi*size_t(N.y)+my)*size_t(N.z)+mk]
                                    *(T12[size_t(t)*n[1]+j]*T31[size_t(k)*n[0]+t])*line*P.x[size_t(t)];
                    for (int a=0;a<=LP;a++) ci[a]+=gv*E1[size_t(a)*n[0]+t];
                }
                for (int a=0;a<=LP;a++) { double e=1.0; for (int b=0;a+b<=LP;b++) { cij[a][b]+=ci[a]*e; e*=e2; } }
            }
            for (int a=0;a<=LP;a++)
                for (int b=0;a+b<=LP;b++)
                {
                    double e=1.0;
                    for (int c=0;a+b+c<=LP;c++) { const dcmplx v=cij[a][b]*e; Wr.q[a][b][c]+=v.real(); Wi.q[a][b][c]+=v.imag(); e*=e3; }
                }
        }
    }
    void ContractCubeTransition(const BoxGeom& g, const PairPoly& qr, const PairPoly& qi, const QPhase& P,
                                const ivec3_t& N, cvec_t& dst) const
    {
        switch (qr.lp)
        {
            case 0: ContractCubeTransitionN<0>(g,qr,qi,P,N,dst); return;
            case 1: ContractCubeTransitionN<1>(g,qr,qi,P,N,dst); return;
            case 2: ContractCubeTransitionN<2>(g,qr,qi,P,N,dst); return;
            case 3: ContractCubeTransitionN<3>(g,qr,qi,P,N,dst); return;
            case 4: ContractCubeTransitionN<4>(g,qr,qi,P,N,dst); return;
            case 5: ContractCubeTransitionN<5>(g,qr,qi,P,N,dst); return;
            case 6: ContractCubeTransitionN<6>(g,qr,qi,P,N,dst); return;
            case 7: ContractCubeTransitionN<7>(g,qr,qi,P,N,dst); return;
            case 8: ContractCubeTransitionN<8>(g,qr,qi,P,N,dst); return;
        }
        throw std::logic_error("ContractCubeTransition: lp outside [0,kMaxPoly)");
    }
    void GatherCubeTransition(const BoxGeom& g, const PairPoly& q, const QPhase& P, const ivec3_t& N,
                              const cvec_t& V, GridPoly& Wr, GridPoly& Wi) const
    {
        switch (q.lp)
        {
            case 0: GatherCubeTransitionN<0>(g,q,P,N,V,Wr,Wi); return;
            case 1: GatherCubeTransitionN<1>(g,q,P,N,V,Wr,Wi); return;
            case 2: GatherCubeTransitionN<2>(g,q,P,N,V,Wr,Wi); return;
            case 3: GatherCubeTransitionN<3>(g,q,P,N,V,Wr,Wi); return;
            case 4: GatherCubeTransitionN<4>(g,q,P,N,V,Wr,Wi); return;
            case 5: GatherCubeTransitionN<5>(g,q,P,N,V,Wr,Wi); return;
            case 6: GatherCubeTransitionN<6>(g,q,P,N,V,Wr,Wi); return;
            case 7: GatherCubeTransitionN<7>(g,q,P,N,V,Wr,Wi); return;
            case 8: GatherCubeTransitionN<8>(g,q,P,N,V,Wr,Wi); return;
        }
        throw std::logic_error("GatherCubeTransition: lp outside [0,kMaxPoly)");
    }
    //! One LMultiplet pair's (tasks x primitive pairs), the ONE loop both directions share: \a body(task, box, poly
    //! of the Gaussian only, ip, jp) for every live primitive-pair box.  An LMultiplet beyond the tensor extent THROWS
    //! (a silently skipped pair is a wrong number).
    template <class Body>
    void ForTransitionBoxes(size_t sp, const std::vector<std::pair<size_t,size_t>>& sprs, const UnitCell& A,
                            const std::vector<ivec3_t>& N_L, const LevelRoute& route, size_t contractionPairLevel, Body&& body) const
    {
        const std::vector<LMultiplet>& lMultiplets=LMultiplets();
        const LMultiplet& si=lMultiplets[sprs[sp].first]; const LMultiplet& sj=lMultiplets[sprs[sp].second];
        const size_t nIs=si.end-si.begin, nJs=sj.end-sj.begin;
        const rvec_t ei=radials[si.begin]->GetExponents(), ej=radials[sj.begin]->GetExponents();
        const std::vector<LMultipletPairTasks>& tl=BoxTasks(A);
        for (const BoxTask& task : tl[sp].tasks)
            for (size_t ip=0;ip<ei.size();ip++)
                for (size_t jp=0;jp<ej.size();jp++)
                {
                    const size_t L=PrimitivePairLevel(route, contractionPairLevel, ei[ip], ej[jp], PairDegree(si.begin,sj.begin));   // each primitive pair on its own level
                    const BoxGeom bg=MakeBoxGeomFor(ei[ip], radials[si.begin]->GetCenter(), ej[jp],
                                                    radials[sj.begin]->GetCenter()+task.Roff, A, N_L[L], kDensityEps());
                    if (!bg.live) continue;
                    const PairPoly pq=MakePrimPairPoly(si.begin,nIs,sj.begin,nJs,task.Roff,nullptr,ip,jp);
                    if (pq.lp>=kMaxPoly)
                        throw std::logic_error("TransitionCollocation: an LMultiplet pair beyond the separable kernel's extent (lp >= kMaxPoly)");
                    body(task, bg, pq, ip, jp, L);
                }
    }
    //! \copydoc TransitionCollocation::CollocateTransition
    std::vector<cvec_t> CollocateTransition(const mat_t<dcmplx>& dD, const cellphase_t& ketPhase, const rvec3_t& q,
                                            const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                            const std::vector<double>& ecut_L, double relFieldSharp=-1.0) const
    {
        const size_t K=N_L.size(), nn=size();
        if (K==0 || ecut_L.size()!=K) throw std::invalid_argument("CollocateTransition: the ladder shapes disagree");
        if (dD.rows()!=nn || dD.columns()!=nn) throw std::invalid_argument("CollocateTransition: dD is not n x n in this basis");
        qchem::report::Timed timer("response: collocate transition density (pair scatter)");
        const LevelRoute route{&ecut_L, 0.0, 0.0, relFieldSharp, nullptr};   // as CollocateDensityFolded's
        std::vector<cvec_t> u(K);
        for (size_t l=0;l<K;l++) u[l]=cvec_t(size_t(N_L[l].x)*N_L[l].y*N_L[l].z, dcmplx(0.0));
        const std::vector<LMultiplet>& lMultiplets=LMultiplets();
        std::vector<std::pair<size_t,size_t>> sprs;
        for (size_t a=0;a<lMultiplets.size();a++) for (size_t b=a;b<lMultiplets.size();b++) sprs.push_back({a,b});
        auto scatterLMultiplet=[&](size_t sp, std::vector<cvec_t>& dst)
        {
            const LMultiplet& si=lMultiplets[sprs[sp].first]; const LMultiplet& sj=lMultiplets[sprs[sp].second];
            const size_t nIs=si.end-si.begin, nJs=sj.end-sj.begin;
            const size_t L=PairLevel(si.begin,sj.begin,ecut_L,0.0,0.0,relFieldSharp);
            double wr[kMaxLMultiplet*kMaxLMultiplet], wi[kMaxLMultiplet*kMaxLMultiplet];
            ivec3_t lastN(1<<30,0,0);
            ForTransitionBoxes(sp, sprs, A, N_L, route, L, [&](const BoxTask& task, const BoxGeom& bg, const PairPoly&, size_t ip, size_t jp, size_t Lp)
            {
                if (!(task.n==lastN))
                {
                    const dcmplx ph=ketPhase(task.n);
                    const double qn=kTwoPi*(q.x*task.n.x+q.y*task.n.y+q.z*task.n.z);
                    const dcmplx qph(std::cos(qn), std::sin(qn));
                    bool any=false;
                    for (size_t a=0;a<nIs;a++)
                        for (size_t b=0;b<nJs;b++)
                        {
                            const size_t i=si.begin+a, j=sj.begin+b;
                            dcmplx c(0.0);
                            if (j>i)       c=dD(i,j)*std::conj(ph)+dD(j,i)*ph*qph;   // the (j,i,-n) partner folded in
                            else if (j==i) c=dD(i,j)*std::conj(ph);                  // its partner is its own task
                            wr[a*nJs+b]=c.real(); wi[a*nJs+b]=c.imag();
                            any = any || c!=dcmplx(0.0);
                        }
                    lastN = any ? task.n : ivec3_t(1<<30,0,0);
                    if (!any) return;
                }
                const PairPoly qr=MakePrimPairPoly(si.begin,nIs,sj.begin,nJs,task.Roff,wr,ip,jp);
                const PairPoly qi=MakePrimPairPoly(si.begin,nIs,sj.begin,nJs,task.Roff,wi,ip,jp);
                ContractCubeTransition(bg, qr, qi, MakeQPhase(bg, q, N_L[Lp], -1.0), N_L[Lp], dst[Lp]);
            });
        };
#ifdef QCHEM_OPENMP
        if (const int nthreads=PairThreads(); nthreads>1)
        {
            const std::vector<size_t>& order=BoxTaskOrder(A);
            // Run-to-run reproducible, as CollocateDensity: fixed round-robin shares, accumulators folded in index order.
            const size_t nacc=size_t(nthreads);
            std::vector<std::vector<cvec_t>> acc(nacc, std::vector<cvec_t>(K));
            std::exception_ptr firstEx;
            #pragma omp parallel for schedule(static,1) num_threads(nthreads)
            for (size_t c=0;c<nacc;c++)
            {
                std::vector<cvec_t>& mine=acc[c];
                for (size_t l=0;l<K;l++) mine[l]=cvec_t(u[l].size(), dcmplx(0.0));
                for (size_t t=c;t<order.size();t+=nacc)
                {
                    try { scatterLMultiplet(order[t], mine); }
                    catch (...)
                    {
                        #pragma omp critical (gpw_transition_throw)
                        if (!firstEx) firstEx=std::current_exception();
                    }
                }
            }
            if (firstEx) std::rethrow_exception(firstEx);
            for (size_t c=0;c<nacc;c++) for (size_t l=0;l<K;l++) for (size_t g=0, m=u[l].size(); g<m; g++) u[l][g]+=acc[c][l][g];
            return u;
        }
#endif
        for (size_t sp=0;sp<sprs.size();sp++) scatterLMultiplet(sp,u);
        return u;
    }
    //! \copydoc TransitionCollocation::IntegrateTransition
    mat_t<dcmplx> IntegrateTransition(const std::vector<cvec_t>& v_L, const cellphase_t& ketPhase, const rvec3_t& q,
                               const UnitCell& A, const std::vector<ivec3_t>& N_L,
                               const std::vector<double>& ecut_L, double relFieldSharp=-1.0) const
    {
        const size_t K=N_L.size(), nn=size();
        if (K==0 || ecut_L.size()!=K || v_L.size()!=K) throw std::invalid_argument("IntegrateTransition: the ladder shapes disagree");
        qchem::report::Timed timer("response: integrate transition potential (pair gather)");
        const LevelRoute route{&ecut_L, 0.0, 0.0, relFieldSharp, nullptr};   // as CollocateTransition's
        mat_t<dcmplx> h(nn, nn, dcmplx(0.0));
        const std::vector<LMultiplet>& lMultiplets=LMultiplets();
        std::vector<std::pair<size_t,size_t>> sprs;
        for (size_t a=0;a<lMultiplets.size();a++) for (size_t b=a;b<lMultiplets.size();b++) sprs.push_back({a,b});
        auto integrateLMultiplet=[&](size_t sp)
        {
            const LMultiplet& si=lMultiplets[sprs[sp].first]; const LMultiplet& sj=lMultiplets[sprs[sp].second];
            const size_t nIs=si.end-si.begin, nJs=sj.end-sj.begin;
            const size_t L=PairLevel(si.begin,sj.begin,ecut_L,0.0,0.0,relFieldSharp);
            double br[kMaxLMultiplet*kMaxLMultiplet], bi[kMaxLMultiplet*kMaxLMultiplet];
            ForTransitionBoxes(sp, sprs, A, N_L, route, L, [&](const BoxTask& task, const BoxGeom& bg, const PairPoly& pq, size_t, size_t, size_t Lp)
            {
                if (v_L[Lp].size()==0) throw std::logic_error("IntegrateTransition: a primitive pair routes to level "+std::to_string(Lp)+", which the field does not carry");
                const double w=A.GetCellVolume()/double(v_L[Lp].size());   // the primitive pair's own level's weight
                GridPoly Wr, Wi;
                GatherCubeTransition(bg, pq, MakeQPhase(bg, q, N_L[Lp], +1.0), N_L[Lp], v_L[Lp], Wr, Wi);
                MomentsToPairs(bg,pq,Wr,si.begin,nIs,sj.begin,nJs,br);
                MomentsToPairs(bg,pq,Wi,si.begin,nIs,sj.begin,nJs,bi);
                const dcmplx ph=ketPhase(task.n);
                const double qn=kTwoPi*(q.x*task.n.x+q.y*task.n.y+q.z*task.n.z);
                const dcmplx qph(std::cos(qn), std::sin(qn));
                for (size_t a=0;a<nIs;a++)
                    for (size_t b=0;b<nJs;b++)
                    {
                        const size_t i=si.begin+a, j=sj.begin+b;
                        if (j<i) continue;                       // the scatter's j >= i set
                        const dcmplx bv=w*dcmplx(br[a*nJs+b], bi[a*nJs+b]);
                        h(i,j)+=ph*bv;                                        // h_ij = Σ_n e^{ik.R_n} W^(ij,n)
                        if (j>i) h(j,i)+=std::conj(ph)*std::conj(qph)*bv;     // h_ji = Σ_n e^{-i(k+q).R_n} W^(ij,n)
                    }
            });
        };
#ifdef QCHEM_OPENMP
        if (const int nthreads=PairThreads(); nthreads>1)
        {
            // Each LMultiplet pair writes its OWN elements (i,j) and (j,i) -- disjoint across pairs, so no reduction.
            std::exception_ptr firstEx;
            #pragma omp parallel for num_threads(nthreads) schedule(dynamic)
            for (size_t sp=0;sp<sprs.size();sp++)
            {
                try { integrateLMultiplet(sp); }
                catch (...)
                {
                    #pragma omp critical (gpw_transition_gthrow)
                    if (!firstEx) firstEx=std::current_exception();
                }
            }
            if (firstEx) std::rethrow_exception(firstEx);
            return h;
        }
#endif
        for (size_t sp=0;sp<sprs.size();sp++) integrateLMultiplet(sp);
        return h;
    }

    // --- 3-centre (DFT) and 4-centre (HF) kernels ---------------------------------------------------
    // General multi-evaluator elements: each (evaluator, index) pair names one basis component, so the
    // same kernel serves both Coulomb/Exchange (the caller just maps its loop indices into the slots).
    // `this` is the A slot.  Normalizations of every slot are folded in, matching MakeOverlap3C /
    // MakeDirect / MakeExchange.  (A member may read another same-type evaluator's private data.)

    // <ab|c> 3-centre integrals (M&D, evaluated on the C radial) -- one named function per kind.
    // \a eC is the FIT (another owner), so its primitives never enter the parent's store: a whole fill passes ONE scratch store to the
    // overloads taking \a ps, and the bare forms (the concept's, the gates' reference) make one per call (S5).
    double OverlapThreeC(const PrimitiveStore& ps, size_t iA, const NR_Evaluator& eB, size_t iB, const NR_Evaluator& eC, size_t iC) const
    {
        return eC.radials[iC]->Overlap3C(ps, *radials[iA], *eB.radials[iB], pols[iA], eB.pols[iB], eC.pols[iC])
             * ns[iA] * eB.ns[iB] * eC.ns[iC];
    }
    double RepulsionThreeC(const PrimitiveStore& ps, size_t iA, const NR_Evaluator& eB, size_t iB, const NR_Evaluator& eC, size_t iC) const
    {
        return eC.radials[iC]->Repulsion3C(ps, *radials[iA], *eB.radials[iB], pols[iA], eB.pols[iB], eC.pols[iC])
             * ns[iA] * eB.ns[iB] * eC.ns[iC];
    }
    double OverlapThreeC  (size_t iA, const NR_Evaluator& eB, size_t iB, const NR_Evaluator& eC, size_t iC) const
        {const PrimitiveStore scratch; return OverlapThreeC  (scratch, iA, eB, iB, eC, iC);}
    double RepulsionThreeC(size_t iA, const NR_Evaluator& eB, size_t iB, const NR_Evaluator& eC, size_t iC) const
        {const PrimitiveStore scratch; return RepulsionThreeC(scratch, iA, eB, iB, eC, iC);}

    // (ab|cd) 4-centre electron-repulsion integral (M&D, evaluated on the D radial).
    double FourC(size_t iA,
                 const NR_Evaluator& eB, size_t iB,
                 const NR_Evaluator& eC, size_t iC,
                 const NR_Evaluator& eD, size_t iD) const
    {
        return eD.radials[iD]->Repulsion4C(Primitives(), *radials[iA], *eB.radials[iB], *eC.radials[iC],   // four blocks of one parent
                                           pols[iA], eB.pols[iB], eC.pols[iC], eD.pols[iD])
             * ns[iA] * eB.ns[iB] * eC.ns[iC] * eD.ns[iD];
    }
    //! The LMultiplet partition as half-open function ranges [begin, end): what an LMultiplet-blocked ERI loop walks (\c LMultipletRanges).
    std::vector<std::pair<size_t,size_t>> LMultipletRanges() const
    {
        std::vector<std::pair<size_t,size_t>> r;
        for (const LMultiplet& s : LMultiplets()) r.push_back({s.begin, s.end});
        return r;
    }
    //! \brief An LMultiplet QUARTET of \c FourC at once: \a out[((a*nb+b)*nc+c)*nd+d] = FourC(a0+a, eB, b0+b, eC, c0+c, eD, d0+d), each the
    //! SAME value FourC gives (\c GaussianRF::Repulsion4CBlock, then the four norms in FourC's order).  The LMultiplets start at a0.. and
    //! hold na.. functions (one radial each).
    void FourCBlock(size_t a0, size_t na, const NR_Evaluator& eB, size_t b0, size_t nb,
                    const NR_Evaluator& eC, size_t c0, size_t nc, const NR_Evaluator& eD, size_t d0, size_t nd, double* out) const
    {
        eD.radials[d0]->Repulsion4CBlock(Primitives(), *radials[a0], *eB.radials[b0], *eC.radials[c0],
                                         &pols[a0], na, &eB.pols[b0], nb, &eC.pols[c0], nc, &eD.pols[d0], nd, out);
        size_t q=0;
        for (size_t a=0;a<na;a++) for (size_t b=0;b<nb;b++) for (size_t c=0;c<nc;c++) for (size_t d=0;d<nd;d++,q++)
            out[q] = out[q] * ns[a0+a] * eB.ns[b0+b] * eC.ns[c0+c] * eD.ns[d0+d];
    }

    //! \brief THE EXPONENTSETS (CP2K's "set"; user naming ruling 2026-12-07): the LMultiplets on ONE site built on ONE exponent list, of ANY l,
    //! wherever the basis file lists them (user 2026-12-07: "this is where we want as much sharing of exponents as possible, across
    //! polarization/l 'shells'").  Read from the basis's \c ExponentSetTable (by content: the centre and the exponents, bit for bit, after
    //! the reader's 0.1 % merge), not from the file's grouping.  Each entry lists its member LMultiplet indices into \c LMultiplets(),
    //! ascending; entries in order of their first member.  Coarser than \c LContractionGroups (one l, consecutive members).
    //! CLIENTS: \c MakeLocalGaussianSeries (one Hermite3 per set pair's primitive triple), \c SetPairTaskGroups (the GPW set-pair walk).
    const std::vector<std::vector<size_t>>& ExponentSets() const
    { return SetTableOverLMultiplets().Members(); }
    //! The basis's \c ExponentSetTable (PGData builds it at Init: ExponentSet note step S1, lane S 2026-12-08), checked to index the
    //! same contractions as \c LMultiplets (both are the runs of consecutive functions on one radial).  THROWS on a mismatch.
    const ExponentSetTable& SetTableOverLMultiplets() const
    {
        const ExponentSetTable& t=SetTable();
        if (t.NumContractions()!=LMultiplets().size())
            throw std::logic_error("NR_Evaluator: the ExponentSet table indexes "+std::to_string(t.NumContractions())
                                   +" contractions, the LMultiplets are "+std::to_string(LMultiplets().size()));
        return t;
    }
    //! \brief THE L-CONTRACTION GROUPS (OpenWork §4, lane H 2026-11-11; name: user ruling 2026-12-08): the LMultiplets cut into maximal
    //! runs of CONSECUTIVE contractions of ONE l on the same primitives (one ExponentSet, the same component list) --
    //! the slice of an \c ExponentSets entry at a single l.  This is Raffenetti's GENERAL contraction: k coefficient vectors over one
    //! exponent list (MOLOPT's two s contractions on one set are one group of k = 2).  A basis whose groups all have k = 1 is Raffenetti's
    //! SEGMENTED basis.  Each entry is a half-open range of LMultiplet indices into \c LMultipletRanges().  Consecutive only, so a
    //! group-ordered loop visits the LMultiplets in order (the canonical-quartet logic of the callers relies on it).  Read from the
    //! basis's \c ExponentSetTable (ExponentSet note step S1).
    const std::vector<std::pair<size_t,size_t>>& LContractionGroups() const
    { return SetTableOverLMultiplets().LContractionGroups(); }
    //! \brief A GROUP QUARTET of \c FourC at once (groups \a gA.. index each evaluator's \c LContractionGroups): for member LMultiplets
    //! (ia, ib, ic, id) of the four groups, \a out[m*n+q] with m=((ia*mb+ib)*mc+ic)*md+id and q=((a*nb+b)*nc+c)*nd+d (n=na*nb*nc*nd, the
    //! components of one member) is FourC of those functions, BIT FOR BIT (\c GaussianRF::Repulsion4CGroupBlock, then the four norms in
    //! FourC's order).  The per-primitive-quartet integrals are evaluated once per group quartet, not once per member quartet.
    void FourCGroupBlock(size_t gA, const NR_Evaluator& eB, size_t gB, const NR_Evaluator& eC, size_t gC,
                         const NR_Evaluator& eD, size_t gD, double* out) const
    {
        const GroupSlot A(*this,gA), B(eB,gB), C(eC,gC), D(eD,gD);
        GaussianRF::Repulsion4CGroupBlock(Primitives(), A.r.data(),A.m, B.r.data(),B.m, C.r.data(),C.m, D.r.data(),D.m,
                                          A.p,A.n, B.p,B.n, C.p,C.n, D.p,D.n, out);
        NormFourC(A, eB, B, eC, C, eD, D, out);
    }
    //! \brief THE THREADED ERI4 FILL'S INPUT (OpenWork §3 "thread-safe only by the serial-phase rule", lane H 2026-11-11): every group
    //! pair (gA <= gB) of this evaluator against itself, its primitive pairs' charge distributions, [Pair(gA,gB)][i*nj+j] (\c
    //! GaussianRF::PairTable).  Built SERIALLY -- it is the only place the threaded fill meets the parent's store -- and read by \c
    //! FourCGroupBlock(table, ...) on the workers.  An uncached compute (a Make): the fill builds it once per UniqueQuartets.
    using GroupPairΩ=std::vector<PrimitivePairTable>;
    GroupPairΩ MakeGroupPairΩ() const
    {
        const auto& G=LContractionGroups();
        const std::vector<LMultiplet>& sh=LMultiplets();
        GroupPairΩ t(G.size()*(G.size()+1)/2);
        for (size_t gb=0;gb<G.size();gb++) for (size_t ga=0;ga<=gb;ga++)
            t[gb*(gb+1)/2+ga]=GaussianRF::PairTable(Primitives(), *radials[sh[G[ga].first].begin], *radials[sh[G[gb].first].begin]);
        return t;
    }
    //! \c FourCGroupBlock of this evaluator against itself (gA <= gB, gC <= gD) with the Ω read from \a t (\c MakeGroupPairΩ): no
    //! cache is touched, so a worker may call it.  The same kernel body as the overload above, so the same bits.
    void FourCGroupBlock(const GroupPairΩ& t, size_t gA, size_t gB, size_t gC, size_t gD, double* out) const
    {
        if (gB<gA || gD<gC) throw std::invalid_argument("NR_Evaluator::FourCGroupBlock(table): a group pair out of order");
        const GroupSlot A(*this,gA), B(*this,gB), C(*this,gC), D(*this,gD);
        GaussianRF::Repulsion4CGroupBlock(A.r.data(),A.m, B.r.data(),B.m, C.r.data(),C.m, D.r.data(),D.m,
                                          A.p,A.n, B.p,B.n, C.p,C.n, D.p,D.n,
                                          t.at(gB*(gB+1)/2+gA), t.at(gD*(gD+1)/2+gC), out);
        NormFourC(A, *this, B, *this, C, *this, D, out);
    }
    //! \brief THE THREADED CROSS-BLOCK ERI4 FILL'S INPUT (lane H 2026-11-16, OpenWork §3 "thread-safe only by the serial-phase rule"):
    //! every group pair (gA of \a eA, gB of \a eB), its primitive pairs' charge distributions, [gA*nGroups(eB)+gB].  Looked up through
    //! THIS evaluator's store, where the store overload of \c FourCGroupBlock (called on this evaluator) puts them, so the Ω are the
    //! same objects and the fill the same bits.  SERIAL ONLY; read by \c FourCGroupBlock(ab, ..., cd, out) on the workers.
    GroupPairΩ MakeGroupPairΩ(const NR_Evaluator& eA, const NR_Evaluator& eB) const
    {
        const auto& GA=eA.LContractionGroups(); const auto& GB=eB.LContractionGroups();
        const std::vector<LMultiplet>& sa=eA.LMultiplets(); const std::vector<LMultiplet>& sb=eB.LMultiplets();
        GroupPairΩ t(GA.size()*GB.size());
        for (size_t ga=0;ga<GA.size();ga++) for (size_t gb=0;gb<GB.size();gb++)
            t[ga*GB.size()+gb]=GaussianRF::PairTable(Primitives(), *eA.radials[sa[GA[ga].first].begin], *eB.radials[sb[GB[gb].first].begin]);
        return t;
    }
    //! \c FourCGroupBlock with both pairs' Ω handed in (\a ab: slots A and B's, \a cd: slots C and D's, from \c MakeGroupPairΩ(eA,eB)):
    //! no store is touched, so a worker may call it.  The same kernel body as the store overload, so the same bits.
    void FourCGroupBlock(const PrimitivePairTable& ab, size_t gA, const NR_Evaluator& eB, size_t gB, const NR_Evaluator& eC, size_t gC,
                         const NR_Evaluator& eD, size_t gD, const PrimitivePairTable& cd, double* out) const
    {
        const GroupSlot A(*this,gA), B(eB,gB), C(eC,gC), D(eD,gD);
        GaussianRF::Repulsion4CGroupBlock(A.r.data(),A.m, B.r.data(),B.m, C.r.data(),C.m, D.r.data(),D.m,
                                          A.p,A.n, B.p,B.n, C.p,C.n, D.p,D.n, ab, cd, out);
        NormFourC(A, eB, B, eC, C, eD, D, out);
    }
    //! The worker count for a group-block fill: \c QCHEM_OPENMP_THREADS (serial by default).  (A store never evicts, so the \c
    //! MakeGroupPairΩ pointers always outlive the fill: the old "one worker under a lattice cache budget" case is gone with S5.)
    static int GroupBlockThreads() {return PairThreads();}
    //! \brief A GROUP TRIPLE of \c RepulsionThreeC / \c OverlapThreeC at once (this is the A slot, \a eC the fit): \a out[m*n+q] with
    //! m=(ia*mb+ib)*mc+ic and q=(a*nb+b)*nc+c is the per-element kernel's value BIT FOR BIT (the three norms in its order).
    void RepulsionThreeCGroupBlock(size_t gA, const NR_Evaluator& eB, size_t gB, const NR_Evaluator& eC, size_t gC, double* out) const
    {
        const GroupSlot A(*this,gA), B(eB,gB), C(eC,gC);   // the ab Ω are this parent's own; the fit's c only meets a local RNLM
        GaussianRF::Repulsion3CGroupBlock(Primitives(), A.r.data(),A.m, B.r.data(),B.m, C.r.data(),C.m, A.p,A.n, B.p,B.n, C.p,C.n, out);
        NormThreeC(A, eB, B, eC, C, out);
    }
    //! \c RepulsionThreeCGroupBlock of this block against itself (gA <= gB) and the fit \a eC, with the ab Ω read from \a t (\c
    //! MakeGroupPairΩ): no store is touched, so a worker may call it.  The same kernel body, so the same bits.
    void RepulsionThreeCGroupBlock(const GroupPairΩ& t, size_t gA, size_t gB, const NR_Evaluator& eC, size_t gC, double* out) const
    {
        if (gB<gA) throw std::invalid_argument("NR_Evaluator::RepulsionThreeCGroupBlock(table): a group pair out of order");
        const GroupSlot A(*this,gA), B(*this,gB), C(eC,gC);
        GaussianRF::Repulsion3CGroupBlock(A.r.data(),A.m, B.r.data(),B.m, C.r.data(),C.m, A.p,A.n, B.p,B.n, C.p,C.n, t.at(gB*(gB+1)/2+gA), out);
        NormThreeC(A, *this, B, eC, C, out);
    }
    //! \brief THE POINT-CHARGE COULOMB INTEGRALS of this block at the points \a pts[p0, p1) (lane S 2026-11-25, the δ-projection Hartree):
    //! for each point g and each function pair fa <= fb, \a sink(g, fa, fb, value) with value \f$(\chi_{fa}\chi_{fb}|\delta_g)=\int\chi_{fa}
    //! \chi_{fb}(r)/|r-r_g|\,dr\f$, normalized as \c Nuclear (whose single-unit-charge value it is, sign +).  \a t = \c MakeGroupPairΩ(),
    //! built serially by the caller: no store is touched here, so each worker runs its own point range.  Every (point, group pair) is one
    //! \c GaussianRF::PointCoulombGroupBlock.  No screening yet: every pair at every point.
    template <class Sink> void PointCoulombPass(const GroupPairΩ& t, const rvec3vec_t& pts, size_t p0, size_t p1, Sink&& sink) const
    {
        const auto& G=LContractionGroups();
        if (t.size()!=G.size()*(G.size()+1)/2) throw std::invalid_argument("NR_Evaluator::PointCoulombPass: the Ω table is not this block's group pairs");
        std::vector<GroupSlot> slot; slot.reserve(G.size());
        for (size_t g=0;g<G.size();g++) slot.emplace_back(*this,g);
        ::qchem::BasisSet::Gaussian::Evaluators::Internal::MnD::RNLM R;   // fully qualified: GaussianRF's alias of it is not exported
        std::vector<double> scratch, blk;
        for (size_t p=p0;p<p1;p++)
            for (size_t gb=0;gb<G.size();gb++) for (size_t ga=0;ga<=gb;ga++)
            {
                const GroupSlot &A=slot[ga], &B=slot[gb];
                const size_t n=A.n*B.n;
                blk.resize(A.m*B.m*n);
                GaussianRF::PointCoulombGroupBlock(A.r.data(),A.m, B.r.data(),B.m, A.p,A.n, B.p,B.n, t[gb*(gb+1)/2+ga], pts[p], R, scratch, blk.data());
                const double* o=blk.data();
                for (size_t ia=0;ia<A.m;ia++) for (size_t ib=0;ib<B.m;ib++, o+=n)
                    for (size_t a=0;a<A.n;a++) for (size_t b=0;b<B.n;b++)
                    {
                        const size_t fa=A.f0[ia]+a, fb=B.f0[ib]+b;
                        if (fb<fa) continue;   // the other orientation of a same-group pair: its (fb, fa) is visited too
                        sink(p, fa, fb, o[a*B.n+b]*ns[fa]*ns[fb]);
                    }
            }
    }
    //! Worker-safe as it stands (its kernel builds each Hermite3 locally).
    void OverlapThreeCGroupBlock(size_t gA, const NR_Evaluator& eB, size_t gB, const NR_Evaluator& eC, size_t gC, double* out) const
    {
        const GroupSlot A(*this,gA), B(eB,gB), C(eC,gC);
        GaussianRF::Overlap3CGroupBlock(A.r.data(),A.m, B.r.data(),B.m, C.r.data(),C.m, A.p,A.n, B.p,B.n, C.p,C.n, out);
        NormThreeC(A, eB, B, eC, C, out);
    }
    //! A GROUP PAIR of the Coulomb metric (this is the A slot): \a out[m*n+q], m=ia*mb+ib over member LMultiplets and q=a*nb+b over their
    //! components, is (a|b) with both norms.  No store is touched, so a worker may call it.
    void RepulsionTwoCGroupBlock(size_t gA, const NR_Evaluator& eB, size_t gB, double* out) const
    {
        const GroupSlot A(*this,gA), B(eB,gB);
        GaussianRF::Repulsion2CGroupBlock(A.r.data(),A.m, B.r.data(),B.m, A.p,A.n, B.p,B.n, out);
        double* o=out;
        for (size_t ia=0;ia<A.m;ia++) for (size_t ib=0;ib<B.m;ib++)
            for (size_t a=0;a<A.n;a++) for (size_t b=0;b<B.n;b++) *o++ *= ns[A.f0[ia]+a]*eB.ns[B.f0[ib]+b];
    }
    //! \brief The species field's 3-centre matrix by group pair: \a sink(i, j, v) for every j >= i with v = \c OperatorThreeC(i, j, g) to
    //! roundoff.  One Hermite3 per primitive triple serves every member pair, component pair and term of \a g.
    template <class Sink> void ForOperatorThreeC(const Math::CartGaussian& g, Sink&& sink) const
    {
        const GaussianRF gr(g.alpha, g.center, GaussDegree(g));
        std::vector<Polarization> pg; std::vector<double> wg;
        for (const auto& t : g.terms) { pg.push_back(Polarization(t.p)); wg.push_back(t.c); }
        std::vector<double> T;
        for (size_t gb=0;gb<LContractionGroups().size();gb++) for (size_t ga=0;ga<=gb;ga++)
        {
            const GroupSlot A(*this,ga), B(*this,gb);
            const std::vector<const Polarization*> pa(A.m,A.p), pb(B.m,B.p);
            const std::vector<size_t> na(A.m,A.n), nb(B.m,B.n);
            T.assign(A.m*A.n*B.m*B.n, 0.0);
            GaussianRF::Overlap3CSetBlock(A.r.data(),pa.data(),na.data(),A.m, B.r.data(),pb.data(),nb.data(),B.m, gr, pg.data(),wg.data(),pg.size(), T.data());
            for (size_t ia=0;ia<A.m;ia++) for (size_t a=0;a<A.n;a++) for (size_t ib=0;ib<B.m;ib++) for (size_t b=0;b<B.n;b++)
                SinkPair(A.f0[ia]+a, B.f0[ib]+b, T[(ia*A.n+a)*B.m*B.n+ib*B.n+b], sink);
        }
    }
    //! The same for \c RepulsionThreeC(i, j, c, alpha), the field's long range.  \a t = \c MakeGroupPairΩ(), so one table serves every charge.
    template <class Sink> void ForRepulsionThreeC(const GroupPairΩ& t, const rvec3_t& c, double alpha, Sink&& sink) const
    {
        const GaussianRF gr(alpha, c, 0);
        const GaussianRF* rc=&gr;
        const Polarization s0(Math::Monomial{0,0,0});
        std::vector<double> T;
        for (size_t gb=0;gb<LContractionGroups().size();gb++) for (size_t ga=0;ga<=gb;ga++)
        {
            const GroupSlot A(*this,ga), B(*this,gb);
            T.resize(A.m*A.n*B.m*B.n);
            GaussianRF::Repulsion3CGroupBlock(A.r.data(),A.m, B.r.data(),B.m, &rc,1, A.p,A.n, B.p,B.n, &s0,1, t.at(gb*(gb+1)/2+ga), T.data());
            const double* o=T.data();
            for (size_t ia=0;ia<A.m;ia++) for (size_t ib=0;ib<B.m;ib++) for (size_t a=0;a<A.n;a++) for (size_t b=0;b<B.n;b++)
                SinkPair(A.f0[ia]+a, B.f0[ib]+b, *o++, sink);
        }
    }
private:
    //! A raw matrix element of a group pair ga <= gb, normed, if it is the pair's j >= i one (the other is visited too, in the same group).
    template <class Sink> void SinkPair(size_t i, size_t j, double raw, Sink& sink) const {if (j>=i) sink(i, j, raw*ns[i]*ns[j]);}
    //! One slot of a group block: the group's member radials, their first functions, and the shared component list.
    struct GroupSlot
    {
        std::vector<const GaussianRF*> r;
        std::vector<size_t>            f0;
        const Polarization*            p=nullptr;
        size_t                         n=0, m=0;
        GroupSlot(const NR_Evaluator& e, size_t g)
        {
            const std::vector<LMultiplet>& sh=e.LMultiplets();
            const auto& G=e.LContractionGroups();
            if (g>=G.size()) throw std::out_of_range("NR_Evaluator group block: group "+std::to_string(g)+" of "+std::to_string(G.size()));
            for (size_t s=G[g].first;s<G[g].second;s++) { r.push_back(e.radials[sh[s].begin]); f0.push_back(sh[s].begin); }
            m=r.size(); n=sh[G[g].first].end-sh[G[g].first].begin; p=&e.pols[f0[0]];
        }
    };
    //! The four norms, in FourC's order, onto a group quartet's block.
    void NormFourC(const GroupSlot& A, const NR_Evaluator& eB, const GroupSlot& B, const NR_Evaluator& eC, const GroupSlot& C,
                   const NR_Evaluator& eD, const GroupSlot& D, double* out) const
    {
        const size_t n=A.n*B.n*C.n*D.n;
        double* o=out;
        for (size_t ia=0;ia<A.m;ia++) for (size_t ib=0;ib<B.m;ib++) for (size_t ic=0;ic<C.m;ic++) for (size_t id=0;id<D.m;id++, o+=n)
        {
            size_t q=0;
            for (size_t a=0;a<A.n;a++) for (size_t b=0;b<B.n;b++) for (size_t c=0;c<C.n;c++) for (size_t d=0;d<D.n;d++,q++)
                o[q] = o[q] * ns[A.f0[ia]+a] * eB.ns[B.f0[ib]+b] * eC.ns[C.f0[ic]+c] * eD.ns[D.f0[id]+d];
        }
    }
    void NormThreeC(const GroupSlot& A, const NR_Evaluator& eB, const GroupSlot& B, const NR_Evaluator& eC, const GroupSlot& C, double* out) const
    {
        const size_t n=A.n*B.n*C.n;
        double* o=out;
        for (size_t ia=0;ia<A.m;ia++) for (size_t ib=0;ib<B.m;ib++) for (size_t ic=0;ic<C.m;ic++, o+=n)
        {
            size_t q=0;
            for (size_t a=0;a<A.n;a++) for (size_t b=0;b<B.n;b++) for (size_t c=0;c<C.n;c++,q++)
                o[q] = o[q] * ns[A.f0[ia]+a] * eB.ns[B.f0[ib]+b] * eC.ns[C.f0[ic]+c];
        }
    }
public:


private:
    // One monomial term of a per-atom local Gaussian operator: the atom's GaussianRF (SHARED across its
    // polynomial terms -- built once per atom image), the term's Cartesian-monomial Polarization, and its coeff.
    struct OpTerm { std::shared_ptr<GaussianRF> gr; Polarization pol; double c; size_t site=0; };   // site: the atom (Sites() order) it images
    // Flatten the structure's per-atom operators (opForZ(Z_a) at R_a) into (gr, pol, c) terms for the 3-centre
    // Overlap3C loop.  For a PERIODIC cell (\a A non-null) the local potential is the FIXED periodic field, so
    // each atom is placed at every IMAGE within (operator reach + max orbital reach) of the home atom: an
    // operator co-located with an imaged chi_j atom that lands near a home orbital contributes, so home-cell
    // atoms alone under-count (measured: Si Gamma -7.67 vs -7.11).  The operator is compact (Gaussian tail), so
    // the set of image layers is finite; a far one still lands in the list but Overlap3C screens it to ~0.  \a A null =
    // the FINITE (molecule/box) limit: home atoms only.  One GaussianRF per atom image, shared by its terms.
    std::vector<OpTerm> BuildOpTerms(const Structure* cl,
                                     const std::function<Gaussian::LatticeSum1E::GaussianFunction(int)>& opForZ,
                                     const UnitCell* A) const
    {
        double maxOrbReach=0.0;                              // the product of two orbitals can spread this far
        for (auto i:indices())
        {
            double amin=radials[i]->GetExponents()[0];
            for (double e:radials[i]->GetExponents()) amin=std::min(amin,e);
            maxOrbReach=std::max(maxOrbReach, std::sqrt(-std::log(kScreenEps())/amin));
        }
        std::vector<OpTerm> ops;
        for (size_t ia=0; ia<cl->Sites().size(); ia++)
        {
            const Site& a=cl->Sites()[ia];
            Gaussian::LatticeSum1E::GaussianFunction g=opForZ(a.Z);
            const int Lg=GaussDegree(g);
            auto place=[&](const rvec3_t& center)
            {
                auto gr=std::make_shared<GaussianRF>(g.alpha, center, Lg);
                for (const auto& t : g.terms) ops.push_back({gr, Polarization(t.p), t.c, ia});
            };
            if (!A) { place(a.R); continue; }           // finite: home atom only
            // The images that matter are those within (operator reach + orbital reach) of a HOME basis centre chi_i (the lattice
            // sum fixes chi_i in the home cell), NOT of the operator's own home position: the two spheres differ by tau_op - tau_i.
            // Filtering on |Roff| alone dropped, for each chi_i, the operator images on the far side of its neighbours -- and
            // DIFFERENT ones for translation-equivalent sites at different tau_i (MnO AFM-II: the two Mn got V_short blocks 2e-3
            // apart; GPW.VshortIsTranslationInvariant, OpenWork §3 "MnO accuracy", 2026-10-23).  So widen by the farthest home centre.
            double homeSpan=0.0;
            for (auto i:indices()) homeSpan=std::max(homeSpan, norm(radials[i]->GetCenter()-a.R));
            const double rEnum=std::sqrt(-std::log(kScreenEps())/g.alpha)+maxOrbReach;   // operator reach + orbital reach
            const double rKeep=rEnum+homeSpan;
            for (const auto& n : LatticePointsInSphere(*A, rKeep + A->GetMaximumCellEdge()))
            {
                const rvec3_t Roff=A->ToCartesian(rvec3_t(double(n.x),double(n.y),double(n.z)));
                const rvec3_t Rc=a.R+Roff;
                bool near=false;                              // within rEnum of SOME home basis centre
                for (auto i:indices()) if (norm(Rc-radials[i]->GetCenter())<=rEnum) {near=true; break;}
                if (near) place(Rc);
            }
        }
        return ops;
    }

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
    //! \brief The collocation KERNEL: two exact algorithms for the SAME integral tables (the separable cube or the reference box walk; the
    //! exp recurrence or a direct exp), so the choice is this evaluator's own implementation detail -- face 2, like an ERI algorithm -- and
    //! not a run input.  PRIVATE and FIXED at production: no public setter (the user, 2026-11-23: a basis describes functions through
    //! op(r)/grad(r), its integral tables and symmetry, and the old \c ToleranceBinding::BindRoute served a test outside those), and
    //! fixed because the box tasks and the integrate-back memos are built with it -- a second kernel in one memo would mix the two.  The
    //! kernel A/B tests set it through their friend (\c CollocationRouteTests, src/forward.H) on a fresh basis, before any work.
    CollocationRoute                   itsRoute;
    friend class ::CollocationRouteTests;
    mutable std::vector<LMultiplet>         itsLMultiplets;          //!< the LMultiplet partition (lazy; geometry-fixed)
    qchem::LazyLock                    itsLMultipletsLock, itsBoxTasksLock;   //!< the two lazies above/below (outer-loop workers)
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
    mutable std::map<std::string, std::shared_ptr<const LatticeSeries>> itsSeries;   //!< the R-resolved 1E series (content-keyed)
    qchem::LazyLock                    itsSeriesLock;      //!< filled from concurrent k blocks
    mutable std::map<std::string, double> itsReach;       //!< SeriesReach per (kernel, eps, LMultiplet type pair) (content-keyed)
    qchem::LazyLock                    itsReachLock;
};

static_assert(is1E_Evaluator <NR_Evaluator>, "NR_Evaluator must satisfy is1E_Evaluator");
static_assert(isDFT_Evaluator<NR_Evaluator>, "NR_Evaluator must satisfy isDFT_Evaluator (ThreeC kernel)");
static_assert( isHF_Evaluator<NR_Evaluator>, "NR_Evaluator must satisfy isHF_Evaluator (FourC kernel)");

} //namespace
