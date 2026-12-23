// File: Calculation/CoulombRoutePolicy.C  THE MOLECULAR COULOMB-ROUTE HEURISTIC (policy CoulombRoute; lane S 2026-11-27, Q2 follow-up).
//! \file Calculation/CoulombRoutePolicy.C
//! \brief THE MOLECULAR COULOMB-ROUTE HEURISTIC (policy CoulombRoute; lane S 2026-11-27, Q2 follow-up).
//! \ingroup qchem
//
// THE RULING (user 2026-11-27, relayed by the controller): ""The memory grows as N⁴" right and right ... so it is very problem dependent,
// which means emphasizing fixed defaults is folly.  However if we can make a heuristic guess at the fasted route, that is very useful.  It
// would be good to have all of our heuristics easy to locate and fine tune, in the code."  So a density model whose Hartree route is NOT
// stated gets the route this policy predicts is CHEAPEST among those that meet eps; a stated route always wins (MoleculeSetup).
//
// EVERY CONSTANT OF THE HEURISTIC IS IN THIS FILE, in one struct (CoulombRouteCalibration), each with its measurement record.  The rigorous
// part (operation COUNTS, a function of the run's sizes) and the empirical part (the per-operation cost RATIOS, the mesh growth, the
// eligibility gate) are kept apart (CLAUDE.md, rigorous vs empirical): CountRouteOperations is the count, the calibration is named, and the
// one place they combine is PredictRouteCosts, whose report row prints both.
//
// THE CANDIDATES.
//  - Exact J (coulomb.route Exact): the four-centre J_ij = Σ_kl (ij|kl) D_kl, the tensor built once and contracted every iteration.  Meets
//    eps always (it is the exact operator; PySCF-checked, Q2).  RAM: its Direct ERI4 tensor (policy::PredictERI4Bytes, a count).
//  - Delta / radial Poisson (coulomb.fit Delta): rho on the XC mesh, a radial Poisson solve per atom.  Its cost is per mesh POINT, and its
//    own eps audit climbs the mesh beyond what XC alone needs (kPoissonMeshGrowth).  Not eligible on a heavy all-electron molecule: the
//    OpenWork §3 row "The δ Poisson Hartree (the molecular default) misses ε on heavy all-electron molecules" (poissonAllElectronZCeiling).
//  - The Gaussian RI-J fit (coulomb.fit Auxiliary): NOT eligible -- it misses eps by 0.1-10 mHa on every Q2 molecule (OpenWork §3 "The
//    Gaussian RI-J fit misses ε": an aux basis generated from the orbital basis is the target).  Listed, so the report shows why.
//  - Analytic (ij|δ_g): listed, never picked (20-500× Poisson, OpenWork §4).
//  - Future (not a candidate yet): exact J INTEGRAL-DIRECT, recomputing the quartets each iteration with no 8·Nq RAM (OOD V-DIRECT-SCF).
//
// THE PICK: the cheapest eligible route by predicted operations.  If exact J does not fit in RAM and Poisson is not eps-eligible, WARN AND
// RUN on Poisson, naming the expected eps miss.  If nothing fits, the ERI4 / mesh policies downstream refuse on resources as they do now.
export module qchem.CoulombRoutePolicy;
import std.compat;

export namespace qchem::policy
{

//! \brief THE HEURISTIC'S CALIBRATION: every empirical number of the route choice, in one place (the user's "easy to locate and fine tune").
//! Costs are RATIOS to one reference operation, the exact-J contraction of one STORED Direct-tensor double per SCF iteration (= 1), because the pick only
//! compares routes and seconds-per-operation are per box (controller amendment 1, 2026-11-27).  \c secondsPerReferenceOp converts for the
//! report's wall estimate only.
//!
//! MEASUREMENT RECORD #1: the Q2 table (doc/Records/Q2MolecularCoulombRoutes.md), LDA dzvp all-electron H₂O, CH₄, SF₆, TeF₆ at eps 1e-5 and
//! 1e-6, 4 threads, on a BUSY SHARED box (janr1, no FMA): every figure below is loose by ~2.5× (TeF₆ AE exact J ran 6.5 s/iteration at eps
//! 1e-5 and 16.7 s at 1e-6 on the same mesh and tensor).  Re-measure on a quiet box before tuning finer than that.
struct CoulombRouteCalibration
{
    //! Seconds per reference operation (one STORED Direct-tensor double, n_i(n_i+1)/2 n_j² of them, contracted once).  Q2: TeF₆ AE eps
    //! 1e-5, (6.46 s/it − ~0.9 s XC) over 1.4e8 stored doubles ≈ 4e-8; SF₆ AE (1.42 − ~0.4) over 7.1e7 ≈ 1.4e-8.  Busy box, 4 threads.  Used
    //! only for the report's predicted wall.
    double secondsPerReferenceOp = 4.0e-8;
    //! Building one quartet, in contractions: the tensor is built once (on the first Fock build).  ⚠ UNCALIBRATED: Q2's timings do not
    //! separate the build (it sits inside the first iteration), so 3 is a PLACEHOLDER of the right order, and the run report's policy row
    //! prints "uncalibrated" beside it (\c quartetBuildRatioMeasured) until a measurement record replaces it (controller 2026-11-27).
    double quartetBuildRatio = 3.0;
    bool   quartetBuildRatioMeasured = false;
    //! The XC term's cost per mesh point per iteration, in contractions: common to both routes on the same mesh, it matters only through
    //! the larger mesh the Poisson route climbs to.  Q2: CH₄ AE exact 0.32 s/it on 1.2e5 points, H₂O AE 0.12 s/it on 7.2e4 ≈ 2-3e-6 s/point
    //! ≈ 60 reference operations (busy box).
    double xcPerMeshPoint = 60.0;
    //! The δ Poisson route's cost per mesh point per iteration (XC included: the two share the collocation), in contractions.  Q2, s/it over
    //! the Poisson arm's own final mesh: CH₄ 1.8e-5, H₂O 1.4e-5, SF₆ 2.6e-5, TeF₆ 2.3e-5 (eps 1e-5) to 3.3e-5 (1e-6) s/point ≈ 500
    //! reference operations (busy box).
    double poissonPerMeshPoint = 500.0;
    //! How much larger the mesh the Poisson route's eps audit climbs to is than the mesh XC alone settles on: Q2's final-rung point ratio,
    //! Poisson arm over exact arm, eps 1e-5: CH₄ 1.0, H₂O 1.25, SF₆ 2.9, TeF₆ 1.8; eps 1e-6: CH₄ 2.5, H₂O 2.2, SF₆ 1.3, TeF₆ 2.6.  Median 2.
    double poissonMeshGrowth = 2.0;
    //! Iterations to price a run at (both routes: Q2's median is 10).
    double iterationsGuess = 10.0;
    //! THE EMPIRICAL ELIGIBILITY GATE of the Poisson route on an ALL-ELECTRON molecule: the largest Z it is trusted to meet eps for.  A STAND-IN
    //! for an open DEFECT, not physics: OpenWork §3 "The δ Poisson Hartree (the molecular default) misses ε on heavy all-electron molecules,
    //! and a tighter ε does not help".  Q2: S (16) is inside eps at 1e-6 (3× over at 1e-5), Te (52) misses by 14-180×.  Closing that row
    //! removes this gate (set it to 0 = no ceiling).
    int poissonAllElectronZCeiling = 18;
    //! The fraction of the available memory the exact-J tensor may claim (as kERI4WarnFraction: the rest of the run needs the other half).
    double exactRamFraction = 0.5;
};
inline constexpr CoulombRouteCalibration kCoulombRouteCalibration{};

//! What setup already knows about the run, for the count (no basis is built: \a blockSizes are predicted from the basis file).
struct CoulombRouteInputs
{
    std::vector<size_t> blockSizes;   //!< the orbital blocks' function counts (one block when no symmetry is imposed)
    double meshPoints=0.0;            //!< the XC mesh's ENTRY rung, predicted (atoms × nRadial × angular points)
    bool   allElectron=true;
    int    Zmax=0;                    //!< the heaviest element
    double exactBytes=0.0;            //!< the exact-J Direct tensor's predicted bytes (policy::PredictERI4Bytes, DirectOnly, the high end)
    //! The memory the exact-J tensor is judged against.  A route choice that changes the numbers must read the DETERMINISTIC budget
    //! (QueryMemoryBudget), never the live figure: otherwise the same deck gives different energies depending on what else the box is
    //! running (controller 2026-11-27).  ExactCoulomb's own warn/refuse reads the ResourceRoom; it never changes a number.
    double availableBytes=0.0;
};

//! THE RIGOROUS PART: operation counts.  \c quartets is the number of stored (ij|kl) doubles of the Direct tensor (policy::CountERI4Bytes / 8).
struct CoulombRouteCounts { double quartets=0.0, meshPoints=0.0; };
inline CoulombRouteCounts CountRouteOperations(const CoulombRouteInputs& in, double quartetBytes)
{
    return {quartetBytes/8.0, in.meshPoints};
}

enum class PickedCoulombRoute { Exact, Delta };
struct CoulombRouteCandidate
{
    std::string name;
    double      ops=0.0;        //!< predicted cost of the whole run, in reference operations (contractions)
    double      seconds=0.0;    //!< ops × secondsPerReferenceOp: the report's estimate only
    double      bytes=0.0;      //!< the route's own large holder (exact: its tensor; others: not predicted here)
    bool        eligible=false;
    std::string whyNot;         //!< empty when eligible
};
struct CoulombRouteChoice
{
    PickedCoulombRoute route=PickedCoulombRoute::Delta;
    std::vector<CoulombRouteCandidate> candidates;
    std::string why;            //!< the pick's reason, one line
    bool        warn=false;     //!< no candidate met eps within RAM: Poisson runs, and its eps miss is expected
};

//! \brief THE COMBINATION, in one visible place: the counts × the calibration, the eligibility, the pick.
inline CoulombRouteChoice PredictRouteCosts(const CoulombRouteInputs& in, double quartetBytes,
                                            const CoulombRouteCalibration& cal=kCoulombRouteCalibration)
{
    const CoulombRouteCounts n=CountRouteOperations(in, quartetBytes);
    CoulombRouteChoice out;
    auto seconds=[&](double ops){return ops*cal.secondsPerReferenceOp;};

    CoulombRouteCandidate exact{"exact J (four-centre)"};
    exact.ops=(cal.iterationsGuess+cal.quartetBuildRatio)*n.quartets + cal.iterationsGuess*cal.xcPerMeshPoint*n.meshPoints;
    exact.seconds=seconds(exact.ops); exact.bytes=in.exactBytes;
    exact.eligible=in.exactBytes<=cal.exactRamFraction*in.availableBytes;
    if (!exact.eligible) exact.whyNot="its ERI4 tensor exceeds "+std::to_string(int(100*cal.exactRamFraction))+"% of the memory budget";

    CoulombRouteCandidate delta{"delta, radial Poisson (rho on the XC mesh)"};
    delta.ops=cal.iterationsGuess*cal.poissonPerMeshPoint*cal.poissonMeshGrowth*n.meshPoints;
    delta.seconds=seconds(delta.ops);
    delta.eligible=!(in.allElectron && cal.poissonAllElectronZCeiling>0 && in.Zmax>cal.poissonAllElectronZCeiling);
    if (!delta.eligible) delta.whyNot="misses eps on an all-electron molecule with Z > "+std::to_string(cal.poissonAllElectronZCeiling)
                                     +" (OpenWork §3, the heavy all-electron delta row)";

    out.candidates={exact, delta,
                    {"Gaussian RI-J (auxiliary fit)", 0.0, 0.0, 0.0, false, "misses eps by 0.1-10 mHa on every Q2 molecule (OpenWork §3, the RI-J row)"},
                    {"delta, analytic (ij|delta_g)",  0.0, 0.0, 0.0, false, "20-500x the Poisson route (OpenWork §4)"}};

    if (exact.eligible && (!delta.eligible || exact.ops<=delta.ops))
    {
        out.route=PickedCoulombRoute::Exact;
        out.why=delta.eligible ? "the cheaper of the routes that meet eps" : "the only route that meets eps within RAM";
    }
    else if (delta.eligible)
    {
        out.route=PickedCoulombRoute::Delta;
        out.why=exact.eligible ? "the cheaper of the routes that meet eps" : "exact J does not fit in RAM";
    }
    else
    {
        out.route=PickedCoulombRoute::Delta;
        out.warn=true;
        out.why="no route meets eps within RAM: exact J does not fit, and the delta route is expected to miss eps on this heavy "
                "all-electron molecule (OpenWork §3) -- state coulomb.route Exact on a bigger box, or a pseudopotential";
    }
    return out;
}

} // namespace qchem::policy
