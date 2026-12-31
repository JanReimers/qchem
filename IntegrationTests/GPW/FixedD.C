// File: IntegrationTests/GPW/FixedD.C  THE FIXED-D PROBE (lane A 2026-11-29; doc/OpenWork.md §3 "Tier escapes").
//
// WHY THIS EXISTS.  The user, 2026-11-29: "Right now we are 5% code development, 95% waiting for tests.  This will degrade 1% code
// development, 99% waiting if we are not careful."  Every tier escape (short passed, then long or the panel failed) is asked "why could
// short not catch it?" and "can a short test capture it?".  November's three real accuracy escapes were each a grid, screening or routing
// change that moved a transition-metal-oxide anchor at k222 or on a vendored-state restart, and only the panel saw them.  No SCF moved:
// the HAMILTONIAN AT A FIXED D moved, and a fixed D needs no SCF.  And the user's direction the same day: "should we be incorporating
// converged saved states into the UT/IT tests ... If restored states start acting differently for any reason we catch it right away.
// Maybe only 10-20% of tests need to be full SCF."
//
// So a probe RESTORES a vendored converged state (decks/states/) on its own setup and, without converging anything:
//   1. REFUSES BY NAME a restore whose producer settings differ from the run's in any key the test does not state (the fingerprint's
//      WARM class restarts warm and names each difference; a gate demands an exact resume, or exactly its stated differences);
//   2. measures the Hamiltonian at that D against an INDEPENDENT ROUTE per tolerance a change can move it through
//      (\c SolidCalculation::ToleranceAudit): every pair on the finest level against the pair routing, a 100x tighter collocation floor
//      against the D-aware screen -- pin 10's instruments, in the same test;
//   3. takes ONE bounded SCF step, whose first iterate is the SCF's own E and [F,D] at the restored D (no mixing has happened yet):
//      any Hamiltonian change shows in them.  On a density-mixing restore both are read at the OUTPUT of that step, F[D]'s fill (policy
//      RestoredStart, 2026-12-28).  The test pins both, re-judged by pin 10 when they move (the vendored file is never refreshed).
// Seconds of the short tier, not the panel's minutes.  The material files gate it.
//
// WHY THE PINS, beside the refusal (controller ruling 2026-11-29): the fingerprint records every SETTING a state was produced on, and a
// difference in one refuses here by name; but no setting can record a RULE changed in code -- the pair routing's relative -> absolute
// bound (4cb017f0), the k-fold's D-aware screen on |P(R)| (3c973a2b8) -- and those are exactly the escapes.  A rule change moves the
// energy and [F,D] at a fixed D, so the pins see it; the two routes say whether the new number is the right one.  The routes are audited
// OUTSIDE the one step's BoundedSCF scope, so scripts/anchordiff compares what they print.
export module qchem.Tests.FixedD;
import std.compat;
import qchem.Json;   // nlohmann::json, from its ONE owner (Common/Json.C)
export import qchem.SolidCalculation;
export import qchem.Deck;
import qchem.SCFCap;          // BoundedSCF: the one step is a bounded loop by design
import qchem.SCFIterator;     // IterationRow: the first iterate's E and [F,D]
import qchem.SCFParams;
import qchem.SolidState;      // ReadSolidState: the file's banked energy and [F,D], printed beside the pins
import qchem.BasisSet.Gaussian.Lattice.GPWTolerances;

export namespace qchem::fixedD
{

//! \brief CALIBRATION, the pair routing's DELIVERED energy accuracy at its default tolerance (\c kPairRoutingEps 1e-7): the energy against
//! every pair on the finest level.  There is no rigorous energy bound yet (the routing bound is per pair; OpenWork "pair routing from
//! eps"), so the gate reads the calibration's own measurement record (GPWTolerances.C \c kPairRoutingEps): TiO2 k222 converged to < 1e-8
//! Ha at 1e-7; NaF q9 k222 3 nHa; Na / Li / MnO / Si <= 5 nHa; the 2026-11-28 pin-10 re-judges MnO2 3-4 nHa, NiO 0.6 nHa (SCF-level).
//! The relative rule it replaced was 322 uHa lean on the beta-MnO2 control basis (4cb017f0).
//! PER ATOM since 2026-12-11 (lane A, the static V_long route's quadrature floor on the same absolute pair bound): the finest-level
//! reference now lifts the static route too, so the gate measures both, and the routing error is a sum over pairs, so it grows with the
//! cell (user 2026-12-11: the energy calibration per ATOM).  Measured at the vendored D's, 1e-7: NiO k222 2.57e-8 (4 atoms, 6.4e-9 per
//! atom; was 3.9e-9 with the density routing alone), MnO k222 uniform 7.1e-9 (4), beta-MnO2 r015 1.5e-10 (6); the scan of
//! ~/Code/qchem6-runs/anchors/lane-a-pairrouting/ read <= 2.6e-8 per cell on Si / NaF / MnO2 / NiO.  A calibration until OpenWork
//! "pair routing from eps" derives the routing tolerance from the target.
inline constexpr double kRoutingDeliveredPerAtom = 1.0e-8;
inline constexpr double RoutingDelivered(std::size_t atoms) { return kRoutingDeliveredPerAtom*static_cast<double>(atoms); }

//! The screening route's reference: the collocation floor \c densityEps this much tighter than the run's (lane S judged the k-fold's NiO
//! move at 1e-12 against the default 1e-10, 2026-11-24).
inline constexpr double kScreenTighter = 1.0e-2;

//! The Hamiltonian at a calculation's D against the two INDEPENDENT ROUTES (pin 10's instruments): what a rule change in the routing or
//! the collocation screen is judged against.
struct Routes
{
    double routingΔE=0.0, routingΔH=0.0;   //!< production minus every pair on the finest level (pairRoutingEps 1e-300): dE, max|dH_ij|
    double screenΔE=0.0,  screenΔH=0.0;    //!< production minus the collocation floor densityEps x kScreenTighter
    double seconds=0.0;                    //!< both references' wall time
};

//! Audit  c's Hamiltonian at its D -- the last iterate's, or the restored one before any iteration (\c ToleranceAudit) -- on both
//! routes.  Each reference builds its own basis and Hamiltonian (OpenWork §4: on the Becke mesh that is minutes).  THROWS when a reference
//! is refused on resources: a gate must run.  Printed OUTSIDE any BoundedSCF scope, so scripts/anchordiff compares it.
Routes AuditRoutes(const SolidCalculation& c)
{
    const auto t0=std::chrono::steady_clock::now();
    const BasisSet::Gaussian::GPWTolerances run=c.SizedSetup()->opts.solid.tolerances;
    auto audit=[&](BasisSet::Gaussian::GPWTolerances ref, const std::string& name)
    {
        auto R=c.ToleranceAudit(ref, name);
        if (!R) throw std::runtime_error("fixedD::AuditRoutes: the "+name+" reference was refused on resources ("+R.Error().when+")");
        return R.TakeValue();
    };
    BasisSet::Gaussian::GPWTolerances fin=run;   fin.pairRoutingEps=1e-300;
    BasisSet::Gaussian::GPWTolerances tight=run; tight.densityEps=BasisSet::Gaussian::DensityEps(run)*kScreenTighter;   // the value USED: an unstated one is stored as 0
    if (!(BasisSet::Gaussian::DensityEps(tight)<BasisSet::Gaussian::DensityEps(run)))
        throw std::logic_error("fixedD::AuditRoutes: the screening reference is no tighter than the run, so its route would compare the run with itself");
    const auto Rr=audit(fin,   "every pair on the finest level (pairRoutingEps 1e-300)");
    const auto Rs=audit(tight, "collocation floor densityEps x 1e-2");
    Routes r{.routingΔE=Rr.ΔE, .routingΔH=Rr.maxAbsΔH, .screenΔE=Rs.ΔE, .screenΔH=Rs.maxAbsΔH};
    r.seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
    std::printf("[fixed D] routes at D: routing dE %.3e (max|dH| %.3e)  screening dE %.3e (max|dH| %.3e)  %.1f s\n",
                r.routingΔE, r.routingΔH, r.screenΔE, r.screenΔH, r.seconds);
    return r;
}

//! What one probe measured at a restored state's D.
struct Probe
{
    std::vector<std::string> warm;         //!< the restore's WARM differences, as \c RestartSummary names them (empty: an exact resume)
    std::optional<Routes> routes;          //!< the two routes at the restored D (empty when the probe was asked for the pins only)
    double E1=0.0;                         //!< the SCF's first iterate at the restored D: total energy
    //! ... and its WORST BLOCK's [F,D] (the trace's "[F,D]max"): the operator pin at the vendored D.  The anchors were set in this measure,
    //! which OpenWork row 386 left as the accelerators' own; the stop measure moved to [F,D]_occ (\c FD1occ), an operator pin just the same.
    double FD1=0.0;
    double FD1occ=0.0;                     //!< ... and its [F,D]_occ (the stop measure; printed)
    double savedE=0.0;                     //!< what the PRODUCER banked in the file (its last iterate): printed, never gated
    double seconds=0.0;                    //!< the probe's wall time (the routes, if asked, and the one step), setup excluded
};

//! Probe \a c, built by \c PrepareRestart (or \c deck::Prepare on a restart deck) and not yet iterated.  \a expectedWarm: the WARM
//! fingerprint differences the test states (a substring of each \c RestartSummary::warm line); any OTHER difference THROWS, naming it --
//! a restore onto settings the state was not produced on cannot hold a pin.  \a schedule runs the one step (each stage capped at one
//! iteration, under a \c BoundedSCF).  \a withRoutes: audit both routes first (\c AuditRoutes); a SHORT gate pins E1 and [F,D] only (each
//! route rebuilds a Hamiltonian) and leaves the routes to its periodic owner.
Probe Measure(SolidCalculation& c, const std::vector<SCFStage>& schedule, const std::vector<std::string>& expectedWarm={}, bool withRoutes=true)
{
    const auto t0=std::chrono::steady_clock::now();
    Probe p;
    const auto& from=c.RestartedFrom();
    if (!from) throw std::logic_error("fixedD::Measure: the calculation was not restored from a saved state");
    p.warm=from->warm;
    std::string unstated;
    for (const std::string& w : p.warm)
    {
        bool stated=false;
        for (const std::string& e : expectedWarm) stated |= w.find(e)!=std::string::npos;
        if (!stated) unstated+="\n  "+w;
    }
    if (!unstated.empty())
        throw std::runtime_error("fixedD::Measure: REFUSED -- the state "+from->path+" was produced on other settings than this run's, and the "
                                 "test does not state these differences:"+unstated);
    std::printf("[fixed D] %s restore of %s\n", p.warm.empty() ? "EXACT" : "WARM (stated)", from->path.c_str());
    if (withRoutes) p.routes=AuditRoutes(c);

    // THE ONE STEP: the first iterate's E and [F,D] are the SCF's own at the restored D (it builds F from D before it mixes anything).
    bool first=true;
    c.OnIteration([&](const SCFIterator::IterationRow& row)
    {
        if (!first) return;
        first=false;
        p.E1 =row.eb.GetTotalEnergy();
        p.FD1=row.ValueOf("[F,D]max").value();   // a row that measured none throws: the probe is about it
        p.FD1occ=row.ValueOf("[F,D]").value();
    });
    {
        BoundedSCF bounded("the fixed-D probe: one step at a restored state reads its first iterate's E and [F,D]; it converges nothing");
        (void)c.Converge(schedule, [](SCFParams& s){ s.NMaxIter=1; });
    }
    c.OnIteration(nullptr);
    if (first) throw std::logic_error("fixedD::Measure: the one step ran no iteration");
    if (auto saved=ReadSolidState(from->path)) p.savedE=saved->summary.energy;
    p.seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
    std::printf("[fixed D] first iterate E %.10f  [F,D]max %.6e  [F,D]_occ %.6e   (the producer's last iterate: E %.10f)  %.1f s\n", p.E1, p.FD1, p.FD1occ, p.savedE, p.seconds);
    return p;
}

//! \c Measure on a RESTART DECK (decks/panel/, loaded by \c panel::LoadDeck, or one built in code): built on the deck's own setup, the
//! one step on its own schedule.
Probe MeasureDeck(const nlohmann::json& deck, const std::vector<std::string>& expectedWarm={}, bool withRoutes=true)
{
    const auto t0=std::chrono::steady_clock::now();
    qchem::deck::RunSpec spec;
    qchem::deck::FromJson(deck, spec);
    const auto c=qchem::deck::PrepareAs<SolidCalculation>(spec);
    std::printf("[fixed D] setup (the deck's build and restore) %.1f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
    return Measure(*c, qchem::deck::ScheduleToRun(spec), expectedWarm, withRoutes);
}

} // namespace qchem::fixedD
