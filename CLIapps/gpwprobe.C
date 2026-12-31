// File: CLIapps/gpwprobe.C  THE GPW CAMPAIGN INSTRUMENTS -- the hand-run ladders, sweeps and probes that used to
// sit in IntegrationTests/GPW_SCF_UT.C as DISABLED_ tests (doc/TestSuitePlan.md §8, verdict P, 2026-09-15).
//
// ONE instrument survives here (D-ENV step 6d.5, 2026-10-04):
//
//   gpwprobe becke-ladder SYSTEM   SYSTEM = si | naf | mn | al          the V2.6 Becke (nR, degree) ladder: converge one system, freeze its density, and
//                                                                       score a ladder of Becke rules -- an instrument that READS, not a run to reproduce
//   gpwprobe routing-audit DECK REF... [--run-eps E] [--set k=v]...     (REF x:X = the reference at V_long raster demand X) the pair routing's DELIVERED error: at the deck's D (its restored state, else its
//                                                                       converged SCF) the run (pairRoutingEps E, default 1e-300 = every pair on the
//                                                                       finest level) against each reference REF = EPS (pairRoutingEps) | v:EPS (vlocEps)
//                                                                       | pv:EPS (both) | i:EPS (imageTailEps) | d:EPS (densityEps) | s:EPS (screenEps): the energy and max|dH| it delivers, per term -- the
//                                                                       pairRoutingEta measurement
//
// Every other probe that lived here (ladder, ksweep, naf-smear, gate1, mno, nio) is now an input DECK (rundeck <deck> [--set key=value]...) or a hard-coded
// integration test; their environment knobs are gone.  The table below says where each went.  An instrument is something a human runs with knobs and
// READS; a test is something ctest runs and JUDGES -- and the judging half moved to ITMain.
#include <cstdio>
#include <optional>   // std::nullopt: an OFF SCF gate
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>
#include <memory>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <fstream>
#include <filesystem>
#include <chrono>

import qchem.ParseNumber;
import qchem.Tests.GPW_Harness;      // the recipe vocabulary + the instruments shared with the gates
import qchem.ChargeDensity;          // SpinResolved_CD
import qchem.SCFAccelerator.Factory;   // SCFAccelerators::Type
import qchem.Deck;                   // routing-audit: the deck's build, restore and schedule
import qchem.SolidCalculation;       // deck::PrepareAs<SolidCalculation>: the routing audit drives the cell
import qchem.Json;

using namespace qchem;
using namespace qchem::tests::gpw;

namespace
{
int nFailed=0;
void Check(bool ok, const std::string& what)
{
    std::cout << (ok ? "[PASS] " : "[FAIL] ") << what << std::endl;
    if (!ok) ++nFailed;
}

//========================================================================================================
// RETIRED 2026-10-04 (D-ENV step 6d.5), each as a DECK (rundeck <deck> [--set key=value]...) or a hard-coded test -- the env knobs went with them:
//   ladder     (SI_LADDER, SI_XC)      -> decks/ladder/Si_{2x1x1,2x2x1,2x2x2}_gamma.json (supercells are materials.json entries); the folding GATE is
//                                         ITMain GPW_Si.Γ_Imp_eqK211.  SI_XC=becke is `--set SolidQuadratureMesh(solid).cellKind=Becke`.
//   ksweep     (GPW_KSHIFT)            -> decks/probes/Si_single_k.json  --set solid.kShift=[s,s,s]
//   naf-smear  (NAF_ECUT, NAFGDM_*)    -> decks/probes/NaF_gdm_smear.json
//   gate1      (GATE1_*)               -> decks/probes/{LiMn2O4_spinel,MnO2_lambda_spinel}_gate1.json  --set solid.hubbard.N.U_eV=...
//   mno / nio  (MNO_*, NIO_*)          -> decks/MnO_AFM2_free.json, decks/NiO_AFM2_acbn0.json   (6d.3)
// What stays is the one INSTRUMENT that is not a run: becke-ladder scores quadrature rules on a frozen density (no knobs, nothing to reproduce from a deck).
//========================================================================================================

//========================================================================================================
// THE V2.6 BECKE RECIPE LADDER: converge one system, freeze its density, and score a ladder of Becke
// (nR, degree) rules against a strict-refinement reference AND against the uniform route -- the yardstick
// (user 2026-09-06) is the smallest rung whose max|dVxc| matches what the cheap uniform route delivers.
// Four bonding characters: covalent Si, ionic NaF, the open-d Mn sextet box, the nearly-free-electron Al
// metal (the worst case: charge ON the fuzzy-Voronoi partition surface -- it backed the degree-17 flip out).
//========================================================================================================
int BeckeRecipeLadder(const std::string& system)
{
    if (system=="si")
    {
        const Material si=Materials::Get("Si_diamond");
        const Lattice_3D lat=LatticeOf(si);
        RunOptions o=OptionsFor(si, "Si V2.6 ladder");
        o.solid.densityEcut=60.0;
        SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;   // converge on the uniform route: the probe density
        o.imposeSymmetry=false;                            // free mesh: the ladder measures the RULE, not the fold
        SCFParams par=ProductionGates(); par.MergeTol=SCFParams{}.MergeTol;
        GpwReport report("Si "+o.label, false);
        o.scf=par; auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
        Check(bool(calc->Result()), "converged");
        BeckeLadder(Handles(*calc), lat.GetStructure(), "Si-covalent");
    }
    else if (system=="naf")
    {
        const Material naf=Materials::Get("NaF_rocksalt");
        const Lattice_3D lat=LatticeOf(naf);
        RunOptions o=NaFOptions(naf, "NaF V2.6 ladder");
        o.imposeSymmetry=false;
        GpwReport report("NaF "+o.label, false);
        o.scf=NaFGates(); auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisNaFSR2(*naf.cell), o)).TakeValue(); (void)calc->Converge();
        Check(bool(calc->Result()), "converged");
        BeckeLadder(Handles(*calc), lat.GetStructure(), "NaF-ionic");
    }
    else if (system=="mn")
    {
        // NOTE the probe pair is UNPOLARIZED while the run is spin-native: the ladder measures the GRID's
        // ability to integrate a real, strongly aspherical density, not this run's energy.
        const Material box=Materials::Get("Mn_box16");
        const Lattice_3D lat=LatticeOf(box);
        RunOptions o=MnBoxOptions(box, "Mn V2.6 ladder");
        SCFParams par=Gates(40, 1e-5, std::nullopt); par.SmearingkT=5e-3;
        std::shared_ptr<const BasisSet::Real_BS> mnbasis(
            BasisSet::Gaussian::Factory(BasisSetData::VALENCE_LOWQ_SR, box.cell.get(), BasisSet::Gaussian::Engine::MnD,
                                        BasisSet::Gaussian::Angular::Cartesian));
        GpwReport report("Mn "+o.label, false);
        o.scf=par; auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(lat, mnbasis, o)).TakeValue(); (void)calc->Converge();
        Check(bool(calc->Result()), "converged");
        BeckeLadder(Handles(*calc), lat.GetStructure(), "Mn-openshell-d");
    }
    else if (system=="al")
    {
        const Material al=Materials::Get("Al_fcc");
        const Lattice_3D lat=LatticeOf(al);
        RunOptions o=AlOptions(al, "Al V2.6 ladder");
        o.imposeSymmetry=false;
        SCFParams par=AlGates(); par.SmearingkT=0.02;      // smeared: a converged, non-rotating density to freeze
        GpwReport report("Al "+o.label, false);
        o.scf=par; auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisLowQ(*al.cell, BasisSetData::VALENCE_LOWQ_SR), o)).TakeValue(); (void)calc->Converge();
        Check(bool(calc->Result()), "converged");
        BeckeLadder(Handles(*calc), lat.GetStructure(), "Al-metal");
    }
    else throw std::runtime_error("becke-ladder: SYSTEM must be si | naf | mn | al");
    return nFailed;
}

//========================================================================================================
// `gpwprobe mno` and `gpwprobe nio` WERE HERE (the rocksalt AFM-II campaign run with ~57 MNO_*/NIO_* environment knobs) -- RETIRED 2026-10-04,
// D-ENV step 6d.3.  A run is now an input DECK:  rundeck decks/MnO_AFM2_free.json  /  decks/NiO_AFM2_acbn0.json  [--set key=value]...  and every
// knob has a deck key (doc/Records/EnvKnobInventory.md §10.2).  Its PASS/FAIL checks live in the integration tests, per the ruling that an
// important gate is a hard-coded test: the AFM-II anchor (GPW_MnO.Γ_Shub_Pol_Smear_Anchor_Long), the ordering gate
// (GPW_MnO.DISABLED_Γ_Shub_Pol_Smear_Ordering_Long -- currently a FALSE claim, doc/OpenWork.md §3), the +U oracle gate (…_U_…_CP2K_Long).
// The probe's m(r) point sample and the |m~(q_AFM)| check were dropped with it (D-POINTPROBE: the integrated site moment replaces them).
//========================================================================================================

//========================================================================================================
// THE PAIR ROUTING'S DELIVERED ERROR (lane A 2026-12-11, OpenWork "pair routing's eps from the accuracy target"): the routing bound
// SpectralReach is per pair and relative; what it DELIVERS on a cell energy and on H_ij is measured here, at a FIXED D, against the
// independent route (every pair on the finest level, pairRoutingEps 1e-300).  The run itself is built at 1e-300 (so ToleranceAudit's
// run - reference is (finest) - (routed at EPS) directly), restored from the deck's state when it names one, else converged cold.
//========================================================================================================
int RoutingAudit(const std::string& deckPath, const std::vector<std::string>& refs, const std::vector<std::string>& sets, double runEps)
{
    namespace fs=std::filesystem;
    std::ifstream in(deckPath);
    if (!in) throw std::runtime_error("routing-audit: cannot open "+deckPath);
    nlohmann::json deck=nlohmann::json::parse(in);
    const fs::path dir=fs::absolute(fs::path(deckPath)).parent_path();
    deck::ResolveBasisFile(deck, dir);
    bool restored=false;
    if (deck.contains("state") && deck["state"].contains("restartFrom"))
    {   // a relative .h5 names a vendored state (decks/states/, beside decks/panel/), as the panel's LoadDeck resolves it
        const std::string r=deck["state"]["restartFrom"].get<std::string>();
        if (r.size()>3 && r.substr(r.size()-3)==".h5" && fs::path(r).is_relative())
            deck["state"]["restartFrom"]=(fs::exists(dir/r) ? dir/r : dir.parent_path()/"states"/r).string();
        restored=true;
    }
    for (const auto& a : sets) deck::ApplySet(deck, a);
    deck::RunSpec spec; deck::FromJson(deck, spec);
    if (runEps>0.0) spec.opts.solid.tolerances.pairRoutingEps=runEps;   // default 1e-300: the run = the independent route
    auto t0=std::chrono::steady_clock::now();
    auto calc=deck::PrepareAs<SolidCalculation>(spec);
    std::printf("[routing-audit] setup %.1f s (%s)\n", std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(),
                restored ? "restored" : "cold: converging the deck's schedule");
    if (!restored) Check(bool(calc->Converge(deck::ScheduleToRun(spec))), "converged");
    const auto run=calc->SizedSetup()->opts.solid.tolerances;
    std::printf("[routing-audit] the run's tolerances: vlocEps %.3e  rasterX %.4g  vlocRasterX %.4g  xcRasterX %.4g\n", run.vlocEps, run.rasterX,
                run.vlocRasterX, run.xcRasterX);
    std::printf("[routing-audit] %-10s %14s %12s %8s   per term (dE, max|dH|)\n", "eps", "dE (Ha)", "max|dH|", "s");
    for (const std::string& tok : refs)
    {   // EPS = pairRoutingEps EPS; v:EPS = vlocEps EPS; pv:EPS = both; i:EPS = imageTailEps EPS (the XC tables' image-tail screen);
        // d:EPS = densityEps EPS (the collocation / gather boxes); s:EPS = screenEps EPS (the analytic 1E lattice sums: ΔS is reported too)
        auto ref=run;
        const auto c=tok.find(':');
        const std::string kind = c==std::string::npos ? "p" : tok.substr(0,c);
        const double e=qchem::StatedNumber(c==std::string::npos ? tok : tok.substr(c+1), "the exponent");
        if (kind=="x") ref.vlocRasterX=e;   // x:X = V_long's raster demand X, every tolerance else the run's (its DELIVERED raster alias)
        else
        {
            if (kind.find('p')!=std::string::npos) ref.pairRoutingEps=e;
            if (kind.find('v')!=std::string::npos) ref.vlocEps=e;
            if (kind.find('i')!=std::string::npos) ref.imageTailEps=e;
            if (kind.find('d')!=std::string::npos) ref.densityEps=e;
            if (kind.find('s')!=std::string::npos) ref.screenEps=e;
        }
        t0=std::chrono::steady_clock::now();
        auto R=calc->ToleranceAudit(ref, "reference "+tok);
        if (!R) { std::printf("[routing-audit] %-10s REFUSED on resources\n", tok.c_str()); continue; }
        const auto& r=R.Value();
        std::printf("[routing-audit] %-10s %14.6e %12.4e %8.1f  ", tok.c_str(), -r.ΔE, r.maxAbsΔH,
                    std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
        for (const auto& t : r.terms) if (t.ΔE!=0.0 || t.maxAbsΔH!=0.0) std::printf(" %s(%.2e,%.2e)", t.label.c_str(), -t.ΔE, t.maxAbsΔH);
        if (r.maxAbsΔS>0.0) std::printf(" S(%.2e e,%.2e) dE_S %.2e", -r.trDΔS, r.maxAbsΔS, -r.ΔEofS);
        std::printf("\n");
        std::fflush(stdout);
    }
    return nFailed;
}

void Usage()
{
    std::cout << "gpwprobe becke-ladder {si|naf|mn|al}\n"
                 "gpwprobe routing-audit DECK REF... [--run-eps E] [--set path=value]...   REF = EPS (pairRoutingEps) | v:EPS (vlocEps) | pv:EPS (both) | i:EPS (imageTailEps) | d:EPS (densityEps) | s:EPS (screenEps) | x:X (V_long raster demand)\n  (every other probe is retired: they are decks -- see the table at the top of CLIapps/gpwprobe.C)\n";
}
} // anonymous

int main(int argc, char** argv)
{
    if (argc<2) { Usage(); return 2; }
    const std::string cmd=argv[1];
    try
    {
        if (cmd=="becke-ladder") { if (argc<3) { Usage(); return 2; } return BeckeRecipeLadder(argv[2]); }
        if (cmd=="routing-audit")
        {
            if (argc<4) { Usage(); return 2; }
            std::vector<std::string> e, sets; double runEps=1e-300;
            for (int i=3; i<argc; ++i)
            {
                const std::string a=argv[i];
                if (a=="--set" && i+1<argc) sets.push_back(argv[++i]);
                else if (a=="--run-eps" && i+1<argc) runEps=qchem::StatedNumber(argv[++i], "--run-eps");
                else e.push_back(a);
            }
            return RoutingAudit(argv[2], e, sets, runEps);
        }
        if (cmd=="ladder" || cmd=="ksweep" || cmd=="naf-smear" || cmd=="gate1" || cmd=="mno" || cmd=="nio")
        { std::cerr << "gpwprobe " << cmd << " is RETIRED (D-ENV 6d): it is a DECK now -- see the table at the top of CLIapps/gpwprobe.C and doc/Records/EnvKnobInventory.md §10" << std::endl; return 2; }
    }
    catch (const std::exception& e) { std::cerr << "gpwprobe " << cmd << ": " << e.what() << std::endl; return 1; }
    Usage(); return 2;
}
