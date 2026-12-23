// File: Calculation/Imp/GDMEnergyFloorPolicy.C  Policy GDMEnergyFloor: the row a stage files when its line search reached E's floor.
module qchem.GDMEnergyFloorPolicy;
import std.compat;
import qchem.Policy;
import qchem.Reporting;

namespace qchem::policy
{

void ReportGDMEnergyFloor(const SCFIterator::EnergyFloorRecord& r)
{
    if (!r.fired) return;
    std::ostringstream decided, why;
    decided<<"the GDM line search judged its steps on the DECREASE of [F,D] from iteration "<<r.iteration<<" ("<<r.onFD
           <<" step(s)); E, which had no vote, drifted "<<std::scientific<<std::setprecision(2)<<r.eDrift<<" Ha from the first of them to the start of the last (a floor trial evaluates no energy, so the last step's own change is not in it)";
    if (r.unresolved>=0.0)
        why<<std::scientific<<std::setprecision(3)<<"MEASURED before predicted: an energy line search lowered E by only "<<r.unresolved
           <<" Ha, under 10 sigmaE, at [F,D] "<<r.fd<<" -- E could not judge a step there, whatever the bound below says.  ";
    why<<std::scientific<<std::setprecision(3)<<"[F,D] "<<r.fd<<" reached the energy floor: no step on the orbital manifold can lower E by "
       <<"more than G^2/(2 g kappa Delta), which meets the energy's evaluation noise sigmaE at sqrt(2 g kappa Delta sigmaE) = "<<r.bound
       <<" (the rigorous bound, g "<<std::defaultfloat<<r.capacity<<std::scientific<<", Delta "<<r.gap<<" Ha, kappa "<<std::defaultfloat
       <<r.curvature<<" the step curvature the line search measured over the gap model's"<<std::scientific<<"; sigmaE = "
       <<std::defaultfloat<<r.calibration<<std::scientific<<" eps|E| = "<<r.sigmaE<<" Ha, the calibration SCFParams::GDMEnergyNoise).  "
       <<"Below it an energy line search decides on noise, so [F,D] -- the gate's own measure -- decides instead";
    Report("GDMEnergyFloor", decided.str(), Verdict::Choose, why.str(), std::nullopt,
           {{"iteration",(long)r.iteration},{"fd",r.fd},{"bound",r.bound},{"capacity",r.capacity},{"gap",r.gap},
            {"sigmaE",r.sigmaE},{"calibration",r.calibration},{"acceptedOnFD",(long)r.onFD},{"eDrift",r.eDrift},{"curvature",r.curvature},{"unresolvedDrop",r.unresolved}});
}

void ReportFDFloor(const std::optional<SCFAccelerators::FDFloor>& f, const Gate& minFD)
{
    if (!f || !minFD) return;
    std::ostringstream decided, why;
    decided<<std::scientific<<std::setprecision(3)<<"the stage converged AT the [F,D] roundoff floor "<<f->Floor()<<", above the stated MinFD "<<*minFD;
    why<<std::scientific<<std::setprecision(3)<<"this state cannot deliver an [F,D] below ~"<<f->Floor()<<" in double precision: the "
       <<"orthonormal transform F' = V^T F V cancels terms far larger than its result (an uncontracted core), so its roundoff alone moves "
       <<"[F,D] by up to the rigorous bound "<<f->rigorousT<<" (x the calibration eta_T "<<std::defaultfloat<<f->etaT<<std::scientific
       <<" = what a run delivers, SCFAccelerators::TransformFloorEta).  The gate was max(MinFD, floor); a MinFD below the floor would only run to the cap -- "
       <<"To fix this, please state scf.minFD at or above the floor, or contract the core basis";
    Report("FDFloor", decided.str(), Verdict::Warn, why.str(), std::nullopt,
           report::WithUnits({{"floor",f->Floor()},{"minFD",*minFD},{"rigorousTransform",f->rigorousT},{"etaTransform",f->etaT},
                              {"rigorousContraction",f->rigorousJK},{"contractionBounded",f->contractionBounded}}, {{"minFD",{"",2}}}));
}

void ReportFDFloorContraction(const std::optional<SCFAccelerators::FDFloor>& f, const Gate& minFD)
{
    if (!f || !minFD || !f->ContractionMayFloorAbove(*minFD)) return;
    const double likely=f->IndicativeContractionFloor();
    std::ostringstream decided, why;
    decided<<std::scientific<<std::setprecision(1)<<"the J/K contraction's roundoff may hold [F,D] near "<<likely<<", above the stop gate "
           <<f->Gate(*minFD)<<" = max(stated MinFD "<<*minFD<<", transform floor "<<f->Floor()<<"); the gate is unchanged (reported, not gating)";
    why<<std::scientific<<std::setprecision(3)<<"the HF terms' rigorous J/K roundoff bound, carried to the [F,D] measure, is "<<f->rigorousJK
       <<"; x the INDICATIVE scale "<<std::defaultfloat<<f->etaJKIndicative<<std::scientific<<" (SCFAccelerators::ContractionFloorIndicativeEta, "
       <<"measured on radial Slater/Gaussian/RKB pools with a 50x spread, so it may name a floor up to ~50x too high) that is "<<likely
       <<".  Below it [F,D] may only fluctuate, and the SCF may run to its cap -- To fix this, please state MinFD >= "<<std::setprecision(1)<<likely;
    Report("FDFloorContraction", decided.str(), Verdict::Warn, why.str(), std::nullopt,
           report::WithUnits({{"likelyFloor",likely},{"minFD",*minFD},{"gate",f->Gate(*minFD)},{"rigorousContraction",f->rigorousJK},{"etaIndicative",f->etaJKIndicative}},
                             {{"minFD",{"",2}}}));
}

void ReportFDStopMeasure(const Gate& minFD)
{
    std::ostringstream decided, why;
    const bool isDefault = minFD && *minFD==DefaultMinFD;
    decided<<std::scientific<<std::setprecision(1)<<"the [F,D] stop gate reads [F,D]_occ, the RMS orbital gradient per occupied orbital";
    if (!minFD) decided<<"; MinFD is off (the stage stops on its other gates)";
    else        decided<<", against MinFD "<<*minFD<<(isDefault ? " (the default)" : " (stated)");
    why<<std::scientific<<std::setprecision(1)<<"[F,D]_occ = sqrt(sum_b w_b d_b ||[F'_b,D'_b]||^2/(2 c_b^2) / sum_b w_b d_b Tr D'_b/c_b) over every "
       <<"block b (k weight w, spatial degeneracy d, orbital capacity c): intensive in the system size and the same for one state split into "
       <<"k points, a supercell or irreps.  The worst block's ||[F',D']|| (the trace's [F,D]max, the accelerators' own measure) grows as "
       <<"g sqrt(2 N_occ) of one block, so it held big cells and boxes of molecules tighter (OpenWork row 386, doc/Records/FDIntensive.md).  "
       <<"The default "<<DefaultMinFD<<" is the old 1e-5 over that ratio on a small system (5.7 for Si, 6.3 for H2O)";
    Report("FDStopMeasure", decided.str(), Verdict::Choose, why.str(), std::nullopt,
           report::WithUnits({{"measure","perOccupied"},{"minFD",minFD ? report::json(*minFD) : report::json("off")},{"default",DefaultMinFD},{"stated",bool(minFD) && !isDefault}},
                             {{"minFD",{"",2}}}));
}

} // namespace qchem::policy
