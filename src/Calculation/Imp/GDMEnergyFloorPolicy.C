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

} // namespace qchem::policy
