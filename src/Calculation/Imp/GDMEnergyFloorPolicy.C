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
       <<" = what a run delivers, SCFAccelerators::TransformFloorEta), plus the terms' own roundoff "<<f->rigorousJK<<" x eta_JK "
       <<std::defaultfloat<<f->etaJK<<(f->contractionBounded ? "" : " (a term could not bound its contraction on this basis: the floor holds the transform's part only)")
       <<".  The gate was max(MinFD, floor); a MinFD below the floor would only run to the cap -- "
       <<"To fix this, please state scf.minFD at or above the floor, or contract the core basis";
    Report("FDFloor", decided.str(), Verdict::Warn, why.str(), std::nullopt,
           {{"floor",f->Floor()},{"minFD",*minFD},{"rigorousTransform",f->rigorousT},{"etaTransform",f->etaT},
            {"rigorousContraction",f->rigorousJK},{"etaContraction",f->etaJK},{"contractionBounded",f->contractionBounded}});
}

} // namespace qchem::policy
