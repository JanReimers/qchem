// File: Calculation/GDMEnergyFloorPolicy.C  A direct minimiser's line search reached the energy's floor: policy GDMEnergyFloor.
//
// Below [F,D] = sqrt(2 g Delta sigmaE) no step on the orbital manifold can lower the energy by more than the energy's own evaluation
// noise, so an energy line search decides on noise (OpenWork 3D: NaF Gamma's warm re-convergence wandered 81 iterations on a plateau
// above its 1e-7 gate).  The iterator then judges a step on the DECREASE of [F,D] alone (E has no vote; its drift is recorded) and records what it did
// (SCFIterator::EnergyFloorRecord).  The facade, which owns policy, files the row after the stage: the stage reached E's floor, the
// criterion switched, and the rigorous bound, the calibration and the result that decided it.
export module qchem.GDMEnergyFloorPolicy;
import std.compat;
import qchem.SCFIterator;   // EnergyFloorRecord

export namespace qchem::policy
{

//! \brief POLICY GDMEnergyFloor: file ONE row (verdict Choose) when \a r fired -- the iteration, [F,D] there, the rigorous bound
//! (\c SCFIterator::GDMEnergyFloorFD) with its inputs (g, Delta), the calibrated sigmaE (\c SCFParams::GDMEnergyNoise x eps|E|) and the
//! steps accepted on the [F,D] decrease.  Nothing when it did not fire.  Called by every facade after each stage's \c Iterate.
void ReportGDMEnergyFloor(const SCFIterator::EnergyFloorRecord& r);

} // namespace qchem::policy
