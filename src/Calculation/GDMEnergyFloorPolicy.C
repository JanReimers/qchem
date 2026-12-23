// File: Calculation/GDMEnergyFloorPolicy.C  A direct minimiser's line search reached the energy's floor: policy GDMEnergyFloor.
//! \file Calculation/GDMEnergyFloorPolicy.C
//! \brief A direct minimiser's line search reached the energy's floor: policy GDMEnergyFloor.
//! \ingroup qchem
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

//! \brief POLICY FDFloor (OpenWork row 381, ruled 2026-12-20 option A; filed here beside its sibling, the SCF's other floor): file ONE
//! row (verdict Warn) when the stage converged on the gate max(MinFD, floor) with the [F,D] roundoff floor ABOVE \a minFD -- the stated
//! MinFD is below what this state can deliver in double precision, so the run stopped at the floor instead of running to its cap.  The
//! row carries the rigorous bounds, their calibrations and the floor (\c SCFAccelerators::FDFloor).  Nothing when \a f is empty.
void ReportFDFloor(const std::optional<SCFAccelerators::FDFloor>& f, const Gate& minFD);

//! \brief POLICY FDFloorContraction (user ruling 2026-12-20, verbatim: "(c) reported and warned, not deciding the stop."): file ONE row
//! (verdict Warn) when the stage's last measured floor \a f says the J/K contraction's roundoff may hold [F,D] above the stop gate max(\a minFD, the transform floor) -- the
//! indicative floor (\c SCFAccelerators::ContractionFloorIndicativeEta x the rigorous J/K bound, a scale with a 50x spread across basis
//! families), named with the fix.  The stop is NOT changed by it: a run at a MinFD below that floor may cap.  Nothing otherwise.
void ReportFDFloorContraction(const std::optional<SCFAccelerators::FDFloor>& f, const Gate& minFD);

//! \brief POLICY FDStopMeasure (OpenWork row 386, user 2026-12-21: "OK got it, we can do both steps now."): file ONE row (verdict Choose)
//! per stage recipe naming what the [F,D] stop gate reads -- [F,D]_occ, the RMS orbital gradient per occupied orbital over every block
//! (\c SCFAccelerators::OccupiedNorm) -- and \a minFD with where it came from: the default \c DefaultMinFD, a stated value, or off.  The
//! values at the stop, in both measures, are the iterator's own report keys (\c fdAtStop, \c fdMaxAtStop).  Called by every facade
//! beside its \c ReportSCFRecipe.
void ReportFDStopMeasure(const Gate& minFD);

} // namespace qchem::policy
