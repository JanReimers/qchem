// File: Calculation/Imp/RasterPilotBall.C  The density ball's climb policy (the interface says why; the loop is qchem.Climb's).
module qchem.RasterPilotBall;
import std.compat;

namespace qchem
{

void BallClimb::RequireDistinct(const BallReading& r)
{
    if (!(r.c2>r.c1*(1.0+kCoincident)))
        throw std::logic_error("BallClimb: the density-ball pair "+std::to_string(r.c1)+" vs "+std::to_string(r.c2)+" (effective balls) reaches "
                               "no new |G| layer -- an empty certificate is never a reading (controller ruling 2026-12-11)");
}

} // namespace qchem
