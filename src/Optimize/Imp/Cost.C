// File: Optimize/Imp/Cost.C  The default value noise.
module qchem.Optimize.Cost;
import std.compat;

namespace qchem::Optimize
{

double RoundoffNoise(double value) {return kRoundoffUnits*std::numeric_limits<double>::epsilon()*std::fabs(value);}

} // namespace qchem::Optimize
