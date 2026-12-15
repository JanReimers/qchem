// File: Math/Imp/Projections.C  The projections record's out-of-line bodies.
module qchem.Projections;
import std.compat;

namespace qchem
{

//! A std::map node's bookkeeping beside its value: libc++'s __tree_node_base is three pointers (left, right, parent) and the
//! red/black flag, padded to 32 bytes on a 64-bit target.  A layout fact of the standard library we build with (libc++, CLAUDE.md),
//! not a calibration.
constexpr double kMapNodeHeaderBytes=32.0;

double Projections::HeldBytes() const
{
    switch (itsKind)
    {
    case Kind::None:   return 0.0;
    case Kind::Vector: return double(itsA.size())*sizeof(double);
    case Kind::GMap:   return double(itsG.size())*(sizeof(ΔG_Map::value_type)+kMapNodeHeaderBytes);
    case Kind::Levels:
    {
        double b=0.0;
        for (const rvec_t& r:itsL.rho)  b+=double(r.size())*sizeof(double);
        for (const rvec_t& r:itsL.rung) b+=double(r.size())*sizeof(double);
        return b;
    }
    }
    return 0.0;
}

} //namespace
