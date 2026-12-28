// File: Math/Imp/Projections.C  The bodies of the projections record and of the arithmetic on ΔG_Map.
module qchem.Projections;
import std.compat;
import qchem.Blaze;
import qchem.NanMax;   // a largest value keeps a NaN

namespace qchem
{

ΔG_Map& operator+=(ΔG_Map& a, const ΔG_Map& b) { for (const auto& [k,v] : b) a[k]+=v; return a; }
ΔG_Map& operator-=(ΔG_Map& a, const ΔG_Map& b) { for (const auto& [k,v] : b) a[k]-=v; return a; }
ΔG_Map& operator*=(ΔG_Map& a, double s)         { for (auto& [k,v] : a) v=s*v; return a; }

double MaxAbs(const ΔG_Map& m)
{
    double x=0.0;
    for (const auto& [k,v] : m) x=NanMax(x,std::abs(v));
    return x;
}

namespace
{
//! a += b or a -= b, level by level; an empty \a a starts as zeros of b's sizes.
void AddLevels(std::vector<rvec_t>& a, const std::vector<rvec_t>& b, double sign, const char* what)
{
    if (b.empty()) return;
    if (a.empty()) { a.assign(b.size(), rvec_t()); for (size_t l=0;l<b.size();l++) a[l]=rvec_t(b[l].size(), 0.0); }
    if (a.size()!=b.size()) throw std::logic_error(std::string("LevelFields: cannot add ")+what+" of different ladders");
    for (size_t l=0;l<a.size();l++)
    {
        if (a[l].size()!=b[l].size()) throw std::logic_error(std::string("LevelFields: ")+what+" of different rasters");
        if (sign>0) a[l]+=b[l]; else a[l]-=b[l];
    }
}
}

void LevelFields::Require() const
{
    if (!finish) throw std::logic_error("LevelFields: no ladder to finish the collocation on (an empty record)");
}

LevelFields& LevelFields::Add(const LevelFields& b, double sign)
{
    if (!finish) finish=b.finish;
    AddLevels(rho, b.rho, sign, "levels");
    AddLevels(rung, b.rung, sign, "rung levels");
    return *this;
}

LevelFields& LevelFields::Scale(double s)
{
    for (rvec_t& r:rho)  r*=s;
    for (rvec_t& r:rung) r*=s;
    return *this;
}

double LevelFields::MaxAbs() const
{
    double x=0.0;
    for (const rvec_t& r:rho)  for (double v:r) x=NanMax(x,std::abs(v));
    for (const rvec_t& r:rung) for (double v:r) x=NanMax(x,std::abs(v));
    return x;
}

Projections& Projections::operator*=(double s)
{
    if (itsKind==Kind::Vector) itsA*=s;
    else if (itsKind==Kind::GMap) itsG*=s;
    else if (itsKind==Kind::Levels) itsL.Scale(s);
    return *this;
}

double Projections::MaxAbs() const
{
    if (itsKind==Kind::GMap) return qchem::MaxAbs(itsG);
    if (itsKind==Kind::Levels) return itsL.MaxAbs();
    double x=0.0;
    for (double v : itsA) x=NanMax(x,std::abs(v));
    return x;
}

void Projections::RequireKind(Kind k, const char* what) const
{
    if (itsKind==k) return;
    throw std::logic_error(std::string("Projections::")+what+": this record holds "+Name(itsKind)+
        ", not "+Name(k)+".  Only the paired implementation, which knows its realization, reads a member; "
        "everything else uses the dispatching operations.");
}

const char* Projections::Name(Kind k)
{
    return k==Kind::Vector ? "a coefficient vector (rvec_t)" : k==Kind::GMap ? "a G-space map (ΔG_Map)"
         : k==Kind::Levels ? "a ladder's level collocation (LevelFields)" : "nothing (empty)";
}

Projections& Projections::Accumulate(const Projections& b, double sign, const char* what)
{
    if (b.itsKind==Kind::None) return *this;
    if (itsKind==Kind::None) { *this=b; if (sign<0) *this*=-1.0; return *this; }
    if (itsKind!=b.itsKind)
        throw std::logic_error(std::string("Projections::operator")+what+": cannot combine "+Name(itsKind)+
                               " with "+Name(b.itsKind));
    if (itsKind==Kind::Vector)
    {
        if (itsA.size()!=b.itsA.size())
            throw std::logic_error(std::string("Projections::operator")+what+": coefficient vectors of different lengths");
        if (sign>0) itsA+=b.itsA; else itsA-=b.itsA;
    }
    else if (itsKind==Kind::Levels) itsL.Add(b.itsL, sign);
    else
    {
        if (sign>0) itsG+=b.itsG; else itsG-=b.itsG;
    }
    return *this;
}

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
