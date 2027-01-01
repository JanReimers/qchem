// File: Symmetry/Imp/AbelianGroup.C  Build the concrete abelian operations for a molecule.
module qchem.Symmetry.Molecule.AbelianGroup;
import std.compat;
import qchem.Symmetry.StructureSymmetry;                // the whole group's name, for a refusal
import qchem.Symmetry.Molecule.Internal.PointGroup;     // the axes and mirror planes, Op, IsSymmetryOf

namespace qchem::Symmetry::Molecule
{

rvec3_t Centroid(const std::vector<SymPoint>& pts)
{
    rvec3_t c(0,0,0);
    if (pts.empty()) return c;
    for (const auto& p : pts) c += p.r;
    return c/double(pts.size());
}

//---------------------------------------------------------------------------------------
//  The abelian subgroup the SCF is blocked by, chosen from operations TESTED on the points -- never from the group's name, which a list
//  can lack and a rounded geometry can make too large.
//
namespace
{
double  Length   (const rvec3_t& a) {return std::sqrt(a*a);}
rvec3_t Normalize(const rvec3_t& a) {const double n=Length(a); return n>0.0 ? a/n : rvec3_t(0,0,1);}

//! A right-handed orthonormal frame: \a ez along z, \a ex along the part of x perpendicular to it, \f$e_y=e_z\times e_x\f$.
struct AxisFrame
{
    rvec3_t ez{0,0,1}, ex{1,0,0}, ey{0,1,0};
    AxisFrame()=default;
    AxisFrame(const rvec3_t& z, const rvec3_t& x);   //!< Neither need be unit; an \a x along \a z (or zero) gives some perpendicular \a ex.
};

AxisFrame::AxisFrame(const rvec3_t& z, const rvec3_t& x)
    : ez(Normalize(z))
{
    ex = x-(x*ez)*ez;
    if (ex*ex <= 1e-12*(x*x)) ex = Cross(ez, fabs(ez.x) < 0.9 ? rvec3_t(1,0,0) : rvec3_t(0,1,0));
    ex = Normalize(ex);
    ex = Normalize(ex-(ex*ez)*ez);   // once more: the first pass leaves roundoff over |ex|
    ey = Cross(ez,ex);
}

} // namespace

std::vector<SymOp> AbelianOpsInFrame(const CharacterTable& t, const rvec3_t& z, const rvec3_t& x)
{
    const AxisFrame f(z,x);
    std::vector<SymOp> ops;
    for (const std::string& tag : t.opTags)
    {
        if      (tag=="E")   ops.push_back(Op::E());
        else if (tag=="i")   ops.push_back(Op::Inversion());
        else if (tag=="C2z") ops.push_back(Op::Cn(f.ez,2));
        else if (tag=="C2y") ops.push_back(Op::Cn(f.ey,2));
        else if (tag=="C2x") ops.push_back(Op::Cn(f.ex,2));
        else if (tag=="sxy") ops.push_back(Op::Sigma(f.ez));   // plane _|_ z
        else if (tag=="sxz") ops.push_back(Op::Sigma(f.ey));   // plane _|_ y
        else if (tag=="syz") ops.push_back(Op::Sigma(f.ex));   // plane _|_ x
        else if (tag=="sh")  ops.push_back(Op::Sigma(f.ez));   // C2h / Cs principal plane
        else throw std::logic_error("AbelianOpsInFrame: unknown op tag "+tag);
    }
    return ops;
}

namespace
{
//! An abelian group placed on a set of points.
struct FramedGroup
{
    std::string group;   //!< One of \c AbelianGroupSymbols.
    AxisFrame   frame;
    bool        holds;   //!< Does every operation of \a group in \a frame map the points onto themselves?
};

//! The points' two-fold axes and mirror planes, each tested, and the line they lie on if they do.
struct Elements
{
    std::vector<rvec3_t>   twofold, planes;
    std::optional<rvec3_t> line;
    Elements(const std::vector<SymPoint>& pts, const rvec3_t& o, double tol) : planes(DetectMirrorPlanes(pts,o,tol))
    {
        for (const auto& a : DetectRotationAxes(pts,o,tol)) if (IsSymmetryOf(Op::Cn(a.axis,2), pts, o, tol)) twofold.push_back(a.axis);
        line=DetectLine(pts, o, tol);
    }
};

//! The frames in which \a group could hold, the preferred first.  \a z and \a x, where given, are kept.
std::vector<AxisFrame> Frames(const std::string& group, const Elements& e, const std::optional<rvec3_t>& z, const std::optional<rvec3_t>& x)
{
    const rvec3_t any(0,0,0);                                    // AxisFrame picks a perpendicular
    const bool    secondary = group=="C2v" || group=="D2" || group=="D2h", mirror = group=="Cs";
    std::vector<rvec3_t> principal;
    if (z) principal={*z};
    else
    {
        if (e.line && !mirror) principal.push_back(*e.line);
        if (e.line &&  mirror) principal.push_back(AxisFrame(*e.line,any).ex);   // a plane THROUGH the line
        principal.append_range(mirror ? e.planes : e.twofold);
    }
    std::vector<AxisFrame> f;
    for (const rvec3_t& p : principal)
    {
        if (!secondary || (e.line && !z && !x)) { f.push_back(AxisFrame(p, x.value_or(any))); continue; }
        if (x) { if (Perpendicular(Normalize(p),Normalize(*x))) f.push_back(AxisFrame(p,*x)); continue; }
        const AxisFrame along(p,any);
        if (group=="C2v")
            for (const auto& n : e.planes) { if (Perpendicular(n,along.ez)) f.push_back(AxisFrame(p,n)); }
        else
            for (const auto& a : e.twofold) if (Perpendicular(a,along.ez)) f.push_back(z ? AxisFrame(p,a) : AxisFrame(p,Cross(p,a)));
    }
    if (f.empty()) f.push_back(AxisFrame(z.value_or(rvec3_t(0,0,1)), x.value_or(z ? any : rvec3_t(1,0,0))));   // C1, Ci; or nothing fits
    return f;
}

FramedGroup Place(const std::string& group, const Elements& e, const std::vector<SymPoint>& pts, const rvec3_t& o, double tol,
                  const std::optional<rvec3_t>& z={}, const std::optional<rvec3_t>& x={})
{
    const CharacterTable t=AbelianCharacterTable(group);
    const std::vector<AxisFrame> frames=Frames(group, e, z, x);
    for (const AxisFrame& f : frames)
        if (std::ranges::all_of(AbelianOpsInFrame(t, f.ez, f.ex), [&](const SymOp& op){ return IsSymmetryOf(op, pts, o, tol); })) return {group, f, true};
    return {group, frames.front(), false};
}

//! \a group on the points, about their centroid: the first frame made of the points' own two-fold axes and mirror planes in which every
//! operation holds within \a tol.  An axis that is given is kept.  When none holds, \c holds is false and the frame is the first tried.
FramedGroup FrameSubgroup(const std::string& group, const std::vector<SymPoint>& pts, double tol, const std::optional<rvec3_t>& z, const std::optional<rvec3_t>& x)
{
    const rvec3_t o=Centroid(pts);
    return Place(group, Elements(pts,o,tol), pts, o, tol, z, x);
}

//! The largest of the eight abelian groups that holds on the points within \a tol, in the order the declaration of \c BuildAbelianGroup gives.  C1 always holds.
FramedGroup LargestAbelianSubgroup(const std::vector<SymPoint>& pts, double tol)
{
    const rvec3_t  o=Centroid(pts);
    const Elements e(pts,o,tol);
    for (const char* group : {"D2h","C2v","D2","C2h","Cs","C2","Ci"})
        if (FramedGroup g=Place(group, e, pts, o, tol); g.holds) return g;
    return {"C1", AxisFrame(), true};
}
} // namespace

static std::string GroupName(const std::vector<SymPoint>& pts, double tol)
{
    std::vector<int> species; std::vector<rvec3_t> places;
    for (const SymPoint& p : pts) {species.push_back(p.species); places.push_back(p.r);}
    return StructureSymmetry::Detect(species, places, tol)->PointGroupName();
}

std::string WhyNotSubgroup(const std::vector<SymPoint>& pts, double tol, const AbelianChoice& stated)
{
    if (!IsAbelianGroupName(stated.group))
        return "\""+stated.group+"\" is not one of the abelian groups C1, Ci, Cs, C2, C2h, C2v, D2, D2h (the groups whose irreps have blocks)";
    if (stated.z && Length(*stated.z)==0.0) return "its axis z is the zero vector";
    if (stated.x && Length(*stated.x)==0.0) return "its axis x is the zero vector";
    if (stated.z && stated.x && !(std::fabs((*stated.z)*(*stated.x)) < 1e-3*Length(*stated.z)*Length(*stated.x))) return "its axes z and x are not perpendicular";
    const FramedGroup    g=FrameSubgroup(stated.group, pts, tol, stated.z, stated.x);
    if (g.holds) return {};
    const CharacterTable t=AbelianCharacterTable(stated.group);
    const auto [ez,ex,ey]=g.frame;
    const std::vector<SymOp> ops=AbelianOpsInFrame(t, ez, ex);
    const size_t failed=std::ranges::find_if(ops, [&](const SymOp& op){ return !IsSymmetryOf(op, pts, Centroid(pts), tol); })-ops.begin();
    return "its operation "+t.opTags.at(failed)+" (frame z="+std::format("({:.3g},{:.3g},{:.3g})",ez.x,ez.y,ez.z)+", x="
           +std::format("({:.3g},{:.3g},{:.3g})",ex.x,ex.y,ex.z)+") is not a symmetry of the structure, whose group is "+GroupName(pts, tol);
}

AbelianGroup BuildAbelianGroup(const std::vector<SymPoint>& pts, double tol, const std::optional<AbelianChoice>& stated)
{
    if (stated)
        if (const std::string why=WhyNotSubgroup(pts, tol, *stated); !why.empty())
            throw std::invalid_argument("BuildAbelianGroup: the stated subgroup "+stated->group+" is not a subgroup: "+why);
    const FramedGroup f=stated ? FrameSubgroup(stated->group, pts, tol, stated->z, stated->x) : LargestAbelianSubgroup(pts, tol);
    AbelianGroup g{.table=AbelianCharacterTable(f.group), .ops={}, .ez=f.frame.ez, .ex=f.frame.ex, .ey=f.frame.ey};
    g.ops=AbelianOpsInFrame(g.table, g.ez, g.ex);
    return g;
}

} //namespace
