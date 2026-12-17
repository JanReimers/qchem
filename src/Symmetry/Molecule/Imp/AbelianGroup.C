// File: Symmetry/Imp/AbelianGroup.C  Build the concrete abelian operations for a molecule.
module qchem.Symmetry.Molecule.AbelianGroup;
import std.compat;

namespace qchem::Symmetry::Molecule
{

static rvec3_t Unit(const rvec3_t& a)
{
    double n = sqrt(a*a);
    return (n>0.0) ? a/n : rvec3_t(0,0,1);
}
static bool Perp(const rvec3_t& a, const rvec3_t& b) { return fabs(a*b) < 1e-3; } // a,b unit
static rvec3_t AnyPerp(const rvec3_t& u)
{
    rvec3_t t = (fabs(u.x) < 0.9) ? rvec3_t(1,0,0) : rvec3_t(0,1,0);
    return Unit(Cross(u,t));
}

bool IsAbelianGroupName(const std::string& g)
{
    for (const char* n : {"C1","Ci","Cs","C2","C2h","C2v","D2","D2h"}) if (g==n) return true;
    return false;
}

std::vector<SymOp> AbelianOpsInFrame(const CharacterTable& t, const rvec3_t& ez0, const rvec3_t& ex0)
{
    const rvec3_t ez=Unit(ez0), ex=Unit(ex0), ey=Unit(Cross(ez,ex));
    std::vector<SymOp> ops;
    for (const std::string& tag : t.opTags)
    {
        if      (tag=="E")   ops.push_back(Op::E());
        else if (tag=="i")   ops.push_back(Op::Inversion());
        else if (tag=="C2z") ops.push_back(Op::Cn(ez,2));
        else if (tag=="C2y") ops.push_back(Op::Cn(ey,2));
        else if (tag=="C2x") ops.push_back(Op::Cn(ex,2));
        else if (tag=="sxy") ops.push_back(Op::Sigma(ez));   // plane _|_ z
        else if (tag=="sxz") ops.push_back(Op::Sigma(ey));   // plane _|_ y
        else if (tag=="syz") ops.push_back(Op::Sigma(ex));   // plane _|_ x
        else if (tag=="sh")  ops.push_back(Op::Sigma(ez));   // C2h / Cs principal plane
        else throw std::logic_error("AbelianOpsInFrame: unknown op tag "+tag);
    }
    return ops;
}

// The frame (ez, ex) for abelian group A on the points: a stated axis wins; an unstated one comes from the points' own C2 axes and mirror
// planes, per group type (the rule detection always used).
static std::pair<rvec3_t,rvec3_t> FrameFor(const std::string& A, const PointGroup& pg, const std::vector<SymPoint>& pts, const rvec3_t& o, double tol,
                                           const std::optional<rvec3_t>& zStated, const std::optional<rvec3_t>& xStated)
{
    std::vector<rvec3_t> c2;
    for (const auto& a : FindRotationAxes(pts,o,tol)) if (a.order%2==0) c2.push_back(a.axis);
    std::vector<rvec3_t> planes = FindMirrorPlanes(pts,o,tol);

    rvec3_t ez(0,0,1), ex(1,0,0), ey(0,1,0);
    if (zStated)
    {
        ez=Unit(*zStated);
        if (xStated) ex=Unit(*xStated);
        else
        {
            bool found=false;   // a secondary element perpendicular to the stated z: a C2 (D2, D2h) or a plane normal (C2v)
            const std::vector<rvec3_t>& cand = (A=="C2v") ? planes : c2;
            for (const auto& a : cand) if (Perp(a,ez)) { ex=a; found=true; break; }
            if (!found) ex=AnyPerp(ez);
        }
        return {ez,ex};
    }
    if (pg.top == TopType::Linear)          // any perpendicular direction is a C2 / sigma_v
    {
        ez = pg.principalAxis; ex = AnyPerp(ez);
    }
    else if (A=="D2" || A=="D2h")           // three mutually perpendicular C2 axes
    {
        if (!c2.empty()) ez = c2[0];
        for (const auto& a : c2) if (Perp(a,ez)) { ey=a; break; }
        ex = Unit(Cross(ez,ey));             // as detection always built it (AbelianOpsInFrame rebuilds ey = ez x ex: the same axis, sign apart)
    }
    else if (A=="C2v")                       // a C2 axis with two perpendicular planes on it
    {
        for (const auto& a : c2)
        {
            std::vector<rvec3_t> v;
            for (const auto& n : planes) if (Perp(n,a)) v.push_back(n);
            rvec3_t e1, e2; bool ok=false;
            if (!v.empty()) { e1=v[0]; for (const auto& n : v) if (Perp(n,e1)) { e2=n; ok=true; break; } }
            if (ok) { ez=a; ex=e1; break; }
        }
    }
    else if (A=="C2" || A=="C2h")            // single C2 axis; ex,ey arbitrary perpendicular
    {
        ez = c2.empty() ? pg.principalAxis : c2[0];
        ex = AnyPerp(ez);
    }
    else if (A=="Cs")                        // single mirror plane
    {
        ez = planes.empty() ? pg.principalAxis : planes[0];
        ex = AnyPerp(ez);
    }
    if (xStated) ex=Unit(*xStated);
    return {ez,ex};
}

std::string WhyNotSubgroup(const std::vector<SymPoint>& pts, double tol, const AbelianChoice& stated)
{
    if (!IsAbelianGroupName(stated.group))
        return "\""+stated.group+"\" is not one of the abelian groups C1, Ci, Cs, C2, C2h, C2v, D2, D2h (the groups whose irreps have blocks)";
    if (stated.z && std::sqrt((*stated.z)*(*stated.z))==0.0) return "its axis z is the zero vector";
    if (stated.x && std::sqrt((*stated.x)*(*stated.x))==0.0) return "its axis x is the zero vector";
    if (stated.z && stated.x && !Perp(Unit(*stated.z),Unit(*stated.x))) return "its axes z and x are not perpendicular";
    const PointGroup pg=DetectPointGroup(pts, tol);
    const rvec3_t o=Centroid(pts);
    const auto [ez,ex]=FrameFor(stated.group, pg, pts, o, tol, stated.z, stated.x);
    const CharacterTable t=AbelianCharacterTable(stated.group);
    const std::vector<SymOp> ops=AbelianOpsInFrame(t, ez, ex);
    for (size_t i=0;i<ops.size();i++)
        if (!IsSymmetryOf(ops[i], pts, o, tol))
            return "its operation "+t.opTags[i]+" (frame z="+std::format("({:.3g},{:.3g},{:.3g})",ez.x,ez.y,ez.z)+", x="
                   +std::format("({:.3g},{:.3g},{:.3g})",ex.x,ex.y,ex.z)+") is not a symmetry of the structure, whose group is "+pg.symbol;
    return {};
}

AbelianGroup BuildAbelianGroup(const std::vector<SymPoint>& pts, double tol, const std::optional<AbelianChoice>& stated)
{
    PointGroup pg = DetectPointGroup(pts, tol);
    rvec3_t    o  = Centroid(pts);
    if (stated)
        if (const std::string why=WhyNotSubgroup(pts, tol, *stated); !why.empty())
            throw std::invalid_argument("BuildAbelianGroup: the stated subgroup "+stated->group+" is not a subgroup: "+why);
    const std::string A = stated ? stated->group : pg.abelian;
    const auto [ez,ex] = FrameFor(A, pg, pts, o, tol, stated ? stated->z : std::nullopt, stated ? stated->x : std::nullopt);

    AbelianGroup g; g.table = AbelianCharacterTable(A);
    g.ez=Unit(ez); g.ex=Unit(ex); g.ey=Unit(Cross(g.ez,g.ex));
    g.ops = AbelianOpsInFrame(g.table, ez, ex);
    for (size_t i=0;i<g.ops.size();i++)
        if (!IsSymmetryOf(g.ops[i], pts, o, tol))   // a broken invariant: the detected group's own subgroup always holds
            throw std::logic_error("BuildAbelianGroup: constructed op "+g.table.opTags[i]+" is not a symmetry");
    return g;
}

} //namespace
