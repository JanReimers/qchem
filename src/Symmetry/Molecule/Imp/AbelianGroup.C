// File: Symmetry/Imp/AbelianGroup.C  Build the concrete abelian operations for a molecule.
module qchem.Symmetry.Molecule.AbelianGroup;
import std.compat;

namespace qchem::Symmetry::Molecule
{

static double Length(const rvec3_t& a) {return std::sqrt(a*a);}
static bool   Perpendicular(const rvec3_t& a, const rvec3_t& b) {return std::fabs(a*b) < 1e-3*Length(a)*Length(b);}

std::string WhyNotSubgroup(const std::vector<SymPoint>& pts, double tol, const AbelianChoice& stated)
{
    if (!IsAbelianGroupName(stated.group))
        return "\""+stated.group+"\" is not one of the abelian groups C1, Ci, Cs, C2, C2h, C2v, D2, D2h (the groups whose irreps have blocks)";
    if (stated.z && Length(*stated.z)==0.0) return "its axis z is the zero vector";
    if (stated.x && Length(*stated.x)==0.0) return "its axis x is the zero vector";
    if (stated.z && stated.x && !Perpendicular(*stated.z,*stated.x)) return "its axes z and x are not perpendicular";
    const FramedGroup    g=FrameSubgroup(stated.group, pts, tol, stated.z, stated.x);
    if (g.holds) return {};
    const CharacterTable t=AbelianCharacterTable(stated.group);
    const auto [ez,ex,ey]=g.frame;
    const std::vector<SymOp> ops=AbelianOpsInFrame(t, ez, ex);
    const size_t failed=std::ranges::find_if(ops, [&](const SymOp& op){ return !IsSymmetryOf(op, pts, Centroid(pts), tol); })-ops.begin();
    return "its operation "+t.opTags.at(failed)+" (frame z="+std::format("({:.3g},{:.3g},{:.3g})",ez.x,ez.y,ez.z)+", x="
           +std::format("({:.3g},{:.3g},{:.3g})",ex.x,ex.y,ex.z)+") is not a symmetry of the structure, whose group is "+DetectPointGroup(pts, tol).symbol;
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
