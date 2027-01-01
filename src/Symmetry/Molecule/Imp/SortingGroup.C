// File: Symmetry/Molecule/Imp/SortingGroup.C  The group and its axes, chosen on the atoms; its irreps; and the sorting.
module qchem.Symmetry.Molecule.SortingGroup;
import std.compat;
import qchem.Symmetry.Molecule.Internal.PointGroup;         // the axes and mirror planes, Op, IsSymmetryOf
import qchem.Symmetry.Molecule.Internal.PointGroupIrreps;
import qchem.Vector3D;                                      // Cross, norm

namespace qchem::Symmetry::Molecule
{
namespace
{
//! Each group's operations by name, in the order in which their matrices are added.
using Listed=std::pair<std::string_view,std::vector<std::string_view>>;
const std::vector<Listed>& Groups()
{
    static const std::vector<Listed> groups      // a fixed table, never written again
    {
        {"C1",  {"E"}},
        {"Cs",  {"E","sh"}},
        {"Ci",  {"E","i"}},
        {"C2",  {"E","C2z"}},
        {"C2v", {"E","C2z","sxz","syz"}},
        {"C2h", {"E","C2z","i","sh"}},
        {"D2",  {"E","C2z","C2y","C2x"}},
        {"D2h", {"E","C2z","C2y","C2x","i","sxy","sxz","syz"}},
    };
    return groups;
}

rvec3_t Normalize(const rvec3_t& a) {const double n=norm(a); return n>0.0 ? a/n : rvec3_t(0,0,1);}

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
    if (ex*ex <= 1e-12*(x*x)) ex = Cross(ez, std::fabs(ez.x) < 0.9 ? rvec3_t(1,0,0) : rvec3_t(0,1,0));
    ex = Normalize(ex);
    ex = Normalize(ex-(ex*ez)*ez);   // once more: the first pass leaves roundoff over |ex|
    ey = Cross(ez,ex);
}

std::vector<NamedOperation> OperationsInFrame(std::string_view group, const AxisFrame& f)
{
    const auto listed=std::ranges::find(Groups(), group, &Listed::first);
    if (listed==Groups().end())
        throw std::invalid_argument("OperationsOnAxes: '"+std::string(group)+"' is not a group that sorts functions (C1 Cs Ci C2 C2v C2h D2 D2h)");
    std::vector<NamedOperation> ops;
    auto add=[&](std::string_view name, const SymOp& op) {ops.push_back({std::string(name), op.W});};
    for (const std::string_view name : listed->second)
    {
        if      (name=="E")   add(name, Op::E());
        else if (name=="i")   add(name, Op::Inversion());
        else if (name=="C2z") add(name, Op::Cn(f.ez,2));
        else if (name=="C2y") add(name, Op::Cn(f.ey,2));
        else if (name=="C2x") add(name, Op::Cn(f.ex,2));
        else if (name=="sxz") add(name, Op::Sigma(f.ey));
        else if (name=="syz") add(name, Op::Sigma(f.ex));
        else                  add(name, Op::Sigma(f.ez));   // sxy, sh
    }
    return ops;
}

std::vector<SymPoint> PointsOf(const std::vector<int>& species, const std::vector<rvec3_t>& positions)
{
    if (species.size()!=positions.size())
        throw std::invalid_argument("SortingGroup: "+std::to_string(species.size())+" species for "+std::to_string(positions.size())+" positions");
    std::vector<SymPoint> pts;
    for (const auto& [Z, r] : std::views::zip(species, positions)) pts.push_back({Z, r});
    return pts;
}

//---------------------------------------------------------------------------------------
//  The group is chosen from operations TESTED on the points -- never from the name of the whole group, which a list can lack and a rounded geometry can make too large.
//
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
std::vector<AxisFrame> Frames(std::string_view group, const Elements& e, const std::optional<rvec3_t>& z, const std::optional<rvec3_t>& x)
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

//! A group placed on the points: the first frame in which every operation holds, or else the first tried and the operation that fails there.
struct Placed
{
    AxisFrame   frame;
    std::string failed;   //!< empty when the group holds
};

Placed Place(std::string_view group, const Elements& e, const std::vector<SymPoint>& pts, const rvec3_t& o, double tol, const std::optional<rvec3_t>& z={},
             const std::optional<rvec3_t>& x={})
{
    const std::vector<AxisFrame> frames=Frames(group, e, z, x);
    auto failedIn=[&](const AxisFrame& f) -> std::string
    {
        for (const NamedOperation& op : OperationsOnAxes(group, f.ez, f.ex)) if (!IsSymmetryOf({op.W, rvec3_t(0,0,0)}, pts, o, tol)) return op.name;
        return {};
    };
    for (const AxisFrame& f : frames) if (failedIn(f).empty()) return {f, {}};
    return {frames.front(), failedIn(frames.front())};
}

//! The group's action on the atoms, about the centre \a o, or why it has none.
StructureSymmetry::Detected OnTheAtoms(std::string_view group, const AxisFrame& f, const std::vector<int>& species, const std::vector<rvec3_t>& positions, const rvec3_t& o,
                                       double tol)
{
    std::vector<SymOp> ops;
    for (const NamedOperation& op : OperationsOnAxes(group, f.ez, f.ex)) ops.push_back({op.W, o-op.W*o});
    // Place has judged the distances.  Here each image only has to find its atom, and twice the tolerance leaves room for the roundoff between the two.
    return StructureSymmetry::Detect(species, positions, ops, 2.0*tol);
}

IrrepName NameOf(const NamedIrrep& irrep) {return {irrep.name, irrep.matrices.conjugatePair ? 1 : irrep.matrices.Dimension()};}
std::string Written(const rvec3_t& a) {return std::format("({:.3g},{:.3g},{:.3g})",a.x,a.y,a.z);}
} // namespace

bool IsSortingGroup(std::string_view name) {return std::ranges::contains(Groups(), name, &Listed::first);}

std::vector<NamedOperation> OperationsOnAxes(std::string_view name, const rvec3_t& z, const rvec3_t& x) {return OperationsInFrame(name, AxisFrame(z,x));}

std::vector<IrrepName> IrrepsOf(std::string_view name)
{
    const AxisFrame f;
    std::vector<rmat3_t> W;
    for (const NamedOperation& op : OperationsInFrame(name, f)) W.push_back(op.W);
    std::vector<IrrepName> irreps;
    for (const NamedIrrep& irrep : PointGroupIrreps(W, f.ez, f.ex)) irreps.push_back(NameOf(irrep));
    return irreps;
}

SortingGroup::SortingGroup(std::string_view name, const rvec3_t& z, const rvec3_t& x, const rvec3_t& centre, double tol, StructureSymmetryPtr symmetry)
    : itsName(name), itsZ(z), itsX(x), itsCentre(centre), itsTol(tol), itsSymmetry(std::move(symmetry))
{
    for (NamedIrrep& irrep : PointGroupIrreps(itsSymmetry->Rotations(), itsZ, itsX))
    {
        itsIrreps.push_back(NameOf(irrep));
        itsMatrices.push_back(std::move(irrep.matrices));
    }
    std::vector<SymOp> ops;
    for (const rmat3_t& W : itsSymmetry->Rotations()) ops.push_back({W, itsCentre-W*itsCentre});
    itsStabiliser=Stabiliser::OpList(std::make_shared<const std::vector<SymOp>>(std::move(ops)));
}

SortingGroup SortingGroup::Detect(const std::vector<int>& species, const std::vector<rvec3_t>& positions, double tol)
{
    const std::vector<SymPoint> pts=PointsOf(species, positions);
    const rvec3_t  o=Centroid(pts);
    const Elements e(pts,o,tol);
    std::string why;
    for (const std::string_view group : {"D2h","C2v","D2","C2h","Cs","C2","Ci","C1"})
    {
        const Placed p=Place(group, e, pts, o, tol);
        if (!p.failed.empty()) continue;
        if (auto symmetry=OnTheAtoms(group, p.frame, species, positions, o, tol)) return SortingGroup(group, p.frame.ez, p.frame.ex, o, tol, symmetry.TakeValue());
        else why=symmetry.Error();
    }
    throw std::invalid_argument("SortingGroup::Detect: not even the identity holds: "+why);
}

SortingGroup::Detected SortingGroup::Stated(const StatedGroup& stated, const std::vector<int>& species, const std::vector<rvec3_t>& positions, double tol)
{
    if (!IsSortingGroup(stated.name))
        return Detected::Fail("\""+stated.name+"\" is not one of the abelian groups C1, Ci, Cs, C2, C2h, C2v, D2, D2h (the groups whose irreps have blocks)");
    if (stated.z && norm(*stated.z)==0.0) return Detected::Fail("its axis z is the zero vector");
    if (stated.x && norm(*stated.x)==0.0) return Detected::Fail("its axis x is the zero vector");
    if (stated.z && stated.x && !(std::fabs((*stated.z)*(*stated.x)) < 1e-3*norm(*stated.z)*norm(*stated.x))) return Detected::Fail("its axes z and x are not perpendicular");

    const std::vector<SymPoint> pts=PointsOf(species, positions);
    const rvec3_t o=Centroid(pts);
    const Placed  p=Place(stated.name, Elements(pts,o,tol), pts, o, tol, stated.z, stated.x);
    if (!p.failed.empty())
        return Detected::Fail("its operation "+p.failed+" (frame z="+Written(p.frame.ez)+", x="+Written(p.frame.ex)+") is not a symmetry of the structure, whose group is "
                              +StructureSymmetry::Detect(species, positions, tol)->PointGroupName());
    auto symmetry=OnTheAtoms(stated.name, p.frame, species, positions, o, tol);
    if (!symmetry) return Detected::Fail(symmetry.Error());
    return Detected::Ok(SortingGroup(stated.name, p.frame.ez, p.frame.ex, o, tol, symmetry.TakeValue()));
}

IrrepBlocks<double> SortingGroup::Sort(const std::vector<AoLMultiplet>& lMultiplets) const
{
    std::vector<rmat_t> M;
    for (const rmat3_t& W : itsSymmetry->Rotations()) M.push_back(BuildOperationRep(lMultiplets, W, itsCentre, itsTol));
    return IrrepBlocks<double>(M, itsMatrices);
}

} //namespace
