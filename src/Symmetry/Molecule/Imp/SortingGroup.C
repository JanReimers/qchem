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

IrrepName NameOf(const NamedIrrep& irrep)
{
    const bool pair=irrep.matrices.conjugatePair;
    return {irrep.name, pair ? 1 : irrep.matrices.Dimension(), pair};
}
std::string Written(const rvec3_t& a) {return std::format("({:.3g},{:.3g},{:.3g})",a.x,a.y,a.z);}

//---------------------------------------------------------------------------------------
//  The axes of a whole group, read from its exact operations.
//
bool Parallel(const rvec3_t& a, const rvec3_t& b) {return std::fabs(a*b)>1.0-1e-6;}   // unit vectors

//! The smallest k with \f$R^k=1\f$.
int OrderOf(const rmat3_t& R)
{
    rmat3_t P=R;
    for (int k=1; k<=1000; k++, P=rmat3_t(P*R))
    {
        double off=0;
        for (int i=0;i<3;i++) for (int j=0;j<3;j++) off=std::max(off, std::fabs(P(i,j)-(i==j)));
        if (off<1e-6) return k;
    }
    throw std::logic_error("SortingGroup: an operation of infinite order");
}

//! An axis, the highest order of a rotation about it, and of a rotation joined to a reflection across it (or to the inversion).
struct GroupAxis
{
    rvec3_t direction;
    int     proper=1, improper=0;
    bool    halfTurn=false, mirror=false;   //!< is the half turn about it an operation; the reflection across it?
    std::pair<int,int> Rank() const {return {proper, improper};}   // proper first: the main axis of D2d is the one of its three two-fold axes that has the S4
};

std::vector<GroupAxis> AxesOf(const std::vector<rmat3_t>& W)
{
    std::vector<GroupAxis> axes;
    for (const rmat3_t& w : W)
    {
        const bool    proper=Determinant(w)>0;
        const rmat3_t R=proper ? w : rmat3_t(w*(-1.0));       // the rotation in it
        if (const double trace=R(0,0)+R(1,1)+R(2,2); trace>3.0-1e-6) continue;   // E and the inversion have no axis
        rvec3_t a(R(2,1)-R(1,2), R(0,2)-R(2,0), R(1,0)-R(0,1));
        const bool halfTurn=norm(a)<1e-6;
        if (halfTurn)                                          // R = 2aa^T - 1: the longest column of R + 1 lies along a
        {
            a=rvec3_t(0,0,0);
            for (int j=0;j<3;j++) if (const rvec3_t c(R(0,j)+(j==0), R(1,j)+(j==1), R(2,j)+(j==2)); norm(c)>norm(a)) a=c;
        }
        a=Normalize(a);
        auto known=std::ranges::find_if(axes, [&](const GroupAxis& g) {return Parallel(g.direction, a);});
        if (known==axes.end()) known=axes.insert(axes.end(), GroupAxis{.direction=a});
        int& order= proper ? known->proper : known->improper;
        order=std::max(order, OrderOf(w));
        if (halfTurn) (proper ? known->halfTurn : known->mirror)=true;
    }
    return axes;
}

//! The axes on which the irreps of a group outside the eight are named, or why the stated ones are not such.
Outcome<AxisFrame,std::string> FrameOf(const std::vector<rmat3_t>& W, const std::vector<SymPoint>& pts, const rvec3_t& o, double tol, const StatedGroup& stated)
{
    using Result=Outcome<AxisFrame,std::string>;
    const std::vector<GroupAxis> axes=AxesOf(W);
    const auto highest=std::ranges::max(axes | std::views::transform(&GroupAxis::Rank));
    std::vector<rvec3_t> main;
    for (const GroupAxis& a : axes) if (a.Rank()==highest) main.push_back(a.direction);
    rvec3_t z=main.front();
    if (stated.z)
    {
        const auto along=std::ranges::find_if(main, [&](const rvec3_t& a) {return std::fabs(a*Normalize(*stated.z))>1.0-1e-6;});
        if (along==main.end()) return Result::Fail("its axis z="+Written(*stated.z)+" is not the group's axis of highest order, "+Written(z));
        z= (*along)*(*stated.z)>0 ? *along : rvec3_t(*along*(-1.0));
    }
    // Each candidate for x, with the number of atoms on the axis, or in the plane that x and z span.
    std::vector<std::pair<int,rvec3_t>> second;
    auto across=[&](const GroupAxis& a) {return std::fabs(a.direction*z)<1e-6;};
    auto count=[&](auto&& on) {return int(std::ranges::count_if(pts, [&](const SymPoint& p) {return on(rvec3_t(p.r-o));}));};
    for (const GroupAxis& a : axes)
        if (a.halfTurn && across(a)) second.emplace_back(count([&](const rvec3_t& r) {return norm(Cross(r,a.direction))<=2.0*tol;}), a.direction);
    if (second.empty())
        for (const GroupAxis& a : axes)
            if (a.mirror && across(a)) second.emplace_back(count([&](const rvec3_t& r) {return std::fabs(r*a.direction)<=2.0*tol;}), Cross(a.direction,z));
    if (second.empty()) return Result::Ok(AxisFrame(z, stated.x.value_or(rvec3_t(0,0,0))));
    if (stated.x)
    {
        for (const auto& [n, x] : second) if (Parallel(x, Normalize(*stated.x))) return Result::Ok(AxisFrame(z, x*(*stated.x)>0 ? x : rvec3_t(x*(-1.0))));
        return Result::Fail("its axis x="+Written(*stated.x)+" is neither a two-fold axis across z nor in a mirror plane that holds z, as "+Written(second.front().second)+" is");
    }
    return Result::Ok(AxisFrame(z, std::ranges::max_element(second, {}, [](const auto& c) {return c.first;})->second));
}

//! \brief The irreps of D_nh or C_nv as those of the line that it stands for, in the order Σ, Π, Δ, ...: a place in this order does not depend on n.
//!
//! B1 and B2 are left out: they belong to l = n/2, and the functions stop below that.
std::vector<NamedIrrep> OfTheLine(std::vector<NamedIrrep> irreps)
{
    static constexpr std::array<std::string_view,6> letter{"Σ","Π","Δ","Φ","Γ","H"};
    std::vector<std::tuple<int,bool,bool,NamedIrrep>> placed;   // Λ, u, and Σ-
    for (NamedIrrep& irrep : irreps)
    {
        const std::string name=irrep.name;
        if (name[0]=='B') continue;
        const bool u=name.back()=='u', g=name.back()=='g';
        int  Λ=0;
        if (name[0]=='E') std::from_chars(name.data()+1, name.data()+name.size(), Λ);
        // A1g is Σg+ and A2g Σg-.  The half turn across the line also exchanges its ends, so for u it is the other way round: A2u is Σu+.
        const bool minus= Λ==0 && (name[1]=='2')!=u;
        irrep.name= (Λ<int(letter.size()) ? std::string(letter[Λ]) : "Λ="+std::to_string(Λ))+(g ? "g" : u ? "u" : "")+(Λ>0 ? "" : minus ? "-" : "+");
        placed.emplace_back(Λ, u, minus, std::move(irrep));
    }
    std::ranges::sort(placed, {}, [](const auto& p) {return std::tuple(std::get<0>(p), std::get<1>(p), std::get<2>(p));});
    std::vector<NamedIrrep> line;
    for (auto& p : placed) line.push_back(std::move(std::get<3>(p)));
    return line;
}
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

SortingGroup::SortingGroup(std::string_view name, const rvec3_t& z, const rvec3_t& x, const rvec3_t& centre, double tol, StructureSymmetryPtr symmetry, std::optional<int> turns)
    : itsName(name), itsZ(z), itsX(x), itsCentre(centre), itsTol(tol), itsTurns(turns), itsSymmetry(std::move(symmetry))
{
    std::vector<NamedIrrep> irreps=PointGroupIrreps(itsSymmetry->Rotations(), itsZ, itsX);
    if (itsTurns) irreps=OfTheLine(std::move(irreps));
    for (NamedIrrep& irrep : irreps)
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
    if (stated.z && norm(*stated.z)==0.0) return Detected::Fail("its axis z is the zero vector");
    if (stated.x && norm(*stated.x)==0.0) return Detected::Fail("its axis x is the zero vector");
    if (stated.z && stated.x && !(std::fabs((*stated.z)*(*stated.x)) < 1e-3*norm(*stated.z)*norm(*stated.x))) return Detected::Fail("its axes z and x are not perpendicular");

    if (!IsSortingGroup(stated.name)) return Whole(stated, StructureSymmetry::Detect(species, positions, tol), species, positions, tol);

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

SortingGroup::Detected SortingGroup::Whole(const StatedGroup& stated, const StructureSymmetryPtr& whole, const std::vector<int>& species, const std::vector<rvec3_t>& positions,
                                           double tol)
{
    const std::string symbol=whole->PointGroupName();
    const std::string asked = stated.name=="Dinfh" ? "D∞h" : stated.name=="Cinfv" ? "C∞v" : stated.name;
    if (asked!=symbol)
        return Detected::Fail("\""+stated.name+"\" is neither the molecule's whole group, "+symbol+", nor one of the abelian groups C1, Ci, Cs, C2, C2h, C2v, D2, D2h");
    const bool IsALine = symbol=="D∞h" || symbol=="C∞v";
    StructureSymmetryPtr symmetry=whole;
    std::optional<int>   turns;
    if (IsALine)
    {
        if (!stated.highestL) return Detected::Fail("the whole group "+symbol+" of a linear molecule needs the highest l of the functions to sort");
        turns=std::max(6, 2*(*stated.highestL)+2);   // even, and above 2l.  From 6 on every E has its number
        symmetry=whole->WithAxisOrder(*turns);
    }
    const std::vector<SymPoint> pts=PointsOf(species, positions);
    const rvec3_t o=Centroid(pts);
    const auto frame=FrameOf(symmetry->Rotations(), pts, o, tol, stated);
    if (!frame) return Detected::Fail(frame.Error());
    // An exact operation may miss by twice the tolerance: it takes the symmetric places onto each other, and the atom and its image can both be off theirs.
    return Detected::Ok(SortingGroup(symbol, frame.Value().ez, frame.Value().ex, o, 2.0*tol, std::move(symmetry), turns));
}

IrrepBlocks<double> SortingGroup::Sort(const std::vector<AoLMultiplet>& lMultiplets) const
{
    if (itsTurns)
        for (const AoLMultiplet& m : lMultiplets)
            if (2*m.rep->L()>=*itsTurns)
                throw std::invalid_argument("SortingGroup: functions of l="+std::to_string(m.rep->L())+" in the group "+itsName+", which was made for turns by 2pi/"
                                            +std::to_string(*itsTurns)+" and holds only for l below "+std::to_string(*itsTurns/2));
    std::vector<rmat_t> M;
    for (const rmat3_t& W : itsSymmetry->Rotations()) M.push_back(BuildOperationRep(lMultiplets, W, itsCentre, itsTol));
    return IrrepBlocks<double>(M, itsMatrices);
}

} //namespace
