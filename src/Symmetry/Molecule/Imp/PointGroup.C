// File: Symmetry/Imp/PointGroup.C  Implementation of point-group operations + primitives.
module qchem.Symmetry.Molecule.PointGroup;
import std.compat;
import qchem.Constants;   // π, Square
import qchem.Matrix3D;      // Matrix3D, Eigen3 + SymEigen3 (real symmetric 3x3 eigensolve)

namespace qchem::Symmetry::Molecule
{

static rvec3_t Normalize(const rvec3_t& a)
{
    double n = sqrt(a*a);                       // a*a is the dot product
    return (n>0.0) ? a/n : rvec3_t(0,0,1);
}

// Proper rotation by angle theta (rad) about the unit axis u (Rodrigues, right-handed).
static Matrix3D<double> RotMatrix(const rvec3_t& u, double theta)
{
    double c=cos(theta), s=sin(theta), t=1.0-c;
    double x=u.x, y=u.y, z=u.z;
    return Matrix3D<double>(
        c+x*x*t,    x*y*t-z*s,  x*z*t+y*s,
        y*x*t+z*s,  c+y*y*t,    y*z*t-x*s,
        z*x*t-y*s,  z*y*t+x*s,  c+z*z*t);
}
// Reflection through the plane with unit normal n:  I - 2 n n^T.
static Matrix3D<double> ReflMatrix(const rvec3_t& n)
{
    double x=n.x, y=n.y, z=n.z;
    return Matrix3D<double>(
        1-2*x*x,  -2*x*y,   -2*x*z,
        -2*x*y,   1-2*y*y,  -2*y*z,
        -2*x*z,   -2*y*z,   1-2*z*z);
}

namespace Op
{
using PointOp=SymOp;
static PointOp At(const Matrix3D<double>& W) {return {W, rvec3_t(0,0,0), SpinAction::None};}
PointOp E        () {return At(Matrix3D<double>(1,0,0, 0,1,0, 0,0,1));}
PointOp Inversion() {return At(Matrix3D<double>(-1,0,0,0,-1,0,0,0,-1));}
PointOp Cn   (const rvec3_t& axis, int n, int power) {const rvec3_t u=Normalize(axis); return At(RotMatrix(u, 2.0*π*power/n));}
PointOp Sigma(const rvec3_t& normal)                 {return At(ReflMatrix(Normalize(normal)));}
PointOp Sn   (const rvec3_t& axis, int n, int power) {const rvec3_t u=Normalize(axis); return At(ReflMatrix(u) * RotMatrix(u, 2.0*π*power/n));}
} // namespace Op

rvec3_t Centroid(const std::vector<SymPoint>& pts)
{
    rvec3_t c(0,0,0);
    if (pts.empty()) return c;
    for (const auto& p : pts) c += p.r;
    return c/double(pts.size());
}

//! How far \a op, acting about \a origin, misses mapping the points onto themselves: the largest distance from an image to the nearest
//! same-species point, or nothing when that exceeds \a tol.
static std::optional<double> Miss(const SymOp& op, const std::vector<SymPoint>& pts, const rvec3_t& origin, double tol)
{
    double worst2=0;
    for (const auto& p : pts)
    {
        const rvec3_t image = origin + op.W*(p.r - origin);
        double nearest2=std::numeric_limits<double>::infinity();
        for (const auto& q : pts) if (q.species==p.species) { const rvec3_t d=q.r-image; nearest2=std::min(nearest2, d*d); }
        if (!(nearest2 <= Square(tol))) return std::nullopt;
        worst2=std::max(worst2, nearest2);
    }
    return sqrt(worst2);
}

bool IsSymmetryOf(const SymOp& op, const std::vector<SymPoint>& pts,
                  const rvec3_t& origin, double tol)
{
    if (op.tau*op.tau!=0.0) throw std::invalid_argument("IsSymmetryOf: a point operation about a held origin has tau = 0");
    return Miss(op, pts, origin, tol).has_value();
}

//---------------------------------------------------------------------------------------
Matrix3D<double> InertiaTensor(const std::vector<SymPoint>& pts, const rvec3_t& origin)
{
    double Ixx=0,Iyy=0,Izz=0,Ixy=0,Ixz=0,Iyz=0;
    for (const auto& p : pts)
    {
        rvec3_t r = p.r - origin;
        double  w = p.species;          // Z as the (symmetry-respecting) weight
        double r2 = r*r;
        Ixx += w*(r2 - r.x*r.x);  Iyy += w*(r2 - r.y*r.y);  Izz += w*(r2 - r.z*r.z);
        Ixy -= w*r.x*r.y;         Ixz -= w*r.x*r.z;         Iyz -= w*r.y*r.z;
    }
    return Matrix3D<double>(Ixx,Ixy,Ixz, Ixy,Iyy,Iyz, Ixz,Iyz,Izz);
}

PrincipalAxes ClassifyTop(const std::vector<SymPoint>& pts, const rvec3_t& origin, double tol, double rtol)
{
    Eigen3 e = SymEigen3(InertiaTensor(pts,origin));   // real symmetric 3x3, eigenvalues ascending (equal ones in a fixed order)

    PrincipalAxes pa;
    for (int k=0;k<3;k++) { pa.moment[k]=e.eval[k]; pa.axis[k]=Normalize(e.evec[k]); }

    double scale = (pa.moment[2]>0.0) ? pa.moment[2] : 1.0;
    auto eq = [&](double x,double y){ return fabs(x-y) <= rtol*scale; };
    bool d01  = eq(pa.moment[0], pa.moment[1]);
    bool d12  = eq(pa.moment[1], pa.moment[2]);
    // On ONE LINE, atom by atom: a small moment does not say so (a long rod with a methyl group at its end has one, and a C3 axis only).
    const bool onALine = std::ranges::all_of(pts, [&](const SymPoint& p)
        { const rvec3_t off=Cross(p.r-origin, pa.axis[0]); return off*off <= tol*tol; });

    pa.uniqueAxis = -1;
    if      (onALine)      { pa.top=TopType::Linear;     pa.uniqueAxis=0; } // C_inf axis
    else if (d01 && d12)     pa.top=TopType::Spherical;
    else if (d01)          { pa.top=TopType::Symmetric;  pa.uniqueAxis=2; } // oblate  m0=m1<m2
    else if (d12)          { pa.top=TopType::Symmetric;  pa.uniqueAxis=0; } // prolate m0<m1=m2
    else                     pa.top=TopType::Asymmetric;
    return pa;
}

//---------------------------------------------------------------------------------------
// Two unit CANDIDATE directions are one when they are parallel or antiparallel to roundoff.  Two estimates of one axis are both kept and
// tested: on rounded coordinates one can fail where the other holds (water's principal axes, two of its moments being nearly equal).
static bool SameAxis(const rvec3_t& a, const rvec3_t& b)
{
    rvec3_t c = Cross(a,b);
    return (c*c) < 1e-14;                        // |a x b|^2 = sin^2(angle), a,b unit
}
// Append d (normalized) to v unless its line is already present.
static void AddAxis(std::vector<rvec3_t>& v, const rvec3_t& d)
{
    if (d*d < 1e-12) return;                     // skip the null direction
    rvec3_t u = Normalize(d);
    for (const auto& e : v) if (SameAxis(u,e)) return;
    v.push_back(u);
}
//! Two symmetry axes, or two plane normals, FOUND on the points are one when they lie within this angle's sine of each other, and
//! perpendicular when they lie within it of a right angle.  Distinct elements of one point group with axes up to 12-fold are at least 15
//! degrees apart, while two estimates of the same axis differ by the tolerance over the atoms' distance from it.
constexpr double kSameElement=0.05;
static bool SameElement  (const rvec3_t& a, const rvec3_t& b) {const rvec3_t c=Cross(a,b); return c*c < Square(kSameElement);}
static bool Perpendicular(const rvec3_t& a, const rvec3_t& b) {return fabs(a*b) < kSameElement;}
//! An axis or plane normal that passed its test, and by how much.
struct Found { rvec3_t axis; int order; double miss; };
//! One entry per element: the highest order found on it, and the estimate that misses least (by more than roundoff; else the first).
static void AddFound(std::vector<Found>& found, const Found& a, double tol)
{
    for (auto& f : found)
        if (SameElement(f.axis,a.axis))
        {
            if (a.order>f.order || (a.order==f.order && a.miss < f.miss-1e-6*tol)) f=a;
            return;
        }
    found.push_back(a);
}
//! The axes, highest order first; equal orders keep the order they were found in (the frame is taken from the first).
static std::vector<RotationAxis> ByOrder(std::vector<Found> found)
{
    std::ranges::stable_sort(found, std::ranges::greater{}, &Found::order);
    std::vector<RotationAxis> axes;
    for (const auto& f : found) axes.push_back({f.axis,f.order});
    return axes;
}

// Candidate rotation/improper axis directions: principal axes, centroid->atom vectors, same-species pair midpoints, pair-plane normals,
// and the normals of an atom's polygons.
static std::vector<rvec3_t> CandidateAxes(const std::vector<SymPoint>& pts, const rvec3_t& origin, double tol)
{
    std::vector<rvec3_t> cand;
    PrincipalAxes pa = ClassifyTop(pts, origin, tol);
    for (int k=0;k<3;k++) AddAxis(cand, pa.axis[k]);
    size_t N = pts.size();
    for (size_t i=0;i<N;i++)
    {
        rvec3_t ri = pts[i].r - origin;
        AddAxis(cand, ri);                       // through an atom
        for (size_t j=i+1;j<N;j++)
        {
            if (pts[i].species != pts[j].species) continue;
            rvec3_t rj = pts[j].r - origin;
            AddAxis(cand, ri+rj);                // through a same-species pair midpoint (C2)
            AddAxis(cand, Cross(ri,rj));         // normal to the pair's plane
        }
    }
    // An axis C_n with n >= 3 either passes through a given atom i (added above) or turns it into j and j into k, all three at one distance
    // from the origin and |ij| = |jk|: the axis is that triangle's normal.  So ONE atom away from the origin finds every such axis, an
    // axis with no atom on it included; the species with the fewest such atoms has the fewest triangles.
    std::map<int,std::vector<rvec3_t>> bySpecies;
    for (const auto& p : pts) if (const rvec3_t r=p.r-origin; r*r > Square(tol)) bySpecies[p.species].push_back(r);
    if (bySpecies.empty()) return cand;
    const std::vector<rvec3_t>& s=std::ranges::min_element(bySpecies, {}, [](const auto& kv){ return kv.second.size(); })->second;
    auto length=[](const rvec3_t& a){ return sqrt(a*a); };
    const rvec3_t& i=s.front();
    const double   R=length(i), near=4*tol;      // a distance between two atoms, each off by up to tol, on both sides of the comparison
    for (const rvec3_t& j : s)
    {
        const double ij=length(j-i);
        if (ij<=near || fabs(length(j)-R)>near) continue;
        for (const rvec3_t& k : s)
            if (fabs(length(k)-R)<=near && length(k-i)>near && fabs(length(k-j)-ij)<=near) AddAxis(cand, Cross(j-i,k-j));
    }
    return cand;
}
// Largest same-species orbit size (capped) = highest rotation order worth testing.
static int MaxOrbit(const std::vector<SymPoint>& pts)
{
    std::map<int,int> count;
    for (const auto& p : pts) count[p.species]++;
    int n=2; for (const auto& kv : count) n = std::max(n, kv.second);
    return std::min(n,12);
}
std::vector<RotationAxis> FindRotationAxes(const std::vector<SymPoint>& pts,
                                           const rvec3_t& origin, double tol)
{
    int Nmax = MaxOrbit(pts);
    std::vector<Found> axes;
    for (const auto& d : CandidateAxes(pts,origin,tol))           // highest C_n per candidate line
        for (int n=Nmax; n>=2; --n)
            if (const auto miss=Miss(Op::Cn(d,n), pts, origin, tol)) { AddFound(axes, {d,n,*miss}, tol); break; }
    return ByOrder(std::move(axes));
}

std::vector<rvec3_t> FindMirrorPlanes(const std::vector<SymPoint>& pts,
                                      const rvec3_t& origin, double tol)
{
    // Candidate plane normals: principal axes (for sigma_h) and same-species pair differences
    // (perpendicular-bisector planes that swap the pair, for sigma_v / sigma_d).
    std::vector<rvec3_t> cand;
    PrincipalAxes pa = ClassifyTop(pts, origin, tol);
    for (int k=0;k<3;k++) AddAxis(cand, pa.axis[k]);
    size_t N = pts.size();
    for (size_t i=0;i<N;i++) for (size_t j=i+1;j<N;j++)
        if (pts[i].species == pts[j].species) AddAxis(cand, pts[i].r - pts[j].r);

    std::vector<Found> found;
    for (const auto& nrm : cand)
        if (const auto miss=Miss(Op::Sigma(nrm), pts, origin, tol)) AddFound(found, {nrm,1,*miss}, tol);
    std::vector<rvec3_t> planes;
    for (const auto& f : found) planes.push_back(f.axis);
    return planes;
}

bool HasInversion(const std::vector<SymPoint>& pts, const rvec3_t& origin, double tol)
{
    return IsSymmetryOf(Op::Inversion(), pts, origin, tol);
}

std::vector<RotationAxis> FindImproperAxes(const std::vector<SymPoint>& pts,
                                           const rvec3_t& origin, double tol)
{
    int Smax = 2*MaxOrbit(pts);
    std::vector<Found> axes;
    for (const auto& d : CandidateAxes(pts,origin,tol))           // highest S_n (n>=3) per line
        for (int n=Smax; n>=3; --n)                           // S_1=sigma, S_2=i handled elsewhere
            if (const auto miss=Miss(Op::Sn(d,n), pts, origin, tol)) { AddFound(axes, {d,n,*miss}, tol); break; }
    return ByOrder(std::move(axes));
}

//---------------------------------------------------------------------------------------
//  The abelian subgroup the SCF is blocked by, chosen from operations TESTED on the points -- never from the group's name, which a list
//  can lack and a rounded geometry can make too large.
//
AxisFrame::AxisFrame(const rvec3_t& z, const rvec3_t& x)
    : ez(Normalize(z))
{
    ex = x-(x*ez)*ez;
    if (ex*ex <= 1e-12*(x*x)) ex = Cross(ez, fabs(ez.x) < 0.9 ? rvec3_t(1,0,0) : rvec3_t(0,1,0));
    ex = Normalize(ex);
    ex = Normalize(ex-(ex*ez)*ez);   // once more: the first pass leaves roundoff over |ex|
    ey = Cross(ez,ex);
}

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
//! The points' two-fold axes and mirror planes, each tested, and the line they lie on if they do.
struct Elements
{
    std::vector<rvec3_t>   twofold, planes;
    std::optional<rvec3_t> line;
    Elements(const std::vector<SymPoint>& pts, const rvec3_t& o, double tol) : planes(FindMirrorPlanes(pts,o,tol))
    {
        for (const auto& a : FindRotationAxes(pts,o,tol)) if (IsSymmetryOf(Op::Cn(a.axis,2), pts, o, tol)) twofold.push_back(a.axis);
        if (const PrincipalAxes pa=ClassifyTop(pts, o, tol); pa.top==TopType::Linear) line=pa.axis[0];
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
} // namespace

FramedGroup FrameSubgroup(const std::string& group, const std::vector<SymPoint>& pts, double tol, const std::optional<rvec3_t>& z, const std::optional<rvec3_t>& x)
{
    const rvec3_t o=Centroid(pts);
    return Place(group, Elements(pts,o,tol), pts, o, tol, z, x);
}

FramedGroup LargestAbelianSubgroup(const std::vector<SymPoint>& pts, double tol)
{
    const rvec3_t  o=Centroid(pts);
    const Elements e(pts,o,tol);
    for (const char* group : {"D2h","C2v","D2","C2h","Cs","C2","Ci"})
        if (FramedGroup g=Place(group, e, pts, o, tol); g.holds) return g;
    return {"C1", AxisFrame(), true};
}

PointGroup DetectPointGroup(const std::vector<SymPoint>& pts, double tol)
{
    PointGroup pg{};
    rvec3_t o = Centroid(pts);
    PrincipalAxes pa = ClassifyTop(pts, o, tol);
    pg.abelian      = LargestAbelianSubgroup(pts, tol).group;
    pg.top          = pa.top;
    pg.hasInversion = HasInversion(pts, o, tol);

    // Linear: D∞h (with i) or C∞v.
    if (pa.top == TopType::Linear)
    {
        pg.symbol = pg.hasInversion ? "D∞h" : "C∞v";
        pg.principalAxis = pa.axis[pa.uniqueAxis];
        pg.principalOrder = 0; pg.order = 0; pg.nC2perp = -1; pg.nSigma = -1;

        return pg;
    }

    auto axes     = FindRotationAxes(pts, o, tol);
    auto planes   = FindMirrorPlanes(pts, o, tol);
    auto improper = FindImproperAxes(pts, o, tol);
    pg.nSigma = (int)planes.size();

    int nHigh=0; for (const auto& a : axes) if (a.order>=3) ++nHigh;

    // Cubic / icosahedral: more than one high-order (>=3) axis.
    if (nHigh >= 2)
    {
        int mx = axes[0].order;
        bool hasS4=false; for (const auto& s : improper) if (s.order==4) hasS4=true;
        std::string sym; int h;
        if      (mx==3) { if (pg.hasInversion){sym="Th";h=24;} else if(hasS4){sym="Td";h=24;} else {sym="T";h=12;} }
        else if (mx==4) { if (pg.hasInversion){sym="Oh";h=48;} else {sym="O";h=24;} }
        else            { if (pg.hasInversion){sym="Ih";h=120;} else {sym="I";h=60;} }
        pg.symbol=sym; pg.order=h; pg.principalOrder=mx; pg.principalAxis=axes[0].axis;
        pg.nC2perp=-1;
        return pg;
    }

    // No proper rotation axis: Cs / Ci / C1.
    if (axes.empty())
    {
        if      (!planes.empty())   { pg.symbol="Cs"; pg.order=2; }
        else if (pg.hasInversion)   { pg.symbol="Ci"; pg.order=2; }
        else                        { pg.symbol="C1"; pg.order=1; }
        pg.principalOrder=1; pg.principalAxis=rvec3_t(0,0,1); pg.nC2perp=0;

        return pg;
    }

    // Single principal axis C_n.
    int n = axes[0].order;
    rvec3_t ax = axes[0].axis;
    pg.principalOrder = n; pg.principalAxis = ax;

    int nperp=0;
    for (size_t i=1;i<axes.size();++i)
        if (axes[i].order==2 && Perpendicular(axes[i].axis, ax)) ++nperp;
    pg.nC2perp = nperp;

    bool sigmaH=false; int nSigmaV=0;
    for (const auto& nrm : planes)
    {
        if      (SameElement(nrm, ax))   sigmaH=true;          // normal || principal -> sigma_h
        else if (Perpendicular(nrm, ax)) ++nSigmaV;            // normal _|_ principal -> sigma_v/d
    }
    bool hasS2n=false; for (const auto& s : improper) if (SameElement(s.axis,ax) && s.order==2*n) hasS2n=true;

    std::string N = std::to_string(n), sym; int h;
    if (nperp == n)                                            // D family
    {
        if      (sigmaH)        { sym="D"+N+"h"; h=4*n; }
        else if (nSigmaV==n)    { sym="D"+N+"d"; h=4*n; }
        else                    { sym="D"+N;     h=2*n; }
    }
    else                                                       // C family
    {
        if      (sigmaH)        { sym="C"+N+"h"; h=2*n; }
        else if (nSigmaV==n)    { sym="C"+N+"v"; h=2*n; }
        else if (hasS2n)        { sym="S"+std::to_string(2*n); h=2*n; }
        else                    { sym="C"+N;     h=n; }
    }
    pg.symbol=sym; pg.order=h;
    return pg;
}

} //namespace
