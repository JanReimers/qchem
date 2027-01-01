// File: Symmetry/Molecule/Internal/Imp/PointGroup.C  A molecule's axes and mirror planes, and the group they generate.
module qchem.Symmetry.Molecule.Internal.PointGroup;
import std.compat;
import qchem.Constants;   // π, Square
import qchem.Matrix3D;      // Matrix3D, Eigen3 + SymEigen3 (real symmetric 3x3 eigensolve)

namespace qchem::Symmetry::Molecule
{

rvec3_t Centroid(const std::vector<SymPoint>& pts)
{
    rvec3_t c(0,0,0);
    if (pts.empty()) return c;
    for (const auto& p : pts) c += p.r;
    return c/double(pts.size());
}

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
//! The inertia tensor about \a origin, each point weighted by its species number.
static Matrix3D<double> InertiaTensor(const std::vector<SymPoint>& pts, const rvec3_t& origin)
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

//! The principal axes of inertia, unit vectors, by ascending moment (equal ones in a fixed order).
static std::array<rvec3_t,3> PrincipalAxes(const std::vector<SymPoint>& pts, const rvec3_t& origin)
{
    const Eigen3 e=SymEigen3(InertiaTensor(pts,origin));
    return {Normalize(e.evec[0]), Normalize(e.evec[1]), Normalize(e.evec[2])};
}

// Atom by atom: a small moment does not say that they are on one line (a long rod with a methyl group at its end has one, and a C3 axis only).
std::optional<rvec3_t> DetectLine(const std::vector<SymPoint>& pts, const rvec3_t& origin, double tol)
{
    const rvec3_t line=PrincipalAxes(pts, origin)[0];
    const bool onIt=std::ranges::all_of(pts, [&](const SymPoint& p) {const rvec3_t off=Cross(p.r-origin, line); return off*off <= tol*tol;});
    return onIt ? std::optional(line) : std::nullopt;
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
bool Perpendicular(const rvec3_t& a, const rvec3_t& b) {return fabs(a*b) < kSameElement;}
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
    for (const rvec3_t& a : PrincipalAxes(pts, origin)) AddAxis(cand, a);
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
std::vector<RotationAxis> DetectRotationAxes(const std::vector<SymPoint>& pts,
                                           const rvec3_t& origin, double tol)
{
    int Nmax = MaxOrbit(pts);
    std::vector<Found> axes;
    for (const auto& d : CandidateAxes(pts,origin,tol))           // highest C_n per candidate line
        for (int n=Nmax; n>=2; --n)
            if (const auto miss=Miss(Op::Cn(d,n), pts, origin, tol)) { AddFound(axes, {d,n,*miss}, tol); break; }
    return ByOrder(std::move(axes));
}

std::vector<rvec3_t> DetectMirrorPlanes(const std::vector<SymPoint>& pts,
                                      const rvec3_t& origin, double tol)
{
    // Candidate plane normals: principal axes (for sigma_h) and same-species pair differences
    // (perpendicular-bisector planes that swap the pair, for sigma_v / sigma_d).
    std::vector<rvec3_t> cand;
    for (const rvec3_t& a : PrincipalAxes(pts, origin)) AddAxis(cand, a);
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

std::vector<RotationAxis> DetectImproperAxes(const std::vector<SymPoint>& pts,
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
//  The group.
//
namespace
{
//! The largest group looked for: that of a ring of 120 equal atoms.
constexpr size_t kMaxPointGroupOrder=480;

double MaxDifference(const rmat3_t& a, const rmat3_t& b)
{
    double d=0.0;
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) d=std::max(d, std::fabs(a(i,j)-b(i,j)));
    return d;
}
//! Two matrices closer than this in every element are one operation found twice; those of one group of the largest order differ by 0.05 or more.
constexpr double kSameOperation=0.02;

//! What \a generators and the identity generate; empty when it grows too large, as it does when they are no operations of one group.
std::vector<rmat3_t> Generated(const std::vector<rmat3_t>& generators)
{
    std::vector<rmat3_t> G{rmat3_t()};
    for (size_t g=0; g<G.size(); g++)   // G grows
        for (const rmat3_t& h : generators)
        {
            const rmat3_t product=G[g]*h;
            if (std::ranges::any_of(G, [&](const rmat3_t& x) {return MaxDifference(x, product)<kSameOperation;})) continue;
            if (G.size()==kMaxPointGroupOrder) return {};
            G.push_back(product);
        }
    return G;
}

//! \brief The exact group nearest to \a G, whose members are each a little off, so that a product of two is a member only nearly.  Empty when \a G is not nearly a group.
//!
//! In a group \f$g=(gh)h^{-1}\f$ for every \a h.  The mean of the right-hand side over \a h, with the nearest member for \f$gh\f$, squares the error each time.
std::vector<rmat3_t> NearestGroup(std::vector<rmat3_t> G)
{
    const size_t n=G.size();
    std::vector<size_t> product(n*n);
    for (size_t g=0;g<n;g++)
    {
        std::vector<char> reached(n, false);
        for (size_t h=0;h<n;h++)
        {
            const rmat3_t gh=G[g]*G[h];
            const size_t at=size_t(std::ranges::min_element(G, {}, [&](const rmat3_t& x) {return MaxDifference(x, gh);})-G.begin());
            if (reached[at]) return {};   // in a group g h differs for every h
            reached[at]=true;
            product[g*n+h]=at;
        }
    }
    auto error=[&]
    {
        double worst=0.0;
        for (size_t g=0;g<n;g++) for (size_t h=0;h<n;h++) worst=std::max(worst, MaxDifference(G[g]*G[h], G[product[g*n+h]]));
        return worst;
    };
    constexpr double kExact=1e-14;
    double before=std::numeric_limits<double>::infinity();
    for (double now=error(); now>kExact; now=error())
    {
        if (!(now<0.5*before)) break;     // rounding is all that is left, or it does not converge
        before=now;
        std::vector<rmat3_t> better;
        for (size_t g=0;g<n;g++)
        {
            rmat3_t mean(0,0,0, 0,0,0, 0,0,0);
            for (size_t h=0;h<n;h++) mean+=(1.0/double(n))*(G[product[g*n+h]]*Transpose(G[h]));
            for (int i=0;i<6;i++) mean=0.5*(mean+Transpose(Invert(mean)));   // the nearest rotation: Newton's iteration for the orthogonal polar factor
            better.push_back(mean);
        }
        G=std::move(better);
    }
    return error()<1e-12 ? G : std::vector<rmat3_t>{};
}

std::vector<SymOp> AsOperations(const std::vector<rmat3_t>& G)
{
    std::vector<SymOp> ops;
    for (const rmat3_t& W : G) ops.push_back({W, rvec3_t(0,0,0)});
    return ops;
}
} //anon

std::vector<SymOp> DetectPointGroup(const std::vector<SymPoint>& pts, const rvec3_t& origin, double tol)
{
    std::vector<rmat3_t> found;
    for (const RotationAxis& a : DetectRotationAxes(pts, origin, tol)) found.push_back(Op::Cn(a.axis, a.order).W);
    for (const rvec3_t&      n : DetectMirrorPlanes(pts, origin, tol)) found.push_back(Op::Sigma(n).W);
    if (IsSymmetryOf(Op::Inversion(), pts, origin, tol))               found.push_back(Op::Inversion().W);
    for (const RotationAxis& a : DetectImproperAxes(pts, origin, tol)) found.push_back(Op::Sn(a.axis, a.order).W);
    return AsOperations(NearestGroup(Generated(found)));
}

std::vector<SymOp> LinearPointGroup(const rvec3_t& axis, int n, bool twoEqualEnds)
{
    if (n<1) throw std::invalid_argument("LinearPointGroup: "+std::to_string(n)+" turns about the axis");
    const rvec3_t e=Normalize(Cross(axis, std::fabs(Normalize(axis).x)<0.9 ? rvec3_t(1,0,0) : rvec3_t(0,1,0)));
    std::vector<rmat3_t> G;
    for (int k=0;k<n;k++) G.push_back(k==0 ? rmat3_t() : Op::Cn(axis, n, k).W);
    for (int k=0;k<n;k++) G.push_back(Op::Sigma(Op::Cn(axis, 2*n, k).W*e).W);
    if (twoEqualEnds)
    {
        const rmat3_t across=Op::Sigma(axis).W;
        for (int k=0;k<2*n;k++) G.push_back(across*G[k]);
    }
    return AsOperations(G);
}

// Read off the matrices.  A rotation by an angle a has the trace 1 + 2 cos a.  R + R^T - (tr R - 1) 1 is a multiple of the projector on its axis.
std::string SchoenfliesSymbol(const std::vector<rmat3_t>& group)
{
    auto trace=[](const rmat3_t& R) {return R(0,0)+R(1,1)+R(2,2);};
    auto axisOf=[&](const rmat3_t& R)   // of a rotation other than the identity
    {
        const rmat3_t P=R+Transpose(R)-(trace(R)-1.0)*rmat3_t();
        rvec3_t best(0,0,0);
        for (int j=0;j<3;j++) if (const rvec3_t c(P(0,j), P(1,j), P(2,j)); c*c>best*best) best=c;
        return Normalize(best);
    };
    struct Element {rvec3_t axis; int order;};
    std::vector<Element> rotations;       // those other than the identity
    std::vector<rvec3_t> mirrorNormals;
    bool   inversion=false;
    size_t improper=0;
    for (const rmat3_t& R : group)
    {
        const bool    proper=Determinant(R)>0.0;
        const rmat3_t P= proper ? R : -1.0*R;                             // a mirror is the inversion times the half turn about its normal
        const bool    noTurn=MaxDifference(P, rmat3_t())<0.5*kSameOperation;
        if (!proper) improper++;
        if (noTurn) {inversion = inversion || !proper; continue;}
        const double angle=std::acos(std::clamp(0.5*(trace(P)-1.0), -1.0, 1.0));
        if (proper) rotations.push_back({axisOf(P), int(std::ceil(2.0*π/angle-1e-3))});   // the turn by 2 pi/n itself is in the group, so the largest is the axis's order
        else if (trace(P)< -1.0+1e-3) mirrorNormals.push_back(axisOf(P));
    }
    const size_t proper=group.size()-improper;
    if (improper!=0 && improper!=proper) throw std::invalid_argument("SchoenfliesSymbol: the operations are not a group");
    if (rotations.empty()) return improper==0 ? "C1" : inversion ? "Ci" : "Cs";
    const Element principal=*std::ranges::max_element(rotations, {}, &Element::order);
    const bool cubic=principal.order>=3 && std::ranges::any_of(rotations, [&](const Element& r) {return r.order>=3 && !SameElement(r.axis, principal.axis);});
    if (cubic)
    {
        const std::string name= proper==12 ? "T" : proper==24 ? "O" : proper==60 ? "I" : throw std::invalid_argument("SchoenfliesSymbol: the operations are not a group");
        return improper==0 ? name : inversion ? name+"h" : name+"d";
    }
    const int         n=principal.order;
    const std::string N=std::to_string(n);
    auto isMirror=[&](const rvec3_t& normal) {return std::ranges::any_of(mirrorNormals, [&](const rvec3_t& m) {return SameElement(m, normal);});};
    if (proper==size_t(n))
        return improper==0 ? "C"+N : isMirror(principal.axis) ? "C"+N+"h" : !mirrorNormals.empty() ? "C"+N+"v" : "S"+std::to_string(2*n);
    if (proper!=size_t(2*n)) throw std::invalid_argument("SchoenfliesSymbol: the operations are not a group");
    // With three two-fold axes any of them may have come out as the principal one.
    const bool across= n==2 ? std::ranges::any_of(rotations, [&](const Element& r) {return isMirror(r.axis);}) : isMirror(principal.axis);
    return improper==0 ? "D"+N : across ? "D"+N+"h" : "D"+N+"d";
}

} //namespace
