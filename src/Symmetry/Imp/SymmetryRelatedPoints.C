// File: Symmetry/Imp/SymmetryRelatedPoints.C  The means over the points that a group takes into each other.
module qchem.Symmetry.SymmetryRelatedPoints;
import std.compat;
import qchem.Vector3D;

namespace qchem::Symmetry
{

// CHECKED ONCE HERE, so the loops below index without a test: in a group, the points of a set times the operations that leave one of them in place number the whole group.  Sets
// without that are not the group's, and their means would be silently wrong (the O2 box of 2026-11-01, whose innermost points lie closer together than the tolerance).
SymmetryRelatedPoints::SymmetryRelatedPoints(const std::vector<Set>& sets, std::vector<Op> ops, std::vector<char> fixedByAFlip)
    : itsOps(std::move(ops)), itsFixedByAFlip(std::move(fixedByAFlip))
{
    itsFlipsSpin=std::ranges::any_of(itsOps, [](const Op& op) {return op.spin==SpinAction::Flip;});
    size_t n=0;
    for (const Set& s : sets) n+=s.points.size();
    itsPoints.reserve(n); itsFirst.reserve(sets.size()+1); itsRepresentatives.reserve(sets.size()); itsAboutEven.reserve(sets.size());
    itsOpFromRepresentative.resize(n);
    const size_t none=sets.size();
    itsSetOf.assign(n, none);
    auto refuse=[](const std::string& why) {throw std::logic_error("SymmetryRelatedPoints: "+why);};
    if (itsFixedByAFlip.size()!=(itsFlipsSpin ? n : 0)) refuse(std::to_string(itsFixedByAFlip.size())+" marks of a flip for "+std::to_string(n)+" points");

    for (const auto& [k, s] : std::views::enumerate(sets))
    {
        const std::string which="set "+std::to_string(k);
        if (s.points.empty() || s.points.size()*s.inPlace.size()!=NumOps())
            refuse(which+" has "+std::to_string(s.points.size())+" points and "+std::to_string(s.inPlace.size())+" operations that leave the first in place: their product is not the "
                   +std::to_string(NumOps())+" of the group");
        itsFirst.push_back(itsPoints.size());
        itsRepresentatives.push_back(size_t(s.points.front().first));
        for (const auto& [point, op] : s.points)
        {
            if (point<0 || size_t(point)>=n || itsSetOf[size_t(point)]!=none) refuse(which+" names point "+std::to_string(point)+", which is not there or is in a set already");
            if (op<0 || size_t(op)>=NumOps()) refuse("no single operation takes point "+std::to_string(itsRepresentatives.back())+" to point "+std::to_string(point)+", which is related to it");
            itsPoints.push_back(size_t(point));
            itsSetOf               [size_t(point)]=size_t(k);
            itsOpFromRepresentative[size_t(point)]=size_t(op);
        }
        rmat3_t even(0,0,0, 0,0,0, 0,0,0), odd(0,0,0, 0,0,0, 0,0,0);
        for (int h : s.inPlace)
        {
            const Op& op=itsOps.at(size_t(h));
            const rmat3_t Wt=Transpose(op.rotation);
            even+=Wt;
            if (FlipsSpin()) odd+=(op.spin==SpinAction::Flip ? -1.0 : 1.0)*Wt;
        }
        const double inv=1.0/double(s.inPlace.size());
        itsAboutEven.push_back(inv*even);
        if (FlipsSpin()) itsAboutOdd.push_back(inv*odd);
    }
    itsFirst.push_back(itsPoints.size());
}

void SymmetryRelatedPoints::RequirePerPoint(size_t n, const char* who) const
{
    if (n!=NumPoints()) throw std::invalid_argument(std::string("SymmetryRelatedPoints::")+who+": "+std::to_string(n)+" values for "+std::to_string(NumPoints())+" points");
}

void SymmetryRelatedPoints::AverageScalars(rvec_t& f, bool odd) const
{
    for (size_t s=0; s<NumSets(); s++)
    {
        double sum=0.0;
        for (size_t p : PointsOf(s)) sum+= odd ? Sign(p)*f[p] : f[p];
        sum/=double(SizeOfSet(s));
        for (size_t p : PointsOf(s)) f[p]= odd ? Sign(p)*sum : sum;
    }
}

void SymmetryRelatedPoints::Average(rvec_t& perPoint) const
{
    RequirePerPoint(perPoint.size(), "Average");
    AverageScalars(perPoint, false);
}

// A flip that leaves a point in place makes the magnetization zero there, which the sum over the set does not show: it holds one operation for each point.
void SymmetryRelatedPoints::AverageSpin(rvec_t& rho, rvec_t& m) const
{
    RequirePerPoint(rho.size(), "AverageSpin");
    RequirePerPoint(m  .size(), "AverageSpin");
    AverageScalars(rho, false);
    if (FlipsSpin()) for (size_t i=0; i<m.size(); i++) if (itsFixedByAFlip[i]) m[i]=0.0;
    AverageScalars(m, FlipsSpin());
}

// The mean at the representative is s = P (1/n) sum_m chi_m W_m^T g(m), with P the mean over the operations that leave it in place, and a point's is chi_m W_m s.
void SymmetryRelatedPoints::AverageVectors(rvec3vec_t& g, bool odd) const
{
    const std::vector<rmat3_t>& P= odd ? itsAboutOdd : itsAboutEven;
    auto chi     =[&](size_t p) {return odd ? Sign(p) : 1.0;};
    auto rotation=[&](size_t p) -> const rmat3_t& {return itsOps[itsOpFromRepresentative[p]].rotation;};
    for (size_t k=0; k<NumSets(); k++)
    {
        rvec3_t s(0,0,0);
        for (size_t p : PointsOf(k)) s+=chi(p)*(Transpose(rotation(p))*g[p]);
        s=(1.0/double(SizeOfSet(k)))*(P[k]*s);
        for (size_t p : PointsOf(k)) g[p]=chi(p)*(rotation(p)*s);
    }
}

// The gradient of m is NOT set to zero where a flip leaves the point in place: m is zero there, but its slope need not be (the oxygen of antiferromagnetic MnO).
void SymmetryRelatedPoints::AverageGradients(rvec3vec_t& up, rvec3vec_t& down) const
{
    RequirePerPoint(up  .size(), "AverageGradients");
    RequirePerPoint(down.size(), "AverageGradients");
    if (!FlipsSpin()) {AverageVectors(up, false); AverageVectors(down, false); return;}
    const size_t n=up.size();
    rvec3vec_t t(n), m(n);
    for (size_t i=0; i<n; i++) {t[i]=up[i]+down[i]; m[i]=up[i]-down[i];}
    AverageVectors(t, false);
    AverageVectors(m, true);
    for (size_t i=0; i<n; i++) {up[i]=0.5*(t[i]+m[i]); down[i]=0.5*(t[i]-m[i]);}
}

rvec_t SymmetryRelatedPoints::SumOverSets(const rvec_t& perPoint) const
{
    RequirePerPoint(perPoint.size(), "SumOverSets");
    rvec_t sum(NumSets(), 0.0);
    for (size_t s=0; s<NumSets(); s++) for (size_t p : PointsOf(s)) sum[s]+=perPoint[p];
    return sum;
}

rvec_t SymmetryRelatedPoints::ToAllPoints(const rvec_t& perSet) const
{
    if (perSet.size()!=NumSets())
        throw std::invalid_argument("SymmetryRelatedPoints::ToAllPoints: "+std::to_string(perSet.size())+" values for "+std::to_string(NumSets())+" sets of related points");
    rvec_t all(NumPoints());
    for (size_t i=0; i<all.size(); i++) all[i]=perSet[itsSetOf[i]];
    return all;
}

} // namespace
