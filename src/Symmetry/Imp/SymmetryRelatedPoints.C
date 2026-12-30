// File: Symmetry/Imp/SymmetryRelatedPoints.C  The means over the points that a group takes into each other.
module qchem.Symmetry.StructureSymmetry;
import std.compat;
import qchem.Vector3D;

namespace qchem::Symmetry
{

// CHECKED ONCE HERE, so the loops below index without a test: in a group, one operation leads to each point, and the identity leaves the representative in place.  A set without that has
// orbits that are not the group's, and its means would be silently wrong (the O2 box of 2026-11-01, whose innermost points lie closer together than the tolerance).
SymmetryRelatedPoints::SymmetryRelatedPoints(Lattice_3D::Fold fold, const std::vector<SymOp>& ops, const std::vector<rmat3_t>& rotations, std::vector<char> fixedByAFlip)
    : itsFold(std::move(fold)), itsOpFromRepresentative(itsFold.owner.size()), itsFixedByAFlip(std::move(fixedByAFlip))
{
    for (size_t k=0; k<ops.size(); k++) itsOps.push_back({rotations[k], ops[k].sigma});
    itsFlipsSpin=std::ranges::any_of(itsOps, [](const Op& op) {return op.spin==SpinAction::Flip;});
    for (int r : itsFold.repRaw) itsRepresentatives.push_back(size_t(r));
    for (size_t s=0; s<NumSets(); s++)
    {
        for (auto [m, o] : itsFold.members[s])
        {
            if (o<0) throw std::logic_error("SymmetryRelatedPoints: no single operation takes point "+std::to_string(itsRepresentatives[s])+" to point "+std::to_string(m)
                                            +", which is related to it");
            itsOpFromRepresentative[size_t(m)]=size_t(o);
        }
        rmat3_t even(0,0,0, 0,0,0, 0,0,0), odd(0,0,0, 0,0,0, 0,0,0);
        for (int h : itsFold.stab[s])
        {
            const rmat3_t Wt=Transpose(itsOps[size_t(h)].W);
            even+=Wt;
            if (FlipsSpin()) odd+=(itsOps[size_t(h)].spin==SpinAction::Flip ? -1.0 : 1.0)*Wt;
        }
        const double inv=1.0/double(itsFold.stab[s].size());
        itsAboutEven.push_back(inv*even);
        if (FlipsSpin()) itsAboutOdd.push_back(inv*odd);
    }
}

void SymmetryRelatedPoints::RequirePerPoint(size_t n, const char* who) const
{
    if (n!=NumPoints()) throw std::invalid_argument(std::string("SymmetryRelatedPoints::")+who+": "+std::to_string(n)+" values for "+std::to_string(NumPoints())+" points");
}

void SymmetryRelatedPoints::Average(rvec_t& perPoint) const
{
    RequirePerPoint(perPoint.size(), "Average");
    Lattice_3D::SymmetrizeValues(itsFold, perPoint);
}

// A flip that leaves a point in place makes the magnetization zero there, which the sum over the set does not show: it holds one operation for each point.
void SymmetryRelatedPoints::AverageSpin(rvec_t& rho, rvec_t& m) const
{
    RequirePerPoint(rho.size(), "AverageSpin");
    RequirePerPoint(m  .size(), "AverageSpin");
    Lattice_3D::SymmetrizeValues(itsFold, rho);
    if (!FlipsSpin()) {Lattice_3D::SymmetrizeValues(itsFold, m); return;}
    for (size_t i=0; i<m.size(); i++) if (itsFixedByAFlip[i]) m[i]=0.0;
    std::vector<SpinAction> spin;
    for (const Op& op : itsOps) spin.push_back(op.spin);
    Lattice_3D::SymmetrizeValuesSigned(itsFold, spin, m);
}

// The mean at the representative is s = P (1/n) sum_m chi_m W_m^T g(m), with P the mean over the operations that leave it in place, and a point's is chi_m W_m s.
void SymmetryRelatedPoints::AverageVectors(rvec3vec_t& g, bool odd) const
{
    auto chi=[&](int o){return odd && itsOps[size_t(o)].spin==SpinAction::Flip ? -1.0 : 1.0;};
    const std::vector<rmat3_t>& P= odd ? itsAboutOdd : itsAboutEven;
    for (size_t r=0; r<NumSets(); r++)
    {
        rvec3_t s(0,0,0);
        for (auto [m, o] : itsFold.members[r]) s+=chi(o)*(Transpose(itsOps[size_t(o)].W)*g[size_t(m)]);
        s=(1.0/double(itsFold.members[r].size()))*(P[r]*s);
        for (auto [m, o] : itsFold.members[r]) g[size_t(m)]=chi(o)*(itsOps[size_t(o)].W*s);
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
    for (size_t s=0; s<NumSets(); s++) for (auto [m, o] : itsFold.members[s]) sum[s]+=perPoint[size_t(m)];
    return sum;
}

rvec_t SymmetryRelatedPoints::ToAllPoints(const rvec_t& perSet) const
{
    if (perSet.size()!=NumSets())
        throw std::invalid_argument("SymmetryRelatedPoints::ToAllPoints: "+std::to_string(perSet.size())+" values for "+std::to_string(NumSets())+" sets of related points");
    rvec_t all(NumPoints());
    for (size_t i=0; i<all.size(); i++) all[i]=perSet[size_t(itsFold.owner[i])];
    return all;
}

} // namespace
