// File: Calculation/Imp/BeckeMeshClimb.C  The Becke mesh's client of the climb engine (the interface says why).
module qchem.BeckeMeshClimb;
import std.compat;
import qchem.Mesh.Recipe;

namespace qchem
{
using qcMesh::MeshParams;

const MeshParams& BeckeMeshClimb::Mesh(const ClimbPoint& p) const
{
    auto it=meshes.find(p);
    if (it==meshes.end()) throw std::logic_error("BeckeMeshClimb::Mesh: a point the climb never handed out");
    return it->second;
}

namespace
{
double AngularCode(const MeshParams& m) {return m.angularDegree*16.0+double(int(m.angular));}

//! The Becke ladder as a ClimbClient: angular (ChainLookPast) and radial (SingleDifference) axes; a point names its mesh by value.
class BeckeMeshClient : public ClimbClient
{
public:
    BeckeMeshClient(const qcMesh::BeckeLadderCalibration& cal, const BeckeMeshDistance& distance, const BeckeAngularRuleQuery& ruleOn,
                    const BeckeRungAffordable& affordable, std::map<ClimbPoint, MeshParams>& meshes)
        : itsCal(cal), itsDistance(distance), itsRuleOn(ruleOn), itsAffordable(affordable), itsMeshes(meshes) {}

    //! \brief The point naming \a m, registered.  A point is a RUNG (the two axes), as ClimbBeckeLadder's SameRung compared them: a mesh
    //! the ladder hands out keeps the first registration at its rung; the climb's \a start overwrites (it is the mesh this round runs on).
    ClimbPoint Register(const MeshParams& m, bool start=false)
    {
        const ClimbPoint p{AngularCode(m), double(m.nRadial)};
        if (start) itsMeshes.insert_or_assign(p, m); else itsMeshes.emplace(p, m);
        return p;
    }
    const MeshParams& Mesh(const ClimbPoint& p) const {return itsMeshes.at(p);}
    //! The builder's account of a degree, asked once.
    const std::optional<qcMesh::AngularRuleMissing>& Missing(int degree)
    {
        if (auto it=itsMissing.find(degree); it!=itsMissing.end()) return it->second;
        std::optional<qcMesh::AngularRuleMissing> m;
        if (itsRuleOn) if (auto r=itsRuleOn(degree); !r) m=r.Error();
        return itsMissing.emplace(degree, std::move(m)).first->second;
    }

    const std::vector<ClimbAxis>& Axes() const override {return itsAxes;}
    Outcome<ClimbPoint, ClimbRungMissing> Above(const ClimbPoint& at, size_t axis) override
    {
        using O=Outcome<ClimbPoint, ClimbRungMissing>;
        const std::optional<MeshParams> up = axis==0 ? qcMesh::BeckeAngularRungAbove(Mesh(at), itsCal) : qcMesh::BeckeRadialRungAbove(Mesh(at));
        if (!up) return O::Fail({});
        const ClimbPoint p=Register(*up);
        if (axis==0)
            if (const auto& m=Missing(up->angularDegree))
                return O::Fail({false, "degree "+std::to_string(m->degree)+" has no invariant rule on site "+std::to_string(m->site), p});
        if (const auto& why=Unaffordable(p))
            return O::Fail({false, "its reference does not fit: "+*why, p});
        return O::Ok(p);
    }
    //! The pilot's affordability answer for a rung's reference, asked once per rung.
    const std::optional<std::string>& Unaffordable(const ClimbPoint& p)
    {
        if (auto it=itsUnaffordable.find(p); it!=itsUnaffordable.end()) return it->second;
        std::optional<std::string> why;
        if (itsAffordable) why=itsAffordable(Mesh(p));
        return itsUnaffordable.emplace(p, std::move(why)).first->second;
    }
    //! A rung's identity is the mesh it names (a site-adapted substitution that maps two degrees to one rule is a follow-up: the builder
    //! would have to say which rule each degree builds).
    std::string Identity(const ClimbPoint& p) const override {return Name(p);}
    std::string Name(const ClimbPoint& p) const override
    {
        const MeshParams& m=Mesh(p);
        return std::to_string(m.nRadial)+"/"+std::to_string(m.angularDegree);
    }
    Outcome<ClimbDifference, ClimbRefusal> Distance(const ClimbPoint& a, const ClimbPoint& b) override {return itsDistance(Mesh(a), Mesh(b));}
    //! The rungs of the plain ladder above \a at (no rule query, no resource query: nothing is built or reported).
    std::optional<int> RungsAbove(const ClimbPoint& at, size_t axis) const override
    {
        int n=0;
        std::optional<MeshParams> m=Mesh(at);
        while ((m = axis==0 ? qcMesh::BeckeAngularRungAbove(*m, itsCal) : qcMesh::BeckeRadialRungAbove(*m))) ++n;
        return n;
    }

private:
    const qcMesh::BeckeLadderCalibration& itsCal;
    const BeckeMeshDistance&              itsDistance;
    const BeckeAngularRuleQuery&          itsRuleOn;
    const BeckeRungAffordable&            itsAffordable;
    std::map<ClimbPoint, std::optional<std::string>> itsUnaffordable;
    std::map<ClimbPoint, MeshParams>&     itsMeshes;
    std::map<int, std::optional<qcMesh::AngularRuleMissing>> itsMissing;
    std::vector<ClimbAxis> itsAxes{{"angular", ClimbTailModel::ChainLookPast, false}, {"radial", ClimbTailModel::SingleDifference, false}};
};
} // namespace

BeckeMeshClimb ClimbBeckeMesh(const MeshParams& start, double target, const qcMesh::BeckeLadderCalibration& cal, const BeckeMeshDistance& distance,
                              int maxRaises, const BeckeAngularRuleQuery& ruleOn, const BeckeMeshClimb* before, const BeckeRungAffordable& affordable,
                              int round, ClimbRules::EarlyBound early)
{
    BeckeMeshClimb out;
    if (before) out.meshes=before->meshes;   // the carried steps' points keep naming their meshes
    BeckeMeshClient client(cal, distance, ruleOn, affordable, out.meshes);
    const ClimbPoint p0=client.Register(start, true);
    out.result=Climb(client, p0, ClimbRules{.target=target, .maxRaises=maxRaises, .round=round, .earlyBound=early},
                     before ? before->result.steps : std::vector<ClimbStep>{});
    if (out.result.missingAt)
    {
        const ClimbPoint& at=out.result.missingAt->second;
        if (out.result.missingAt->first==0) out.missingRule=client.Missing(out.Mesh(at).angularDegree);
        out.unaffordable=client.Unaffordable(at);
    }
    return out;
}

} // namespace qchem
