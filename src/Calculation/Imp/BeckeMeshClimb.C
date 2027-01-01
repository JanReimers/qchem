// File: Calculation/Imp/BeckeMeshClimb.C  The Becke mesh's client of the climb engine (the interface says why).
module qchem.BeckeMeshClimb;
import std.compat;
import qchem.Mesh.Recipe;
import qchem.Reporting;
import qchem.Policy;   // policy QuadratureMeshSettledByBound

namespace qchem
{
using qcMesh::MeshParams;

const MeshParams& BeckeMeshClimb::Mesh(const ClimbPoint& p) const
{
    auto it=meshes.find(p);
    if (it==meshes.end()) throw std::logic_error("BeckeMeshClimb::Mesh: a point the climb never handed out");
    return it->second;
}

report::json BeckeMeshClimb::StepRecord(const ClimbStep& step, const MeshNamer& name) const
{
    report::json j{{"axis",step.axisName},{"delivered",step.delivered},{"tailEstimate",step.tailEstimate},{"mesh",name(Mesh(step.rung))},
                   {"reference",name(Mesh(step.reference))},{"over",step.over}};
    if (step.beyond)
    {
        j["beyond"]=name(Mesh(*step.beyond)); j["d1"]=step.delivered; j["d2"]=step.beyondDelivered; j["r"]=step.ratio; j["d2AtRoundoff"]=step.beyondAtRoundoff;
        for (const auto& f : step.further) j["further"].push_back({{"mesh",name(Mesh(f.rung))},{"delivered",f.delivered},{"atRoundoff",f.atRoundoff}});
    }
    if (step.carried) {j["carried"]=true; j["r"]=step.ratio; if (!step.beyond) j["below"]=step.below;}
    if (step.openAtEnd) {j["openAtEnd"]=true; j["measuredSum"]=step.measuredSum;}
    j["climb"]=ClimbStepRecord(step, [&](const ClimbPoint& p){return name(Mesh(p));});   // the one step schema (V-PILOT-CLIMB step 5)
    return j;
}

std::string BeckeMeshClimb::StepBracket(const ClimbStep& step, const MeshNamer& name) const
{
    std::ostringstream o;
    o<<std::scientific<<std::setprecision(3);
    if (step.carried)
    {
        o<<" [carried from the previous round's D: ";
        if (step.beyond)
        {
            o<<"d2 "<<step.beyondDelivered<<" against "<<name(Mesh(*step.beyond));
            for (const auto& f : step.further) o<<", further "<<f.delivered<<" against "<<name(Mesh(f.rung));
        }
        else o<<"the difference below "<<step.below;
        if (step.beyondAtRoundoff) o<<", at its roundoff: estimate d1 + d2]";
        else                       o<<", r = d2/d1 re-formed with this d1 "<<step.ratio<<"]";
    }
    else if (step.beyond)
    {
        o<<" [one rung past: d2 "<<step.beyondDelivered<<" against "<<name(Mesh(*step.beyond));
        if (step.beyondAtRoundoff) o<<", at its roundoff: no change seen, estimate d1 + d2";
        else                       o<<", r = d2/d1 "<<step.ratio;
        for (const auto& f : step.further) o<<"; r >= 1 under the target, so further: "<<f.delivered<<" against "<<name(Mesh(f.rung))<<(f.atRoundoff ? " (at its roundoff)" : "");
        o<<"]";
    }
    return o.str();
}

void BeckeMeshClimb::ReportSettledByBound(double target, const MeshNamer& name) const
{
    for (const ClimbStep& step : result.steps)   // the bound is the audit, its assumption named
        if (step.earlyBound>0.0 && !step.over)
            policy::Report("QuadratureMeshSettledByBound", "the "+step.axisName+" axis settles "+name(Mesh(step.rung))+" by the early bound",
                           policy::Verdict::Choose, std::format("assumed: later differences <= the largest measured one; bound {:.3e} (the measured sum + {} "
                           "rung(s) left x the largest measured difference) under {:.3e}, its share of the target {:.3e}, so no look-past reference is built (user ruling "
                           "2026-12-13)", step.earlyBound, step.rungsLeft, step.allowance, target), std::nullopt,
                           report::json{{"bound",step.earlyBound},{"rungsLeft",step.rungsLeft},{"target",target},{"mesh",name(Mesh(step.rung))}});
}

void BeckeMeshClimb::ReportErrorSum(double target, bool stated, const MeshNamer& name) const
{
    static constexpr std::array<const char*, 2> axes={"angular", "radial"};   // the client's axes, in its order
    for (const ClimbResult::SumOver& s : result.sumOver)
    {
        const double sum=ClimbErrorSum(s.estimates);
        const std::string mesh=name(Mesh(s.at)), axis=axes.at(s.axis);
        policy::Report("QuadratureMeshErrorSum", stated ? "the stated mesh "+mesh+" misses the target on the sum of its two errors"
                                                        : "the "+axis+" axis is raised from "+mesh,
                       stated ? policy::Verdict::Warn : policy::Verdict::Choose,
                       std::format("the angular error {:.3e} and the radial error {:.3e} each meet the target {:.3e}, their sum {:.3e} does not (the errors "
                                   "add; user ruling 2027-01-01){}", s.estimates.at(0), s.estimates.at(1), target, sum,
                                   stated ? std::string("; a stated mesh is never raised") : "; the "+axis+" error is the larger"), std::nullopt,
                       report::json{{"mesh",mesh},{"angular",s.estimates.at(0)},{"radial",s.estimates.at(1)},{"sum",sum},{"target",target},{"axis",axis},{"raised",!stated}});
    }
}

std::string BeckeMeshClimb::ShareText(const ClimbStep& step, double target) const
{
    if (step.allowance==target) return {};
    return std::format(" (judged on {:.3e}, what the other axis's {:.3e} leaves of it)", step.allowance, step.spent);
}

std::string BeckeMeshClimb::SettledText(double target) const
{
    if (!result.errorSum) return "both axes meet the target";
    return std::format("both axes together meet the target: their errors add to {:.3e}, target {:.3e}", *result.errorSum, target);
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
                              int round, ClimbRules::EarlyBound early, ClimbRules::Judge judge)
{
    BeckeMeshClimb out;
    if (before) out.meshes=before->meshes;   // the carried steps' points keep naming their meshes
    BeckeMeshClient client(cal, distance, ruleOn, affordable, out.meshes);
    const ClimbPoint p0=client.Register(start, true);
    out.result=Climb(client, p0, ClimbRules{.target=target, .judge=judge, .maxRaises=maxRaises, .round=round, .earlyBound=early},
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
