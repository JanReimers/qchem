// File: src/Mesh/Imp/BeckeClimb.C  The bodies of qchem.Mesh.BeckeClimb (CleanCode D-BODIES-TU-LOCAL: the interface holds declarations only, its static SameRung helper stays TU-local here).
module qchem.Mesh.BeckeClimb;
import std.compat;
import qchem.Mesh.XCPolicy;   // MeshParams, BeckeLadderCalibration, BeckeAngularRungAbove / BeckeRadialRungAbove
import qchem.Mesh.Recipe;   // MeshParams and the mesh kinds (V-MESH-FACTORY step 5: qchem.Mesh no longer re-exports it)

namespace qchem::qcMesh
{

static bool SameRung(const MeshParams& a, const MeshParams& b)
{
    return a.nRadial==b.nRadial && a.angularDegree==b.angularDegree && a.angular==b.angular;
}

//! The angular differences a step measured, in order: d1 (\a d, this round's), d2 (its look past), then each further look.
static std::vector<double> Chain(double d, const BeckeClimbStep& s)
{
    std::vector<double> c={d, s.beyondDelivered};
    for (const auto& f : s.further) c.push_back(f.delivered);
    return c;
}
//! The chain's last look past is at its roundoff: it saw no change, so the estimate is the chain's sum (no ratio formed).
static bool LastAtRoundoff(const BeckeClimbStep& s) {return s.further.empty() ? s.beyondAtRoundoff : s.further.back().atRoundoff;}
static double Sum(const std::vector<double>& c) {double t=0.0; for (double x : c) t+=x; return t;}

BeckeClimbResult ClimbBeckeLadder(const MeshParams& start, double target, const BeckeLadderCalibration& cal,
                                  const BeckeRungDistance& distance, int maxRaises, const BeckeAngularRuleQuery& ruleOn,
                                  const std::vector<BeckeClimbStep>& carried)
{
    if (maxRaises<0) throw std::invalid_argument("ClimbBeckeLadder: maxRaises must be >= 0 (0 = no cap)");
    if (!(target>0.0)) throw std::invalid_argument("ClimbBeckeLadder: the target must be > 0");
    BeckeClimbResult out;
    MeshParams cur=start;
    struct Last {MeshParams rung; double d;};
    std::optional<Last> before[2];   // per axis: (rung, difference) at its last measurement
    static const char* const name[2]={"angular", "radial"};
    // Each pair once: a look-ahead's pair (above, past) is the audit the next raise would ask for.
    struct Measured {MeshParams a, b; BeckeRungDifference d;};
    std::vector<Measured> measured;
    auto dist=[&](const MeshParams& a, const MeshParams& b) -> BeckeRungDifference
    {
        for (const auto& m : measured) if (SameRung(m.a, a) && SameRung(m.b, b)) return m.d;
        const BeckeRungDifference d=distance(a, b);
        measured.push_back({a, b, d});
        return d;
    };
    // The builder's answer per degree, asked once: can the mesh be built there (a site-adapted mesh needs every site's rule)?
    std::map<int, std::optional<AngularRuleMissing>> missingAt;
    auto missing=[&](int degree) -> const std::optional<AngularRuleMissing>&
    {
        if (auto it=missingAt.find(degree); it!=missingAt.end()) return it->second;
        std::optional<AngularRuleMissing> m;
        if (ruleOn) if (auto r=ruleOn(degree); !r) m=r.Error();
        return missingAt.emplace(degree, std::move(m)).first->second;
    };
    // The previous round's audit of this rung pair on the angular axis, if it formed a ratio (its own, or one it carried in turn).
    auto carriedFor=[&](const MeshParams& rung, const MeshParams& ref) -> const BeckeClimbStep*
    {
        for (const auto& p : carried)
            if (p.axis==name[0] && SameRung(p.rung, rung) && SameRung(p.reference, ref) && (p.beyond || p.below>0.0)) return &p;
        return nullptr;
    };
    auto rungName=[](const MeshParams& m){return std::to_string(m.nRadial)+"/"+std::to_string(m.angularDegree);};
    auto noRule=[&](const AngularRuleMissing& m, const std::string& what)
    {
        out.missingRule=m;
        return "the angular axis "+what+": degree "+std::to_string(m.degree)+" has no invariant rule on site "+std::to_string(m.site)
               +", so that axis is unaudited";
    };
    for (;;)
    {
        out.missingRule.reset();   // this rung's account only
        const std::optional<MeshParams> up[2]={BeckeAngularRungAbove(cur, cal), BeckeRadialRungAbove(cur)};
        int worstAxis=-1; double worst=0.0;
        std::string ended;   // an axis with no rung above: unaudited, so it blocks Settled -- but the OTHER axis still climbs (as the pilot did)
        for (int a=0;a<2;++a)
        {
            if (!up[a]) { ended=std::string("the ladder's ")+name[a]+" axis has no rung above "+rungName(cur)+", so that axis is unaudited"; continue; }
            if (a==0) if (const auto& m=missing(up[a]->angularDegree)) { ended=noRule(*m, "has no buildable rung above "+rungName(cur)); continue; }
            const double d=dist(cur, *up[a]).delivered;
            std::optional<double> dBelow;
            if (before[a] && !SameRung(before[a]->rung, cur)) dBelow=before[a]->d;
            double est=BeckeTailEstimate(d, dBelow);
            before[a]=Last{cur, d};
            BeckeClimbStep step{cur, name[a], *up[a], d, est, false};
            if (dBelow) step.below=*dBelow;
            const bool angularWithoutAConvergingRatio = a==0 && (!dBelow || d>=*dBelow);
            if (angularWithoutAConvergingRatio && est<=target)
                if (const BeckeClimbStep* p=carriedFor(cur, *up[a]))
                {   // the previous round's other difference on this pair, re-formed with this round's d1
                    if (p->beyond)
                    {   // its chain of looks past, re-formed with this round's d1
                        const std::vector<double> chain=Chain(d, *p);
                        const double e = LastAtRoundoff(*p) ? Sum(chain) : BeckeChainEstimate(chain);
                        if (std::isfinite(e)) { step.carried=true; step.ratio=BeckeRatio(p->beyondDelivered, d); est=e; }
                    }
                    else if (d<p->below)
                    {
                        step.carried=true;
                        step.ratio=BeckeRatio(d, p->below);
                        est=BeckeTailEstimate(d, p->below);
                    }
                    if (step.carried)
                    {
                        if (p->beyond) {step.beyond=p->beyond; step.beyondDelivered=p->beyondDelivered; step.beyondAtRoundoff=p->beyondAtRoundoff; step.further=p->further;}
                        else            step.below=p->below;
                        step.tailEstimate=est;
                    }
                }
            if (angularWithoutAConvergingRatio && !step.carried && est<=target)
            {   // the axis would settle on a lower bound: measure one rung past
                const std::optional<MeshParams> past=BeckeAngularRungAbove(*up[a], cal);
                if (!past) { ended="the angular axis cannot look past "+rungName(*up[a])+" (the ladder's end) to confirm "+rungName(cur)+", so it is unaudited"; out.steps.push_back(step); continue; }
                if (const auto& m=missing(past->angularDegree)) { ended=noRule(*m, "cannot look past "+rungName(*up[a])+" to confirm "+rungName(cur)); out.steps.push_back(step); continue; }
                const BeckeRungDifference d2=dist(*up[a], *past);
                step.beyond=*past;
                step.beyondDelivered=d2.delivered;
                step.ratio=BeckeRatio(d2.delivered, d);
                step.beyondAtRoundoff=d2.AtRoundoff();
                est = step.beyondAtRoundoff ? d+d2.delivered : BeckeLookAheadEstimate(d, d2.delivered);
                // No converging ratio yet, but the measured part meets the target: across a rule-family switch r >= 1 is not a divergent
                // tail, so look one more rung past (BeckeChainEstimate).
                MeshParams last=*past;
                std::optional<AngularRuleMissing> stoppedBy;   // the chain ran out at a site without the rule (else: the ladder's end)
                while (!std::isfinite(est) && Sum(Chain(d, step))<=target)
                {
                    const std::optional<MeshParams> next=BeckeAngularRungAbove(last, cal);
                    if (!next) break;
                    if (const auto& m=missing(next->angularDegree)) { stoppedBy=m; break; }
                    const BeckeRungDifference dk=dist(last, *next);
                    step.further.push_back({*next, dk.delivered, dk.AtRoundoff()});
                    est = dk.AtRoundoff() ? Sum(Chain(d, step)) : BeckeChainEstimate(Chain(d, step));
                    last=*next;
                }
                step.tailEstimate=est;
                // THE CHAIN OPEN WHERE NO RUNG FURTHER EXISTS (lane S 2026-12-11, controller ruling (A)): no ratio converged, yet every measured
                // difference sums under the target, and there is no rung past the last look.  A raise could not certify either -- each rung
                // above reads the same open chain to the same end -- so the axis ENDS here, unaudited (AxisEnd), and says its measured sum.
                // LiCoO2 PBE k222 (target 4e-5): 1.84e-7 / 1.85e-7 / 2.28e-7 to L89, sum 6.0e-7; the old raise went L53 -> L77, ended
                // unaudited there too, and the L77 run's GGA tables needed 9.8 GB.  A sum OVER the target still raises (NaF PBE).  Lane A's
                // review (2026-12-12): the raised rung's chain is a SUFFIX of this one, so no ratio in it can converge either.  The step is
                // pushed with over = false (as the first look-past end above), and out.missingRule has one writer per rung (it is reset at
                // the rung's top, and only the angular axis sets it), so the climb's end reports the rung it stopped at.
                if (!std::isfinite(est))
                {
                    const double sum=Sum(Chain(d, step));
                    if (sum<=target)
                    {
                        step.openAtEnd=true;
                        step.measuredSum=sum;
                        std::ostringstream os;
                        os<<std::scientific<<std::setprecision(2)<<"the angular axis's chain of looks past "<<rungName(cur)<<" is open at "
                          <<rungName(last)<<(stoppedBy ? " (the next degree has no invariant rule on site "+std::to_string(stoppedBy->site)+")" : " (the ladder's end)")
                          <<": no ratio converged (the tail is OPEN), so "<<rungName(cur)<<" is UNAUDITED -- its error is at least the measured sum "
                          <<sum<<" (under the target "<<target<<"), and a raise could not certify either";
                        ended=os.str();
                        if (stoppedBy) out.missingRule=stoppedBy;
                        out.steps.push_back(step);
                        continue;
                    }
                }
            }
            step.over=est>target;
            out.steps.push_back(step);
            if (est>target && est>worst) { worst=est; worstAxis=a; }
        }
        if (worstAxis<0)
        {
            out.mesh=cur;
            out.end = ended.empty() ? BeckeClimbResult::End::Settled : BeckeClimbResult::End::AxisEnd;
            out.why = ended;
            return out;
        }
        cur=*up[worstAxis]; ++out.raises;
        if (maxRaises>0 && out.raises>=maxRaises) { out.mesh=cur; out.end=BeckeClimbResult::End::RaiseCap; return out; }
    }
}

} // namespace qchem::qcMesh
