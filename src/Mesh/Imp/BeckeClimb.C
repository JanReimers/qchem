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

BeckeClimbResult ClimbBeckeLadder(const MeshParams& start, double target, const BeckeLadderCalibration& cal, bool siteAdapted,
                                  const BeckeRungDistance& distance, int maxRaises)
{
    if (maxRaises<0) throw std::invalid_argument("ClimbBeckeLadder: maxRaises must be >= 0 (0 = no cap)");
    if (!(target>0.0)) throw std::invalid_argument("ClimbBeckeLadder: the target must be > 0");
    BeckeClimbResult out;
    MeshParams cur=start;
    struct Last {MeshParams rung; double d;};
    std::optional<Last> before[2];   // per axis: (rung, difference) at its last measurement
    static const char* const name[2]={"angular", "radial"};
    for (;;)
    {
        const std::optional<MeshParams> up[2]={BeckeAngularRungAbove(cur, cal, siteAdapted), BeckeRadialRungAbove(cur)};
        int worstAxis=-1; double worst=0.0;
        std::string ended;   // an axis with no rung above: unaudited, so it blocks Settled -- but the OTHER axis still climbs (as the pilot did)
        for (int a=0;a<2;++a)
        {
            if (!up[a]) { ended=std::string("the ladder's ")+name[a]+" axis has no rung above "+std::to_string(cur.nRadial)+"/"
                                +std::to_string(cur.angularDegree)+", so that axis is unaudited"; continue; }
            const double d=distance(cur, *up[a]);
            std::optional<double> dBelow;
            if (before[a] && !SameRung(before[a]->rung, cur)) dBelow=before[a]->d;
            const double est=BeckeTailEstimate(d, dBelow);
            before[a]=Last{cur, d};
            out.steps.push_back({cur, name[a], *up[a], d, est, est>target});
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
