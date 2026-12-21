// File: Calculation/Imp/MinimumCheckPolicy.C  Policy MinimumCheck: λ_min of the converged state's orbital Hessian, and its row.
module qchem.MinimumCheckPolicy;
import std;
import qchem.LASolver.Davidson;
import qchem.Policy;
import qchem.Reporting;

namespace qchem::policy
{

MinimumCheckReading JudgeMinimum(const LinearOperator<double>& H, const rvec_t& diagonal, const MinimumCheckParams& p)
{
    using V=MinimumCheckReading::Verdict;
    MinimumCheckReading r;
    r.dimension=H.Dimension();
    if (r.dimension==0) { r.verdict=V::Minimum; r.lambda=std::numeric_limits<double>::infinity(); r.residual=0.0; r.asymmetry=0.0; return r; }   // no rotation: nothing to lower

    DavidsonParams dp;
    dp.nRoots=1;
    dp.tol=p.residualTol;
    dp.maxIter=p.maxApplications;
    dp.stop=DavidsonParams::Stop::Sign;
    auto out=SolveDavidson<double>(H, &diagonal, {}, dp);
    if (!out)
    {
        r.verdict=V::Unreliable;
        r.residual=out.Error().residual;
        r.applications=out.Error().iterations;
        r.detail=out.Error().detail;
        return r;
    }
    r.applications=out->iterations;
    r.lambda   =out->values[0];
    r.residual =out->residuals[0];
    r.asymmetry=out->asymmetry;
    r.lowest   =out->vectors[0];
    using S=DavidsonSolution<double>::Sign;
    const bool asymmetric = !(r.asymmetry < p.unreliableRatio*std::abs(r.lambda));   // NaN-safe: a NaN asymmetry or λ is unreliable
    if (asymmetric)                  r.verdict=V::Unreliable;
    else if (out->sign==S::Negative) r.verdict=V::Saddle;
    else if (out->sign==S::Positive) r.verdict=V::Minimum;
    else                             r.verdict=V::Undecided;
    return r;
}

MinimumCheckReading CheckMinimum(const Response::Reference& ref, const Response::OrbitalFrame<double>& frame,
                                 const Hamiltonian::ResponseKernel<double>& kernel, const MinimumCheckParams& p)
{
    const Response::OrbitalHessian<double> H(ref, frame, kernel);
    MinimumCheckReading r=JudgeMinimum(H, H.GetDiagonal(), p);
    r.blocks=ref.NumBlocks();
    if (r.lowest.size()>0) r.soft=H.Dominant(r.lowest);
    return r;
}

namespace
{
std::string Rotation(const Response::RotationShare& s)
{
    std::ostringstream o;
    o<<"orbital "<<s.i<<" -> "<<s.a<<" of block "<<s.irrep.Label()<<" ("<<std::fixed<<std::setprecision(0)<<100.0*s.share<<"% of the soft direction)";
    return o.str();
}
const char* VerdictName(MinimumCheckReading::Verdict v)
{
    using V=MinimumCheckReading::Verdict;
    switch (v)
    {
        case V::Minimum:    return "minimum";
        case V::Saddle:     return "saddle";
        case V::Unreliable: return "unreliable";
        case V::Undecided:  return "undecided";
    }
    return "?";
}
} // namespace

void ReportMinimumCheck(const MinimumCheckReading& r, const std::string& scope)
{
    using V=MinimumCheckReading::Verdict;
    std::ostringstream decided, why;
    decided<<std::scientific<<std::setprecision(4);
    why<<std::scientific<<std::setprecision(3);
    switch (r.verdict)
    {
        case V::Minimum:
            decided<<"the stage stopped on a MINIMUM: the lowest orbital-Hessian eigenvalue is "<<r.lambda<<" Ha";
            why<<"Davidson's lowest root converged (residual "<<r.residual<<" Ha) above zero after "<<r.applications<<" Hessian applications";
            break;
        case V::Saddle:
            decided<<"the stage stopped on a SADDLE, not a minimum: the lowest orbital-Hessian eigenvalue is "<<r.lambda
                   <<" Ha, and rotating "<<Rotation(r.soft)<<" lowers the energy.  This answer is NOT the ground state of the model";
            why<<"a Ritz value below zero bounds the lowest eigenvalue from above (Courant-Fischer), after "<<r.applications
               <<" Hessian applications.  The SCF met its [F,D] gate at a stationary point that is not a minimum; stepping off it is doc/MinimumCheckPlan.md M4";
            break;
        case V::Unreliable:
            decided<<"NO verdict: the orbital Hessian is not reliable here";
            if (!r.detail.empty()) why<<"Davidson failed: "<<r.detail;
            else why<<"the operator's asymmetry on Davidson's subspace, "<<r.asymmetry<<", is comparable to |lambda_min| = "<<std::abs(r.lambda)
                    <<" Ha: H is not dE/dD for some term (doc/Pins.md pin 32a), so no step is taken on it";
            break;
        case V::Undecided:
            decided<<"NO verdict: the lowest orbital-Hessian eigenvalue "<<r.lambda<<" Ha is not told from zero";
            why<<"its residual "<<r.residual<<" Ha after "<<r.applications<<" Hessian applications (the cap) does not settle its sign";
            break;
    }
    why<<".  Checked: "<<r.dimension<<" rotations, "<<scope;
    report::json detail={{"verdict",VerdictName(r.verdict)},{"lambdaMin",r.lambda},{"residual",r.residual},{"asymmetry",r.asymmetry},
                         {"rotations",(long)r.dimension},{"applications",(long)r.applications},{"blocks",(long)r.blocks}};
    if (r.verdict!=V::Unreliable && r.dimension>0)
        detail["soft"]={{"block",r.soft.irrep.Label()},{"i",(long)r.soft.i},{"a",(long)r.soft.a},{"share",r.soft.share}};
    Report("MinimumCheck", decided.str(), r.verdict==V::Minimum ? Verdict::Choose : Verdict::Warn, why.str(), std::nullopt, detail);
}

void ReportSaddleStep(const MinimumCheckReading& r, const SaddleStep& step)
{
    report::json trials=report::json::array();
    for (const auto& [t, e] : step.trials) trials.push_back({t, e});
    const report::json detail={{"kick",(long)step.kick},{"t",step.t},{"e0",step.e0},{"e",step.e},{"lambdaMin",r.lambda},
                               {"soft",{{"block",r.soft.irrep.Label()},{"i",(long)r.soft.i},{"a",(long)r.soft.a}}},{"trials",trials}};
    std::ostringstream decided, why;
    decided<<std::setprecision(10);
    why<<std::scientific<<std::setprecision(3);
    if (step.e<step.e0)
    {
        decided<<"stepped off the saddle (kick "<<step.kick<<"): "<<Rotation(r.soft)<<" by t = "<<std::defaultfloat<<std::setprecision(4)<<step.t
               <<std::setprecision(12)<<", E "<<step.e0<<" -> "<<step.e<<" Ha; the stage runs again from the rotated orbitals";
        why<<"user ruling 2026-12-20: an internal saddle is STEPPED and the stage continues.  t from an energy line search along the "
           <<"soft direction (lambda_min "<<r.lambda<<" Ha), "<<step.trials.size()<<" trial(s)";
        Report("MinimumCheckStep", decided.str(), Verdict::Choose, why.str(), std::nullopt, detail);
    }
    else
    {
        decided<<"NO step: no trial along the soft direction lowered E below the saddle's "<<step.e0<<" Ha; the stage stops on the saddle";
        why<<"lambda_min "<<r.lambda<<" Ha says the energy falls along "<<Rotation(r.soft)<<" to second order, yet "<<step.trials.size()
           <<" trial(s) did not find it lower: the curvature is not the energy's (doc/Pins.md pin 32a) or the descent is shorter than the first trial";
        Report("MinimumCheckStep", decided.str(), Verdict::Warn, why.str(), std::nullopt, detail);
    }
}

void ReportSaddleKickCap(const MinimumCheckReading& r, size_t cap)
{
    std::ostringstream decided, why;
    decided<<"still on a SADDLE after "<<cap<<" steps off it (the safety cap): lambda_min "<<std::scientific<<std::setprecision(4)<<r.lambda
           <<" Ha along "<<Rotation(r.soft)<<".  This answer is NOT the ground state of the model";
    why<<"MinimumCheckParams::maxKicks = "<<cap<<" per stage, a net like NMaxIter (user ruling 2026-12-20: \"2 kicks per stage\"); a run that "
       <<"needs more is landing on saddles faster than the steps leave them";
    Report("MinimumCheckStep", decided.str(), Verdict::Warn, why.str(), std::nullopt, {{"cap",(long)cap},{"lambdaMin",r.lambda}});
}

void ReportMinimumNotChecked(const std::string& why)
{
    Report("MinimumCheck", "NOT checked: whether the stage stopped on a minimum is unknown", Verdict::Warn, why, std::nullopt,
           {{"verdict","not checked"}});
}

} // namespace qchem::policy
