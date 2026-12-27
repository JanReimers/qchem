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
    dp.negativeResolution=p.directionRatio;
    // THE START SPACE MUST REACH EVERY SECTOR (OpenWork "Davidson can miss lambda_min itself", lane A 2026-12-21).  An operator that
    // commutes with a symmetry the run does not impose keeps Davidson's space inside its start vectors' sectors, so a lower root in
    // another sector is never seen: a false MINIMUM (measured: H2O's triplet operator skipped its third root from the default smallest-gap
    // start).  Nor may the smallest-gap unit vector sit BESIDE a random one: on such an operator it can be an exact eigenvector, whose
    // zero residual meets the Sign stop's "lowest root converged" at once (UTCalculation MinimumCheck.ALowerRootInASector...).  So the
    // start is ONE vector: the smallest-gap unit vector (where a saddle's soft rotation usually lives) PLUS a pseudo-random part of norm kRandomShare, which gives it a component in every sector and keeps
    // it off any exact eigenvector.  Davidson's preconditioned expansion then finds the extreme root from it, as Lanczos does.  The seed
    // is fixed, so the check is deterministic.
    std::vector<vec_t<double>> start;
    {
        constexpr double kRandomShare=0.3;   // a CHOICE: large enough that every sector is reached at roundoff-safe amplitude, small enough to keep the smallest gap dominant
        size_t k=0;
        for (size_t i=1; i<r.dimension; ++i) if (diagonal[i]<diagonal[k]) k=i;
        std::mt19937_64 g(20261221);   // fixed: the same start vector on every run (a local engine: no shared state)
        std::uniform_real_distribution<double> u(-1.0, 1.0);
        vec_t<double> v(r.dimension);
        double nv=0.0;
        for (size_t i=0; i<r.dimension; ++i) { v[i]=u(g); nv+=v[i]*v[i]; }
        for (size_t i=0; i<r.dimension; ++i) v[i]*=kRandomShare/std::sqrt(nv);
        v[k]+=1.0;
        start.push_back(std::move(v));
    }
    auto out=SolveDavidson<double>(H, &diagonal, start, dp);
    if (!out)
    {
        r.verdict=V::Unreliable;
        r.residual=out.Error().residual;
        r.applications=out.Error().iterations;
        r.detail=out.Error().detail;
        return r;
    }
    r.applications=out->iterations;
    r.verdictApplications=out->signIterations;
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

MinimumCheckReading CheckMinimum(const Response::Reference& ref, const Response::OrbitalFrame<dcmplx>& frame,
                                 const Hamiltonian::ResponseKernel<dcmplx>& kernel, const MinimumCheckParams& p)
{
    const Response::OrbitalHessian<dcmplx> H(ref, frame, kernel);
    MinimumCheckReading r=JudgeMinimum(H, H.GetDiagonal(), p);
    r.blocks=ref.NumBlocks();
    if (r.lowest.size()>0) r.soft=H.Dominant(r.lowest);
    return r;
}

MinimumCheckScreen ScreenMinimumCheck(double minGap, bool heldFrontier, double level)
{
    MinimumCheckScreen s{.minGap=minGap, .level=level, .heldFrontier=heldFrontier};
    s.check = heldFrontier || !(minGap>=level);   // NaN-safe: an unread gap is checked, never screened out
    return s;
}

void ReportMinimumCheckScreened(const MinimumCheckScreen& s)
{
    Report("MinimumCheck", std::format("NOT checked: the screen cleared it (smallest gap {:.4f} Ha >= level {:.2f} Ha)", s.minGap, s.level),
           Verdict::Choose,
           "a saddle needs the response kernel to lower the softest rotation by more than its whole gap; at this gap that is far past "
           "the lowering measured on any solid (kMinimumCheckGapLevel, its record at the declaration), so the orbital Hessian is not built",
           std::nullopt, {{"verdict","screened"},{"minGap",s.minGap},{"level",s.level},{"heldFrontier",s.heldFrontier}});
}

MinimumCheckReading CheckExternalSpin(const Response::Reference& ref, const Response::OrbitalFrame<double>& frame,
                                      const Hamiltonian::ResponseKernel<double>& kernel, const MinimumCheckParams& p)
{
    const Response::OrbitalHessian<double> H(ref, frame, kernel, Response::RotationKind::SpinPolarising);
    MinimumCheckReading r=JudgeMinimum(H, H.GetDiagonal(), p);
    r.blocks=ref.NumBlocks();
    if (r.lowest.size()>0) r.soft=H.Dominant(r.lowest);
    return r;
}

namespace
{
constexpr double kFirstTrial=0.1;    // the line search's first t, a tenth of a scaled radian: E falls by ~|lambda_min| 1e-2 there, far above its noise
constexpr const char* kComplexOrbitals="complex orbitals (real -> complex rotations)";   // the widened model of the M5 (b) row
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
            why<<"a Ritz value below zero bounds the lowest eigenvalue from above (Courant-Fischer), after "<<r.verdictApplications
               <<" Hessian applications";
            if (r.applications>r.verdictApplications)
                why<<"; "<<r.applications-r.verdictApplications<<" more resolved the direction to residual "<<r.residual<<" Ha";
            why<<".  The SCF met its [F,D] gate at a stationary point that is not a minimum; stepping off it is doc/MinimumCheckPlan.md M4";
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
    report::json detail=report::WithUnits({{"verdict",VerdictName(r.verdict)},{"lambdaMin",r.lambda},{"residual",r.residual},{"asymmetry",r.asymmetry},
                         {"rotations",(long)r.dimension},{"applications",(long)r.applications},{"verdictApplications",(long)r.verdictApplications},
                         {"blocks",(long)r.blocks}}, {{"lambdaMin",{"",3}}});
    if (r.verdict!=V::Unreliable && r.dimension>0)
        detail["soft"]={{"block",r.soft.irrep.Label()},{"i",(long)r.soft.i},{"a",(long)r.soft.a},{"share",r.soft.share}};
    Report("MinimumCheck", decided.str(), r.verdict==V::Minimum ? Verdict::Choose : Verdict::Warn, why.str(), std::nullopt, detail);
}

void ReportSaddleStep(const MinimumCheckReading& r, const SaddleStep& step)
{
    report::json trials=report::json::array();
    for (const auto& [t, e] : step.trials) trials.push_back({t, e});
    const report::json detail=report::WithUnits({{"kick",(long)step.kick},{"t",step.t},{"e0",step.e0},{"e",step.e},{"lambdaMin",r.lambda},{"residual",r.residual},
                               {"soft",{{"block",r.soft.irrep.Label()},{"i",(long)r.soft.i},{"a",(long)r.soft.a}}},{"trials",trials}}, {{"lambdaMin",{"",3}}});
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
        const bool directionResolved = r.residual<=kSaddleDirectionRatio*std::abs(r.lambda);   // NaN-safe: an unread residual is not resolved
        why<<"the curvature "<<r.lambda<<" Ha says the energy falls along "<<Rotation(r.soft)<<" to second order, yet none of "<<step.trials.size()-1
           <<" trial(s) found it lower: ";
        if (directionResolved)
            why<<"the direction is resolved (residual "<<r.residual<<" Ha), so the curvature is not the energy's (doc/Pins.md pin 32a) or the descent is "
                 "shorter than the first trial, t = "<<std::defaultfloat<<kFirstTrial;
        else
            why<<"the direction is POOR (residual "<<r.residual<<" Ha, above "<<std::defaultfloat<<kSaddleDirectionRatio<<" of the curvature, after "<<r.applications
               <<" Hessian applications), so it mixes in stiff rotations that raise the energy.  The saddle itself is proven";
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
    Report("MinimumCheckStep", decided.str(), Verdict::Warn, why.str(), std::nullopt, report::WithUnits({{"cap",(long)cap},{"lambdaMin",r.lambda}}, {{"lambdaMin",{"",3}}}));
}

void ReportExternalCheck(const MinimumCheckReading& r, const std::string& widened, const std::string& scope)
{
    using V=MinimumCheckReading::Verdict;
    std::ostringstream decided, why;
    decided<<std::scientific<<std::setprecision(4);
    why<<std::scientific<<std::setprecision(3);
    switch (r.verdict)
    {
        case V::Minimum:
            decided<<"STABLE against "<<widened<<": the lowest eigenvalue over its rotations is "<<r.lambda<<" Ha";
            why<<"Davidson's lowest root converged (residual "<<r.residual<<" Ha) above zero after "<<r.applications<<" Hessian applications";
            break;
        case V::Saddle:
            decided<<"UNSTABLE toward "<<widened<<": a LOWER energy exists in the "<<widened<<" model (lowest eigenvalue "<<r.lambda
                   <<" Ha, rotating "<<Rotation(r.soft)<<").  The run keeps the model it was given; to look for the lower state, run it as "
                   <<widened;
            why<<"an EXTERNAL instability is a model choice: the code warns and never substitutes (user ruling 2026-12-20, doc/Pins.md pin 31).  "
               <<"A Ritz value below zero bounds the lowest eigenvalue from above (Courant-Fischer), after "<<r.applications<<" Hessian applications";
            break;
        case V::Unreliable:
            decided<<"NO verdict on "<<widened<<": the operator is not reliable here";
            if (!r.detail.empty()) why<<"Davidson failed: "<<r.detail;
            else why<<"its asymmetry on Davidson's subspace, "<<r.asymmetry<<", is comparable to |lambda_min| = "<<std::abs(r.lambda)
                    <<" Ha: H is not dE/dD for some term (doc/Pins.md pin 32a)";
            break;
        case V::Undecided:
            decided<<"NO verdict on "<<widened<<": the lowest eigenvalue "<<r.lambda<<" Ha is not told from zero";
            why<<"its residual "<<r.residual<<" Ha after "<<r.applications<<" Hessian applications (the cap) does not settle its sign";
            break;
    }
    why<<".  Checked: "<<r.dimension<<" rotations, "<<scope;
    report::json detail=report::WithUnits({{"widened",widened},{"verdict",VerdictName(r.verdict)},{"lambdaMin",r.lambda},{"residual",r.residual},
                         {"asymmetry",r.asymmetry},{"rotations",(long)r.dimension},{"applications",(long)r.applications},{"blocks",(long)r.blocks}}, {{"lambdaMin",{"",3}}});
    if (r.verdict!=V::Unreliable && r.dimension>0)
        detail["soft"]={{"block",r.soft.irrep.Label()},{"i",(long)r.soft.i},{"a",(long)r.soft.a},{"share",r.soft.share}};
    Report("MinimumCheckExternal", decided.str(), r.verdict==V::Minimum ? Verdict::Choose : Verdict::Warn, why.str(), std::nullopt, detail);
}

void ReportExternalNotChecked(const std::string& widened, const std::string& why)
{
    Report("MinimumCheckExternal", "NOT checked: whether "+widened+" would lower the energy is unknown", Verdict::Warn, why, std::nullopt,
           {{"widened",widened},{"verdict","not checked"}});
}

void ReportMinimumNotChecked(const std::string& why)
{
    Report("MinimumCheck", "NOT checked: whether the stage stopped on a minimum is unknown", Verdict::Warn, why, std::nullopt,
           {{"verdict","not checked"}});
}

} // namespace qchem::policy

namespace qchem::policy
{
MinimumCheckReading CheckAndReportRealBlocks(const Response::Reference& ref, const Response::OrbitalFrame<double>& frame,
                                            const Hamiltonian::ResponseKernel<double>& kernel, const RealBlockCheckContext& ctx)
{
    // A molecule or an atom STEPS off an internal saddle (M4), so the direction is resolved here; the external check below only reports.
    auto r=CheckMinimum(ref, frame, kernel, {.directionRatio=kSaddleDirectionRatio});
    ReportMinimumCheck(r, ctx.scope+(ctx.complexRotationsSeeOnlyTheirGap
        ? "; real -> complex rotations: stable by construction where the smallest gap is > 0 (no term sees an imaginary δD; their own row)"
        : "; real -> complex rotations are not checked: exact exchange or +U sees an imaginary δD (doc/MinimumCheckPlan.md M5 (b))"));
    // THE EXTERNAL CHECK RHF -> UHF (M5 (a)): only on a MINIMUM (at an internal saddle the answer is not the model's ground state, so a
    // widening question is premature; M4 steps first and the re-converged stage is checked again), and only on an UnPolarized run.
    if (!ctx.polarized && r.verdict==MinimumCheckReading::Verdict::Minimum)
    {
        const std::string widened="Polarized (UHF / UKS)";
        ReportExternalCheck(CheckExternalSpin(ref, frame, kernel), widened, ctx.externalScope);
    }
    // THE REAL -> COMPLEX DIRECTION (M5 (b) R1): by construction where no term sees an imaginary δD, at any internal verdict (the gap
    // diagonal is the state's, saddle or not).  Otherwise the internal row's scope says it is not checked.
    if (ctx.complexRotationsSeeOnlyTheirGap) ReportComplexByConstruction(SmallestGapRotation(ref), ref.OrbitalRotations().size());
    return r;
}

std::optional<Response::OrbitalRotation> SmallestGapRotation(const Response::Reference& ref)
{
    std::optional<Response::OrbitalRotation> best;
    for (const auto& rot : ref.OrbitalRotations())
        if (!best || rot.gap<best->gap) best=rot;
    return best;
}

void ReportComplexByConstruction(const std::optional<Response::OrbitalRotation>& soft, size_t rotations)
{
    if (!soft)
    {
        ReportExternalNotChecked(kComplexOrbitals, "the state has no rotations that move charge (every block full or empty)");
        return;
    }
    const std::string pair=std::format("block {} orbital {} -> {}", soft->block, soft->i, soft->a);
    const std::string because="no term sees the imaginary part of δD (no exact exchange, no +U): an imaginary rotation's δD is antisymmetric "
                              "and carries no density, so J and a semilocal XC answer zero and the real -> complex Hessian is its gap diagonal";
    report::json detail={{"widened",kComplexOrbitals},{"verdict", soft->gap>0.0 ? "stable by construction" : "not claimed"},
                         {"minGap",soft->gap},{"rotations",(long)rotations},
                         {"soft",{{"block",(long)soft->block},{"i",(long)soft->i},{"a",(long)soft->a}}}};
    if (soft->gap>0.0)
        Report("MinimumCheckExternal", std::format("STABLE BY CONSTRUCTION against {}: the lowest eigenvalue over its rotations is the smallest "
                                                   "gap, {:.4e} Ha ({})", kComplexOrbitals, soft->gap, pair),
               Verdict::Choose, because, std::nullopt, detail);
    else
        Report("MinimumCheckExternal", std::format("NOT claimed stable against {}: the smallest gap is {:.4e} Ha ({}), at or below zero",
                                                   kComplexOrbitals, soft->gap, pair),
               Verdict::Warn, because+"; a gap at or below zero (a degenerate frontier, a held or non-aufbau fill) is the internal check's "
               "business, never stable by construction", std::nullopt, detail);
}

SaddleStep SearchAlongSoftDirection(const std::function<double(double)>& energyAt, size_t kick)
{
    constexpr size_t kMaxDoublings=8;    // t up to 25.6: past any swap (the trials stop at the first rise)
    SaddleStep step; step.kick=kick;
    step.e0=energyAt(0.0);
    step.trials.push_back({0.0, step.e0});
    double tBest=0.0, eBest=step.e0, tPrev=0.0, ePrev=step.e0;
    double t=kFirstTrial;
    for (size_t k=0; k<=kMaxDoublings; ++k, t*=2.0)
    {
        const double e=energyAt(t);
        step.trials.push_back({t, e});
        if (!(e<eBest))
        {   // the first rise (or a NaN): the minimum is bracketed by tPrev's neighbours
            if (tBest>0.0)
            {   // the parabola through (tPrev, ePrev), (tBest, eBest), (t, e) -- its vertex, if it lies inside and is lower
                const double a=tPrev, b=tBest, c=t, fa=ePrev, fb=eBest, fc=e;
                const double num=(b-a)*(b-a)*(fb-fc)-(b-c)*(b-c)*(fb-fa), den=(b-a)*(fb-fc)-(b-c)*(fb-fa);
                if (den!=0.0)
                {
                    const double tv=b-0.5*num/den;
                    if (tv>a && tv<c) { const double ev=energyAt(tv); step.trials.push_back({tv, ev}); if (ev<eBest) { tBest=tv; eBest=ev; } }
                }
            }
            break;
        }
        tPrev=tBest; ePrev=eBest; tBest=t; eBest=e;
    }
    step.t=tBest; step.e=eBest;
    return step;
}
} // namespace qchem::policy
