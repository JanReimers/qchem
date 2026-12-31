// File: Calculation/Imp/MinimumCheckPolicy.C  Policy MinimumCheck: λ_min of the converged state's orbital Hessian, and its row.
module qchem.MinimumCheckPolicy;
import std;
import qchem.LASolver.Davidson;
import qchem.Policy;
import qchem.Reporting;
import qchem.Symmetry.Orbital;   // Orbital_QNs: an orbital's name as the orbital table prints it

namespace qchem::policy
{

//! A number the check may not have (Davidson failed): null in the report.
static report::json OrNull(const std::optional<double>& x) {return x ? report::json(*x) : report::json(nullptr);}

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
    dp.signMargin=p.zeroMargin;
    r.margin=dp.signMargin;
    // THE START SPACE MUST REACH EVERY SECTOR (OpenWork "Davidson can miss lambda_min itself", lane A 2026-12-21).  An operator that
    // commutes with a symmetry the run does not impose keeps Davidson's space inside its start vectors' sectors, so a lower root in
    // another sector is never seen: a false MINIMUM (measured: H2O's triplet operator skipped its third root from the default smallest-gap
    // start).  Nor may the smallest-gap unit vector sit BESIDE a random one: on such an operator it can be an exact eigenvector, whose
    // zero residual meets the Sign stop's "lowest root converged" at once (UTCalculation MinimumCheck.ALowerRootInASector...).  So the
    // start is ONE vector: the smallest-gap unit vector (where a saddle's soft rotation usually lives) PLUS a pseudo-random part of norm kRandomShare, which gives it a component in every sector and keeps
    // it off any exact eigenvector.  Davidson's preconditioned expansion then finds the extreme root from it, as Lanczos does.  The seed
    // is fixed, so the check is deterministic.
    // THE RANDOM PART IS WEIGHTED DOWN ON THE STEEP ROTATIONS, by min(1, s/gap).  At equal weight a heavy atom's steep-core pairs (gaps to 1e7 Ha)
    // set the first Ritz value near 1e5 Ha, and the solve spent its cap coming down: no verdict on 41 of the short tier's 236 atom checks.
    std::vector<vec_t<double>> start;
    {
        constexpr double kRandomShare=0.3;   // a CHOICE: large enough that every sector is reached at roundoff-safe amplitude, small enough to keep the smallest gap dominant
        //! Below this gap (Hartree) every rotation keeps the full random weight; above it the weight falls as 1/gap.  A CALIBRATION: a soft or
        //! negative root lives where the gap is below ~1 Ha, and those rotations must stay reached.  MEASURED (lane A 2026-12-27, MinimumCheckDesign.md
        //! §9; 193 molecular and 232 atomic Hessians): 1 to 3 is clean (at 1, no false minimum in 74 saddles x 500 starts, where the flat weight gave 3 in
        //! 74 x 300).  At 0.3 and below stretched N2 LDA can stall; from 10 up false minima return, and at 100 the caps do.
        constexpr double kSoftGap=1.0;
        size_t k=0;
        for (size_t i=1; i<r.dimension; ++i) if (diagonal[i]<diagonal[k]) k=i;
        std::mt19937_64 g(20261221);   // fixed: the same start vector on every run (a local engine: no shared state)
        std::uniform_real_distribution<double> u(-1.0, 1.0);
        vec_t<double> v(r.dimension);
        double nv=0.0;
        const double soft=std::max(kSoftGap, diagonal[k]);   // an ion whose SMALLEST gap is 150 Ha: its softest rotations keep the full weight
        for (size_t i=0; i<r.dimension; ++i) { v[i]=u(g)*soft/std::max(soft, std::abs(diagonal[i])); nv+=v[i]*v[i]; }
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
    // An antisymmetric part moves λ by at most its norm (Bauer-Fike), so it must be small beside what the verdict reads: |λ|, or the margin.
    const bool asymmetric = !(*r.asymmetry < p.unreliableRatio*std::max(std::abs(*r.lambda), r.margin));
    if (asymmetric)                  r.verdict=V::Unreliable;
    else if (out->sign==S::Negative) r.verdict=V::Saddle;
    else if (out->sign==S::Positive) r.verdict=V::Minimum;
    else if (out->zeroToMargin)      r.verdict=V::Flat;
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
    s.check = heldFrontier || minGap<level;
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
//! An orbital's fractional occupation in words.  kRoundoff: a fill's own roundoff, for the word only.
const char* FillName(double f)
{
    constexpr double kRoundoff=1e-8;
    return f>=1.0-kRoundoff ? "occupied" : f<=kRoundoff ? "empty" : "partly filled";
}
//! The orbital's name as the run's orbital table prints it (\c tOrbitalsImp's principal number, counted from 1 within its block, then the
//! block's label): "2p", "3A1".  With no symmetry imposed the number alone names it.
std::string OrbitalName(const Irrep& irrep, size_t index)
{
    const size_t n=irrep.sym->GetPrincipleOffset()+index+1;
    const bool theNumberAloneNamesIt = irrep.sym->Space().family==::qchem::Symmetry::Family::Unit;
    return theNumberAloneNamesIt ? std::to_string(n) : Orbital_QNs(n, Irrep(Spin::None, irrep.sym)).Label();
}
//! \brief A rotation IN WORDS, the one routine every row uses (user 2026-12-27: "some users (including me) might not understand what the
//! 2 -> 3 notation means"): "mixing occupied orbital 2p with empty orbital 3p (spin up, 93% of the soft direction)".  The report's detail
//! keeps the stored indices (from 0).
std::string Rotation(const Response::RotationShare& s)
{
    std::string text=std::format("mixing {} orbital {} with {} orbital {}", FillName(s.fi), OrbitalName(s.irrep, s.i), FillName(s.fa), OrbitalName(s.irrep, s.a));
    std::string aside = s.irrep.ms==Spin::Up ? "spin up" : s.irrep.ms==Spin::Down ? "spin down" : "";
    if (const double percent=std::round(100.0*s.share); percent<100.0) aside+=std::format("{}{:.0f}% of the soft direction", aside.empty() ? "" : ", ", percent);
    return aside.empty() ? text : text+" ("+aside+")";
}
const char* VerdictName(MinimumCheckReading::Verdict v)
{
    using V=MinimumCheckReading::Verdict;
    switch (v)
    {
        case V::Minimum:    return "minimum";
        case V::Saddle:     return "saddle";
        case V::Unreliable: return "unreliable";
        case V::Flat:       return "flat";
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
            decided<<"the stage stopped on a MINIMUM: the lowest orbital-Hessian eigenvalue is "<<r.lambda.value()<<" Ha";
            why<<"Davidson's lowest root converged (residual "<<r.residual.value()<<" Ha) above zero after "<<r.applications<<" Hessian applications";
            break;
        case V::Saddle:
            decided<<"the stage stopped on a SADDLE, not a minimum: the lowest orbital-Hessian eigenvalue is "<<r.lambda.value()
                   <<" Ha, and "<<Rotation(r.soft)<<" lowers the energy.  This answer is NOT the ground state of the model";
            why<<"a Ritz value below zero bounds the lowest eigenvalue from above (Courant-Fischer), after "<<r.verdictApplications
               <<" Hessian applications";
            if (r.applications>r.verdictApplications)
                why<<"; "<<r.applications-r.verdictApplications<<" more resolved the direction to residual "<<r.residual.value()<<" Ha";
            why<<".  The SCF met its [F,D] gate at a stationary point that is not a minimum; stepping off it is doc/MinimumCheckPlan.md M4";
            break;
        case V::Unreliable:
            decided<<"NO verdict: the orbital Hessian is not reliable here";
            if (!r.detail.empty()) why<<"Davidson failed: "<<r.detail;
            else why<<"the operator's asymmetry on Davidson's subspace, "<<r.asymmetry.value()<<", is comparable to |lambda_min| = "<<std::abs(r.lambda.value())
                    <<" Ha: H is not dE/dD for some term (doc/Pins.md pin 32a), so no step is taken on it";
            break;
        case V::Flat:
            decided<<"the stage stopped on a FLAT point: the lowest orbital-Hessian eigenvalue, "<<std::setprecision(1)<<r.lambda.value()
                   <<" Ha, is zero to the accuracy this SCF reached (margin "<<r.margin<<" Ha).  Softest rotation: "<<Rotation(r.soft);
            why<<"usually a symmetry, such as an open p shell that can turn in space at no cost in energy.  No step is taken.  A saddle weaker than "
                 "the margin cannot be ruled out; a tighter SCF gate (MinFD) looks closer";
            break;
        case V::Undecided:
            decided<<"NO verdict: the lowest orbital-Hessian eigenvalue "<<r.lambda.value()<<" Ha is not told from zero";
            why<<"its residual "<<r.residual.value()<<" Ha after "<<r.applications<<" Hessian applications (the cap) does not settle its sign";
            break;
    }
    why<<".  Checked: "<<r.dimension<<" rotations, "<<scope;
    report::json detail=report::WithUnits({{"verdict",VerdictName(r.verdict)},{"lambdaMin",OrNull(r.lambda)},{"margin",r.margin},{"residual",OrNull(r.residual)},{"asymmetry",OrNull(r.asymmetry)},
                         {"rotations",(long)r.dimension},{"applications",(long)r.applications},{"verdictApplications",(long)r.verdictApplications},
                         {"blocks",(long)r.blocks}}, {{"lambdaMin",{"",3}}});
    if (r.verdict!=V::Unreliable && r.dimension>0)
        detail["soft"]={{"block",r.soft.irrep.Label()},{"i",(long)r.soft.i},{"a",(long)r.soft.a},{"share",r.soft.share}};
    Report("MinimumCheck", decided.str(), r.verdict==V::Minimum || r.verdict==V::Flat ? Verdict::Choose : Verdict::Warn, why.str(), std::nullopt, detail);
}

void ReportSaddleStep(const MinimumCheckReading& r, const SaddleStep& step)
{
    report::json trials=report::json::array();
    for (const auto& [t, e] : step.trials) trials.push_back({t, e});
    const report::json detail=report::WithUnits({{"kick",(long)step.kick},{"t",step.t},{"e0",step.e0},{"e",step.e},{"lambdaMin",OrNull(r.lambda)},{"residual",OrNull(r.residual)},
                               {"soft",{{"block",r.soft.irrep.Label()},{"i",(long)r.soft.i},{"a",(long)r.soft.a}}},{"trials",trials}}, {{"lambdaMin",{"",3}}});
    std::ostringstream decided, why;
    decided<<std::setprecision(10);
    why<<std::scientific<<std::setprecision(3);
    if (step.e<step.e0)
    {
        decided<<"stepped off the saddle (kick "<<step.kick<<"): "<<Rotation(r.soft)<<" by t = "<<std::defaultfloat<<std::setprecision(4)<<step.t
               <<std::setprecision(12)<<", E "<<step.e0<<" -> "<<step.e<<" Ha; the stage runs again from the rotated orbitals";
        why<<"user ruling 2026-12-20: an internal saddle is STEPPED and the stage continues.  t from an energy line search along the "
           <<"soft direction (lambda_min "<<r.lambda.value()<<" Ha), "<<step.trials.size()<<" trial(s)";
        Report("MinimumCheckStep", decided.str(), Verdict::Choose, why.str(), std::nullopt, detail);
    }
    else
    {
        decided<<"NO step: no trial along the soft direction lowered E below the saddle's "<<step.e0<<" Ha; the stage stops on the saddle";
        const bool directionResolved = r.residual.value()<=kSaddleDirectionRatio*std::abs(r.lambda.value());
        why<<"the curvature "<<r.lambda.value()<<" Ha says the energy falls on "<<Rotation(r.soft)<<", to second order, yet none of "<<step.trials.size()-1
           <<" trial(s), either way along it, found it lower: ";
        if (directionResolved)
            why<<"the direction is resolved (residual "<<r.residual.value()<<" Ha), so the curvature is not the energy's (doc/Pins.md pin 32a) or the descent is "
                 "shorter than the first trial, t = "<<std::defaultfloat<<kFirstTrial;
        else
            why<<"the direction is POOR (residual "<<r.residual.value()<<" Ha, above "<<std::defaultfloat<<kSaddleDirectionRatio<<" of the curvature, after "<<r.applications
               <<" Hessian applications), so it mixes in stiff rotations that raise the energy.  The saddle itself is proven";
        Report("MinimumCheckStep", decided.str(), Verdict::Warn, why.str(), std::nullopt, detail);
    }
}

void ReportSaddleKickCap(const MinimumCheckReading& r, size_t cap)
{
    std::ostringstream decided, why;
    decided<<"still on a SADDLE after "<<cap<<" steps off it (the safety cap): lambda_min "<<std::scientific<<std::setprecision(4)<<r.lambda.value()
           <<" Ha, "<<Rotation(r.soft)<<".  This answer is NOT the ground state of the model";
    why<<"MinimumCheckParams::maxKicks = "<<cap<<" per stage, a net like NMaxIter (user ruling 2026-12-20: \"2 kicks per stage\"); a run that "
       <<"needs more is landing on saddles faster than the steps leave them";
    Report("MinimumCheckStep", decided.str(), Verdict::Warn, why.str(), std::nullopt, report::WithUnits({{"cap",(long)cap},{"lambdaMin",OrNull(r.lambda)}}, {{"lambdaMin",{"",3}}}));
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
            decided<<"STABLE against "<<widened<<": the lowest eigenvalue over its rotations is "<<r.lambda.value()<<" Ha";
            why<<"Davidson's lowest root converged (residual "<<r.residual.value()<<" Ha) above zero after "<<r.applications<<" Hessian applications";
            break;
        case V::Saddle:
            decided<<"UNSTABLE toward "<<widened<<": a LOWER energy exists in the "<<widened<<" model (lowest eigenvalue "<<r.lambda.value()
                   <<" Ha, "<<Rotation(r.soft)<<").  The run keeps the model it was given; to look for the lower state, run it as "
                   <<widened;
            why<<"an EXTERNAL instability is a model choice: the code warns and never substitutes (user ruling 2026-12-20, doc/Pins.md pin 31).  "
               <<"A Ritz value below zero bounds the lowest eigenvalue from above (Courant-Fischer), after "<<r.applications<<" Hessian applications";
            break;
        case V::Unreliable:
            decided<<"NO verdict on "<<widened<<": the operator is not reliable here";
            if (!r.detail.empty()) why<<"Davidson failed: "<<r.detail;
            else why<<"its asymmetry on Davidson's subspace, "<<r.asymmetry.value()<<", is comparable to |lambda_min| = "<<std::abs(r.lambda.value())
                    <<" Ha: H is not dE/dD for some term (doc/Pins.md pin 32a)";
            break;
        case V::Flat:
            decided<<"NEITHER stable nor unstable toward "<<widened<<": the lowest eigenvalue over its rotations, "<<std::setprecision(1)<<r.lambda.value()
                   <<" Ha, is zero to the accuracy this SCF reached (margin "<<r.margin<<" Ha).  Softest rotation: "<<Rotation(r.soft);
            why<<"an instability weaker than the margin cannot be ruled out; a tighter SCF gate (MinFD) looks closer";
            break;
        case V::Undecided:
            decided<<"NO verdict on "<<widened<<": the lowest eigenvalue "<<r.lambda.value()<<" Ha is not told from zero";
            why<<"its residual "<<r.residual.value()<<" Ha after "<<r.applications<<" Hessian applications (the cap) does not settle its sign";
            break;
    }
    why<<".  Checked: "<<r.dimension<<" rotations, "<<scope;
    report::json detail=report::WithUnits({{"widened",widened},{"verdict",VerdictName(r.verdict)},{"lambdaMin",OrNull(r.lambda)},{"margin",r.margin},{"residual",OrNull(r.residual)},
                         {"asymmetry",OrNull(r.asymmetry)},{"rotations",(long)r.dimension},{"applications",(long)r.applications},{"blocks",(long)r.blocks}}, {{"lambdaMin",{"",3}}});
    if (r.verdict!=V::Unreliable && r.dimension>0)
        detail["soft"]={{"block",r.soft.irrep.Label()},{"i",(long)r.soft.i},{"a",(long)r.soft.a},{"share",r.soft.share}};
    Report("MinimumCheckExternal", decided.str(), r.verdict==V::Minimum || r.verdict==V::Flat ? Verdict::Choose : Verdict::Warn, why.str(), std::nullopt, detail);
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
    auto r=CheckMinimum(ref, frame, kernel, {.directionRatio=kSaddleDirectionRatio, .zeroMargin=ctx.zeroMargin});
    ReportMinimumCheck(r, ctx.scope+(ctx.complexRotationsSeeOnlyTheirGap
        ? "; real -> complex rotations: stable by construction where the smallest gap is > 0 (no term sees an imaginary δD; their own row)"
        : "; real -> complex rotations are not checked: exact exchange or +U sees an imaginary δD (doc/MinimumCheckPlan.md M5 (b))"));
    // THE EXTERNAL CHECK RHF -> UHF (M5 (a)): only on a MINIMUM or a FLAT point, which no step follows either (at an internal saddle the answer is not the model's ground state, so a
    // widening question is premature; M4 steps first and the re-converged stage is checked again), and only on an UnPolarized run.
    using V=MinimumCheckReading::Verdict;
    const bool theStageStaysHere = r.verdict==V::Minimum || r.verdict==V::Flat;
    if (!ctx.polarized && theStageStaysHere)
    {
        const std::string widened="Polarized (UHF / UKS)";
        ReportExternalCheck(CheckExternalSpin(ref, frame, kernel, {.zeroMargin=ctx.zeroMargin}), widened, ctx.externalScope);
    }
    // THE REAL -> COMPLEX DIRECTION (M5 (b) R1): by construction where no term sees an imaginary δD, at any internal verdict (the gap
    // diagonal is the state's, saddle or not).  Otherwise the internal row's scope says it is not checked.
    if (ctx.complexRotationsSeeOnlyTheirGap) ReportComplexByConstruction(SmallestGapRotation(ref), ref.OrbitalRotations().size());
    return r;
}

std::optional<SmallestGap> SmallestGapRotation(const Response::Reference& ref)
{
    std::optional<Response::OrbitalRotation> best;
    for (const auto& rot : ref.OrbitalRotations())
        if (!best || rot.gap<best->gap) best=rot;
    if (!best) return std::nullopt;
    return SmallestGap{.rotation={.irrep=ref.BlockIrrep(best->block), .a=best->a, .i=best->i, .share=1.0, .fa=best->fa, .fi=best->fi},
                       .block=best->block, .gap=best->gap};
}

void ReportComplexByConstruction(const std::optional<SmallestGap>& soft, size_t rotations)
{
    if (!soft)
    {
        ReportExternalNotChecked(kComplexOrbitals, "the state has no rotations that move charge (every block full or empty)");
        return;
    }
    const std::string pair=Rotation(soft->rotation);
    const std::string because="no term sees the imaginary part of δD (no exact exchange, no +U): an imaginary rotation's δD is antisymmetric "
                              "and carries no density, so J and a semilocal XC answer zero and the real -> complex Hessian is its gap diagonal";
    report::json detail={{"widened",kComplexOrbitals},{"verdict", soft->gap>0.0 ? "stable by construction" : "not claimed"},
                         {"minGap",soft->gap},{"rotations",(long)rotations},
                         {"soft",{{"block",(long)soft->block},{"i",(long)soft->rotation.i},{"a",(long)soft->rotation.a}}}};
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
    // WHICH WAY: y and -y are the same eigenvector, but E's odd terms (the SCF's leftover gradient, the cubic) tell them apart, and on a weak saddle they
    // outweigh lambda t^2 at the first trial (Ni 3d8, lambda -3.9e-5: E rises one way and falls 1.7e-6 Ha the other, lane A 2026-12-27).
    double way=1.0;
    auto trial=[&](double at) { const double e=energyAt(way*at); step.trials.push_back({way*at, e}); return e; };
    double tBest=0.0, eBest=step.e0, tPrev=0.0, ePrev=step.e0;   // distances along the way taken
    double t=kFirstTrial;
    for (size_t k=0; k<=kMaxDoublings; ++k, t*=2.0)
    {
        double e=trial(t);
        if (k==0 && !(e<step.e0)) { way=-1.0; e=trial(t); }
        if (!(e<eBest))
        {   // the first rise (or a NaN): the minimum is bracketed by tPrev's neighbours
            if (tBest>0.0)
            {   // the parabola through (tPrev, ePrev), (tBest, eBest), (t, e) -- its vertex, if it lies inside and is lower
                const double a=tPrev, b=tBest, c=t, fa=ePrev, fb=eBest, fc=e;
                const double num=(b-a)*(b-a)*(fb-fc)-(b-c)*(b-c)*(fb-fa), den=(b-a)*(fb-fc)-(b-c)*(fb-fa);
                if (den!=0.0)
                {
                    const double tv=b-0.5*num/den;
                    if (tv>a && tv<c) { const double ev=trial(tv); if (ev<eBest) { tBest=tv; eBest=ev; } }
                }
            }
            break;
        }
        tPrev=tBest; ePrev=eBest; tBest=t; eBest=e;
    }
    step.t = tBest>0.0 ? way*tBest : 0.0; step.e=eBest;
    return step;
}
} // namespace qchem::policy
