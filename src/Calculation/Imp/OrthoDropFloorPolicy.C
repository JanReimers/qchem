// File: Calculation/Imp/OrthoDropFloorPolicy.C  POLICY OrthoDropFloor (qchem.OrthoDropFloorPolicy).
module qchem.OrthoDropFloorPolicy;
import std.compat;
import qchem.Policy;
import qchem.Reporting;
import qchem.NanMax;   // NanMax / NanMin: a max or min that keeps a NaN (D-NAN-SWALLOW-PROD)

namespace qchem::policy
{

double GapRuleFloor(const rvec_t& w, const OrthoGapRule& rule)
{
    if (!(rule.gapRatio>1.0) || !(rule.lowFraction>0.0) || !(rule.floor>=0.0))
        throw std::invalid_argument(std::format("OrthoDropFloor: the gap rule needs gapRatio > 1, lowFraction > 0 and floor >= 0 (got {}, {}, {})",
                                                rule.gapRatio, rule.lowFraction, rule.floor));
    const size_t n=w.size();
    if (n==0) return rule.floor;
    const double wmax=w[n-1];
    size_t k=0;
    while (k<n && w[k]<=0.0) ++k;                          // leading non-positive (roundoff): below any positive floor
    size_t cut=k; double best=1.0;
    for (size_t i=k; i+1<n && w[i]<wmax*rule.lowFraction; ++i)
        if (const double r=w[i+1]/w[i]; r>best) {best=r; cut=i+1;}
    if (best>rule.gapRatio) return std::sqrt(w[cut-1]*w[cut]);   // a clean gap: its geometric middle, so exactly the cluster under it drops
    if (k>0 && k<n) return std::max(rule.floor, std::nextafter(w[k-1], 1.0));
    return rule.floor;
}

namespace
{
std::string RuleName(const OrthoChoice& c, const OrthoFloorInputs& in)
{
    if (c.ortho!=Auto)       return "stated ortho";
    if (in.statedTol>0.0)    return "stated orthoTol";
    if (in.gapRule)          return "gap rule (expert)";
    return "precision floor";
}
std::string OrthoName(Ortho o)
{
    switch (o)
    {
        case Cholesky: return "Cholesky"; case Eigen: return "Eigen"; case SVD: return "SVD"; case Auto: return "Auto";
        case CholeskyPivoted: return "CholeskyPivoted"; case Orthonormal: return "Orthonormal";
    }
    return "?";
}
} // namespace

OrthoChoice OrthoDropFloor(OrthoChoice choice, const OrthoFloorInputs& in, const SpatialBlockedSpectrum& spectrum)
{
    if (choice.ortho!=Auto) return choice;
    choice.blockTol.clear();
    if (in.statedTol>0.0)  { choice.tol=in.statedTol; return choice; }
    if (!in.gapRule)       { choice.tol=kOrthoPrecisionFloor; return choice; }
    choice.tol=in.gapRule->floor;                          // a frame on an S no basis caches (a saved state's) takes the rule's floor
    auto each=[&]<class U>() {for (const SpatialIrrep& g : spectrum.Irreps<U>()) choice.blockTol[g]=GapRuleFloor(spectrum.Of<U>(g).Eigenvalues(), *in.gapRule);};
    each.template operator()<double>();
    each.template operator()<dcmplx>();
    return choice;
}

void ReportOrthoDropFloor(const OrthoChoice& choice, const OrthoFloorInputs& in, const Blocked_LASolver& frames)
{
    const std::string rule=RuleName(choice, in);
    const std::map<SpatialIrrep, double> kept=frames.KeptLambdaMin();
    qchem::report::json blocks=qchem::report::json::array();
    size_t dropped=0, droppingBlocks=0;
    double keptMin=std::numeric_limits<double>::infinity();
    auto walk=[&]<class U>()
    {
        for (const SpatialIrrep& g : frames.Spectrum().Irreps<U>())
        {
            const size_t n=frames.Spectrum().Of<U>(g).size(), m=frames.Of<U>(g).GetOrthoDim();
            const double k=kept.contains(g) ? kept.at(g) : 0.0;
            keptMin=qchem::NanMin(keptMin, k);
            if (m<n) {dropped+=n-m; ++droppingBlocks;}
            blocks.push_back(qchem::report::WithUnits({{"block",g.Label()},{"n",(long)n},{"kept",(long)m},{"lambdaMinFloor",choice.TolFor(g)},{"keptLambdaMin",k},
                              {"lambdaMin",frames.Spectrum().Of<U>(g).Eigenvalues().size()>0 ? frames.Spectrum().Of<U>(g).Eigenvalues()[0] : 0.0}},
                              {{"lambdaMin",{"",3}}}));
        }
    };
    walk.template operator()<double>();
    walk.template operator()<dcmplx>();
    qchem::report::json detail={{"ortho",OrthoName(choice.ortho)},{"rule",rule},{"lambdaMinFloor",choice.tol},{"droppedModes",(long)dropped},
                                {"keptLambdaMin",std::isfinite(keptMin) ? keptMin : 0.0},{"blocks",blocks}};
    if (in.gapRule) detail["gapRule"]={{"gapRatio",in.gapRule->gapRatio},{"lowFraction",in.gapRule->lowFraction},{"floor",in.gapRule->floor}};
    const std::string what = choice.ortho==Auto
        ? std::format("{}: lambda_min {:.1e}{}; dropped {} mode(s) in {} block(s); kept lambda_min {:.2e}", rule, choice.tol,
                      choice.blockTol.empty() ? "" : " (per block)", dropped, droppingBlocks, keptMin)
        : std::format("{} {} (orthoTol {:.1e}); dropped {} mode(s) in {} block(s); kept lambda_min {:.2e}", rule, OrthoName(choice.ortho),
                      choice.tol, dropped, droppingBlocks, keptMin);
    const std::string why = choice.ortho==Auto
        ? std::string("Auto drops, per block, the overlap directions under the eigenvalue floor lambda_min by canonical (Eigen) orthogonalisation (none: plain Cholesky); "
                      "the floor is a stated orthoTol, else the expert gap rule when the deck states orthoGapRule, else the precision floor "
                      "1e-8 (CALIBRATION kOrthoPrecisionFloor: modes under it amplify roundoff ~1e8 and raised Ne's [F,D] floor; dropping far "
                      "above it cost H2O + a near-copy s 1.1 mHa).  keptLambdaMin is the smallest overlap eigenvalue the frames keep: the "
                      "check that the floor was honoured")
        : std::string("a stated orthogonalisation keeps its own meaning (Cholesky and Orthonormal drop nothing; Eigen and SVD drop overlap "
                      "eigenvalues under orthoTol; CholeskyPivoted AOs whose residual pivot falls under it); keptLambdaMin is the smallest "
                      "overlap eigenvalue the frames keep");
    Report("OrthoDropFloor", what, Verdict::Choose, why, std::nullopt, detail);
}

} // namespace qchem::policy
