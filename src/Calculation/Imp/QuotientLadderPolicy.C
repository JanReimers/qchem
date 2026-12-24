// File: Calculation/Imp/QuotientLadderPolicy.C  The setup ladder's rule and its "To fix this" (qchem.QuotientLadderPolicy).
module qchem.QuotientLadderPolicy;
import std.compat;

namespace qchem::policy
{

const char* NameOf(QuotientLadderAction a)
{
    switch (a)
    {
        case QuotientLadderAction::Rebuild:        return "rebuild one rung finer";
        case QuotientLadderAction::RefuseNoRaster: return "refuse: no raster assembles the term";
        case QuotientLadderAction::RefuseStated:   return "refuse: the raster is stated";
        case QuotientLadderAction::RefuseStalled:  return "refuse: the last rung did not halve the excess";
        case QuotientLadderAction::RefuseAtCap:    return "refuse: the raster is at the ladder's cap";
    }
    throw std::logic_error("NameOf(QuotientLadderAction): unknown action");
}

QuotientLadderVerdict JudgeQuotientLadder(const QuotientLadderInputs& in)
{
    if (!in.onARaster)       return {QuotientLadderAction::RefuseNoRaster};
    if (!in.runChoseRasters) return {QuotientLadderAction::RefuseStated};
    const bool stalled = in.previousExcess && in.excess > kQuotientLadderStall*(*in.previousExcess);
    if (stalled)             return {QuotientLadderAction::RefuseStalled};
    if (!(in.xHad<in.xCap))  return {QuotientLadderAction::RefuseAtCap};
    return {QuotientLadderAction::Rebuild, std::min(in.xCap, in.xHad+kQuotientRasterRung)};
}

std::string QuotientLadderFix(const QuotientLadderVerdict& v, const QuotientLadderFixContext& c)
{
    constexpr const char* trim =
        "trim the basis (basis.autoTrim true with an orthoTol > 0; or ortho Eigen with an orthoTol > 0, which drops the directions below it "
        "and the audit with them -- a pivoted Cholesky keeps directions below its tolerance, so the audit judges them)";
    std::ostringstream fix;
    switch (v.action)
    {
        case QuotientLadderAction::Rebuild:
            throw std::logic_error("QuotientLadderFix: a rebuild is not a refusal");
        case QuotientLadderAction::RefuseNoRaster:
            fix<<trim<<", or report the term: its matrix is wrong along the basis's weakest direction";
            break;
        case QuotientLadderAction::RefuseStated:
            fix<<"raise "<<c.key<<" (stated x "<<c.xHad<<"; the ladder's cap is x "<<c.xCap<<"), or state an accuracy "
                 "target and let the run choose the rasters";
            break;
        case QuotientLadderAction::RefuseStalled:
        case QuotientLadderAction::RefuseAtCap:
            fix<<(v.action==QuotientLadderAction::RefuseStalled ? "(the last rung did not halve the excess: the raster is no longer the term's error) " : "")
               <<"tighten the term's routing tolerances (for V_long solid.tolerances.vlocEps, here "<<c.vlocEps
               <<", and the quadrature floor's solid.tolerances.pairRoutingEps, here "<<c.pairRoutingEps<<"), or "<<trim
               <<": the term is still outside at the ladder's cap x "<<c.xCap<<" (lambda_min "<<c.lambdaMin<<"), so a finer raster does not cure it";
            break;
    }
    return fix.str();
}

} // namespace qchem::policy
