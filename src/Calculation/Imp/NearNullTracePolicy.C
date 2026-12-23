// File: Calculation/Imp/NearNullTracePolicy.C  POLICY NearNullTrace (qchem.NearNullTracePolicy).
module qchem.NearNullTracePolicy;
import std.compat;
import qchem.Policy;
import qchem.Reporting;

namespace qchem::policy
{

std::shared_ptr<const NearNullSubspace> NearNullTrace(const Blocked_LASolver& frames)
{
    auto nn=std::make_shared<const NearNullSubspace>(frames, kNearNullTraceLambda);
    const size_t n=nn->Directions();
    qchem::report::json detail={{"lambdaBelow",kNearNullTraceLambda},{"directions",n}};
    if (n==0)
    {
        Report("NearNullTrace", std::format("no nnW column: no overlap direction below {:.0e}", kNearNullTraceLambda), Verdict::Choose,
               std::format("the nnW column reads a frontier orbital's weight in S's directions below the near-null level {:.0e} (EMPIRICAL "
                           "kNearNullTraceLambda: a matrix error there is amplified over 10^4); this basis has none", kNearNullTraceLambda),
               std::nullopt, detail);
        return nn;
    }
    detail["lambdaMin"]=nn->LambdaMin();
    qchem::report::AddUnit(detail, "lambdaMin", {"",3});   // the display precision travels with the value (Reporting R4)
    Report("NearNullTrace", std::format("nnW column: {} overlap directions below {:.0e}, lambda_min {:.2e}", n, kNearNullTraceLambda,
                                        nn->LambdaMin()), Verdict::Choose,
           std::format("the nnW column is the largest weight, in S's directions below the near-null level {:.0e} (EMPIRICAL kNearNullTraceLambda: "
                       "a matrix error there is amplified over 10^4), of the frontier orbitals (the HOMO and LUMO levels, every hole orbital); its 'n' marks a hole orbital "
                       "with weight over 0.5: suspect the basis (trim by contraction), not the grids", kNearNullTraceLambda),
           std::nullopt, detail);
    return nn;
}

void ReportNoNearNullTrace(const std::string& why)
{
    Report("NearNullTrace", "no nnW column: "+why, Verdict::Choose,
           "the nnW column reads a frontier orbital's weight in S's near-null directions; "+why+", so there is nothing to read",
           std::nullopt, qchem::report::json{{"lambdaBelow",kNearNullTraceLambda},{"directions",0},{"why",why}});
}

} // namespace qchem::policy
