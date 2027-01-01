// File: Calculation/Imp/IntegralEnginePolicy.C  Policy IntegralEngines (the interface says why).
module qchem.IntegralEnginePolicy;
import std.compat;
import qchem.Policy;

namespace qchem::policy
{
using BasisSet::Gaussian::GroupName;

void RequireIntegrals(const std::vector<IntegralNeed>& needs, const std::map<BasisSet::Gaussian::IntegralGroup,std::string>& provided, EngineOrigin origin)
{
    const std::string chosen = origin==EngineOrigin::Stated ? "basis.engine stated" : "no basis.engine stated, so the default";
    std::string has;
    for (const auto& [group, engine] : provided) has+=(has.empty() ? "" : ", ")+GroupName(group)+" ("+engine+")";
    for (const IntegralNeed& need : needs)
        if (!provided.contains(need.group))
            Refuse("IntegralEngines", need.neededBy+" on an integral engine without "+GroupName(need.group)+" integrals",
                   need.neededBy+" needs the "+GroupName(need.group)+" integrals, and this run's engines ("+chosen+") provide only: "+(has.empty() ? "nothing" : has)
                   +" -- To fix this, please state basis.engine MnD, for every group or for this one");

    std::map<std::string,std::set<BasisSet::Gaussian::IntegralGroup>> groupsOf;   // per engine
    for (const IntegralNeed& need : needs) groupsOf[provided.at(need.group)].insert(need.group);
    std::string decided;
    for (const auto& [engine, groups] : groupsOf)
    {
        std::string names;
        for (const auto group : groups) names+=(names.empty() ? "" : ", ")+GroupName(group);
        decided+=(decided.empty() ? "" : "; ")+engine+": "+names;
    }
    Report("IntegralEngines", decided, Verdict::Choose, chosen+(groupsOf.size()==1 ? ": one engine computes every group of integrals this run uses" : ": several engines"));
}

void RequireContractionsFit(const std::vector<IntegralNeed>& needs, const BasisSet::Gaussian::IntegralHandles& integrals, size_t longest, const std::string& basis)
{
    const auto engines=integrals.Engines();
    const auto limits =integrals.MaxPrimitives();
    for (const IntegralNeed& need : needs)
        if (const size_t limit=limits.at(need.group); longest>limit)
            Refuse("IntegralEngines", "a contraction of "+std::to_string(longest)+" primitives in basis "+basis,
                   "the "+GroupName(need.group)+" integrals come from "+engines.at(need.group)+", which takes "+std::to_string(limit)
                   +" primitives in one contraction -- To fix this, please state basis.engine MnD");
}
} // namespace qchem::policy
