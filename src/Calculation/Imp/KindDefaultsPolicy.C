// File: Calculation/Imp/KindDefaultsPolicy.C  Policy KindDefaults: an unstated option takes its structure KIND's default, and says so.
module qchem.KindDefaultsPolicy;
import std.compat;
import qchem.Policy;
import qchem.Reporting;

namespace qchem::policy
{

void ReportKindDefaults(const std::string& kind, const std::vector<KindDefault>& filled)
{
    if (filled.empty()) return;
    std::string keys, reason;
    report::json detail=report::json::object();
    for (const KindDefault& d : filled)
    {
        keys  +=(keys.empty()   ? "" : ", ")+d.key+" "+d.value;
        reason+=(reason.empty() ? "" : "; ")+d.key+": "+d.why;
        detail[d.key]={{"value",d.value},{"why",d.why}};
    }
    Report("KindDefaults", "unstated, a "+kind+"'s defaults: "+keys, Verdict::Choose, reason, std::nullopt, detail);
}

} // namespace qchem::policy
