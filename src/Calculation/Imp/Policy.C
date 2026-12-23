// File: Calculation/Imp/Policy.C  The policy rows' reader (the writer is inline in the interface).
module qchem.Policy;
import std.compat;
import qchem.Reporting;

namespace qchem::policy
{

std::vector<report::TimingGroup> RunTimingGroups()
{
    return {{"setup:", "SETUP TOTAL (pre-SCF, s)", ""}, {"scf:", "SCF TOTAL (s)", "SCF s/ITERATION"}};
}

namespace
{
//! RENAMED POLICIES: {current name, former name}.  A row filed under either name answers a query for either, so a run record banked
//! before the rename still reads (the GUI's qviz.policyinfo reads rows generically and names no policy; this is for the C++ readers and
//! any script that asks by name).  An entry stays as long as banked records carry the old name.
constexpr std::pair<std::string_view, std::string_view> kRenamed[]=
{
    {"RunRastersAndTablesMemory", "RunRasterMemory"},   // lane B 2026-12-13: it counts the run's XC orbital tables too (92% of CoO2's)
};
bool SameName(std::string_view rowName, std::string_view asked)
{
    if (rowName==asked) return true;
    for (const auto& [now, was] : kRenamed)
        if ((rowName==now || rowName==was) && (asked==now || asked==was)) return true;
    return false;
}
} // namespace

std::vector<qchem::report::json> Rows(const qchem::report::json& run, std::string_view name)
{
    using json=qchem::report::json;
    std::vector<json> out;
    auto walk=[&](this auto&& self, const json& x) -> void
    {
        if (x.is_object())
            for (auto it=x.begin(); it!=x.end(); ++it)
            {
                if (it.key()=="policy" && it.value().is_array())
                    for (const auto& r : it.value()) if (name.empty() || SameName(r.value("name",""), name)) out.push_back(r);
                self(it.value());
            }
        else if (x.is_array()) for (const auto& y : x) self(y);
    };
    walk(run);
    return out;
}

} // namespace qchem::policy
