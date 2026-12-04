// File: Calculation/Imp/Policy.C  The policy rows' reader (the writer is inline in the interface).
module qchem.Policy;
import std.compat;
import qchem.Reporting;

namespace qchem::policy
{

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
                    for (const auto& r : it.value()) if (name.empty() || r.value("name","")==name) out.push_back(r);
                self(it.value());
            }
        else if (x.is_array()) for (const auto& y : x) self(y);
    };
    walk(run);
    return out;
}

} // namespace qchem::policy
