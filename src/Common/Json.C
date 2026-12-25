//! \file Common/Json.C
//! \brief qchem.Json: nlohmann/json's header in exactly one BMI, and the names the project uses exported.
module;
#include <nlohmann/json.hpp>

//! \brief qchem.Json: nlohmann/json, compiled into one module, with the names the project uses exported.
//! \ingroup qcCommon
//!
//! Import this instead of including \c <nlohmann/json.hpp>.  The run report's alias \c qchem::report::json is \c nlohmann::ordered_json
//! (keys keep insertion order).
//!
//! \anchor Json_usage
//! \par Usage
//! \code
//! import qchem.Json;
//! nlohmann::json j = nlohmann::json::parse(std::ifstream("deck.json"));
//! double ecut = j.value("ecut", 40.0);
//! j["result"] = {{"Etot", -76.02}, {"converged", true}};
//! std::cout << j.dump(2) << "\n";
//! \endcode
//!
//! \par Why one module
//! json is header-only templates, so every module interface that included it absorbed about 30 MB into its BMI.  Here the header sits in
//! exactly one BMI and the names are exported (the \c qchem.Blaze.Core pattern).  When upstream's \c nlohmann.json module stops being
//! experimental this file becomes <tt>export import nlohmann.json;</tt>.  Not fixed here: json's template instantiation cost in a TU
//! that uses it.
export module qchem.Json;

export namespace nlohmann
{
    using nlohmann::basic_json;
    using nlohmann::json;
    using nlohmann::ordered_json;
    using nlohmann::ordered_map;
    using nlohmann::adl_serializer;
    using nlohmann::json_pointer;
    using nlohmann::to_string;
    // operator<< / operator>> are hidden friends of basic_json: found by ADL, nothing to export.
}
// Structured bindings over json::items() (`for (auto& [k,v] : j.items())`) call get<N>(iteration_proxy_value) by ADL in
// nlohmann::detail; a non-exported global-fragment function is not visible to an importer's ADL, so export it.
export namespace nlohmann::detail
{
    using nlohmann::detail::get;
}
