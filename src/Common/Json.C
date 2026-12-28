// File: Common/Json.C  nlohmann/json's header in exactly one BMI, and the names the project uses exported.
//
// WHY ONE MODULE.  json is header-only templates, so every module interface that included it absorbed about 30 MB into its BMI.  Here the
// header sits in one BMI and the names are exported (the qchem.Blaze.Internal.Core pattern).  When upstream's nlohmann.json module stops being
// experimental this file becomes `export import nlohmann.json;`.  Not fixed here: json's template instantiation cost in a TU that uses it.
module;
#include <nlohmann/json.hpp>

//! \brief qchem.Json: the nlohmann/json library as a module.
//! \ingroup qcCommon
//!
//! Import this instead of including \c <nlohmann/json.hpp>: the header is large, and here it is compiled once.  The types keep their own
//! names, \c nlohmann::json and \c nlohmann::ordered_json (its keys keep the order they were added in).  The library's manual is at
//! https://json.nlohmann.me.
//!
//! \anchor Json_usage
//! \par Usage
//! \include Common/examples/Json.C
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
