// File: Json.C  The ONE owner of nlohmann/json's header (module qchem.Json).
//! \file
//! \brief qchem.Json: nlohmann/json's header in exactly one BMI, and the names the code uses exported.
//
// json is header-only templates, so every module interface that #included it absorbed ~28-32 MB of it into its BMI (Deck,
// AtomCalculation, RunOptions, SetupDecisions, Reporting ... were the biggest BMIs after Blaze; laneG-json-module-options.md
// §2).  Here the header sits in exactly one BMI and the names the code uses are EXPORTED -- the qchem.Blaze.Core pattern
// (BlazeCore.C), which is libc++'s std.cppm pattern: a client never depends on reaching a declaration through another
// module's global-module fragment.  Plain (non-module) TUs and the three json_fwd.hpp interfaces stay textual; declarations
// merge with this module's definitions.
//
// When upstream's `nlohmann.json` module is released and no longer experimental, this file becomes `export import nlohmann.json;`
// (option C of the options note).  What this module does NOT fix: json's template INSTANTIATION cost in a TU that uses it
// (Deck.C's ~50 s) -- that needs a non-template seam, measured separately.
module;
#include <nlohmann/json.hpp>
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
