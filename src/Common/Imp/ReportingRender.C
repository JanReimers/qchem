// File: Common/Imp/ReportingRender.C  Implementation of qchem.Reporting.Render: the ONE generic console renderer and its format hints.
//
//   Moved verbatim out of Imp/Reporting.C (the Reporting split R3, doc/ReportingSplitDesign.md).  The renderer infers layout from structure:
//   it walks a json subtree and, per node, chooses key/value table | multi-column table | indented tree -- no section ever names its own
//   layout.
module;
#include "tabulate/table.hpp"

module qchem.Reporting.Render;
import std.compat;
import qchem.Strings;   // MeasureDisplayWidth: the tables measure display width, not bytes
import qchem.Json;      // nlohmann::ordered_json
import qchem.Timing;    // Timed: the renderer charges its tabulate time to a bucket

using namespace tabulate;

namespace qchem::report {

//============================================================================
// Scalar formatting -- a json leaf + its field's FormatHint -> a display string.
// Precision comes from the hint; the unit is appended for key/value leaves (table
// columns carry the unit in the header instead -- see renderTable).
//============================================================================
namespace {

struct FormatHint { std::string unit; int precision = 6; bool fixed = false; };  //!< fixed => decimal places, not sig-figs

bool isScalar(const json& v)                       // primitive leaf, or a flat list of them
{
    if (v.is_primitive()) return true;
    if (v.is_array())
        for (const auto& e : v) if (!e.is_primitive()) return false;
    return v.is_array();                            // empty array counts as a (trivial) scalar list
}

std::string fmtOne(const json& v, const FormatHint& h)
{
    if (v.is_null())            return "-";
    if (v.is_string())          return v.get<std::string>();
    if (v.is_boolean())         return v.get<bool>() ? "true" : "false";
    if (v.is_number_integer())  return std::to_string(v.get<long long>());
    if (v.is_number_unsigned()) return std::to_string(v.get<unsigned long long>());
    if (v.is_number_float())
    {
        std::ostringstream ss;
        if (h.fixed) ss << std::fixed;                     // decimal places (percentages, MB) vs sig-figs
        ss << std::setprecision(h.precision > 0 ? h.precision : 6) << v.get<double>();
        return ss.str();
    }
    return v.dump();
}

// THE UNITS A NODE CARRIES (R4, user ruling 2026-12-23 "Carried with value"): the writer filed them in the node's sidecar (Set with a
// Unit, AddUnit); a field without one takes the generic default, 6 significant figures and no unit.  The leaf names no field.
using Hints = std::map<std::string, FormatHint>;
void addHints(const json& node, Hints& h)
{
    if (!node.is_object() || !node.contains(kUnitsKey)) return;
    for (const auto& [k, u] : node.at(kUnitsKey).items())
        h[k] = FormatHint{ u.value("unit", std::string()), u.value("precision", 6), u.value("fixed", false) };
}
FormatHint hintIn(const Hints& h, const std::string& field)
{
    const auto it = h.find(field);
    return it != h.end() ? it->second : FormatHint{};
}

std::string fmtScalar(const std::string& field, const json& v, bool withUnit, const Hints& hints)
{
    const FormatHint h = hintIn(hints, field);
    if (v.is_array())                               // flat list -> "a, b, c"
    {
        std::string s;
        for (std::size_t i = 0; i < v.size(); ++i) { if (i) s += ", "; s += fmtOne(v[i], h); }
        return s;
    }
    std::string s = fmtOne(v, h);
    if (withUnit && !h.unit.empty() && (v.is_number())) s += " " + h.unit;
    return s;
}

//============================================================================
// The generic renderer.  renderNode dispatches; renderKeyValue / renderTable do the
// two table shapes; deeper nesting recurses with indent (the "tree").
//============================================================================

std::string pad(int indent) { return std::string(std::size_t(indent) * 2, ' '); }

// A two-column key/value table (the degenerate depth-1 layout: an object of scalars).
void renderKeyValue(const std::vector<std::pair<std::string, const json*>>& rows,
                    std::ostream& os, int indent, const Hints& hints)
{
    Table t;
    for (const auto& [k, v] : rows)
        t.add_row(Table::Row_t{ k, fmtScalar(k, *v, /*withUnit*/ true, hints) });
    t.format().hide_border();                       // key/value reads better without a grid
    MeasureDisplayWidth(t);   // DISPLAY width where a cell holds UTF-8 (ΔE/E is one column a character); the byte count elsewhere
    // Named so a run's console cost is visible beside its physics (the molecular cost census, 2026-12-05: tabulate's old width probe
    // swapped the GLOBAL locale twice a cell, ~40% of a sub-second H2O HF run; the probe is ours now, cmake/tabulate-override).
    std::istringstream in([&]{ Timed timed("report: console table render (tabulate)"); return t.str(); }());
    for (std::string line; std::getline(in, line); ) os << pad(indent) << line << "\n";
}

// A multi-column table: an array of uniform objects (>=2 rows).  Columns are the
// union of keys in first-seen order; the unit (if any) rides in the header.
void renderTable(const json& arr, std::ostream& os, int indent)
{
    std::vector<std::string> cols;
    Hints hints;                                    // every row's sidecar: a column takes the unit its rows carry
    for (const auto& row : arr)
    {
        addHints(row, hints);
        for (auto it = row.begin(); it != row.end(); ++it)
            if (it.key() != kUnitsKey && std::find(cols.begin(), cols.end(), it.key()) == cols.end()) cols.push_back(it.key());
    }

    Table t;
    Table::Row_t header;
    for (const auto& c : cols)
    {
        const FormatHint h = hintIn(hints, c);
        header.push_back(h.unit.empty() ? c : c + " (" + h.unit + ")");
    }
    t.add_row(header);

    for (const auto& row : arr)
    {
        Table::Row_t cells;
        for (const auto& c : cols)
            cells.push_back(row.contains(c) ? fmtScalar(c, row.at(c), /*withUnit*/ false, hints) : "-");
        t.add_row(cells);
    }
    t.row(0).format().font_style({ FontStyle::bold });
    // Inter-row rules: if the LEADING column repeats down the table (a GROUPED table -- e.g. scf.basisUsage.usage,
    // many s rows then many p rows) keep a rule only BETWEEN groups (leading value changes) and none within,
    // so each group reads as one block.  If the leading column is all-distinct (e.g. perIrrep, one row per
    // irrep) drop every inter-row rule for a compact list.  Row 1's top (the header rule) is always kept.
    const std::string key0 = cols.empty() ? std::string() : cols.front();
    auto lead = [&](std::size_t r) -> std::string {                        // leading-column value of arr row r
        return arr[r].contains(key0) ? fmtScalar(key0, arr[r].at(key0), false, hints) : std::string();
    };
    bool grouped = false;
    for (std::size_t r = 1; r < arr.size(); ++r) if (lead(r) == lead(r - 1)) { grouped = true; break; }
    for (std::size_t i = 2; i <= arr.size(); ++i)                          // tabulate row i == arr row i-1
    {
        const bool groupBoundary = grouped && lead(i - 1) != lead(i - 2);
        if (!groupBoundary) t.row(i).format().hide_border_top();           // rule only at a group boundary
    }

    MeasureDisplayWidth(t);   // DISPLAY width where a cell holds UTF-8 (Δρ is one column a character); the byte count elsewhere
    // Named so a run's console cost is visible beside its physics (the molecular cost census, 2026-12-05: tabulate's old width probe
    // swapped the GLOBAL locale twice a cell, ~40% of a sub-second H2O HF run; the probe is ours now, cmake/tabulate-override).
    std::istringstream in([&]{ Timed timed("report: console table render (tabulate)"); return t.str(); }());
    for (std::string line; std::getline(in, line); ) os << pad(indent) << line << "\n";
}

// The field/section -> min console-detail map the RenderConsole skeleton anticipated: a few blocks are
// ALWAYS in the json but render only at higher verbosity (the raw basis-usage tuning data -- a consumer like
// valgen renders a friendlier joined view at Normal; a facade's result, which its own console line already says).  Unknown keys => Terse (shown at every level).
Detail keyMinDetail(const std::string& key)
{
    if (key == "exponents" || key == "usage" || key == "result") return Detail::Verbose;
    return Detail::Terse;
}

void renderNode(const json& node, std::ostream& os, int indent, Detail d)
{
    if (node.is_array())
    {
        // Array of >=2 uniform objects -> table; a single object (or empty) reads
        // better as a tree; a flat scalar list is one key/value-ish line.
        const bool objRows = !node.empty() &&
            std::all_of(node.begin(), node.end(), [](const json& e){ return e.is_object(); });
        if (objRows && node.size() >= 2) { renderTable(node, os, indent); return; }
        if (objRows)                                                     // single-row -> tree
        {
            for (const auto& e : node) renderNode(e, os, indent, d);
            return;
        }
        if (isScalar(node)) { os << pad(indent) << fmtScalar("", node, true, {}) << "\n"; return; }
        for (const auto& e : node) renderNode(e, os, indent, d);         // ragged array -> recurse
        return;
    }

    if (node.is_object())
    {
        // Split scalar members (a key/value block) from container members (headed sub-nodes), skipping any
        // member gated above the current detail level.  Insertion order is preserved (ordered_json).
        std::vector<std::pair<std::string, const json*>> scalars;
        std::vector<std::pair<std::string, const json*>> containers;
        Hints hints;
        addHints(node, hints);
        for (auto it = node.begin(); it != node.end(); ++it)
        {
            if (it.key() == kUnitsKey) continue;                         // the units sidecar: read above, never printed
            if ((int)keyMinDetail(it.key()) > (int)d) continue;          // Verbose-only block, below threshold
            (isScalar(it.value()) ? scalars : containers).emplace_back(it.key(), &it.value());
        }

        if (!scalars.empty()) renderKeyValue(scalars, os, indent, hints);
        for (const auto& [k, v] : containers)
        {
            if (v->empty()) continue;                                    // skip empty sections
            os << pad(indent) << k << ":\n";
            renderNode(*v, os, indent + 1, d);
        }
        return;
    }

    os << pad(indent) << fmtScalar("", node, true, {}) << "\n";          // bare scalar
}

} // anonymous namespace

void RenderConsole(const json& node, std::ostream& os, Detail d)
{
    renderNode(node, os, 0, d);                                          // d gates the field->min-level map
}

std::string RenderJson(const json& node) { return node.dump(2); }

namespace
{
//! \a cell right-justified under \a title.  12 columns hold any number at 6 significant figures.
std::string TextCell(const std::string& title, const std::string& cell)
{
    auto columns=[](const std::string& s) {return (std::size_t)std::ranges::count_if(s, [](char c){return (static_cast<unsigned char>(c) & 0xC0)!=0x80;});};   // UTF-8 leading bytes
    const std::size_t width=std::max<std::size_t>(12, columns(title)), have=columns(cell);
    return std::string(width>have ? width-have : 0, ' ')+cell+"  ";
}
std::string TextLine(const json& row, const std::function<std::string(const std::string&, const json&, const Hints&)>& cell)
{
    Hints hints;
    addHints(row, hints);
    std::string line;
    for (const auto& [key, value] : row.items())
        if (key!=kUnitsKey && isScalar(value)) line+=cell(key, value, hints);
    line.erase(line.find_last_not_of(' ')+1);
    return line;
}
std::string TextTitle(const std::string& key, const Hints& hints)
{
    const FormatHint h=hintIn(hints, key);
    return h.unit.empty() ? key : key+" ("+h.unit+")";
}
} // anonymous namespace

std::string TextTitles(const json& row)
{
    return TextLine(row, [](const std::string& k, const json&, const Hints& h){const std::string t=TextTitle(k,h); return TextCell(t,t);});
}
std::string TextRow(const json& row)
{
    return TextLine(row, [](const std::string& k, const json& v, const Hints& h){return TextCell(TextTitle(k,h), fmtScalar(k,v,false,h));});
}



} // namespace qchem::report
