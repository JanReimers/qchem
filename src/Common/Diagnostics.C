//! \file Common/Diagnostics.C
//! \brief ONE place for every diagnostic switch (D-ENV step 2, ruled 2026-10-03).

//! \brief qchem.Diagnostics: one registry of print-only switches, read from QCHEM_DIAGNOSTICS.
//! \ingroup qcCommon
//!
//! \anchor Diagnostics_usage
//! \par Usage
//! \code
//! import qchem.Diagnostics;
//! // In a leaf: print a trace only when the user asked for it (QCHEM_DIAGNOSTICS=nl_per_l).
//! if (qchem::Diagnostics::Enabled("nl_per_l")) std::cout << "  [nl] l=" << l << " E=" << e << "\n";
//! // A diagnostic with an argument (QCHEM_DIAGNOSTICS=mesh_ortho=4):
//! if (auto v = qchem::Diagnostics::Value("mesh_ortho")) depth = std::stoi(*v);
//! // In a test: switch one on for this scope only.
//! qchem::Diagnostics::Scoped on("group");
//! \endcode
//!
//! \par Design
//! A DIAGNOSTIC prints or records something and NEVER changes a number: a trace, a census, a dump.  Before this module
//! each lived as its own `getenv("GPW_...")` in the leaf that used it -- 22 of them, with three different readings of
//! "set" (presence, `!=0`, a numeric argument) and no list anywhere, so a mistyped name silently did nothing.  Now:
//!
//!     QCHEM_DIAGNOSTICS=dm_rank,rss_trace,mesh_ortho=4        one variable, a comma list of `id` or `id=value`
//!     QCHEM_DIAGNOSTICS=list                                   print the registry (id, legacy name, what it does)
//!
//! and each id keeps its OLD environment name as a LEGACY ALIAS (GPW_DM_RANK=1 still works), so no banked recipe breaks.
//! An unknown id in QCHEM_DIAGNOSTICS is a WARNING naming the closest ids -- the typo catch the scattered getenvs could
//! not give.  A legacy alias is ON when set to anything but "0"; its value (e.g. GPW_MESH_ORTHO=4) is the diagnostic's
//! argument.
//!
//! ⚠ A GLOBAL, ON PURPOSE.  A trace in a leaf function must not need a flag threaded through every constructor, and the
//! usual case against globals (hidden coupling in BEHAVIOUR) does not apply: nothing computed may depend on a diagnostic.
//! That is the rule that keeps it honest -- if a switch changes a number it is a TYPED OPTION or an A/B hatch, not a
//! diagnostic.  Read once at first use; \c Scoped overrides one id for a test (single-threaded; restore on destruction).
export module qchem.Diagnostics;
import std.compat;

//! \namespace qchem::Diagnostics
//! \brief The one registry of diagnostic switches: `QCHEM_DIAGNOSTICS=id[=value],...`, legacy aliases, typo warning (D-ENV step 2).
//! A diagnostic prints or records something and never changes a number; the rules are on the module page (\ref Diagnostics_usage "qchem.Diagnostics").
export namespace qchem::Diagnostics
{

//! \brief Is diagnostic \a id switched on (QCHEM_DIAGNOSTICS, its legacy environment alias, or a test's \c Scoped)?
//! \a id must be a registered id -- an unregistered one THROWS (a typo in SOURCE is a bug, not a quiet "off").
bool Enabled(const std::string& id);

//! \brief The argument of an enabled diagnostic ("1" when it was just switched on; "4" for \c mesh_ortho=4 or GPW_MESH_ORTHO=4),
//! or nullopt when it is off.
std::optional<std::string> Value(const std::string& id);

//! \brief One registered diagnostic: its id, its legacy environment name, and a one-line description.
struct Entry { std::string id, legacyEnv, what; };
//! \brief Every registered diagnostic (\c Describe prints it; exported for its unit test).
const std::vector<Entry>& Registry();
//! \brief Print the registry (id, legacy name, description) -- what `QCHEM_DIAGNOSTICS=list` shows.
void Describe(std::ostream& os);

//! \brief The pure parse of a QCHEM_DIAGNOSTICS string: id -> value ("1" when no `=`); ids not in the registry are returned in
//! \a unknown.  A function of its argument so it is unit-testable.
std::map<std::string,std::string> ParseList(const std::string& list, std::vector<std::string>& unknown);

//! \brief TEST ONLY: force \a id on (with \a value) for this object's lifetime, then restore.  Single-threaded.
//!
//! \ref Diagnostics_usage "Sample"
class Scoped
{
public:
    Scoped(const std::string& id, const std::string& value="1");
    ~Scoped();
    Scoped(const Scoped&)=delete; Scoped& operator=(const Scoped&)=delete;
private:
    std::string itsId;
    std::optional<std::string> itsPrev;
};

} // namespace qchem::Diagnostics
