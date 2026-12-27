// File: Common/Diagnostics.C  ONE place for every diagnostic switch.
//
// HISTORY (D-ENV step 2, ruled 2026-10-03).  Before this module each switch was its own getenv("GPW_...") in the leaf that used it: 22 of
// them, with three readings of "set" (presence, !=0, a numeric argument) and no list anywhere, so a mistyped name silently did nothing.
// Each id keeps its old environment name as a legacy alias, so no banked recipe broke.

//! \brief qchem.Diagnostics: one registry of print-only switches, read from the environment variable QCHEM_DIAGNOSTICS.
//! \ingroup qcCommon
//!
//! A diagnostic prints or records something, and never changes a number: a trace, a census, a dump.
//!
//!     QCHEM_DIAGNOSTICS=dm_rank,rss_trace,mesh_ortho=4        a comma-separated list of `id` or `id=value`
//!     QCHEM_DIAGNOSTICS=list                                   prints every id, its old name and what it does
//!
//! \anchor Diagnostics_usage
//! \par Usage
//! \include Common/examples/Diagnostics.C
//!
//! \par Good to know
//! - An unknown id in QCHEM_DIAGNOSTICS prints a warning naming the closest ones.
//! - Some ids have an older environment name that still works.  It is on when set to anything but "0", and its value is the argument.
//! - The switches are read once, at first use, and are global: a trace deep in the code needs no flag passed down to it.  That is safe
//!   only because nothing computed depends on them.  A switch that changes a number is an option of the run, not a diagnostic.
export module qchem.Diagnostics;
import std.compat;

//! \namespace qchem::Diagnostics
//! \brief The one registry of diagnostic switches: `QCHEM_DIAGNOSTICS=id[=value],...`, legacy aliases, typo warning.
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
