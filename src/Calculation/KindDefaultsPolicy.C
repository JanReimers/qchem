// File: Calculation/KindDefaultsPolicy.C  Policy KindDefaults: an unstated option takes its structure KIND's default, and says so.
//! \file Calculation/KindDefaultsPolicy.C
//! \brief Policy KindDefaults: an unstated option takes its structure KIND's default, and says so.
//! \ingroup qchem
//
// One options tree (RunOptions, V-FACADE-PARITY P0) serves the atom, the molecule and the solid, but some defaults differ by kind (model:
// atom HF, molecule PBE0, solid LDA; pp; ortho; the XC mesh).  Each kind's Options function (AtomOptions, MoleculeOptions, SolidOptions)
// is the ONE place its defaults are filled.  Until 2026-12-03 only the molecule's model filed a row (DefaultModel); the atom and the solid
// filled silently (OOD-SOLID-Cleanup G4 "Per-kind defaults: harmonize where the physics allows", item 1).  Now every kind files ONE
// KindDefaults row naming each key it filled, its value, and why the kind differs -- so a reader sees, in the run report, every default a
// run took that it did not state.  No row when the caller stated everything.
export module qchem.KindDefaultsPolicy;
import std.compat;

export namespace qchem::policy
{

//! One default a kind filled: the RunOptions key, the value it took (as a deck would spell it), and why this kind's default is what it is.
struct KindDefault { std::string key, value, why; };

//! \brief POLICY KindDefaults: file one Choose row at the report cursor listing \a filled, the defaults \a kind ("atom", "molecule",
//! "solid") gave the keys its caller left unstated.  Files nothing when \a filled is empty.
void ReportKindDefaults(const std::string& kind, const std::vector<KindDefault>& filled);

} // namespace qchem::policy
