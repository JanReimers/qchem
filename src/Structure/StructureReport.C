// File: Structure/StructureReport.C  A structure's facts in the run report.
//! \file Structure/StructureReport.C
//! \brief qchem.Structure.Report: \c ReportStructure, a structure's atoms and cell written into the run report.
//! \ingroup qcStructure
export module qchem.Structure.Report;
import std.compat;
export import qchem.Structure;

export namespace qchem
{
//! \brief Write \a st into the run report, ONE LEVEL IN to the caller's open scope (the facade's \c structure section): \c nAtoms;
//! \c atoms, one row a site in atom-index order (element, Cartesian x, y, z in bohr, net charge); and for a periodic cell \c cell (the
//! angles, the volume, and \c vectors: a row for each lattice vector, its length and components).  Inert when no run is open.
//!
//! \a coreChargeOf: the charge a pseudopotential run ADDED to each site (\f$Z-Z_\mathrm{ion}\f$, \c Structure::AddNetCharges), taken off
//! again, so \c netCharge is the ion the user stated: 0 for a neutral atom under a pseudopotential.  Absent = nothing was added.
//!
//! \par Usage
//! \code
//! const report::Section here("structure");   // the caller names the context
//! ReportStructure(st);
//! \endcode
void ReportStructure(const Structure& st, const std::function<double(int Z)>& coreChargeOf={});
}
