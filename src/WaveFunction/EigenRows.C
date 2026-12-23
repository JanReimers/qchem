//! \file WaveFunction/EigenRows.C
//! \ingroup qcWaveFunction
//! \brief The ROWS of the eigenvalue/occupation level tables, as pure values (D10).
//!
//! WHY THIS EXISTS.  `DisplayEigen` used to build each row and render it in ONE pass, so nothing about a row
//! was assertable -- and "printing those tables has been a constant source of bugs" (user, 2026-08-10).  The
//! bug list is the evidence: doubly-empty levels dropped BELOW the frontier, `setprecision(0)` rounding a
//! smeared 0.996 to "1/1", and an ABSENT channel's energy filled from the other channel (a row that read as a
//! hole, with the exchange splitting printing exactly 0.00000000).  Every one is a property of the ROWS; every
//! one was found by reading a run log.  These builders take the \c EnergyLevels and return the cell strings a
//! reader sees, so the next one is a unit test (src/WaveFunction/tests/EigenRowsUT.C).  The renderer
//! (tBlocked_WF::DisplayEigen*) only draws them.
//!
//! Polarized rows PAIR the two channels' levels by rank in energy within a (symmetry label, degeneracy) class, not by
//! \c n: \c n indexes a DEGENERATE GROUP, and the exchange splitting reorders levels between the channels (D10's
//! remainder, closed 2026-12-07).
export module qchem.WaveFunction.EigenRows;
import std.compat;
export import qchem.EnergyLevel;     // EnergyLevels, EnergyLevel, Orbital_QNs

export namespace qchem::WaveFunction
{

//! \brief One row of the UNPOLARIZED table: occupation/degeneracy, energy, "<n><symmetry>"; \c l colours the row.
struct EigenRow
{
    std::string occ, e, label;
    size_t      l=0;
};

//! \brief One row of the POLARIZED table.  A channel that does not carry the level prints "--" in every one of its
//! cells and contributes no splitting -- ABSENT IS NOT EMPTY.  \c dnDim is true when the down channel is empty or
//! absent (the renderer greys it).
struct PolarizedEigenRow
{
    std::string occUp, eUp, label, occDn, eDn, dE;
    size_t      l=0;
    bool        dnDim=false;
};

//! \brief The unpolarized rows of \a els: every level up to the HIGHEST OCCUPIED one (never stopping short of it -- a
//! MOM-pinned run can leave a level empty BELOW an occupied one, and that hole is the row a reader needs), then
//! the first empty level past it ends the table.  Stops by OCCUPATION, not by the sign of the energy.
std::vector<EigenRow> UnpolarizedEigenRows(const Orbitals::EnergyLevels& els);

//! \brief The polarized rows of the per-channel levels \a up and \a dn.  A level of one channel pairs with the level of
//! the other that has the same symmetry label and degeneracy and the same rank in energy among those; an unpaired
//! level (a degeneracy only one channel has) prints "--" opposite.  Rows are in order of the pair's lower energy.  A doubly-empty level is dropped only when it sits
//! ABOVE the highest occupied energy over both channels.
std::vector<PolarizedEigenRow> PolarizedEigenRows(const Orbitals::EnergyLevels& up, const Orbitals::EnergyLevels& dn);

//! \brief "n/deg" with the occupation as an integer when it is one (gapped insulator) and with two decimals otherwise
//! (Fermi-smeared) -- a smeared 0.996 must NOT print as "1/1".
std::string OccupationCell(double occ, int degen);

} // namespace qchem::WaveFunction
