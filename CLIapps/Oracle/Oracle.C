//! \file CLIapps/Oracle/Oracle.C
//! \brief The oracle printers shared by the test harness (ITMain) and scfrun: a computed energy against a reference, printed and returned.
//!
//! They wrap qchem.PeriodicTable's reference energies (Saito HF, NIST DFT, Dirac DHF), which stay in qcCommon as data.  The printers
//! moved out of PeriodicTable (user ruling 2026-12-22: "move them to the test harness plus a command-line helper"), which takes the
//! run report out of the data table's imports.  One library, linked by ITMain and scfrun, so the two never keep two copies (the
//! qcRunControlOS shape).  Front-end code only: libqchem never links it.
export module qchem.Oracle;
import std.compat;

export namespace qchem
{
//! Signed relative error (Eref - E)/Eref of a computed energy E against the reference Eref.  Prints a human %/ppm/ppb/ppt line to
//! std::cout unless \a quiet.  Callers bound fabs of the return.
double RelativeError(double E, double Eref, bool quiet = false);

//! Z-keyed oracle checks: E against element Z's stored reference.  Each returns the SIGNED relative error (callers bound fabs of it).
double RelativeHFError (double E, int Z, bool quiet = false);   //!< vs Saito's HF total
double RelativeDFTError(double E, int Z, bool quiet = false);   //!< vs NIST's LDA total
double RelativeDHFError(double E, int Z, bool quiet = false);   //!< vs the Dirac-Hartree-Fock total
}
