// File: Common/ParseNumber.C  A number read from text: a finite number, or a refusal, never a NaN.
module;

//! \brief qchem.ParseNumber: the door a number takes from a text file or a command line into the library.
//! \ingroup qcCommon
//!
//! \c std::stod, \c std::strtod and (under libc++) \c operator>> all read the words "nan" and "inf" as numbers.  A NaN that enters that way
//! passes silently through every sum and product: the NaN trap (doc/Records/FPTrap.md) fires where a NaN is MADE or compared, far from the
//! file that held it.  So a reader of text parses through here and refuses by name.  A JSON file needs none of this: JSON has no NaN.
//!
//! \anchor ParseNumber_usage
//! \par Usage
//! \include Common/examples/ParseNumber.C
export module qchem.ParseNumber;
import std.compat;

export namespace qchem
{
//! The number \a text spells, when the whole of it is one FINITE number; empty for anything else ("nan", "inf", "1e999", "1.5x", "").
std::optional<double> ParseNumber(const std::string& text);
//! The same for a value someone STATED (a command-line flag, a file's field): THROWS std::invalid_argument naming \a what and the text.
double StatedNumber(const std::string& text, const std::string& what);
}
