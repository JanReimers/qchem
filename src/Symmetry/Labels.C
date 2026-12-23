//! \file Symmetry/Labels.C
//! \ingroup qcSymmetry
//! \brief The display labels of the angular quantum numbers: l as a spectroscopic letter, j as a half-integer, an occupation count as
//! a superscript.  CHECKED: a value outside what the label can spell throws, where the raw arrays these replace read past their end.
//!
//! Moved from qcCommon's qchem.Strings, beside the quantum numbers they label (user ruling 2026-12-22, "yes move them to qcSymmetry").
//! The spin arrow is \c SpinLabel, beside \c Spin itself (qchem.Symmetry.Spin).
export module qchem.Symmetry.Labels;
import std.compat;

export namespace qchem
{
//! The spectroscopic letter of orbital angular momentum \a l: s p d f g h i k (l = 0..7).  THROWS std::out_of_range outside that.
std::string_view LLabel(int l);
//! A half-integer j written from its double \a twoj (odd, positive): 1 -> "1/2", 3 -> "3/2".  THROWS std::invalid_argument otherwise.
std::string      JLabel(int twoj);
//! \a n >= 0 in superscript digits: 2 -> "²", 10 -> "¹⁰".  THROWS std::out_of_range on a negative \a n.
std::string      Superscript(int n);
}
