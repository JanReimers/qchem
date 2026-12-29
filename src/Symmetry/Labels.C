// File: Symmetry/Labels.C

//! \brief qchem.Symmetry.Labels: quantum numbers as text: \f$l\f$ as a letter, \f$j\f$ as a fraction, an occupation as a superscript.
//! \ingroup qcSymmetry
//!
//! A value that the text cannot spell throws.  The arrow of a spin is \c SpinLabel, beside \c Spin itself (\ref SymmetrySpin_usage "qchem.Symmetry.Spin").
//!
//! \anchor SymmetryLabels_usage
//! \par Usage
//! \include Symmetry/examples/Labels.C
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
