// File: AD/AD.C  NoGradient: the reason a function gives when it has no derivative.

//! \brief qchem.AD: \c NoGradient, the reason a function gives when it has no derivative to return.
//! \ingroup qcAD
//!
//! The force on an atom is a sum over many terms, and each term is made of integrals over some family of basis functions.  Not every family can give every derivative.
//! A function that cannot must say so, because a zero in its place would be a wrong force that looks right.  So a function that returns derivatives returns a
//! \c qchem::Outcome: the derivatives, or a \c NoGradient that says why there are none.
//!
//! The derivatives themselves come from \ref ADJet_usage "qchem.AD.Jet" or \ref ADEnzyme_usage "qchem.AD.Enzyme".
//!
//! \anchor AD_usage
//! \par Usage
//! \include AD/examples/NoGradient.C
export module qchem.AD;
import std.compat;

export namespace qchem::AD
{

//! \brief Why there is no derivative: see \ref AD_usage "qchem.AD".
struct NoGradient
{
    std::string why;   //!< the reason, as a sentence: "LAPW gives no overlap pullback yet"
};

} // namespace qchem::AD
