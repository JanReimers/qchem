// File: AutoDiff/AutoDiff.C  NoGradient: the reason a function gives when it has no derivative.

//! \brief qchem.AutoDiff: \c NoGradient, the reason a function gives when it has no derivative to return.
//! \ingroup qcAutoDiff
//!
//! The force on an atom is a sum over many terms, and each term is made of integrals over some family of basis functions.  Not every family can give every derivative.
//! A function that cannot must say so, because a zero in its place would be a wrong force that looks right.  So a function that returns derivatives returns a
//! \c qchem::Outcome: the derivatives, or a \c NoGradient that says why there are none.
//!
//! The derivatives themselves come from \ref AutoDiffJet_usage "qchem.AutoDiff.Jet" or \ref AutoDiffEnzyme_usage "qchem.AutoDiff.Enzyme".
//!
//! \anchor AutoDiff_usage
//! \par Usage
//! \include AutoDiff/examples/NoGradient.C
export module qchem.AutoDiff;
import std.compat;

export namespace qchem::AutoDiff
{

//! \brief Why there is no derivative: see \ref AutoDiff_usage "qchem.AutoDiff".
struct NoGradient
{
    std::string why;   //!< the reason, as a sentence: "LAPW gives no overlap pullback yet"
};

} // namespace qchem::AutoDiff
