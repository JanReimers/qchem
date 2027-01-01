// File: Symmetry/Atom/AngularCoupling.C  The angular factors of the repulsion between two levels of an atom.
//
// They came from the radial basis sets, where each evaluator derived from a class that held l and m_l, or kappa and m_j (doc/IrrepDesign.md section 3).  Nothing in them knows a
// radial function.  The labels' names change with step I4 of that plan; then these take an Irrep.

//! \brief qchem.Symmetry.Atom.AngularCoupling: the angular factors of the repulsion between two levels of an atom.
//! \ingroup qcSymmetry
//!
//! The repulsion between an electron in one level of an atom and an electron in another is a short sum over multipoles,
//! \f[ J=\sum_k A_k\,R^k ,\f]
//! where \f$R^k\f$ holds the radial functions and \f$A_k\f$ only the symmetry of the two levels.  The functions of this module give \f$A_0\f$ to \f$A_{10}\f$, for the direct and for the
//! exchange term.  A basis of Slater functions, Gaussians or splines uses the same ones.
//!
//! \par What is averaged
//! A label without a list of \f$m_l\f$ or \f$m_j\f$ stands for the whole level, and the factor is the mean over it.  When both labels list theirs, the factor is the mean over
//! the pairs of listed states.
//!
//! \par Normalization
//! The radial functions are normalized to \f$4\pi\int r^2R^2\,dr=1\f$, so every factor holds \f$(4\pi)^2\f$.
//!
//! \anchor SymmetryAngularCoupling_usage
//! \par Usage
//! \include Symmetry/examples/AngularCoupling.C
export module qchem.Symmetry.Atom.AngularCoupling;
export import qchem.Symmetry;   // the labels
export import qchem.Types;      // rvec11_t

export namespace qchem::Symmetry::Atom
{

//! \brief \f$A_k\f$ of the repulsion between the densities of two levels.
//!
//! Both labels must be relativistic or both not: a mixture throws \c qchem::FaceMissing.  Throws \c std::out_of_range for \f$l>4\f$.
rvec11_t DirectCoupling  (const Symmetry& a, const Symmetry& c);
//! \brief \f$A_k\f$ of the exchange between two levels.  Throws as \c DirectCoupling does.
//!
//! \warning For two relativistic labels that both list their \f$m_j\f$ the result is right only between s levels.
// The defect: OpenWork section 3, "The exchange of an OPEN Dirac level is wrong"; it goes with step I5 of doc/IrrepDesign.md.
rvec11_t ExchangeCoupling(const Symmetry& a, const Symmetry& b);

//! Throws \c std::out_of_range when the factors of \a a are not available, which is for \f$l>4\f$.
void RequireCoupling(const Symmetry& a);

} // namespace
