// File: Symmetry/Atom/Internal/RelAngularIntegrals.C
// Angular coefficients Ak for <LL|LL> relativistic ERIs.
// The large component of spinor (κ,mj) is Σ_{ms} CG(la,mj-ms;½,ms|ja,mj) Y_la^{mj-ms} χ_ms.
// Spin integration reduces each integral to a sum over ms of squared CG weights
// times the corresponding NR angular integral.

//! \brief qchem.Symmetry.Atom.Internal.RelAngularIntegrals: the angular factors \f$A_k\f$ of two relativistic levels \f$\kappa\f$, or of one \f$m_j\f$ in each.
//! \ingroup qcSymmetry
//!
//! \ref SymmetryAngularCoupling_usage "AngularCoupling" takes the means over lists of \f$m_j\f$, and is what other libraries ask.
export module qchem.Symmetry.Atom.Internal.RelAngularIntegrals;
import qchem.Types;

export namespace qchem::RelAngularIntegrals
{
    // Ak coefficients for direct  <κa mja, κc mjc | 1/r12 | κa mja, κc mjc>
    rvec11_t Direct  (int κa, int κc, double mja, double mjc);
    // Ak coefficients for exchange <κa mja, κb mjb | 1/r12 | κb mjb, κa mja>
    rvec11_t Exchange(int κa, int κb, double mja, double mjb);
    // Whole levels: Direct is the SUM over every pair of mj, Exchange the closed formula.
    rvec11_t Direct  (int κa, int κc);
    rvec11_t Exchange(int κa, int κb);
}
