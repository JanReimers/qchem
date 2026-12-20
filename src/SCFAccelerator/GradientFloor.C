// File: SCFAccelerator/GradientFloor.C  The roundoff floor of the SCF's [F,D] measure: a rigorous bound and its named calibration.
//
// OpenWork row 381, RULED 2026-12-20 (user: "Right on all counts.  I agree A makes good sense."): an all-electron run on an UNCONTRACTED
// core floors its [F,D] at ~1e4 eps |E| (Xe ~1e-8), because F' = V^dag F V cancels terms ~1e5 larger than its result.  A minFD below that
// floor cannot be met, so the run caps.  Ruling (A): each iteration the run computes the RIGOROUS forward-error bound of the transform, a
// separate NAMED calibration eta turns it into the floor a run actually delivers, and the stop gate is max(minFD, eta * bound).
//
// CLAUDE.md "keep a rigorous formula and its empirical correction apart": the bound is TransformRoundoffBound (its derivation at the
// declaration), the correction is TransformFloorEta (its measurement record at the declaration), and GradientFloor is the one place they
// combine; a report prints all three.
export module qchem.SCFAccelerator.GradientFloor;
import std.compat;
export import qchem.LASolver;
export import qchem.Types;

export namespace qchem::SCFAccelerators
{

//! The standard roundoff constant \f$\gamma_k = k u/(1-k u)\f$, \f$u = \varepsilon/2\f$ (Higham, Accuracy and Stability of Numerical
//! Algorithms, 2nd ed., §3.1): a sum of \a k products carries a relative error of at most \f$\gamma_k\f$ in the sum of the magnitudes.
double RoundoffGamma(double k);

//! \brief THE RIGOROUS PART: a bound on what the TRANSFORM's roundoff adds to the gate's [F,D] \f$=\|[F',D']\|_F\f$, \f$F'=V^\dagger F V\f$.
//!
//! Derivation.  \f$F'\f$ is two matrix products of inner dimension \f$n\f$ (\a V is \f$n\times m\f$).  For any summation order, blocking or
//! FMA, \f$|fl(AB)-AB| \le \gamma_n |A||B|\f$ elementwise (Higham §3.5).  With \f$X=fl(FV)\f$:
//! \f$|X-FV| \le \gamma_n|F||V|\f$, \f$|fl(V^\dagger X)-V^\dagger X| \le \gamma_n|V|^\dagger|X|\f$ and \f$|X| \le (1+\gamma_n)|F||V|\f$, so
//! \f[ |\delta F'| \le (2\gamma_n+\gamma_n^2)\,|V|^\dagger|F||V| \le \gamma_{2n}\,B,\qquad B=|V|^\dagger|F||V|. \f]
//! The gate reads \f$[F',D']\f$, so \f$|[\delta F',D']| \le |\delta F'||D'|+|D'||\delta F'| \le \gamma_{2n}(B|D'|+|D'|B)\f$, and since \f$B\f$
//! and \f$|D'|\f$ are real symmetric, \f$|D'|B=(B|D'|)^T\f$:
//! \f[ \|[\delta F',D']\|_F \le \gamma_{2n}\,\|Y+Y^T\|_F,\qquad Y=B\,|D'|. \f]
//! WHAT IT COVERS: the transform's roundoff only, at the inputs \a F and \a V as given.  The Fock's own roundoff (a J/K contraction's: it
//! carries the floor on a Slater pool, row 381) and the eigensolve's are NOT in it.  Cost: three real \f$O(n^3)\f$ products.
template <class T> double TransformRoundoffBound(const mat_t<T>& V, const hmat_t<T>& F, const hmat_t<T>& Dprime);
//! The same bound with the solver's own \f$V\f$ (\c LASolver::BackTransform of the identity: \f$U=VU'\f$ with \f$U'=1\f$).
template <class T> double TransformRoundoffBound(const LASolver<T>& s, const hmat_t<T>& F, const hmat_t<T>& Dprime);

//! \brief THE CALIBRATION: \f$\eta_T\f$ = the [F,D] floor an SCF delivers / \c TransformRoundoffBound at its converged state.
//!
//! MEASUREMENT RECORD (lane H 2026-12-20, OpenWork row 381; probe \c DISABLED_FloorProbe_WhichAccumulationCarriesTheFloor on local
//! lane-h-floor-exp bce93bf32, log ~/Code/qchem6-runs/Atoms/floor-probe/bounds.log): exact HF Roothaan from the converged D, radial
//! atom, High Gaussian pool, the last 8 of 14 steps, worst block (s):
//!   Kr: bound 3.20e-5, floor median 1.8e-8 (eta 5.6e-4), largest 3.0e-8 (9.4e-4);
//!   Xe: bound 2.27e-4, floor median 9.1e-8 (eta 4.0e-4), largest 1.2e-7 (5.3e-4).
//! Set to 1e-3, the largest delivered/bound rounded up, so a run AT the floor meets the gate on most iterations, not on one in two.
//! The rigorous bound sums worst-case magnitudes (no cancellation between roundoffs, the linear-in-n gamma), hence eta << 1.
//! NOT valid where the TRANSFORM does not carry the floor: on a Slater pool the J/K contraction does (Xe Slater: floor/bound 1.6e-3, its
//! floor 3x above eta * bound), and stretching this eta over that mechanism is forbidden (a separate bound, a separate eta).
inline constexpr double TransformFloorEta = 1e-3;

//! \brief THE ONE PLACE the rigorous bound and its calibration combine: the [F,D] a run can deliver, \c Floor() = eta * rigorous.
struct GradientFloor
{
    double rigorous = 0.0;                 //!< \c TransformRoundoffBound, worst block
    double eta      = TransformFloorEta;   //!< the calibration (an expert knob: a different eta is a different measurement record)
    double Floor() const {return eta*rigorous;}
    //! The stop gate of ruling (A): \a minFD, or the floor where the floor is higher.
    double Gate(double minFD) const {return std::max(minFD, Floor());}
    //! Which of the two governs \c Gate(minFD).
    bool   FloorGoverns(double minFD) const {return Floor()>minFD;}
};

} //namespace
