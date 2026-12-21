// File: SCFAccelerator/FDFloor.C  The roundoff floor of the SCF's [F,D] measure: a rigorous bound and its named calibration.
//
// OpenWork row 381, RULED 2026-12-20 (user: "Right on all counts.  I agree A makes good sense."): an all-electron run on an UNCONTRACTED
// core floors its [F,D] at ~1e4 eps |E| (Xe ~1e-8), because F' = V^dag F V cancels terms ~1e5 larger than its result.  A minFD below that
// floor cannot be met, so the run caps.  Ruling (A): each iteration the run computes the RIGOROUS forward-error bound of the transform, a
// separate NAMED calibration eta turns it into the floor a run actually delivers, and the stop gate is max(minFD, eta * bound).
//
// CLAUDE.md "keep a rigorous formula and its empirical correction apart": the bound is TransformRoundoffBound (its derivation at the
// declaration), the correction is TransformFloorEta (its measurement record at the declaration), and FDFloor is the one place they
// combine; a report prints all three.
export module qchem.SCFAccelerator.FDFloor;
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

//! \brief An AO-side elementwise error bound \a E (\f$|\delta F_{AO}| \le E\f$, e.g. a J/K contraction's) carried to the gate's measure:
//! \f$\|[\delta F',D']\|_F \le \|Y+Y^T\|_F\f$, \f$Y=(|V|^\dagger E|V|)\,|D'|\f$ -- the transform taken exactly (its own roundoff is
//! second order here and \c TransformRoundoffBound's business), then the commutator step of the derivation above.  No gamma: \a E is
//! already a bound.  \c TransformRoundoffBound is \f$\gamma_{2n}\f$ times this with \f$E=|F|\f$.
double PropagatedFockBound(const rmat_t& absV, const rmat_t& E, const rmat_t& absDprime);
//! Elementwise magnitude of a real or complex matrix, as a real dense matrix (the inputs of \c PropagatedFockBound).
template <class T> rmat_t AbsOf(const mat_t<T>& A);
template <class T> rmat_t AbsOf(const hmat_t<T>& A);

//! \brief THE CALIBRATION: \f$\eta_T\f$ = the [F,D] an SCF delivers at its floor / \c TransformRoundoffBound at that state.
//!
//! MEASUREMENT RECORD (lane H 2026-12-20, OpenWork row 381): the PRODUCTION run, radial atom, HF, High Gaussian pool, the default recipe
//! (DIIS), minFD 1e-11 with the floor switched off (eta 1e-30, a local build), the bound as \c tSCFWaveFunction::FDFloor computes it on
//! every row at the floor; log ~/Code/qchem6-runs/Atoms/floor-probe/etacal.log:
//!   Kr: bound 1.48e-4; [F,D] over iterations 20-100 3.2e-9 .. 1.34e-8, delivered/bound median 4.4e-5, largest 9.0e-5;
//!   Xe: bound 4.00e-4; [F,D] over iterations 21-73 1.0e-8 .. 3.25e-8, delivered/bound median 4.0e-5, largest 8.1e-5.
//! Set to 1e-4, above every row measured, so a run AT the floor meets the gate on its first floor row.  Kr and Xe agree to 10%.
//! (The local probe's exact-Roothaan floor, with V from its own Jacobi frame, read 4e-4 .. 9e-4 of ITS bound; the production bound is
//! 2-5x larger and DIIS delivers 2-5x lower: calibrate on the code's own bound and recipe, never on a stand-in.)
//! The rigorous bound sums worst-case magnitudes (no cancellation between roundoffs, the linear-in-n gamma), hence eta << 1.
//! NOT valid where the TRANSFORM does not carry the floor: on a Slater pool the J/K contraction does (the probe: Xe Slater's floor 3x
//! above this mechanism's), and stretching this eta over that mechanism is forbidden (a separate bound, a separate eta).
inline constexpr double TransformFloorEta = 1e-4;

//! \brief AN INDICATIVE SCALE for the J/K contraction's share of the floor -- REPORTED AND WARNED, NEVER IN THE GATE (user ruling
//! 2026-12-20, verbatim: "(c) reported and warned, not deciding the stop.").  \c IndicativeContractionFloor() = this x the terms' rigorous
//! roundoff bound (\c tHamiltonian::MakeRoundoffBound carried by \c PropagatedFockBound) is "the [F,D] the contraction's roundoff may hold";
//! a policy warns when it lies above MinFD.  It cannot GOVERN because one scale does not fit the basis families:
//! MEASUREMENT RECORD (lane H 2026-12-20, OpenWork row 381; production runs, floor off, ~80 rows at the floor each; logs
//! ~/Code/qchem6-runs/Atoms/floor-probe/etacal2.log, etacal3.log): (largest [F,D] - eta_T bound_T)/bound_JK =
//!   Slater Kr 5.8e-7 (M 1.7e3), Slater Xe 1.5e-7 (M 2.2e3), DHF Xe RKB 1.2e-8 (M 9e3); Gaussian Kr/Xe: none needed (eta_T covers them).
//! A 50x SPREAD (a sqrt(M) shape still leaves 21x).  Set to 6e-7, the largest: so the warning never misses a family measured, and may
//! name a floor up to ~50x too high on others (an RKB pool).  The open fix -- a per-family table or a tighter bound -- is its own row.
inline constexpr double ContractionFloorIndicativeEta = 6e-7;

//! \brief THE ONE PLACE the rigorous bounds and their calibrations combine (ruling A, J/K part ruled (c)): \c Floor() = etaT * rigorousT
//! governs the gate; the contraction's part is reported (\c IndicativeContractionFloor) and warned, never added in.
struct FDFloor
{
    double rigorousT  = 0.0;                   //!< \c TransformRoundoffBound (the governing block's)
    double rigorousJK = 0.0;                   //!< \c PropagatedFockBound of the terms' roundoff bound, the largest block's (0: none reported)
    double etaT       = TransformFloorEta;     //!< the calibration (an expert knob: a different eta is a different measurement record)
    double etaJKIndicative = ContractionFloorIndicativeEta;   //!< the J/K scale: reported and warned only
    bool   contractionBounded = true;          //!< false: a term could not bound its blocks (no J/K estimate exists)
    double Floor() const {return etaT*rigorousT;}
    //! The J/K contraction's roundoff MAY hold [F,D] about here (indicative: see \c ContractionFloorIndicativeEta's 50x spread).
    double IndicativeContractionFloor() const {return etaJKIndicative*rigorousJK;}
    //! The stop gate of ruling (A): \a minFD, or the transform's floor where it is higher.
    double Gate(double minFD) const {return std::max(minFD, Floor());}
    //! Which of the two governs \c Gate(minFD).
    bool   FloorGoverns(double minFD) const {return Floor()>minFD;}
    //! Does the contraction's indicative floor lie above the stop GATE, max(\a minFD, the transform's floor) (the warning's trigger)?
    //! Above the gate only: where the transform's floor already governs, a J/K share beneath it cannot hold the run off its stop, and
    //! a warning there names a floor the gate already sits above (OpenWork row 381's sibling, lane H 2026-12-21: Gaussian Xe's
    //! indicative 3.2e-8 under its transform floor 4.0e-8 warned on every run at MinFD 1e-8).
    bool   ContractionMayFloorAbove(double minFD) const {return contractionBounded && IndicativeContractionFloor()>Gate(minFD);}
};
//! The run's floor is its worst block's transform floor; the J/K estimate is the largest block's (report and warning only).
inline FDFloor WorstBlock(const FDFloor& a, const FDFloor& b)
{
    FDFloor w = b.Floor()>a.Floor() ? b : a;
    w.rigorousJK = std::max(a.rigorousJK, b.rigorousJK);
    w.contractionBounded = a.contractionBounded && b.contractionBounded;
    return w;
}

} //namespace
