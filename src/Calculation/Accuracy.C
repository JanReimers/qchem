// File: Calculation/Accuracy.C  THE ONE ACCURACY TARGET eps (doc/Pins.md pin 31), as a facade-neutral value (V-FACADE-ACCURACY, 2026-11-03).
//! \file Calculation/Accuracy.C
//! \brief THE ONE ACCURACY TARGET eps (doc/Pins.md pin 31), as a facade-neutral value (V-FACADE-ACCURACY, 2026-11-03).
//! \ingroup qchem
//
// Pin 31 (extended 2026-11-03): one target eps governs every numerical approximation, for every structure type -- atom, molecule and
// solid alike.  This is the part every facade shares: the number and what it means for the run's client.  A term that consumes it
// derives its own tolerance from it (the GPW rasters: BasisSet::Gaussian::GridAccuracy, which adds the GPW calibration).
// WHERE IT LIVES (module review of qcCommon step 3; user 2026-12-22, "Yes, add it"): in the POLICY layer, beside RunOptions.  It sat in
// qcCommon "because the term libraries consume it", but none does: every facade consumes eps in its setup (the atom and molecule pilots,
// the solid's rasters, routing and image tails), and the one library that imported it (qcGaussian_BS) did so only because GridAccuracy
// INHERITED AccuracyTarget.  GridAccuracy now takes eps as a plain number, and a library sees a per-term tolerance in Ha.
export module qchem.Accuracy;
import std.compat;

export namespace qchem
{

//! \brief WHAT THE RUN'S CLIENT CONSUMES of the Hamiltonian -- the measure the ONE accuracy target is judged on (user ruling
//! 2026-10-31, doc/GridEpsilonPlan.md §1): a single-point ENERGY is judged on the energy error (eps per atom), and anything that
//! produces forces, a geometry or a surface on the matrix elements (eps per element, max|dH_ij|: the energy error cancels inside
//! Tr D dH, M2c verdict 3).  The run ANSWERS it (who built it: \c Calculation::Consumes), the user never picks a metric.
enum class ClientConsumes { Energy, MatrixElements };

//! \brief THE DEFAULT accuracy target, a USER KNOB's default (deck `accuracy`), named here so it has ONE home: RunOptions::accuracy starts
//! from it, and nothing else may assume it.  1e-5 Ha per atom (per matrix element on a geometry run): about 6 meV per atom, inside the
//! scatter of the functionals themselves, and the eps every banked anchor and calibration measurement of 2026 was taken at (doc/Pins.md
//! pin 31; the GPW calibrations' records, GPWTolerances.C).  A run states its own; 0 states no target (the stated grids).
inline constexpr double kDefaultAccuracyEps = 1.0e-5;

//! \brief The ONE accuracy target eps (deck `accuracy`): Ha per atom on an energy run, Ha per matrix element on a geometry run.  eps is
//! REQUIRED: the run's options start from \c kDefaultAccuracyEps, and no default hides inside the type.
struct AccuracyTarget
{
    explicit AccuracyTarget(double e) : eps(e) {}
    double eps;
    //! The target one term's delivered error is held to: eps x the atom count on an energy run, eps per element on a geometry run.
    double Target(ClientConsumes c, size_t nAtoms) const {return c==ClientConsumes::Energy ? eps*double(nAtoms) : eps;}
    bool operator==(const AccuracyTarget&) const = default;
};

} // namespace qchem
