// File: Calculation/StatedOccupationPolicy.C  POLICY StatedOccupations: the per-irrep fill a deck states, judged against the run's imposed
//! \file Calculation/StatedOccupationPolicy.C
//! \brief POLICY StatedOccupations: the per-irrep fill a deck states, judged against the run's imposed group and electron count (user
//! ruling 2026-12-17, "(A) build both keys, for all kinds").
//! \ingroup qchem
// group and electron count (user ruling 2026-12-17, "(A) build both keys, for all kinds").  Every kind takes the same key and the same rules.
export module qchem.StatedOccupationPolicy;
import std.compat;
export import qchem.RunOptions;   // RunOptions::IrrepOccupation
export import qchem.SCFIterator;  // DegenerateFillRecord

export namespace qchem::policy
{
    //! The resolved fill: per spatial irrep label, the (up, down) count.
    struct IrrepCounts { int up=0, down=0; };
    using StatedFill=std::map<std::string,IrrepCounts>;

    //! An irrep that a fill can name, and how many equal orbitals each of its levels has: electrons of one spin come in multiples of that.
    struct IrrepToFill { std::string name; int equalOrbitals=1; };

    //! \brief POLICY StatedOccupations.  REFUSES (\c policy::Refused) a stated fill that names an irrep the imposed group lacks (\a irreps:
    //! the labels the run's blocks print, with the size of their levels, \a group: the group's name for the message), a label stated twice, a negative count, a count that leaves a
    //! level partly filled, or counts that do not add up to the run's (\a nUp, \a nDown); and an unpolarized run whose stated fill differs between the channels.  Files a
    //! `choose` row naming the held fill otherwise.  \a kind is "molecule", "atom" or "solid" (the message's).
    StatedFill ResolveStatedOccupations(const std::vector<RunOptions::IrrepOccupation>& stated, const std::vector<IrrepToFill>& irreps,
                                        const std::string& group, int nUp, int nDown, bool polarized, const std::string& kind);

    //! \brief POLICY DegenerateIntegerFill (user ruling 2026-12-17, "(b) with (c), warn not refuse ... should also advise"): the stage's
    //! first fill split a DEGENERATE level by integers (\a rec, the iterator's fact), so the run picked an orientation inside a shell its
    //! Hamiltonian holds degenerate and has a FLAT direction.  WARNS (never refuses) and ADVISES the two keys that split the levels for the
    //! run's \a kind, with an example, and names the routes that keep them degenerate (smearing, a Shared fill, the whole group imposed).
    //! A run that STATES its subgroup or its fill files a `choose` row instead: the deck decided the orientation.  Silent for an empty \a rec.
    void ReportDegenerateIntegerFill(const SCFIterator::DegenerateFillRecord& rec, const std::string& kind, const RunOptions& opts);
    //! \brief POLICY FlatDirection, THE HEALTH REPORT of the same case (ruling (b)): a stage that split a degenerate level and then STOPPED
    //! unconverged at [F,D] = \a fd says so, with the energy it may still be off by: the rigorous part (pi/2) x [F,D] -- the gradient times
    //! the largest rotation inside the shell, a first-order estimate, NOT a bound -- times the named calibration \c kFlatDirectionCalibration.
    //! The production gates do not change.  Silent for an empty \a rec or a converged stage.
    void ReportFlatDirection(const SCFIterator::DegenerateFillRecord& rec, bool converged, std::optional<double> fd);
    //! The empirical factor on (pi/2) x [F,D]: MEASURED on the Si atom-in-box integer triplet (lane S 2026-12-17, the cubic box at the gate's
    //! grids, 200 iterations): [F,D] 2.0e-5 left E 1.1e-4 Ha below its roundoff-nudged twin, so the rigorous estimate (3.1e-5) is short by
    //! 3.6.  ONE system: a shell with a stiffer flat direction may want less.
    inline constexpr double kFlatDirectionCalibration = 3.6;
}
