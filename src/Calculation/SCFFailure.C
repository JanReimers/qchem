// File: Calculation/SCFFailure.C  WHY an SCF attempt has no answer -- the failure half of both facades' Outcome door.
//! \file Calculation/SCFFailure.C
//! \brief WHY an SCF attempt has no answer -- the failure half of both facades' Outcome door.
//! \ingroup qchem
//
// Its own module (2026-10-31, OpenWork "PES / run-setup remainders" (4)): it lived in qchem.SolidCalculation, which the molecular
// facade cannot import, so the molecular Converge stayed a bool.  Both facades -- and the PES face, whose SCF failure carries it --
// now import it from here.
export module qchem.SCFFailure;
import std.compat;
export import qchem.AuditFootprint;   // ResourceRefusal: the numbers a refusal on resources carries

export namespace qchem
{

//! \brief WHY an SCF attempt produced no usable answer (doc/OpenWork.md N1).
//!
//! Carried as a VALUE, not thrown: a non-convergent SCF is a legitimate outcome the caller must act on,
//! not a broken invariant.  \c why exists because the detectors distinguish cases that look identical from
//! the energy alone -- a run that simply ran out of iterations, one whose Hartree term ran away
//! (measured 2026-08-25: Eee 13.5 -> 29.0 Ha), and one that converged to the WRONG STATE, e.g. an imposed
//! AFM cell that relaxed to zero moment, which contradicts its own constraint.
struct SCFFailure
{
    enum class Why
    {
        NotConverged,   //!< ran to the iteration limit with the residual still above tolerance
        ChargeSlosh,    //!< the Hartree term ran away (the low-G charge mode un-damped)
        //! \brief the run did NOT keep the magnetic order it was set up to carry -- either it converged
        //! to zero moment, or the moment rose and then collapsed mid-run.  An imposed Shubnikov group is
        //! an ASSERTION about the answer, so contradicting it is a failed postcondition, not a diagnostic.
        OrderLost,
        //! the FIRST iterate's electronic energy was physically impossible (above the electrons-at-infinity limit 0) and the SCF refused to iterate it: the
        //! Hamiltonian is broken, so no number of iterations would make the answer trustworthy (\c tSCFIterator::UnphysicalStop)
        UnphysicalEnergy,
        //! the energy does NOT DESCEND along [F,D]: a direct-min line search found E rising at a trial where the step's own first-order
        //! slope promised a resolved drop, so the Fock matrix is not the derivative of the energy (doc/Pins.md pin 32a) and the minimizer has
        //! no exit (\c tSCFIterator::NoDescentStop).  \c details carries the predicted drop, the observed change and sigmaE.
        NoDescent,
        //! an audit reference the run needs (the raster pilot's) cannot fit in the memory available: REFUSED ON RESOURCES (CLAUDE.md, three
        //! outcomes).  \c resource carries the numbers and the escape; a refusal mid-pilot keeps the converged run and its record.
        ResourceRefused,
        //! a SCHEDULE STAGE the kind cannot run as stated (another setup, an accelerator its setup did not admit; V-FACADE-PARITY P4) was
        //! REFUSED before it ran: \c details names the policy row and its reason.  The stages before it ran and were checkpointed.
        StageRefused,
        //! the SCF ran, but the state the setup asked to save (\c RunOptions::saveStateTo) could NOT be written (a missing directory, a
        //! full disk): a run that asked for a state must not read green without it (doc/OpenWork.md "state.save into a missing
        //! directory", 2026-11-22).  \c details names the path and the writer's reason; the converged answer is still in memory.
        StateNotSaved,
        //! the SCF converged to a state that fills a level of the imposed WHOLE group only partly (user ruling 2027-01-01, "Yes build R3."): its equal orbitals share
        //! the electrons, which Hartree-Fock charges for.  \c details names the level.  A smaller group, or none, lets the level split.
        PartlyFilledLevel,
        //! a RUN CONTROL command (qchem.RunControl: runctl stop / save-and-stop, SIGTERM/SIGUSR1/Ctrl-C, a ctest TIMEOUT's signal) ended
        //! the SCF at an iteration boundary.  Not a failure of the physics: a deliberate, RESUMABLE end.  \c details names the iteration,
        //! the stage and where the state was saved (or that none was); rundeck exits 75 (EX_TEMPFAIL) on it.
        StoppedByUser
    };
    Why         why        = Why::NotConverged;
    size_t      iterations = 0;
    //! The last iterate's energy.  DIAGNOSTIC ONLY -- it is deliberately not reachable as "the energy",
    //! because handing back a plausible number from a failed run is the defect this whole type exists to
    //! prevent (four such numbers were produced in one session: -45.5, -46.3, -56.4, -38.5).
    double      lastEnergy = 0.0;
    std::string details;
    std::optional<ResourceRefusal> resource;   //!< set exactly when \c why is ResourceRefused
};

} // namespace qchem
