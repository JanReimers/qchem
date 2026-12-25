// File: Calculation/GDMHistoryPolicy.C  Does a restore's GDM start from the saved L-BFGS curvature history?  Policy RestoredGDMHistory.
//! \file Calculation/GDMHistoryPolicy.C
//! \brief Does a restore's GDM start from the saved L-BFGS curvature history?  Policy RestoredGDMHistory.
//! \ingroup qchem
//
// A state file may carry the GDM's L-BFGS (s, y) pairs with the occupied frame they live against (format 2.1, OpenWork [G7]).  A restore
// starts at the saved density, so the pairs are carried onto the new run's frame (SCFAccelerators::CarryToFrame) and its L-BFGS starts
// with the curvature the saving run learned instead of none.  THE RULE (user ruling 2026-12-23, "Grid + small moves"): same model and
// basis shape; a changed grid, or atoms moved within a stated bound, KEEPS the history; a change of model, basis or block structure
// (refused by the fingerprint before this is asked), kT > 0, a STATED PR-CG or a stated partition the pairs do not fit, or a move past
// the bound DROPS it.  Both are reported.  A KEPT history makes the stage run L-BFGS (user ruling 2026-12-24, "Yes, use L-BFGS").
export module qchem.GDMHistoryPolicy;
import std.compat;

export namespace qchem::policy
{

//! \brief THE MOVE BOUND (bohr): the largest atom displacement since the save that a carried history survives.  A named CALIBRATION
//! (no rigorous bound exists: the pairs hold the saving geometry's curvature, which degrades smoothly with the move), measured by lane A
//! 2026-12-23 on an in-process prototype (the controller's shared notes, laneA-lbfgs-carried-history-prototype.md); the grid
//! and 0.02 / 0.3 bohr rows re-measured through the state file by CalculationFacade.AWarmRestoreOnLBFGSStartsFromTheSavedGDMHistory.  Iterations of the
//! restore, PR-CG / L-BFGS with no history / L-BFGS with the carried history, dzvp LDA on the Ladder:
//!   H2O, O moved  0.02: 6 / 8 / 6   0.1: 7 / 8 / 7   0.2: 7 / 9 / 8   0.3: 7 / 9 / 8   0.5: 8 / 9 / 8
//!   O2 triplet, one O moved along the bond  0.1: 6 / 6 / 6   0.3: 7 / 7 / 9 (the carried history COSTS two)
//! So the history ties PR-CG up to 0.1 bohr, trails it from 0.2 (H2O), and is worse than none by 0.3 (O2).  Grid changes at fixed atoms
//! (H2O and O2 mesh 50/17 -> 70/23: 3 / 3 / 2; O atom radial 30 -> 120: 4 / 5 / 4; Si k222 density Ecut 20 -> 30: 4 / 6 / 3) keep it.
inline constexpr double GDMHistoryMoveBound = 0.1;

//! What the restore knows when its accelerator is built.  The history is judged on its OWN merits, BEFORE the stage's direction is
//! chosen (user ruling 2026-12-24, "Yes, use L-BFGS": a restored stage that KEEPS its history runs L-BFGS, so the direction follows this
//! answer and cannot be one of its inputs).  Only a STATED direction or partition is read here.
struct GDMHistoryInputs
{
    bool        saved = false;          //!< the state file carries a history
    size_t      pairs = 0;              //!< ...holding this many (s, y) pairs
    std::string savedModel;             //!< the saving run's model ("L-BFGS(8)")
    std::optional<bool> savedJoint;     //!< the saving run's partition: one space over several blocks (true), one per block (false);
                                        //!< unset when the history has one block (it fits either partition)
    bool        exact = false;          //!< an exact resume
    double      maxDisplacement = 0.0;  //!< bohr, since the save
    double      kT = 0.0;               //!< the restored stage's smearing width (Ha)
    bool        gdm = false;            //!< the accelerator about to be built has a GDM (standalone, or the Ladder's rung)
    bool        statedPRCG = false;     //!< the run STATES PR-CG for that GDM (a stated direction always wins, and PR-CG keeps no pairs)
    bool        runsJoint = true;       //!< the partition the stage's GDM WILL run: the stated one, else the rule's
                                        //!< (\c CalculationImp::StageGDMPartition): Joint (true) or PerBlock (false)
    bool        partitionStated = false; //!< ...and whether the run stated it (only the DROP reason's wording)
};

//! \brief POLICY RestoredGDMHistory: KEEP or DROP the saved history for the restored stage's GDM, one row (verdict Choose) with the
//! displacement, the bound (\c GDMHistoryMoveBound) and why.  Silent when there is no GDM to ask about.  Answers keep; the stage's
//! direction is then chosen from the answer (\c CalculationImp::ChooseStageGDMDirection).
bool KeepGDMHistory(const GDMHistoryInputs& in);

} // namespace qchem::policy
