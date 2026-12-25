// File: Calculation/Imp/GDMHistoryPolicy.C  Policy RestoredGDMHistory: keep or drop a restore's saved L-BFGS curvature history.
module qchem.GDMHistoryPolicy;
import std.compat;
import qchem.Policy;

namespace qchem::policy
{

bool KeepGDMHistory(const GDMHistoryInputs& in)
{
    if (!in.gdm) return false;
    std::ostringstream moved;
    moved<<std::setprecision(3)<<"the atoms moved "<<in.maxDisplacement<<" bohr since the save, the bound is "<<GDMHistoryMoveBound
         <<" bohr (GDMHistoryMoveBound, a calibration)";
    std::string decided, why;
    bool keep=false;
    if (!in.saved)
    {
        decided="DROP: the state carries no GDM history";
        why="the state file was saved by a run whose GDM held no L-BFGS pair (format 2.0, PR-CG, or no GDM step), so the restored GDM starts "
            "with no curvature";
    }
    else if (in.statedPRCG)
    {
        decided="DROP: the restored stage's GDM is stated PR-CG";
        why="PR-CG keeps no curvature pairs to start from, and a stated direction always wins";
    }
    else if (in.savedJoint && *in.savedJoint!=in.runsJoint)
    {
        decided="DROP: this stage's partition is not the saving run's";
        why=std::string("the pairs were learned ")+(*in.savedJoint ? "over one space of every block (Joint)" : "block by block (PerBlock)")
           +", and this stage runs "+(in.runsJoint ? "Joint" : "PerBlock")
           +(in.partitionStated ? " (stated)" : " (the rule's partition, policy StageGDMDirection)")+": the spaces do not map";
    }
    else if (in.kT>0.0)
    {
        decided="DROP: the restored stage is smeared (kT > 0)";
        why="the pairs were learned at integer occupations; a smeared stage's GDM does not run on them";
    }
    else if (!(in.maxDisplacement<=GDMHistoryMoveBound))   // a NaN displacement drops (D-NAN-SWALLOW-PROD)
    {
        decided="DROP: the atoms moved past the bound";
        why=moved.str()+": past it the saving geometry's curvature costs iterations (measured: O2 moved 0.3 bohr took 9 with the history, 7 "
            "with PR-CG)";
    }
    else
    {
        keep=true;
        decided="KEEP: "+std::to_string(in.pairs)+" pair(s) of "+in.savedModel+(in.exact ? " (an exact resume)" : " (a warm start)");
        why=(in.maxDisplacement>0.0 ? moved.str()+"; " : std::string())+"same model and basis shape (the fingerprint refused anything else), "
            "so the pairs are carried onto this run's occupied frame and the L-BFGS starts with the saving run's curvature (user ruling 2026-12-23); "
            "so the stage runs L-BFGS (user ruling 2026-12-24, \"Yes, use L-BFGS\"; policy StageGDMDirection); handed over at the first GDM "
            "step, and DROPPED there (line '[GDM] saved history DROPPED', report savedHistory) if a block's occupied count has changed by "
            "then: the L-BFGS then starts cold, as a cold stage's does (an electron that moved between blocks puts the stage far from the "
            "saved answer, the regime L-BFGS was ruled for)";
    }
    Report("RestoredGDMHistory", decided, Verdict::Choose, why, std::nullopt,
           {{"saved",in.saved},{"pairs",(long)in.pairs},{"maxDisplacement",in.maxDisplacement},{"bound",GDMHistoryMoveBound},{"kT",in.kT},
            {"statedPRCG",in.statedPRCG},{"runsJoint",in.runsJoint},{"kept",keep}});
    return keep;
}

} // namespace qchem::policy
