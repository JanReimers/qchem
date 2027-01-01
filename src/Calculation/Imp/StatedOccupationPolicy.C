// File: Calculation/Imp/StatedOccupationPolicy.C  The stated per-irrep fill's refusals and its row (qchem.StatedOccupationPolicy).
module qchem.StatedOccupationPolicy;
import qchem.Policy;
import qchem.Reporting;   // report::json (a row's detail)

namespace qchem::policy
{

StatedFill ResolveStatedOccupations(const std::vector<RunOptions::IrrepOccupation>& stated, const std::vector<IrrepToFill>& irreps,
                                    const std::string& group, int nUp, int nDown, bool polarized, const std::string& kind)
{
    std::string legal; for (const auto& i : irreps) legal+=(legal.empty()?"":", ")+i.name;
    StatedFill fill;
    int up=0, down=0;
    std::string held;
    for (const auto& o : stated)
    {
        const auto irrep=std::ranges::find(irreps, o.irrep, &IrrepToFill::name);
        if (irrep==irreps.end())
            Refuse("StatedOccupations", "a stated occupation of irrep \""+o.irrep+"\", which the "+kind+"'s imposed group "+group+" does not have",
                   "its irreps are "+legal+" -- To fix this, please state occupations of those irreps (or impose the group that has \""+o.irrep+"\")");
        if (fill.count(o.irrep))
            Refuse("StatedOccupations", "irrep \""+o.irrep+"\" stated twice in occupations", "each irrep's fill is stated once -- To fix this, please "
                   "state one entry per irrep, with its up and down counts");
        if (o.up<0 || o.down<0)
            Refuse("StatedOccupations", "a negative occupation of irrep \""+o.irrep+"\"", "a count is a number of electrons -- To fix this, please "
                   "state up and down counts of 0 or more");
        if (!polarized && o.up!=o.down)
            Refuse("StatedOccupations", "an unpolarized run stating different up and down counts for irrep \""+o.irrep+"\"",
                   "an unpolarized run holds one density for both channels -- To fix this, please state spin Polarized, or equal up and down counts");
        for (const auto& [count, spin] : {std::pair(o.up,"up"), std::pair(o.down,"down")})
            if (const int n=irrep->equalOrbitals; count%n!=0)
            {
                const int below=count/n*n;
                Refuse("StatedOccupations", std::to_string(count)+" "+spin+" electrons in irrep \""+o.irrep+"\" of "+group+", whose levels have "+std::to_string(n)
                       +" equal orbitals", "that leaves a level partly filled, and the block of the whole group cannot say which of the equal orbitals is filled -- To fix this, "
                       "please state "+(below>0 ? std::to_string(below)+" or " : std::string())+std::to_string(below+n)+" "+spin+", or a smaller group that splits the level");
            }
        fill[o.irrep]={o.up,o.down};
        up+=o.up; down+=o.down;
        held+=(held.empty()?"":", ")+o.irrep+" "+std::to_string(o.up)+"↑ "+std::to_string(o.down)+"↓";
    }
    if (up!=nUp || down!=nDown)
        Refuse("StatedOccupations", "stated occupations holding "+std::to_string(up)+"↑ "+std::to_string(down)+"↓ electrons in a run of "
               +std::to_string(nUp)+"↑ "+std::to_string(nDown)+"↓",
               "the stated counts must add up to the run's electrons in each channel (its multiplicity and charge set them) -- To fix this, please "
               "state counts that sum to "+std::to_string(nUp)+" up and "+std::to_string(nDown)+" down, or the charge and multiplicity that match");
    Report("StatedOccupations", "hold the stated fill in "+group+": "+held, Verdict::Choose,
           "a stated fill is held through the SCF: aufbau never moves electrons between irreps (an integer open shell can have no aufbau fixed "
           "point -- the Si atom's p pair, whose empty p lies 2.5 mHa below the occupied two); an irrep not stated holds no electrons");
    return fill;
}

void ReportDegenerateIntegerFill(const SCFIterator::DegenerateFillRecord& rec, const std::string& kind, const RunOptions& opts)
{
    if (rec.levels.empty()) return;
    std::string where;
    for (const auto& l : rec.levels)
        where+=(where.empty()?"":"; ")+std::format("{} electron(s) in {} degenerate orbitals of block {} at {:.6f} Ha", l.electrons, l.orbitals, l.block, l.energy);
    if (opts.subgroup || !opts.occupations.empty())
    {
        Report("DegenerateIntegerFill", "a degenerate level filled by integers ("+where+"), oriented by the deck's "+(opts.subgroup ? "stated subgroup "
               +opts.subgroup->group : std::string("stated occupations")), Verdict::Choose, "the stated symmetry choice decides how the shell's levels split");
        return;
    }
    std::string advice;
    if (kind=="solid")
        advice="state a subgroup of the cell's group that splits the shell, e.g. \"subgroup\": \"D2h\" (an abelian group; axes z, x when the Cartesian "
               "frame is not the one meant; a polarized run also states \"spins\") -- on the Si atom-in-box triplet it converged in 23 iterations where the "
               "free run crawled 200.  Occupations stated per irrep are NOT available on a solid (its k-blocks are not split into irreps: OpenWork "
               "row \"solid symmetry-adapted blocks\")";
    else if (kind=="molecule")
        advice="state a subgroup that splits the shell and the fill per irrep, e.g. \"subgroup\": \"D2h\", \"occupations\": [{\"irrep\": \"B3u\", "
               "\"up\": 1, \"down\": 0}, ...] (the irreps the level table prints; every electron stated)";
    else
        advice="state the fill per l and m set, e.g. \"occupations\": [{\"irrep\": \"s\", \"up\": 1, \"down\": 1}, {\"irrep\": \"p{1,0}\", \"up\": 2, "
               "\"down\": 0}] (p{1,0} is the maximally stretched p pair p+1 p0; the m left out form an empty block)";
    Report("DegenerateIntegerFill", "a degenerate level filled by INTEGERS: "+where, Verdict::Warn,
           "the fill chose an orientation inside a shell the Hamiltonian holds degenerate, so the SCF has a flat direction (rotations inside "
           "the shell) and may crawl along it, stopping wherever the iteration cap finds it.  To split the levels on purpose: "+advice+".  "
           "Smearing (scf.smearingkT), degenerateLevelFill Shared and imposing the WHOLE group keep the levels DEGENERATE (a fractional, "
           "symmetric fill): they do not split them");
}

void ReportFlatDirection(const SCFIterator::DegenerateFillRecord& rec, bool converged, std::optional<double> fd)
{
    if (rec.levels.empty() || converged || !fd) return;
    const double rigorous=0.5*std::numbers::pi*(*fd);
    const double dE=kFlatDirectionCalibration*rigorous;
    Report("FlatDirection", std::format("stopped on a FLAT direction: [F,D] {:.2e} along the split shell; the energy may still move by ~{:.1e} Ha", *fd, dE),
           Verdict::Warn, std::format("the first fill split a degenerate level by integers and the stage stopped unconverged; estimate = (pi/2) x [F,D] = "
           "{:.2e} (the gradient times the largest rotation inside the shell: first order, not a bound) x calibration {} (kFlatDirectionCalibration, "
           "measured on the Si atom-in-box triplet) = {:.2e} Ha.  The answer depends on where the iteration cap found the orientation: split the "
           "levels on purpose (policy DegenerateIntegerFill)", rigorous, kFlatDirectionCalibration, dE), std::nullopt,
           qchem::report::json{{"fd",*fd},{"rigorous",rigorous},{"calibration",kFlatDirectionCalibration},{"energyUncertainty",dE}});
}

} // namespace qchem::policy
