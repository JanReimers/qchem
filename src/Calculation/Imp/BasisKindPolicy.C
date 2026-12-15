// File: Calculation/Imp/BasisKindPolicy.C  Policy BasisKind: what the run does with the KIND its orbital basis file states.
module qchem.BasisKindPolicy;
import std.compat;
import qchem.BasisSet.Gaussian.Point.BasisFiles;   // KindOfBasisFile, KindName
import qchem.BasisSet.Gaussian.Point.Factory;      // CheckPPProvenance: the file's declared q per element
import qchem.Pseudopotential.Set;                  // PseudopotentialSet::Get: the functional a set was generated for
import qchem.Policy;

namespace qchem::policy
{

void JudgeBasisKind(const std::string& bsdFile, const std::string& basisName, const std::string& ppSet,
                    const std::vector<std::pair<std::string,int>>& species)
{
    using BasisSet::Gaussian::BasisKind;
    const BasisSet::Gaussian::BasisFileKind kind=BasisSet::Gaussian::KindOfBasisFile(bsdFile);
    const std::string kindName=BasisSet::Gaussian::KindName(kind.kind);
    const bool fitFile = kind.kind==BasisKind::CoulombFit || kind.kind==BasisKind::ExchangeFit;
    if (fitFile)
        Refuse("BasisKind", "the orbital basis "+basisName+" is a "+kindName+" file",
               "an auxiliary (fitting) basis has no orbital span to solve the SCF in; state an all-electron or pp-valence orbital basis");
    if (kind.kind==BasisKind::PPValence)
    {
        if (ppSet.empty())
            Refuse("BasisKind", "the orbital basis "+basisName+" is a pp-valence ("+kind.ppSet+") file in a run with no pseudopotential",
                   "it has no core functions, so the core electrons would have nowhere to go; state the pseudopotential set ("
                   +kind.ppSet+") or an all-electron basis");
        try { BasisSet::Gaussian::CheckPPProvenance(bsdFile, species); }
        catch (const std::runtime_error& e)
        {
            Refuse("BasisKind", "the orbital basis "+basisName+" was made for another valence count than the run's pseudopotential",
                   std::string(e.what())+" -- state the matching species q, or a basis made for it");
        }
        const std::string fileFunctional=Pseudopotential::PseudopotentialSet::Get(kind.ppSet).Functional();
        const std::string runFunctional =Pseudopotential::PseudopotentialSet::Get(ppSet).Functional();
        if (fileFunctional!=runFunctional)
        {
            Report("BasisKind", "runs "+basisName+" ("+kind.ppSet+") under "+ppSet, Verdict::Warn,
                   "the basis was made for "+fileFunctional+" pseudopotentials and the run's are "+runFunctional+
                   ": the valence counts agree, so the run is a valid "+runFunctional+" calculation, but the exponents were not optimized "
                   "for these pseudopotentials (a model choice, pin 31)");
            return;
        }
        Report("BasisKind", basisName+" is pp-valence ("+kind.ppSet+")", Verdict::Choose,
               "a valence basis for the run's "+ppSet+" pseudopotentials");
        return;
    }
    Report("BasisKind", basisName+(kind.kind==BasisKind::Unstated ? " states no KIND" : " is "+kindName), Verdict::Choose,
           kind.kind==BasisKind::Unstated ? "a user's own file: nothing to judge (no shipped file is unstated)"
           : ppSet.empty() ? "an all-electron basis for an all-electron run"
           : "an all-electron basis under "+ppSet+": PPBasisCoreMismatch judges its core Contractions per species");
}

} // namespace qchem::policy
