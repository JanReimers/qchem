// File: Calculation/Imp/BasisTrimPolicy.C  Policy BasisTrim's channel rule: which occupied channels a trim empties, and the refusal.
module qchem.BasisTrimPolicy;
import std.compat;
import qchem.BasisSet.Gaussian.Point.BasisFiles;            // BasisFile
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;    // Gaussian94Reader: the build's own reader
import qchem.ElectronConfiguration.AtomNR;                  // PseudoAtom_EC: the channels the atom occupies
import qchem.PeriodicTable;
import qchem.Policy;
import qchem.Structure;                                     // Site

namespace qchem::policy
{
using BasisSet::Gaussian::LMultipletTrim;

namespace
{
//! The angular momenta \a bsdFile gives element \a Z once \a trim is applied.
std::set<int> LsLeft(const std::string& bsdFile, int Z, const LMultipletTrim& trim)
{
    BasisSet::Gaussian::Gaussian94Reader file(BasisSet::Gaussian::BasisFile(bsdFile));
    BasisSet::Gaussian::TrimmingReader reader(file, trim);
    const Site atom{Z};
    reader.FindAtom(atom);
    std::set<int> ls;
    while (std::unique_ptr<BasisSet::Gaussian::GaussianRF> rf{reader.ReadNext(atom)})
        for (int l : reader.GetLs()) ls.insert(l);
    return ls;
}
} // namespace

std::vector<EmptiedChannel> ChannelsEmptiedBy(const LMultipletTrim& trim, const std::string& bsdFile,
                                              const std::vector<std::pair<std::string,int>>& species)
{
    std::vector<EmptiedChannel> emptied;
    for (const auto& [element, q] : species)
    {
        const int Z=thePeriodicTable().GetZ(element);
        if (std::ranges::none_of(trim.removed, [&](const auto& t){ return t.Z==Z; })) continue;
        const NLManifoldOccupations occupied=PseudoAtom_EC(Z, 0, q).NLManifolds();
        const std::set<int> written=LsLeft(bsdFile, Z, {}), left=LsLeft(bsdFile, Z, trim);
        std::set<int> ls;
        for (const auto& m : occupied) if (m.count>0) ls.insert(m.l);
        for (int l : ls)
            if (written.contains(l) && !left.contains(l)) emptied.push_back({element, q, l, ConfigurationText(occupied)});
    }
    return emptied;
}

void RequireTrimKeepsOccupied(const LMultipletTrim& trim, const std::string& bsdFile, const std::string& basisName,
                              const std::vector<std::pair<std::string,int>>& species, const std::string& fix)
{
    const std::vector<EmptiedChannel> emptied=ChannelsEmptiedBy(trim, bsdFile, species);
    if (emptied.empty()) return;
    std::string what, why;
    for (const auto& c : emptied)
    {
        what+=(what.empty() ? "" : " and ")+std::string("every ")+"spdf"[c.l]+" function of "+c.element;
        why +=(why .empty() ? "" : ", ")+c.element+" q"+std::to_string(c.q)+" occupies "+c.configuration;
    }
    std::ostringstream removed; trim.Write(removed);
    Refuse("BasisTrim", "a trim of "+basisName+" that removes "+what+" ("+removed.str()+")",
           why+": without those functions the run would solve another model, not the same one better conditioned -- To fix this, please state "+fix);
}

void RequireLtrimLeavesExponents(size_t nExponents, size_t ltrim)
{
    if (nExponents>3*ltrim) return;
    Refuse("BasisTrim", "atom.ltrim "+std::to_string(ltrim)+" on a list of "+std::to_string(nExponents)+" exponents",
           "it drops 3 x ltrim exponents from every occupied l, so none would be left -- To fix this, please state a smaller atom.ltrim, or more "
           "atom.exponents");
}

} // namespace qchem::policy
