// File: Calculation/Imp/BasisTrimPolicy.C  Policy BasisTrim: the Contractions a trim takes, the occupied channels it empties, and the refusals.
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

using BasisSet::Gaussian::TrimmedLMultiplet;

namespace
{
constexpr std::string_view kLLetters="spdfghik";   // l = 0, 1, 2, ...

//! One Contraction the file gives an element: its angular momentum, its number among those of that l, its exponents.
struct FileContraction { int l; size_t number; rvec_t exponents; };

//! The Contractions \a bsdFile gives element \a Z once \a trim is applied, in file order (an SP block is one in s and one in p).
std::vector<FileContraction> ContractionsLeft(const std::string& bsdFile, int Z, const LMultipletTrim& trim)
{
    BasisSet::Gaussian::Gaussian94Reader file(BasisSet::Gaussian::BasisFile(bsdFile));
    BasisSet::Gaussian::TrimmingReader reader(file, trim);
    const Site atom{Z};
    reader.FindAtom(atom);
    std::vector<FileContraction> left;
    while (std::unique_ptr<BasisSet::Gaussian::GaussianRF> rf{reader.ReadNext(atom)})
        for (const auto& [l, number] : std::views::zip(reader.GetLs(), reader.GetNumbers()))
            if (std::ranges::none_of(left, [&](const auto& c){ return c.l==l && c.number==number; }))   // a verbatim repeat has the first's number
                left.push_back({l, number, rf->GetExponents()});
    return left;
}
size_t CountOf(int l, const std::vector<FileContraction>& cs) {return std::ranges::count(cs, l, &FileContraction::l);}

std::string Symbol(int Z) {return thePeriodicTable().GetSymbol(Z);}
//! "Li s 2": the second s Contraction of Li in the file.
std::string NameOf(int Z, int l, size_t number) {return Symbol(Z)+" "+kLLetters[l]+" "+std::to_string(number);}
std::string TextOf(const rvec_t& exponents)
{
    std::ostringstream os; os<<"{";
    for (size_t k=0;k<exponents.size();k++) os<<(k ? ", " : "")<<exponents[k];
    os<<"}";
    return os.str();
}
//! One entry of a deck's basis.trim, \a number as text (a number, or the N the reader fills in).
std::string DeckEntry(int Z, int l, const std::string& number)
{
    return "{\"el\": \""+Symbol(Z)+"\", \"l\": \""+kLLetters[l]+"\", \"contraction\": "+number+"}";
}
int QOf(int Z, const std::vector<std::pair<std::string,int>>& species)
{
    const auto s=std::ranges::find(species, Symbol(Z), &std::pair<std::string,int>::first);
    return s==species.end() ? 0 : s->second;
}
std::string OccupiesText(const EmptiedChannel& c) {return c.element+" q"+std::to_string(c.q)+" occupies "+c.configuration;}
std::string FunctionsText(const EmptiedChannel& c) {return std::string("every ")+kLLetters[c.l]+" function of "+c.element;}

//! Every entry that names a Contraction by number must find it.
void RequireNumbersExist(const LMultipletTrim& trim, const std::string& bsdFile, const std::string& basisName,
                         const std::vector<std::pair<std::string,int>>& species)
{
    for (const TrimmedLMultiplet& t : trim.removed)
    {
        if (t.number==0) continue;
        const std::string decided="basis.trim names "+NameOf(t.Z,t.l,t.number)+" of "+basisName;
        if (std::ranges::none_of(species, [&](const auto& s){ return s.first==Symbol(t.Z); }))
            Refuse("BasisTrim", decided, "the cell has no "+Symbol(t.Z)+" -- To fix this, please state an element of the cell, or drop the entry");
        const std::vector<FileContraction> all=ContractionsLeft(bsdFile, t.Z, {});
        if (std::ranges::any_of(all, [&](const auto& c){ return c.l==t.l && c.number==t.number; })) continue;
        std::string have;
        for (const auto& c : all) have+=(have.empty() ? "" : ", ")+NameOf(t.Z,c.l,c.number)+" "+TextOf(c.exponents);
        Refuse("BasisTrim", decided, "the file has no such contraction.  It lists, with their exponents: "+have
               +" -- To fix this, please state one of these numbers");
    }
}

//! An atom's last function of an l it occupies stays.
void RequireOccupiedKept(const LMultipletTrim& trim, const std::string& bsdFile, const std::string& basisName,
                         const std::vector<std::pair<std::string,int>>& species, const std::string& fix)
{
    const std::vector<EmptiedChannel> emptied=ChannelsEmptiedBy(trim, bsdFile, species);
    if (emptied.empty()) return;
    std::string what, why;
    for (const auto& c : emptied)
    {
        what+=(what.empty() ? "" : " and ")+FunctionsText(c);
        why +=(why .empty() ? "" : ", ")+OccupiesText(c);
    }
    std::ostringstream removed; trim.Write(removed);
    Refuse("BasisTrim", "a trim of "+basisName+" that removes "+what+" ("+removed.str()+")",
           why+": without those functions the run would solve another model, not the same one better conditioned -- To fix this, please state "+fix);
}

//! Fewer Contractions of an occupied l than the atom occupies levels of it: the run is still the user's to make, and it is told.
void WarnBelowOccupiedLevels(const LMultipletTrim& trim, const std::string& bsdFile, const std::string& basisName,
                             const std::vector<std::pair<std::string,int>>& species)
{
    for (const auto& [element, q] : species)
    {
        const int Z=thePeriodicTable().GetZ(element);
        if (std::ranges::none_of(trim.removed, [&](const auto& t){ return t.Z==Z; })) continue;
        const std::vector<FileContraction> written=ContractionsLeft(bsdFile, Z, {}), left=ContractionsLeft(bsdFile, Z, trim);
        const NLManifoldOccupations occupied=PseudoAtom_EC(Z, 0, q).NLManifolds();
        std::map<int,size_t> levels;
        for (const auto& m : occupied) if (m.count>0) ++levels[m.l];
        for (const auto& [l, n] : levels)
        {
            const size_t kept=CountOf(l,left);
            const bool theTrimLeftTooFew = kept<n && kept<CountOf(l,written);
            if (!theTrimLeftTooFew) continue;
            Report("BasisTrim", "run with "+std::to_string(kept)+" "+kLLetters[l]+" function"+(kept==1 ? "" : "s")+" on "+element+" ("+basisName+" trimmed)",
                   Verdict::Warn, element+" q"+std::to_string(q)+" occupies "+ConfigurationText(occupied)+", "+std::to_string(n)+" "+kLLetters[l]
                   +" levels, so fewer functions than that cannot hold them all and the energy can move by many mHa.  To fix this, please drop fewer "
                   +kLLetters[l]+" contractions in basis.trim");
        }
    }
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
        const std::vector<FileContraction> written=ContractionsLeft(bsdFile, Z, {}), left=ContractionsLeft(bsdFile, Z, trim);
        std::set<int> ls;
        for (const auto& m : occupied) if (m.count>0) ls.insert(m.l);
        for (int l : ls)
            if (CountOf(l,written)>0 && CountOf(l,left)==0) emptied.push_back({element, q, l, ConfigurationText(occupied)});
    }
    return emptied;
}

void JudgeStatedTrim(const LMultipletTrim& trim, const std::string& bsdFile, const std::string& basisName,
                     const std::vector<std::pair<std::string,int>>& species)
{
    if (trim.empty()) return;
    RequireNumbersExist(trim, bsdFile, basisName, species);
    RequireOccupiedKept(trim, bsdFile, basisName, species, "a basis.trim that keeps at least one function of that l");
    WarnBelowOccupiedLevels(trim, bsdFile, basisName, species);
}

void JudgeAutoTrimCut(const LMultipletTrim& trim, const std::string& bsdFile, const std::string& basisName,
                      const std::vector<std::pair<std::string,int>>& species, double orthoTol,
                      const std::function<CutConditioning(const LMultipletTrim&)>& conditioning)
{
    if (trim.empty()) return;
    const TrimmedLMultiplet cut=trim.removed.back();
    LMultipletTrim earlier=trim; earlier.removed.pop_back();   // each of these took ONE Contraction, or it had been refused
    const std::vector<FileContraction> before=ContractionsLeft(bsdFile, cut.Z, earlier), after=ContractionsLeft(bsdFile, cut.Z, trim);
    std::vector<size_t> taken;
    for (const auto& c : before)
        if (std::ranges::none_of(after, [&](const auto& a){ return a.l==c.l && a.number==c.number; })) taken.push_back(c.number);
    if (taken.size()<2)
    {
        RequireOccupiedKept(trim, bsdFile, basisName, species, "basis.autoTrim false (the basis runs as written, whatever its conditioning), a smaller "
                            "orthoTol, or a basis with fewer diffuse functions");
        return;
    }

    const std::string many=std::to_string(taken.size())+" "+kLLetters[cut.l]+" contractions of "+Symbol(cut.Z);
    std::string why="they share the exponents "+TextOf(cut.exponents)+", and autoTrim cuts by exponents";
    for (const auto& c : ChannelsEmptiedBy(trim, bsdFile, species))
        why+="; together they are "+FunctionsText(c)+", and "+OccupiesText(c)+", so the run would solve another model";
    std::ostringstream facts; facts<<std::setprecision(3)<<".  Cutting ONE of them";
    if (!earlier.empty()) { facts<<", after "; earlier.Write(facts); }
    facts<<", at orthoTol "<<orthoTol<<": ";
    for (size_t k=0;k<taken.size();k++)
    {
        LMultipletTrim one=earlier; one.removed.push_back({.Z=cut.Z, .l=cut.l, .number=taken[k]});
        const CutConditioning c=conditioning(one);
        facts<<(k ? "; " : "")<<NameOf(cut.Z,cut.l,taken[k])<<": min eig S "<<c.lambdaMin<<" at k="<<c.k<<", "<<c.aoDrops<<" AO drop"<<(c.aoDrops==1 ? "" : "s")<<" left";
    }
    std::string line;
    for (const TrimmedLMultiplet& t : earlier.removed)
    {
        const auto all=ContractionsLeft(bsdFile, t.Z, {});
        for (const auto& c : all) if (LMultipletTrim{{t}}.Removes(t.Z, c.l, c.exponents, c.number)) line+=DeckEntry(t.Z,c.l,std::to_string(c.number))+", ";
    }
    line="\"trim\": ["+line+DeckEntry(cut.Z,cut.l,"N")+"]";
    Refuse("BasisTrim", "basis.autoTrim of "+basisName+": its next cut would remove "+many+" at once",
           why+facts.str()+".  These numbers do not say what each cut costs in energy -- To fix this, please state in the basis block, in place of autoTrim, "
           +line+" with N the one to drop, and state the same trim in every phase of an energy difference");
}

void RequireLtrimLeavesExponents(size_t nExponents, size_t ltrim)
{
    if (nExponents>3*ltrim) return;
    Refuse("BasisTrim", "atom.ltrim "+std::to_string(ltrim)+" on a list of "+std::to_string(nExponents)+" exponents",
           "it drops 3 x ltrim exponents from every occupied l, so none would be left -- To fix this, please state a smaller atom.ltrim, or more "
           "atom.exponents");
}

} // namespace qchem::policy
