// File: BasisSet/Gaussian/Point/Imp/LMultipletTrim.C  The trim value and its reader decorator.
module qchem.BasisSet.Gaussian.Point.LMultipletTrim;
import std.compat;
import qchem.PeriodicTable;   // the element symbol in the report
import qchem.Structure;       // Site::Z

namespace qchem::BasisSet::Gaussian
{

bool LMultipletTrim::Removes(int Z, int l, const rvec_t& ex, size_t number) const
{
    for (const auto& s : removed)
    {
        if (s.Z!=Z || s.l!=l) continue;
        if (s.number>0) { if (s.number==number) return true; continue; }
        if (s.exponents.size()!=ex.size()) continue;
        bool same=true;
        for (size_t i=0;i<ex.size() && same;i++)
            same = fabs(s.exponents[i]-ex[i]) <= 1e-10*std::max(fabs(ex[i]),1.0);
        if (same) return true;
    }
    return false;
}

std::ostream& LMultipletTrim::Write(std::ostream& os) const
{
    if (removed.empty()) return os << "(none)";
    for (size_t i=0;i<removed.size();i++)
    {
        const auto& s=removed[i];
        os << (i?"; ":"") << thePeriodicTable().GetSymbol(s.Z);
        if (s.number>0) { os << " " << "spdfghik"[s.l] << " " << s.number; continue; }
        os << " l=" << s.l << " {";
        for (size_t k=0;k<s.exponents.size();k++) os << (k?",":"") << s.exponents[k];
        os << "}";
    }
    return os;
}

// Read the next Contraction the TRIM keeps.  A multi-l one (SP) survives with its untrimmed Ls; one whose
// every l is trimmed is skipped whole (the caller never sees it, so it is as if the file never held it).
GaussianRF* TrimmingReader::ReadNext(const Site& atom)
{
    while (std::unique_ptr<GaussianRF> rf{itsInner.ReadNext(atom)})
    {
        const rvec_t ex=rf->GetExponents();
        const std::vector<int> Ls=itsInner.GetLs();
        const auto before=std::ranges::find_if(itsRead, [&](const Read& r){ return r.Ls==Ls && r.rf==*rf; });
        std::vector<size_t> numbers;
        if (before!=itsRead.end()) numbers=before->numbers;   // a verbatim repeat: the reader's caller drops it, so it has no number of its own
        else
        {
            for (int l : Ls) numbers.push_back(1+std::ranges::count_if(itsRead, [&](const Read& r){ return std::ranges::contains(r.Ls, l); }));
            itsRead.push_back({*rf, Ls, numbers});
        }
        itsLs.clear();
        itsNumbers.clear();
        for (const auto& [l, number] : std::views::zip(Ls, numbers))
            if (!itsTrim.Removes(atom.Z, l, ex, number)) { itsLs.push_back(l); itsNumbers.push_back(number); }
        if (!itsLs.empty()) return rf.release();   // the caller owns it, exactly as from the inner reader
    }
    itsLs.clear();
    itsNumbers.clear();
    return nullptr;
}

} // namespace
