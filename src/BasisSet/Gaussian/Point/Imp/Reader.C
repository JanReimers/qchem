// File: BasisSet/Gaussian/Point/Imp/Reader.C  The one Contraction-reading loop of the Gaussian IrrepBasisSet readers, and its report rows.
module qchem.BasisSet.Gaussian.Point.Reader;
import std.compat;
import qchem.PeriodicTable;   // the element symbol of a row
import qchem.Reporting;       // basis.elements rows, only inside an open "basis" section
import qchem.BasisSet.Gaussian.ExponentSets;   // the 0.1 % set rule (SameExponentSet)
import qchem.Types;

namespace qchem::BasisSet::Gaussian
{

namespace
{
//! \a rf rebuilt on the exponents \a to (same length, each within 0.1 % of rf's): the same raw file coefficients, so each primitive's
//! normalization is re-folded at its new exponent.  A one-primitive radial is rebuilt uncontracted (its scale is the basis's ns).
std::unique_ptr<GaussianRF> OnExponents(const GaussianRF& rf, const rvec_t& to)
{
    const rvec_t from=rf.GetExponents();
    const rvec_t& c=rf.GetCoeffs();
    const int L=rf.GetL();
    if (from.size()==1) return std::make_unique<GaussianRF>(to[0], rf.GetCenter(), L);
    rvec_t raw(from.size());
    for (size_t k=0;k<from.size();k++)
    {
        rvec_t one(1), e(1); one[0]=1.0; e[0]=from[k];
        raw[k]=c[k]/GaussianRF(one, e, rf.GetCenter(), L).GetCoeffs()[0];   // the folded coefficient over its primitive's norm
    }
    return std::make_unique<GaussianRF>(raw, to, rf.GetCenter(), L);
}
std::string ListString(const rvec_t& v)
{
    std::ostringstream os; os.precision(10);
    for (size_t k=0;k<v.size();k++) os<<(k ? " " : "")<<v[k];
    return os.str();
}
}

std::vector<ReadContraction> ReadContractions(Reader& bsr, const Structure& cl, bool spherical)
{
    namespace rpt = qchem::report;
    // Announced where a caller set a home for it: the orbital basis's `basis` section, or a fit's own `fitbasis` row (D-REPORT-TREE-REVIEW
    // B3: the fit opens its row before it reads its file, so its elements land in it; under B2 the seed's fit is no longer built inside
    // the molecule's basis section, and a basis-only test filed no fit elements at all).
    const bool report=rpt::InSection("basis") || rpt::InSection("fitbasis");
    std::map<int,size_t> atoms;                    // Z -> atoms of it (the row's count)
    if (report) for (const Site& site : cl.Sites()) ++atoms[site.Z];
    std::map<int,bool> reported;                   // Z -> its row filed (once per element, from its first site)

    std::vector<ReadContraction> out;
    for (const Site& site : cl.Sites())
    {
        const size_t first=out.size();
        bsr.FindAtom(site);
        while (std::unique_ptr<GaussianRF> rf{bsr.ReadNext(site)})
        {
            const std::vector<int> newLs=bsr.GetLs();
            // THE 0.1 % EXPONENT-SET MERGE (user ruling 2026-12-08, "Keep 0.1 % merge"; ExponentSet note step S1): a contraction whose
            // exponents agree to 0.1 % with a set already read on this site joins that set, rebuilt on the set's (first-read) exponents,
            // so every engine sees ONE list per set.  Never silent: a console line and, inside a basis section, an `exponentSetMerges` row.
            for (size_t k=first; k<out.size(); ++k)
            {
                const rvec_t to=out[k].rf->GetExponents(), from=rf->GetExponents();
                if (!SameExponentSet(to, from)) continue;
                const double mis=ExponentSetMismatch(to, from);
                if (mis==0.0) break;                                       // already the set's list
                std::string ls; for (int l : newLs) ls+=(ls.empty() ? "" : ",")+std::to_string(l);
                std::cout<<"[basis] ExponentSet merge: "<<thePeriodicTable().GetSymbol(site.Z)<<" l="<<ls<<" exponents {"<<ListString(from)
                         <<"} take the set's {"<<ListString(to)<<"} (max relative difference "<<mis<<", the reader's 0.1 % rule)"<<std::endl;
                if (report)
                {
                    rpt::Row row("exponentSetMerges");
                    rpt::Set("element", thePeriodicTable().GetSymbol(site.Z));
                    rpt::Set("ls", ls);
                    rpt::Set("from", ListString(from));
                    rpt::Set("to", ListString(to));
                    rpt::Set("maxRelativeDifference", mis);
                }
                rf=OnExponents(*rf, to);
                break;
            }
            // The same Contraction twice IN THIS SITE'S ENTRY: drop the repeat.  The scan stays on this site (from \c first): GaussianRF's ==
            // calls centres within 0.01 bohr the same, so a scan over every site read so far dropped a SECOND ATOM's whole basis when two
            // sites sat closer than that (lane S 2026-12-19: H 0.008 bohr apart lost one H's functions; the imposed run then segfaulted in
            // the SALC build, a free one ran silently on half the basis).
            bool duplicate=false;
            for (size_t k=first; k<out.size(); ++k)
                if (*out[k].rf==*rf && out[k].Ls==newLs) { duplicate=true; break; }
            if (!duplicate) out.push_back({std::move(rf), newLs});          // another l on a shared radial: its own block
        }
        if (!report || reported[site.Z]) continue;
        reported[site.Z]=true;
        std::map<int,size_t> perL;                 // l -> Contractions carrying it on this atom
        size_t nFunctions=0;
        for (size_t i=first; i<out.size(); ++i)
            for (int l : out[i].Ls)
            {
                ++perL[l];
                nFunctions+= spherical ? size_t(2*l+1) : size_t((l+1)*(l+2)/2);
            }
        std::string perLCounts;
        for (const auto& [l,n] : perL) perLCounts+=(perLCounts.empty() ? "" : " ")+std::to_string(n)+(l<8 ? std::string(1,"spdfghik"[l]) : "(l="+std::to_string(l)+")");
        rpt::Row row("elements");
        rpt::Set("element",    thePeriodicTable().GetSymbol(site.Z));
        rpt::Set("Z",          (long)site.Z);
        rpt::Set("atoms",      (long)atoms[site.Z]);
        rpt::Set("contractions", perLCounts);
        rpt::Set("nFunctions", (long)nFunctions);
    }
    return out;
}

} //namespace qchem::BasisSet::Gaussian
