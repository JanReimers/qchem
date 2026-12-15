// File: BasisSet/Gaussian/Evaluators/Imp/ExponentSets.C  The ExponentSet partition (bodies; the interface carries the design).
module qchem.BasisSet.Gaussian.ExponentSets;
import std.compat;

namespace qchem::BasisSet::Gaussian
{

ExponentSetTable::ExponentSetTable(std::vector<ContractionInput> in)
{
    auto sameCentre=[](const rvec3_t& a, const rvec3_t& b){ return a.x==b.x && a.y==b.y && a.z==b.z; };
    auto sameList=[](const rvec_t& a, const rvec_t& b)
    {
        if (a.size()!=b.size()) return false;
        for (size_t k=0;k<a.size();k++) if (a[k]!=b[k]) return false;
        return true;
    };
    std::vector<rvec3_t> centres;
    itsSetOf.resize(in.size());
    for (size_t c=0;c<in.size();c++)
    {
        if (in[c].end<=in[c].begin || (c>0 && in[c].begin!=in[c-1].end) || (c==0 && in[c].begin!=0))
            throw std::logic_error("ExponentSetTable: contraction "+std::to_string(c)+"'s function range is not contiguous with the one before");
        if (in[c].exponents.size()==0)
            throw std::logic_error("ExponentSetTable: contraction "+std::to_string(c)+" has no exponents");
        size_t s=0;
        for (; s<itsMembers.size(); s++)
            if (sameCentre(centres[s], in[c].centre) && sameList(itsExponents[s], in[c].exponents)) break;
        if (s==itsMembers.size())
        {
            itsMembers.emplace_back();
            itsExponents.push_back(in[c].exponents);
            centres.push_back(in[c].centre);
        }
        itsMembers[s].push_back(c);
        itsSetOf[c]=s;
        // The L-contraction groups: extend the open run when this contraction is in the same set with the same components.
        if (!itsGroups.empty())
        {
            const size_t f=itsGroups.back().first;   // the run's first contraction
            if (itsGroups.back().second==c && itsSetOf[f]==s && in[f].components==in[c].components) { itsGroups.back().second=c+1; continue; }
        }
        itsGroups.push_back({c,c+1});
    }
}

double ExponentSetMismatch(const rvec_t& a, const rvec_t& b)
{
    if (a.size()!=b.size()) throw std::invalid_argument("ExponentSetMismatch: the two exponent lists differ in length");
    double m=0.0;
    for (size_t k=0;k<a.size();k++) m=std::max(m, std::fabs(a[k]-b[k])/(0.5*(a[k]+b[k])));
    return m;
}

bool SameExponentSet(const rvec_t& a, const rvec_t& b)
{
    // The 0.1 % rule GaussianRF::operator== has always applied to a duplicate LMultiplet (|a-b| / mean < 1e-3), now the set rule too.
    return a.size()==b.size() && ExponentSetMismatch(a,b)<1e-3;
}

} // namespace qchem::BasisSet::Gaussian
