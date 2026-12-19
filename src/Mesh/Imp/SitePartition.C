// File: Mesh/Imp/SitePartition.C  The CSR shares record's two answers.
module qchem.Mesh.SitePartition;
import std.compat;

namespace qchem::qcMesh
{

SiteShares::SiteShares(size_t nSites, std::vector<size_t> begin, std::vector<uint32_t> site, std::vector<double> share)
    : itsNSites(nSites), itsBegin(std::move(begin)), itsSite(std::move(site)), itsShare(std::move(share))
{
    if (itsBegin.empty() || itsSite.size()!=itsShare.size() || itsBegin.back()!=itsSite.size())
        throw std::invalid_argument("SiteShares: the CSR arrays do not agree (begin needs NPoints+1 entries ending at the share count)");
    for (uint32_t a : itsSite) if (a>=itsNSites) throw std::invalid_argument("SiteShares: a share names a site past NSites");
    for (double w : itsShare)
        if (!std::isfinite(w) || w<0.0) throw std::logic_error("SiteShares: a share is negative or not finite (the partition is broken)");
}

rvec_t SiteShares::Integrals(const rvec_t& f, double w) const
{
    if (f.size()!=NPoints())
        throw std::invalid_argument("SiteShares::Integrals: "+std::to_string(f.size())+" field values for "+std::to_string(NPoints())+" points");
    rvec_t out(itsNSites, 0.0);
    for (size_t g=0; g+1<itsBegin.size(); g++)
        for (size_t q=itsBegin[g]; q<itsBegin[g+1]; q++) out[itsSite[q]]+=itsShare[q]*f[g];
    for (size_t a=0; a<itsNSites; a++) out[a]*=w;
    return out;
}

rvec_t SiteShares::Integrals(const rvec_t& f, const rvec_t& w) const
{
    if (f.size()!=NPoints() || w.size()!=NPoints())
        throw std::invalid_argument("SiteShares::Integrals: "+std::to_string(f.size())+" field values and "+std::to_string(w.size())
                                    +" weights for "+std::to_string(NPoints())+" points");
    rvec_t out(itsNSites, 0.0);
    for (size_t g=0; g+1<itsBegin.size(); g++)
        for (size_t q=itsBegin[g]; q<itsBegin[g+1]; q++) out[itsSite[q]]+=itsShare[q]*w[g]*f[g];
    return out;
}

double SiteShares::MaxUnitDeviation() const
{
    double dev=0.0;
    for (size_t g=0; g+1<itsBegin.size(); g++)
    {
        double s=0.0;
        for (size_t q=itsBegin[g]; q<itsBegin[g+1]; q++) s+=itsShare[q];
        const double d=std::fabs(s-1.0);
        if (!(d<=dev)) dev=d;   // NaN-aware: a non-finite share must read as a deviation, never vanish into std::max
    }
    return dev;
}

double SiteShares::MaxDeviationFrom(const SiteShares& o) const
{
    if (o.NPoints()!=NPoints() || o.itsNSites!=itsNSites)
        throw std::invalid_argument("SiteShares::MaxDeviationFrom: the two records hold different points or sites");
    double dev=0.0;
    std::vector<double> row(itsNSites, 0.0);
    for (size_t g=0; g+1<itsBegin.size(); g++)
    {
        std::fill(row.begin(), row.end(), 0.0);
        for (size_t q=itsBegin[g]; q<itsBegin[g+1]; q++) row[itsSite[q]]+=itsShare[q];
        for (size_t q=o.itsBegin[g]; q<o.itsBegin[g+1]; q++) row[o.itsSite[q]]-=o.itsShare[q];
        for (double d : row) if (!(std::fabs(d)<=dev)) dev=std::fabs(d);   // NaN-aware, as MaxUnitDeviation
    }
    return dev;
}

} // namespace qchem::qcMesh
