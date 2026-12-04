// File: Calculation/Imp/BasisUsageHistory.C  The run report's basis-usage blocks, and policy BasisUsageHistory (their size cap).
module qchem.BasisUsageHistory;
import std.compat;
import qchem.Policy;
import qchem.Reporting;

namespace qchem::policy
{

static rvec_t Rounded(const rvec_t& p)   // to 1e-4: a heat map's resolution, and a quarter of the json a full double would take
{
    rvec_t r(p.size());
    for (size_t i=0;i<p.size();++i) r[i]=std::round(p[i]*1e4)/1e4;
    return r;
}

void BasisUsageHistory::Clear()
{
    itsKept.clear(); itsLast.reset(); itsSeen=0; itsEvery=1; itsValuesPerRow=0;
}

void BasisUsageHistory::Add(const SCFIterator::IterationRow& row)
{
    if (row.usage.empty()) return;
    const size_t position=++itsSeen;
    itsLast=row;
    itsValuesPerRow=0; for (const auto& b : row.usage) itsValuesPerRow+=b.pop.size();
    if ((position-1)%itsEvery!=0) return;
    Kept k{position, row.iteration, {}};
    for (const auto& b : row.usage) k.pop.push_back(Rounded(b.pop));
    itsKept.push_back(std::move(k));
    // THE CAP: over budget, double the stride and drop the rows off it (the first row, position 1, is on every stride).
    while (double(itsKept.size()+1)*double(itsValuesPerRow)*kBytesPerValue>kCapBytes && itsKept.size()>1)
    {
        itsEvery*=2;
        std::erase_if(itsKept, [this](const Kept& r){ return (r.position-1)%itsEvery!=0; });
    }
}

void BasisUsageHistory::ReportThinning() const
{
    if (itsEvery<=1 || !itsLast) return;
    std::ostringstream decided, why;
    decided<<"kept every "<<itsEvery<<"th iteration's basis usage plus the last ("<<itsKept.size()+(itsKept.back().position==itsSeen ? 0 : 1)
           <<" of "<<itsSeen<<" rows) in scf.basisUsage.usageHistory";
    why<<"the whole history would be ~"<<std::fixed<<std::setprecision(1)<<double(itsSeen)*double(itsValuesPerRow)*kBytesPerValue/1048576.0
       <<" MB of json ("<<itsValuesPerRow<<" populations a row), over its "<<kCapBytes/1048576.0<<" MB cap";
    Report("BasisUsageHistory", decided.str(), Verdict::Choose, why.str(), std::nullopt,
           qchem::report::json{{"every",(long)itsEvery},{"rows",(long)itsSeen},{"valuesPerRow",(long)itsValuesPerRow},
                               {"capBytes",kCapBytes},{"bytesPerValue",kBytesPerValue}});
}

void BasisUsageHistory::File()
{
    namespace rpt = qchem::report;
    if (!itsLast) { Clear(); return; }
    rpt::json rows=rpt::json::array();            // the committed fill, full precision, one row per function
    for (const auto& b : itsLast->usage)
        for (size_t i=0;i<b.pop.size();++i) rows.push_back(rpt::json{{"irrep",b.irrep},{"index",(long)i},{"pop",b.pop[i]}});
    rpt::Set("usage", std::move(rows));

    rpt::json irreps=rpt::json::array(), iterations=rpt::json::array(), pop=rpt::json::array();
    for (const auto& b : itsLast->usage) irreps.push_back(b.irrep);
    const auto put=[&](size_t iteration, const std::vector<rvec_t>& blocks)
    {
        rpt::json r=rpt::json::array();
        for (const auto& p : blocks) { std::vector<double> v(p.size()); for (size_t i=0;i<p.size();++i) v[i]=p[i]; r.push_back(std::move(v)); }
        iterations.push_back((long)iteration);
        pop.push_back(std::move(r));
    };
    for (const auto& k : itsKept) put(k.iteration, k.pop);
    if (itsKept.empty() || itsKept.back().position!=itsSeen)   // the last row always closes the history
    {
        std::vector<rvec_t> last; for (const auto& b : itsLast->usage) last.push_back(Rounded(b.pop));
        put(itsLast->iteration, last);
    }
    rpt::Set("usageHistory", rpt::json{{"irreps",irreps},{"every",(long)itsEvery},{"iterations",iterations},{"pop",pop}});
    Clear();
}

} // namespace qchem::policy
