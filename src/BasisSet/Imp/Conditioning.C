// File: BasisSet/Imp/Conditioning.C  The basis conditioning report.
module qchem.BasisSet.Conditioning;
import std.compat;
import qchem.NanMax;   // NanMax / NanMin: a max or min that keeps a NaN (D-NAN-SWALLOW-PROD)
import qchem.BasisSet.Orbital_1E_IBS;
import qchem.LASolver;
import qchem.LASolver.OverlapConditioning;
import qchem.Reporting;
import qchem.FormatGuard;   // FormatGuard
import qchem.Symmetry;

namespace qchem::BasisSet
{

//! Every block of \a bs at its CONSTRUCTED scalar, with its spectrum: the basis's ONE cached S and its eigendecomposition, built once
//! per block (\c tBasisSet::GetOverlapSpectrum, user rulings Q1 and Q6 2026-12-13), so the three walks below share one
//! diagonalisation per block with each other and with the run's LASolver frames.  \a f(b, spectrum).  The walk is the basis's own
//! \c ForEachBlock (the one real/complex branch).
template <class T, class F> static void ForEachBlockWithSpectrum(const tBasisSet<T>& bs, F&& f)
{
    const SpatialBlockedSpectrum& sp=bs.GetOverlapSpectrum();
    bs.ForEachBlock([&]<class U>(size_t, const Orbital_1E_IBS<U>* b) {f(b, sp.template Of<U>(SpatialIrrep(b->GetSymt())));});
}

template <class T> size_t ReportConditioning(const tBasisSet<T>& bs, double dropFloor)
{
    namespace rpt = qchem::report;
    size_t removed=0, wouldDrop=0, nBlocks=0;
    double lambdaMin=0.0, cond=0.0;
    std::string lambdaMinAt, condAt;
    ForEachBlockWithSpectrum(bs, [&](const auto* b, const auto& sp)   // analytic: no grids needed
    {
        const auto& S=sp.S();
        const std::string label=b->GetSymmetry().GetLabel();
        const OverlapConditioning c=AnalyzeOverlap(sp);
        {
            rpt::Row row("perIrrep");
            rpt::Set("irrep",      label);
            rpt::Set("nFunctions", (long)b->GetNumFunctions());
            rpt::Set("real",       b->IsReal());   // TRIM fact from the irrep (doc/RealComplexPlan.md Step 1)
            rpt::Set("runsReal",   std::is_same_v<typename std::decay_t<decltype(S)>::ElementType,double>);   // the block's CONSTRUCTED scalar (3c-3 evidence)
            rpt::Set("lambdaMin",  c.lambdaMin, {"",3});   // the display precision travels with the value (Reporting R4)
            rpt::Set("lambdaMax",  c.lambdaMax, {"",3});
            rpt::Set("cond",       c.cond, {"",3});
        }
        // REDUNDANT AOs, a REPORT: what a pivoted Cholesky would drop (empty on a healthy basis).  Nothing is removed here -- the
        // trim that removes LMultiplets is the vet stage (basis.autoTrim); the key said "removed" once and was read as a removal.
        for (size_t idx : PivotedCholeskyDropsBelow(sp, dropFloor))
        {
            rpt::Row r("redundant");
            rpt::Set("irrep", label);
            rpt::Set("index", (long)idx);
            ++removed;
        }
        if (S.rows()==0) return;
        if (nBlocks==0 || c.lambdaMin<lambdaMin) { lambdaMin=c.lambdaMin; lambdaMinAt=label; }
        if (nBlocks==0 || c.cond>cond)           { cond=c.cond;           condAt=label; }
        wouldDrop+=c.wouldDrop;
        ++nBlocks;
    });
    {
        rpt::Scope summary("conditioning");
        rpt::Set("lambdaMin",   lambdaMin, {"",3});
        rpt::Set("lambdaMinAt", lambdaMinAt);
        rpt::Set("cond",        cond, {"",3});
        rpt::Set("condAt",      condAt);
        rpt::Set("floor",       ConditioningFloor);
        rpt::Set("wouldDrop",   (long)wouldDrop);
    }
    // Straight to cout, like the other tagged lines: report::Log is silent in a run with no console, and this line must never be.
    qchem::FormatGuard keep(std::cout);
    std::cout<<"[basis trim] report only: "<<nBlocks<<" block(s), min eig S "<<std::scientific<<std::setprecision(3)<<lambdaMin<<" at "
             <<lambdaMinAt<<", max cond(S) "<<cond<<" at "<<condAt<<", "<<wouldDrop<<" AO(s) would drop at floor "<<std::setprecision(0)
        <<ConditioningFloor<<std::defaultfloat<<std::endl;
    return removed;
}

template <class T> double MinOverlapEigenvalue(const tBasisSet<T>& bs)
{
    double lmin=1e300;
    ForEachBlockWithSpectrum(bs, [&](const auto*, const auto& sp)
    {
        lmin=qchem::NanMin(lmin, AnalyzeOverlap(sp).lambdaMin);
    });
    return lmin;
}

template <class T> std::optional<SingularOverlap> NumericallySingularOverlap(const tBasisSet<T>& bs)
{
    std::optional<SingularOverlap> worst;
    double worstRatio=0.0;
    ForEachBlockWithSpectrum(bs, [&](const auto* b, const auto& sp)
    {
        const auto& S=sp.S();
        if (S.rows()==0) return;
        const OverlapConditioning c=AnalyzeOverlap(sp);
        const double floor=RoundoffEigenvalueFloor(S.rows(), c.lambdaMax);
        if (c.lambdaMin>floor) return;
        const double ratio=c.lambdaMin/floor;   // <= 1; the most negative is the worst
        if (!worst || ratio<worstRatio)
        {
            worst=SingularOverlap{b->GetSymmetry().GetLabel(), S.rows(), c.lambdaMin, c.lambdaMax, floor};
            worstRatio=ratio;
        }
    });
    return worst;
}

template std::optional<SingularOverlap> NumericallySingularOverlap<double>(const tBasisSet<double>&);
template std::optional<SingularOverlap> NumericallySingularOverlap<dcmplx>(const tBasisSet<dcmplx>&);
template size_t ReportConditioning<double>(const tBasisSet<double>&, double);
template size_t ReportConditioning<dcmplx>(const tBasisSet<dcmplx>&, double);
template double MinOverlapEigenvalue<double>(const tBasisSet<double>&);
template double MinOverlapEigenvalue<dcmplx>(const tBasisSet<dcmplx>&);

} // namespace qchem::BasisSet
