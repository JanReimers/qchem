// File: BasisSet/Imp/Fit_IBS.C  The bodies of the scalar fit faces' metric dispatch (R1.0, user ruling 2026-08-23, go 2026-12-06).
module qchem.BasisSet.Orbital_DFT_IBS;
import std.compat;

namespace qchem::BasisSet
{

void FIT_SF_NonOrtho::AcceptMetric(FitMetricVisitor<double>& v) const {v.Solve(*this);}

namespace
{
//! The two-case visitor behind RequireDiagonalMetric: it keeps the Ortho face it is shown, and only that.
template <class T> struct DiagonalOnly;
template <> struct DiagonalOnly<double> : FitMetricVisitor<double>
{
    const FIT_SF_Ortho<double>* ortho=nullptr;
    void Diagonal(const FIT_SF_Ortho<double>& b) override {ortho=&b;}
    void Solve   (const FIT_SF_NonOrtho&) override {}
};
template <> struct DiagonalOnly<dcmplx> : FitMetricVisitor<dcmplx>
{
    const FIT_SF_Ortho<dcmplx>* ortho=nullptr;
    void Diagonal(const FIT_SF_Ortho<dcmplx>& b) override {ortho=&b;}
};
} //anonymous namespace

template <class T> std::shared_ptr<const FIT_SF_Ortho<T>> RequireDiagonalMetric(const std::shared_ptr<const FIT_SF_ABS<T>>& b, std::string_view who)
{
    if (!b) throw std::logic_error(std::string(who)+": needs a fit basis, got none");
    DiagonalOnly<T> v;
    b->AcceptMetric(v);
    if (!v.ortho)
        throw std::logic_error(std::string(who)+": the fit basis '"+b->Name()+"' has an overlap metric that needs a solve, and this consumer "
                               "needs a DIAGONAL metric (its projection divided by the diagonal is the fit) -- R1.0, FIT_SF_Ortho");
    return std::shared_ptr<const FIT_SF_Ortho<T>>(b, v.ortho);   // the aliasing constructor: co-owns b
}
template std::shared_ptr<const FIT_SF_Ortho<double>> RequireDiagonalMetric(const std::shared_ptr<const FIT_SF_ABS<double>>&, std::string_view);
template std::shared_ptr<const FIT_SF_Ortho<dcmplx>> RequireDiagonalMetric(const std::shared_ptr<const FIT_SF_ABS<dcmplx>>&, std::string_view);

} //namespace
