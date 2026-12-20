// File: BasisSet/Internal/Imp/PairWeightTable.C  The whole weight tables (moved from Imp/PairWeights.C 2026-12-19: internal to the family).
module qchem.BasisSet.Internal.PairWeightTable;
import std.compat;

namespace qchem::BasisSet
{

rmat_t RealWeightTable(const PairWeights& w, const char* who)
{
    const size_t n=w.NumFunctions();
    rmat_t A(n, n);
    std::vector<double> row(n);
    for (size_t i=0;i<n;i++)
    {
        w.Fill(i, 1, 0, n, ivec3_t(0,0,0), row.data());
        for (size_t j=0;j<n;j++) A(i,j)=row[j];
    }
    (void)who;
    return A;
}
mat_t<dcmplx> ComplexWeightTable(const PairWeights& w, const char* who)
{
    const size_t n=w.NumFunctions();
    mat_t<dcmplx> A(n, n);
    std::vector<dcmplx> row(n);
    for (size_t i=0;i<n;i++)
    {
        w.Fill(i, 1, 0, n, row.data());
        for (size_t j=0;j<n;j++) A(i,j)=row[j];
    }
    (void)who;
    return A;
}

} // namespace qchem::BasisSet
