// File: Symmetry/Imp/SALC.C  Build the SALC transform O by irrep projection.
module qchem.Symmetry.Molecule.SALC;
import std.compat;
import qchem.Blaze;
import qchem.NanMax;

namespace qchem::Symmetry::Molecule
{

namespace
{
//! An orthonormal basis of a matrix's columns, and the length of the longest column it does not reach.
struct ColumnSpace {std::vector<rvec_t> basis; double leftOver=0;};
//! Gram-Schmidt on a projector, column by column.  A column whose new part is SHORT is passed over: normalising a part of length x multiplies its roundoff by 1/x,
//! and the false direction then shows as one column too many.  A molecule turned a billionth of a radian from its axes has such columns (a p function's part in the
//! wrong irrep).  None is needed: while k columns are missing, the squares of the n new parts add up to at least k, so one of them is at least sqrt(k/n) long.
ColumnSpace OrthonormalColumns(const rmat_t& P)
{
    constexpr double kShort=1e-3;   // roundoff grows to 1e-13, and nothing is missed below a million functions
    ColumnSpace c;
    auto newPart=[&](size_t j)
    {
        rvec_t v = blazem::column(P, j);
        for (const auto& b : c.basis) v -= blazem::dot(b, v) * b;
        return v;
    };
    std::vector<size_t> passed;
    for (size_t j=0;j<P.columns();++j)
    {
        const rvec_t v=newPart(j);
        if (const double length=blazem::norm(v); length>kShort) c.basis.push_back(rvec_t(v/length)); else passed.push_back(j);
    }
    for (size_t j : passed) c.leftOver=NanMax(c.leftOver, blazem::norm(newPart(j)));
    return c;
}
}

SALCs BuildSALCs(const std::vector<AoLMultiplet>& lMultiplets, const AbelianGroup& g,
                 const rvec3_t& origin, double tol)
{
    size_t nAO = 0;
    for (const auto& s : lMultiplets) nAO = std::max(nAO, s.offset + s.nComponents());  // angular-agnostic (Cart or sph)
    const size_t nops = g.ops.size();
    const double h = double(nops);

    // Operation representation matrices M(g) on the AO basis.
    std::vector<rmat_t> M; M.reserve(nops);
    for (const auto& op : g.ops) M.push_back(BuildOperationRep(lMultiplets, op.W, origin, tol));

    SALCs out;
    out.group=g.table.symbol;   // the irreps' index space (CleanCode D-IRREP-INDEX-COLLIDE)
    out.O = rmat_t(nAO, nAO, 0.0);
    out.irrep.resize(nAO);
    out.blockStart.push_back(0);
    for (const auto& op : g.ops) out.ops.push_back({op.W, origin-op.W*origin});

    size_t col = 0;
    for (size_t r=0; r<g.table.nIrreps(); ++r)
    {
        // Projector onto irrep r:  P = (1/h) sum_g chi_r(g) M(g).
        rmat_t P(nAO, nAO, 0.0);
        for (size_t k=0;k<nops;++k) P += double(g.table.chi[r][k]) * M[k];
        P /= h;

        double trace=0; for (size_t i=0;i<nAO;++i) trace+=P(i,i);
        const size_t rank=size_t(std::max(0.0,std::round(trace)));   // the trace of a projector is its rank
        const ColumnSpace c=OrthonormalColumns(P);
        // Checked before the columns are written, which would run past the end of O: the ranks add up to nAO only for a group.
        if (std::fabs(trace-double(rank))>1e-6 || c.basis.size()!=rank || !(c.leftOver<=1e-9) || col+rank>nAO)
            throw std::logic_error("BuildSALCs: irrep "+g.table.irreps[r]+" of "+g.table.symbol+": its projector's trace is "+std::to_string(trace)+", and "
                                   +std::to_string(c.basis.size())+" columns leave "+std::format("{:.1e}",c.leftOver)+" of it: the operations are not a group on this basis");

        for (const auto& b : c.basis)
        {
            for (size_t i=0;i<nAO;i++) out.O(i,col) = b[i];
            out.irrep[col] = g.table.irreps[r];
            ++col;
        }
        out.blockStart.push_back(col);
    }
    if (col!=nAO) throw std::logic_error("BuildSALCs: "+std::to_string(col)+" columns for "+std::to_string(nAO)+" functions");
    return out;
}

} //namespace
