// File: BasisSet/Imp/PairProjector.C  The periodic face's default whole-density projection: block by block.
module qchem.BasisSet.PairProjector;
import std.compat;

namespace qchem::BasisSet
{

namespace {

//! The default \c ForwardBlocks: each block through its own \c Forward, summed (the additive identity adopts their realization).  A
//! \c FoldBorrower (V-PAIRPROJECTOR-D-BORROW): the projection fold's per-block default.
struct PerBlockForward : private FoldBorrower
{
    static Projections Sum(const PairProjector<dcmplx>& p, const std::vector<FoldBlockRef>& blocks, const std::vector<FoldBlockD>& Ds)
    {
        if (Ds.size()!=blocks.size())
            throw std::logic_error("PairProjector::ForwardBlocks: "+std::to_string(Ds.size())+" density matrices for "+std::to_string(blocks.size())+" blocks");
        Projections ro;
        for (const auto& [b,o,D] : std::views::zip(std::views::iota(size_t(0)), blocks, Ds))
        {
            const Lent d=LentD(D);
            if      (o.real  && d.real ) ro+=p.Forward(*o.real ).Forward(*d.real );
            else if (o.bloch && d.bloch) ro+=p.Forward(*o.bloch).Forward(*d.bloch);
            else throw std::logic_error("PairProjector::ForwardBlocks: block "+std::to_string(b)+"'s density matrix is not on the block's own face");
        }
        return ro;
    }
};

} //anon

Projections PairProjector<dcmplx>::ForwardBlocks(const std::vector<FoldBlockRef>& blocks, const std::vector<FoldBlockD>& Ds) const
{
    return PerBlockForward::Sum(*this, blocks, Ds);
}

} //namespace
