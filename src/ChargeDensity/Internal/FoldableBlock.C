// File: ChargeDensity/Internal/FoldableBlock.C  A density block that can join a k-FOLD: its orbital block and its D, for one call.
export module qchem.ChargeDensity.Internal.FoldableBlock;
import std.compat;
export import qchem.BasisSet.PairProjector;   // FoldBlockRef, FoldBlockD, PairProjector<dcmplx>
export import qchem.ChargeDensity;            // WeightedBlocks<T> (the whole-density pullback / virial)

export namespace qchem
{

//! \brief A periodic density BLOCK that can join its k-composite's fold (lane A 2026-11-22; user ruling "I agree A": the whole density
//! collocates itself).  The composite asks each of its blocks, through a cross-cast between abstract faces inside this library (the
//! leaves and the composite are one tightly coupled family, user 2026-11-22), and gathers the ones that answer into ONE
//! \c PairProjector<dcmplx>::ForwardBlocks call; a block that declines contracts by itself, as before.  Data-free.
//!
//! WHY THE LEAF DECIDES, NOT THE PROJECTOR: a leaf may project differently from the plain \f$D\f$ contraction (\c FactoredRho takes a
//! thin factor where the projector's forward \c FactorPays), and only the leaf knows; folding it anyway would change its projection.
//! The pair-weight objects of one whole-density derivative call, owned by the composite asking (each block's weights hold a reference to
//! that block's D: valid for the call).
using PairWeightStore = std::vector<std::unique_ptr<BasisSet::PairWeights>>;

class FoldableBlock
{
public:
    virtual ~FoldableBlock() = default;
    //! Append my orbital block to \a blocks and a reference to my D to \a Ds (valid while I am unchanged), and answer TRUE -- or answer
    //! FALSE, appending nothing, when projecting through \a p must stay my own call.
    virtual bool JoinFold(const BasisSet::PairProjector<dcmplx>& p, std::vector<BasisSet::FoldBlockRef>& blocks,
                          std::vector<BasisSet::FoldBlockD>& Ds) const=0;
    //! \brief Append my (block, spin, pair weights) to \a b, for ONE whole-density pullback or virial (\c tStatic_PC::PullbackBlocks, user
    //! ruling 2026-11-22 "yes"; the weights, user rulings 2026-12-19), my weights object going into \a store, and answer TRUE -- or FALSE,
    //! appending nothing, when my derivative must stay my own \c DM_Pullback call.  A real block in a complex run joins \a b's \c real list.
    virtual bool JoinPullback(ChargeDensity::WeightedBlocks<double>& b, PairWeightStore& store) const=0;
    virtual bool JoinPullback(ChargeDensity::WeightedBlocks<dcmplx>& b, PairWeightStore& store) const=0;
};

} // namespace qchem
