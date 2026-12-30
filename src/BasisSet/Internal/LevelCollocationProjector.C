// File: BasisSet/Internal/LevelCollocationProjector.C  The STAGE the ρ̃ and raw-raster projectors finish from: a density's collocation
//! \file BasisSet/Internal/LevelCollocationProjector.C
//! \brief The STAGE the ρ̃ and raw-raster projectors finish from: a density's collocation on a ladder of rasters (lane G option A step 2,
//! controller ruling 2026-12-06, on the user's ProjectionKey ruling of 2026-12-05).
//! \ingroup qcBasisSet
// on a ladder of rasters (lane G option A step 2, controller ruling 2026-12-06, on the user's ProjectionKey ruling of 2026-12-05).
//
// A ladder basis (GPW) collocates D level by level; ρ̃ (the Hartree fit, the mixer) and the raw XC raster are two linear finishes of that
// one collocation (\c LevelFinish).  This projector returns the collocation itself (\c LevelFields) under its own \c ContentKey, so a
// density keeps it once and both projectors finish from the kept copy (\c PairProjector::Stage / \c Finish).  Internal: only the two
// projectors that name it as their stage use it.
export module qchem.BasisSet.Internal.LevelCollocationProjector;
import std.compat;
export import qchem.BasisSet.PairProjector;   // PairProjector<dcmplx>, FoldBlockRef
import qchem.BasisSet.Orbital_DFT_IBS;        // cFIT_SF_ABS

export namespace qchem::BasisSet::Internal_Levels
{

//! The level projector on fit basis \a sf (co-owned), over the orbital basis set's overlap \a tables against it: ContentKey {"collocated
//! levels", sf's ID}.  Its per-block forward is the block's \c PairProjection::applyLevels, its k-fold \c applyLevelsFolded; a block without
//! them THROWS (ask \c BlockedPairProjection::Realizes(ProjectionRoute::Levels, blocks) first: the condition under which a ρ̃ or raw-raster
//! projector on \a sf names this as its stage).
std::shared_ptr<const PairProjector<dcmplx>> MakeLevelCollocationProjector(std::shared_ptr<const cFIT_SF_ABS> sf, BlockedPairProjection<dcmplx> tables);

} //namespace
