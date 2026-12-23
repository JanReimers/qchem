// File: BasisSet/Internal/PairWeightTable.C  A walk's WHOLE weight table, for kernels that contract a dense matrix.
//! \file BasisSet/Internal/PairWeightTable.C
//! \brief A walk's WHOLE weight table, for kernels that contract a dense matrix.
//! \ingroup qcBasisSet
//
// INTERNAL to the BasisSet family (CLAUDE.md: no .Internal. import across a library boundary).  For a block that is its own parent (a
// raw molecular block, a plane-wave block) the whole table IS the block's D, so exporting it beside the PairWeights face would be a door
// to D around the ChargeDensity hub (the bag again; controller's review 2026-12-19, V-BLOCK-DENSITY-SEAL).  Only a basis family's own
// derivative walk, whose kernel takes a dense table, builds one: the Gaussian species-field pullback and the plane-wave one-electron sums.
export module qchem.BasisSet.Internal.PairWeightTable;
import std.compat;
export import qchem.BasisSet.PairWeights;

export namespace qchem::BasisSet
{
//! The real weights of a whole image-0 table, \a w.NumFunctions() square: for a walk whose kernels take a dense real weight matrix (the
//! molecular species-field walk).  \a who names the walk in a throw.
rmat_t RealWeightTable(const PairWeights& w, const char* who);
//! The complex weights of a whole table (a plane-wave basis's sums over every (G, G') pair).
mat_t<dcmplx> ComplexWeightTable(const PairWeights& w, const char* who);
} // namespace qchem::BasisSet
