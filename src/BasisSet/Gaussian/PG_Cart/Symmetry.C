//! \file
//! \ingroup qcGaussian_BS
//! \brief Bridge from the Cartesian-Gaussian molecular basis to the symmetry machinery: extract the
//! \c AoLMultiplet layout (centres, monomials, normalization, LMultiplet types) that
//! \c Symmetry::Molecule::SortingGroup::Sort consumes.
export module qchem.BasisSet.Gaussian.PG_Cart.Symmetry;
import std.compat;
export import qchem.Symmetry.Molecule.OperationRep;   // AoLMultiplet
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.PGData;

export namespace qchem::BasisSet::Gaussian::PG_Cart
{
using namespace ::qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD;  // Cartesian glue moved out to PG_Cart_MnD

//! \brief The AO-LMultiplet layout of a (flattened) Cartesian PG basis: one \c AoLMultiplet per l of a Gaussian block,
//! carrying its centre, an \c LMultipletRep over its monomials, per-component normalization, a
//! centre-independent \c lMultipletType (so symmetry-equivalent LMultiplets match), and its \c offset in the global
//! AO ordering.
std::vector<Symmetry::Molecule::AoLMultiplet> ExtractAoLMultiplets(const PGData&);

} //namespace
