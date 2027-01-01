// File: BasisSet/Gaussian/PG_Cart/SymmetryAdapt.C
//! \file BasisSet/Gaussian/PG_Cart/SymmetryAdapt.C
//! \brief PG's factory hook for building a (Molecule-general) SymmetryAdaptedBasisSet from a raw PG basis.
//! \ingroup qcGaussian_BS
// PG's factory hook for building a (Molecule-general) SymmetryAdaptedBasisSet from a raw PG basis.
// The SymmetryAdaptedBasisSet class itself is basis-agnostic (qchem.BasisSet.Gaussian.Point.*); only this
// glue is PG-specific (it extracts AO LMultiplets from PG's PGData).  Lives in the PG namespace so it
// does not collide with the old PG_Cart::SymmetryAdapt used by the legacy SALC test.
export module qchem.BasisSet.Gaussian.PG_Cart.SymmetryAdapt;
import std.compat;
export import qchem.BasisSet;                              // tBasisSet<double>
import qchem.BasisSet.Gaussian.Point.SymmetryAdaptedBasisSet;    // the general SALC basis (return type)
import qchem.Structure;
import qchem.Types;
export import qchem.Symmetry.Molecule.SortingGroup;              // SortingGroup

export namespace qchem::BasisSet::Gaussian::PG_Cart
{

//! \brief The group that sorts the functions on the atoms \a atoms, the largest there is; \a tol in bohr.
Symmetry::Molecule::SortingGroup DetectSortingGroup(const Structure& atoms, double tol);
//! \brief The group \a stated on those atoms, or why it is none of theirs.
Symmetry::Molecule::SortingGroup::Detected DetectSortingGroup(const Structure& atoms, const Symmetry::Molecule::StatedGroup& stated, double tol);

//! \brief The raw molecular AO basis \a rawBasis, sorted into blocks by \a group, one per irrep.
//!
//! The orbital IBS yields its own AO LMultiplets (\c Gaussian::Orbital_1E_IBS::GetAoLMultiplets), \c SortingGroup::Sort combines them, and the blocks decorate the raw basis.
//! The returned object owns the raw basis (KeepAlive).  The atoms are in both arguments: \a group must be one of the molecule the basis stands on.
//! \image html salc_call_flow.svg "Structure + RawBasisSet -> SALC_IBS dataflow" width=640
//! (source: doc/diagrams/salc_call_flow.svg; add doc/diagrams to the Doxyfile IMAGE_PATH to render.)
::qchem::BasisSet::Gaussian::SymmetryAdaptedBasisSet*
SymmetryAdapt(std::shared_ptr<const ::qchem::BasisSet::tBasisSet<double>> rawBasis, const Symmetry::Molecule::SortingGroup& group);

} //namespace
