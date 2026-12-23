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
export import qchem.Structure;                               // Structure
import qchem.BasisSet.Gaussian.Point.SymmetryAdaptedBasisSet;    // the general SALC basis (return type)
export import qchem.Symmetry.Molecule.AbelianGroup;              // AbelianChoice (a stated subgroup)

export namespace qchem::BasisSet::Gaussian::PG_Cart
{

//! \brief Build a symmetry-adapted basis from a raw molecular AO basis + its structure:
//! \c Structure + \c RawBasisSet \f$\rightarrow\f$ \c SALC_IBS.  Pipeline: the orbital IBS yields its own AO
//! LMultiplets (\c Gaussian::Orbital_1E_IBS::GetAoLMultiplets) \f$\rightarrow\f$ detect the point group
//! \f$\rightarrow\f$ \c BuildSALCs \f$\rightarrow\f$ wrap.  The returned object owns the raw basis (KeepAlive).
//! \image html salc_call_flow.svg "Structure + RawBasisSet -> SALC_IBS dataflow" width=640
//! (source: doc/diagrams/salc_call_flow.svg; add doc/diagrams to the Doxyfile IMAGE_PATH to render.)
//! \a stated: a STATED abelian subgroup to block by instead of the detected group's (the policy layer checked it is a subgroup).
::qchem::BasisSet::Gaussian::SymmetryAdaptedBasisSet*
SymmetryAdapt(std::shared_ptr<const ::qchem::BasisSet::tBasisSet<double>> rawBasis, const Structure&, double tol=1e-4,
              const std::optional<Symmetry::Molecule::AbelianChoice>& stated=std::nullopt);

} //namespace
