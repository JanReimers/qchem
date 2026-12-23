//! \file
//! \ingroup qcGaussian_BS
//! \brief Bridge from the in-house spherical-Gaussian molecular basis (PG_Spherical_MnD) to the symmetry
//! machinery: extract the \c AoLMultiplet layout the representation/SALC builders consume -- the spherical
//! counterpart of \c PG_Cart::ExtractAoLMultiplets.  Each LMultiplet's components are the real solid harmonics, and
//! the rep is built from the basis's OWN Cartesian expansion (\c SphData::comps[].terms) in the exact
//! \f$m\f$-ordering and coefficients the basis uses -- self-consistent, no foreign convention to match
//! (see doc/OldPlans/SphericalSALCPlan.md S3a).
export module qchem.BasisSet.Gaussian.Point.PG_Spherical.Symmetry;
import std.compat;
export import qchem.Symmetry.Molecule.OperationRep;   // AoLMultiplet
import qchem.BasisSet.Gaussian.Evaluators.PG_Spherical_MnD;   // SphData

export namespace qchem::BasisSet::Gaussian::PG_Spherical
{
using Evaluators::PG_Spherical_MnD::SphData;

//! \brief The AO-LMultiplet layout of a (flattened) spherical-Gaussian basis: one \c AoLMultiplet per LMultiplet,
//! its components the real solid harmonics.  Its \c SphericalLMultipletRep is built from each harmonic's Cartesian
//! expansion (in the basis's own \f$m\f$-ordering) with per-component normalization, so \c BuildOperationRep
//! produces the correct spherical operation rep.  (Point set reuses \c PG_Cart::StructureToSymPoints --
//! basis-independent.)
std::vector<Symmetry::Molecule::AoLMultiplet> ExtractAoLMultiplets(const SphData&);

} //namespace
