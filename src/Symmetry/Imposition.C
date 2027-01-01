// File: Symmetry/Imposition.C  What a run IMPOSES, as its consumers ask it (V-BS-SYMMETRY S3).
//
// The interface is structure-neutral on purpose (user ruling B, 2026-11-03): a crystal's imposition realizes it today
// (qchem::CrystalImposition, resolved from the lattice and the options), and a molecule's imposed point group can realize it
// later (V-FACADE-PARITY) -- a run without one hands nullptr, which is a stage, not a design.
//! \brief qchem.Symmetry.Imposition: the symmetry a run is held to.
//! \ingroup qcSymmetry
//!
//! Rounding, or a start without the symmetry, lets a calculation drift away from the symmetry it should have.  \c SymmetryImposition gives the two groups that hold it there: one
//! averages the density in space, the other the density matrices of the two spins.
//!
//! \anchor SymmetryImposition_usage
//! \par Usage
//! \include Symmetry/examples/Imposition.C
export module qchem.Symmetry.Imposition;
import std.compat;
export import qchem.Symmetry.StarGroup;       // StarGroup (the density star average)
export import qchem.Symmetry.SpinPairGroup;   // SpinPairGroup (the average of the two spins' density matrices)

export namespace qchem::Symmetry
{

//! \brief What a run imposes, for each of the two that ask.
class SymmetryImposition
{
public:
    virtual ~SymmetryImposition() = default;
    //! The group over which the density matrices of the two spins are averaged, or null for none.
    virtual std::shared_ptr<const SpinPairGroup> PairGroup() const=0;
    //! The group over which the density in space is averaged, or null for none.
    virtual std::shared_ptr<const StarGroup> DensityGroup() const=0;
};

} // namespace qchem::Symmetry
