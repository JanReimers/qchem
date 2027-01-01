// File: Symmetry/Molecule/Irrep.C  A molecular point-group irrep (carries its Mulliken label).
//
// The Symmetry object a SymmetryAdapted_IBS carries: GetLabel() returns the
// Mulliken symbol ("A1", "B2", "Ag", ...), which is what decorates the orbital eigenvalue /
// occupation tables.  SequenceIndex orders the irreps (SortingGroup::Irreps).

//! \brief qchem.Symmetry.Molecule.Irrep: the symmetry label of a molecule's block: A1, B2, Ag, ...
//! \ingroup qcSymmetry
//!
//! The label knows its group, so the irreps of two groups are different keys even when their names or numbers agree.
//!
//! \anchor SymmetryMoleculeIrrep_usage
//! \par Usage
//! \include Symmetry/examples/MoleculeIrrep.C
export module qchem.Symmetry.Molecule.Irrep;
import std.compat;
export import qchem.Symmetry;

namespace qchem::Symmetry::Molecule {

//! \brief One irrep of a molecule's group.
export class Irrep
    : public virtual qchem::Symmetry::Symmetry
{
public:
    //! \brief Throws \c std::invalid_argument for a group that is no point group.
    //! \param label    The irrep's usual name, "B1g".
    //! \param index    Its place among the irreps of its group.
    //! \param group    The group's Schoenflies symbol, "D2h"; "D∞h" or "C∞v" for a linear molecule.
    //! \param partners The irrep's dimension: how many orbitals share one level, spin not counted.
    Irrep(const std::string& label, size_t index, const std::string& group, size_t partners=1);

    virtual size_t SequenceIndex    () const override {return itsIndex;}
    virtual IndexSpaceKey Space     () const override {return {.family=Family::PointGroup, .group=itsGroupId};}
    virtual std::string IndexSpace  () const override {return "PointGroup "+itsGroup;}
    virtual size_t GetDegeneracy    () const override {return itsPartners;}
    virtual size_t GetPrincipleOffset() const override {return 0;}
    virtual std::string GetLabel() const override {return itsLabel;}   //!< the Mulliken label

private:
    std::string itsLabel;
    size_t      itsIndex;
    std::string itsGroup;     //!< for \c IndexSpace()
    int         itsGroupId;   //!< the group as a number: the key field
    size_t      itsPartners;
};

} // namespace qchem::Symmetry::Molecule