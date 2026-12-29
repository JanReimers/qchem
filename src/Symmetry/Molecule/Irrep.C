// File: Symmetry/Molecule/Irrep.C  A 1-D molecular point-group irrep (carries its Mulliken label).
//
// The Symmetry object a SymmetryAdapted_IBS carries: GetLabel() returns the
// Mulliken symbol ("A1", "B2", "Ag", ...), which is what decorates the orbital eigenvalue /
// occupation tables.  Abelian groups only, so the degeneracy is 1.  SequenceIndex orders the
// irreps (their column order in the character table).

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
import qchem.Symmetry.Molecule.CharacterTable;   // AbelianGroupSymbols

namespace qchem::Symmetry::Molecule {

//! \brief The number of a group: its place in \c AbelianGroupSymbols.  Throws for a name that is not there.
export int PointGroupId(std::string_view symbol);

//! \brief One irrep of a molecule's group.
export class Irrep
    : public virtual qchem::Symmetry::Symmetry
{
public:
    //! \a label: the irrep's usual name; \a index: its row in the character table; \a group: the group's name, one of \c AbelianGroupSymbols (anything else throws).
    Irrep(const std::string& label, size_t index, const std::string& group)
        : itsLabel(label), itsIndex(index), itsGroup(group), itsGroupId(PointGroupId(group)) {}

    virtual size_t SequenceIndex    () const override {return itsIndex;}
    virtual IndexSpaceKey Space     () const override {return {.family=Family::PointGroup, .group=itsGroupId};}
    virtual std::string IndexSpace  () const override {return "PointGroup "+itsGroup;}
    virtual size_t GetDegeneracy    () const override {return 1;}      // abelian: 1-D irreps
    virtual size_t GetPrincipleOffset() const override {return 0;}
    virtual std::string GetLabel() const override {return itsLabel;}   //!< the Mulliken label

private:
    std::string itsLabel;
    size_t      itsIndex;
    std::string itsGroup;     //!< the abelian group's symbol, for \c IndexSpace()
    int         itsGroupId;   //!< its \c PointGroupId: the key field
};

} // namespace qchem::Symmetry::Molecule