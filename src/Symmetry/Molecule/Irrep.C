// File: Symmetry/Molecule/Irrep.C  A 1-D molecular point-group irrep (carries its Mulliken label).
//! \file Symmetry/Molecule/Irrep.C
//! \brief A 1-D molecular point-group irrep (carries its Mulliken label).
//! \ingroup qcSymmetry
//
// The Symmetry object a SymmetryAdapted_IBS carries: GetLabel() returns the
// Mulliken symbol ("A1", "B2", "Ag", ...), which is what decorates the orbital eigenvalue /
// occupation tables.  Abelian groups only, so the degeneracy is 1.  SequenceIndex orders the
// irreps (their column order in the character table).
export module qchem.Symmetry.Molecule.Irrep;
import std.compat;
export import qchem.Symmetry;

namespace qchem::Symmetry::Molecule {

//! \brief The id of an ABELIAN point group (the groups SCF blocking uses): its position in this fixed table, so a molecular irrep's
//! index space is an integer (\c IndexSpaceKey::group), the same in every run.  THROWS on a symbol outside the table, naming it.
export constexpr std::array<std::string_view,8> AbelianGroupSymbols{"C1","Cs","Ci","C2","C2v","C2h","D2","D2h"};
export int PointGroupId(std::string_view symbol);

export class Irrep
    : public virtual qchem::Symmetry::Symmetry
{
public:
    //! \a group = the abelian group's Schoenflies symbol (\c SALCs::group): two groups' irreps are different keys even where their
    //! column indices agree (CleanCode D-IRREP-INDEX-COLLIDE).  THROWS on a symbol outside \c AbelianGroupSymbols.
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