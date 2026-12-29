// File: Symmetry/CharacterTable.C  Character tables of the abelian (D2h-family) point groups.
//! \file Symmetry/Molecule/CharacterTable.C
//! \brief Character tables of the abelian (D2h-family) point groups.
//! \ingroup qcSymmetry
//
// Stage 3 of the molecular-symmetry plan.  SCF blocking uses only the 8 abelian point groups
// (D2h and its subgroups); their irreps are all 1-dimensional with characters +/-1, so each
// table is a small +/-1 matrix.  The irrep names are the Mulliken labels that will decorate
// the orbital eigenvalue / occupation tables.  Operations are identified by canonical tags
// (E, C2z, C2y, C2x, i, sxy, sxz, syz, sh) so the geometric builder can produce a concrete
// SymOp per column and the SALC projector can pair chi(g) with the operation rep M(g).
export module qchem.Symmetry.Molecule.CharacterTable;
import std.compat;

export namespace qchem::Symmetry::Molecule
{

struct CharacterTable
{
    std::string                   symbol;   // abelian group, e.g. "C2v"
    std::vector<std::string>      opTags;   // canonical operation tags, one per column
    std::vector<std::string>      irreps;   // Mulliken labels, one per row
    std::vector<std::vector<int>> chi;      // chi[irrep][op] in {+1,-1}; size nIrreps x order

    size_t order()   const { return opTags.size(); }   // group order h (abelian: = #classes)
    size_t nIrreps() const { return irreps.size(); }
};

//! The abelian point groups whose irreps are all real and one-dimensional: \f$D_{2h}\f$ and its subgroups, in a fixed order (a group's
//! position is its id, \c PointGroupId).
constexpr std::array<std::string_view,8> AbelianGroupSymbols{"C1","Cs","Ci","C2","C2v","C2h","D2","D2h"};

//! Is \a group one of \c AbelianGroupSymbols?
bool IsAbelianGroupName(std::string_view group);

//! The character table of the abelian point group \a symbol.  Throws \c std::invalid_argument for a name outside \c AbelianGroupSymbols.
CharacterTable AbelianCharacterTable(const std::string& symbol);

} //namespace
