// One object for a crystal's symmetry: whoever chooses the group makes it, and each reader asks only the face it needs.
import std;
import qchem.Symmetry.StructureSymmetry;
import qchem.Blaze;
using namespace qchem;
using namespace qchem::Symmetry;

// A reader that wants to know which atoms are equivalent, and one that wants to know how the crystal may relax.
std::size_t DifferentAtoms(const SymmetryRelatedAtoms& atoms)
{
    std::size_t n = 0;
    for (std::size_t a=0; a<atoms.NumAtoms(); a++) if (atoms.RepresentativeOf(a)==a) n++;
    return n;
}
std::size_t FreeParameters(const SymmetricMoves& moves) {return moves.Displacements().columns() + moves.Strains().size();}

int main()
{
    // Two layers in a tetragonal cell, mirrored into each other: titanium at the origin, an oxygen above it and one below.
    const rmat3_t              cell{7,0,0, 0,7,0, 0,0,12};                          // lattice vectors in columns, bohr
    const std::vector<int>     species{22, 8, 8};
    const std::vector<rvec3_t> places{{0,0,0}, {0,0,0.3}, {0,0,0.7}};               // along the lattice vectors
    const std::vector<SymOp>   group{{{1,0,0, 0,1,0, 0,0,1}, {}}, {{0,-1,0, 1,0,0, 0,0,1}, {}}, {{-1,0,0, 0,-1,0, 0,0,1}, {}}, {{0,1,0, -1,0,0, 0,0,1}, {}},
                                     {{1,0,0, 0,1,0, 0,0,-1}, {}}, {{0,-1,0, 1,0,0, 0,0,-1}, {}}, {{-1,0,0, 0,-1,0, 0,0,-1}, {}}, {{0,1,0, -1,0,0, 0,0,-1}, {}}};

    const auto found = StructureSymmetry::Detect(cell, species, places, group, 1e-6);
    if (!found) {std::println("{}", found.Error()); return 1;}
    const StructureSymmetryPtr symmetry = *found;
    std::println("{} operations, {} different atoms, {} free parameters", symmetry->NumOps(), DifferentAtoms(*symmetry), FreeParameters(*symmetry));

    // Without its last operation the list is not a group.
    const auto broken = StructureSymmetry::Detect(cell, species, places, {group.begin(), group.end()-1}, 1e-6);
    std::println("seven operations: {}", broken ? "a group" : broken.Error());
    return DifferentAtoms(*symmetry)==2 && FreeParameters(*symmetry)==3 && !broken ? 0 : 1;
}
