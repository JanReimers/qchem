// The displacements of water's atoms that keep its symmetry, and the strains that keep a tetragonal cell tetragonal.
import std;
import qchem.Symmetry.StructureSymmetry;
import qchem.Blaze;
using namespace qchem;
using namespace qchem::Symmetry;

int main()
{
    // Water, with the four operations of C2v about its axis z.
    const std::vector<int>     species{8, 1, 1};
    const std::vector<rvec3_t> places{{0,0,0}, {0,1.43,1.11}, {0,-1.43,1.11}};                 // bohr
    const std::vector<SymOp>   c2v{{{1,0,0, 0,1,0, 0,0,1}, {}}, {{-1,0,0, 0,-1,0, 0,0,1}, {}}, {{-1,0,0, 0,1,0, 0,0,1}, {}}, {{1,0,0, 0,-1,0, 0,0,1}, {}}};
    const auto found = StructureSymmetry::Detect(species, places, c2v, 1e-6);
    if (!found) {std::println("{}", found.Error()); return 1;}
    const SymmetricMoves& moves = **found;

    // Nine coordinates, but only three ways to move: O along z, both H atoms along z, both H atoms outwards.
    const rmat_t J = moves.Displacements();
    std::println("water: {} coordinates, {} displacements that keep the symmetry", J.rows(), J.columns());
    for (std::size_t c=0; c<J.columns(); c++)
        std::println("  O moves by ({:.2f} {:.2f} {:.2f}), the first H by ({:.2f} {:.2f} {:.2f})", J(0,c), J(1,c), J(2,c), J(3,c), J(4,c), J(5,c));

    // One atom in a tetragonal cell, with the turns by 90 degrees about z: the cell may change along z, and in the plane across it.
    const std::vector<SymOp> c4{{{1,0,0, 0,1,0, 0,0,1}, {}}, {{0,-1,0, 1,0,0, 0,0,1}, {}}, {{-1,0,0, 0,-1,0, 0,0,1}, {}}, {{0,1,0, -1,0,0, 0,0,1}, {}}};
    const auto crystal = StructureSymmetry::Detect({6,0,0, 0,6,0, 0,0,9}, {14}, {{0,0,0}}, c4, 1e-6);
    if (!crystal) {std::println("{}", crystal.Error()); return 1;}
    const auto strains = (*crystal)->Strains();
    std::println("a tetragonal cell: {} strains", strains.size());
    return J.columns()==3 && strains.size()==2 ? 0 : 1;
}
