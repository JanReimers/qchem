// The symmetry of a molecule and of a crystal: whoever chooses the group detects it, and each reader asks only the face it needs.
import std;
import qchem.Symmetry.StructureSymmetry;
import qchem.Blaze;
using namespace qchem;
using namespace qchem::Symmetry;

// A reader that wants to know which atoms are equivalent, and one that wants to know how the structure may relax.
std::size_t DifferentAtoms(const SymmetryRelatedAtoms& atoms)
{
    std::size_t n = 0;
    for (std::size_t a=0; a<atoms.NumAtoms(); a++) if (atoms.RepresentativeOf(a)==a) n++;
    return n;
}
std::size_t FreeParameters(const SymmetricMoves& moves) {return moves.Displacements().columns() + moves.Strains().size();}

int main()
{
    // Water and carbon dioxide: species, positions in bohr, and how far an atom may miss its image.
    const auto water = StructureSymmetry::Detect({8, 1, 1}, {{0,0,0.22}, {0,1.43,-0.89}, {0,-1.43,-0.89}}, 1e-4);
    std::println("water: {}, {} operations", water->PointGroupName(), water->NumOps());
    const auto dioxide = StructureSymmetry::Detect({6, 8, 8}, {{0,0,0}, {0,0,2.2}, {0,0,-2.2}}, 1e-4);
    std::println("carbon dioxide: {}, and with turns by a sixth {} operations", dioxide->PointGroupName(), dioxide->WithAxisOrder(6)->NumOps());

    // Two layers in a tetragonal cell, mirrored into each other: titanium at the origin, an oxygen above it and one below.
    const rmat3_t              cell{7,0,0, 0,7,0, 0,0,12};                          // lattice vectors in columns, bohr
    const std::vector<int>     species{22, 8, 8};
    const std::vector<rvec3_t> places{{0,0,0}, {0,0,0.3}, {0,0,0.7}};               // along the lattice vectors
    const StructureSymmetryPtr symmetry = StructureSymmetry::Detect(cell, species, places, 1e-4);
    std::println("crystal: {}, {} operations, {} different atoms, {} free parameters", symmetry->PointGroupName(), symmetry->NumOps(), DifferentAtoms(*symmetry),
                 FreeParameters(*symmetry));

    // Four k points along x and two along y: the quarter turns do not keep this mesh, and a sum over it has the symmetry of the other operations.
    const ivec3_t              N{4,2,1};
    const StructureSymmetryPtr onMesh = symmetry->KeepingKMesh(N, {0,0,0});
    const std::size_t          points = onMesh->IrreducibleKPoints(N, {0,0,0}).points.size();
    std::println("{} operations keep the k mesh and leave {} of its {} points", onMesh->NumOps(), points, N.x*N.y*N.z);

    // A subgroup by its name, here with the axes that the group chooses; or the reason why it has none.
    const auto mirrors = symmetry->Named("C2v");
    if (mirrors) std::println("{} has {} operations, its second axis is ({},{},{})", mirrors->name, mirrors->symmetry->NumOps(), mirrors->x.x, mirrors->x.y, mirrors->x.z);
    const auto oblique = symmetry->Named("C2", rvec3_t{1,2,0});
    if (!oblique) std::println("no C2 about (1,2,0): {}", oblique.Error().reason);
    return water->PointGroupName()=="C2v" && dioxide->WithAxisOrder(6)->NumOps()==24 && DifferentAtoms(*symmetry)==2 && FreeParameters(*symmetry)==3
        && symmetry->NumOps()==16 && onMesh->NumOps()==8 && points==6
        && mirrors && mirrors->symmetry->NumOps()==4 && !oblique ? 0 : 1;
}
