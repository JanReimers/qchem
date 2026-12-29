// Which atoms of water are equivalent, and its forces made symmetric.
import std;
import qchem.Symmetry.SymmetryRelatedAtoms;
import qchem.Blaze;
using namespace qchem;
using namespace qchem::Symmetry;

int main()
{
    // Water, with the four operations of C2v about its axis z.
    const std::vector<int>     species{8, 1, 1};
    const std::vector<rvec3_t> places{{0,0,0}, {0,1.43,1.11}, {0,-1.43,1.11}};                 // bohr
    const std::vector<SymOp>   c2v{{{1,0,0, 0,1,0, 0,0,1}, {}}, {{-1,0,0, 0,-1,0, 0,0,1}, {}}, {{-1,0,0, 0,1,0, 0,0,1}, {}}, {{1,0,0, 0,-1,0, 0,0,1}, {}}};

    const auto found = SymmetryRelatedAtoms::Find(species, places, c2v, 1e-6);
    if (!found) {std::println("{}", found.Error()); return 1;}
    const SymmetryRelatedAtoms& atoms = *found;
    for (std::size_t a=0; a<atoms.NumAtoms(); a++)
        std::println("atom {} is related to atom {}, and {} operations leave it in place", a, atoms.RepresentativeOf(a), atoms.RotationsAbout(a).size());

    rvec3vec_t force{{0,0,-0.2}, {0,0.3,0.1}, {0,-0.1,0.1}};                                  // the two H atoms do not quite agree
    atoms.Average(force);
    std::println("the forces on the H atoms along y are now {:.2f} and {:.2f}", force[1].y, force[2].y);

    // Take the second H away: C2v no longer fits.
    const auto broken = SymmetryRelatedAtoms::Find({8,1}, {places[0], places[1]}, c2v, 1e-6);
    std::println("OH: {}", broken ? "symmetric" : broken.Error());
    return atoms.RepresentativeOf(2)==1 && std::abs(force[1].y-0.2)<1e-12 && !broken ? 0 : 1;
}
