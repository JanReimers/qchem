// A density on the points of a small mesh, made symmetric.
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
    const auto water = StructureSymmetry::Detect(species, places, c2v, 1e-6);
    if (!water) {std::println("{}", water.Error()); return 1;}

    // One point on the axis, two in the plane of the molecule, four anywhere.
    std::vector<rvec3_t> points{{0,0,0.5}, {0,0.7,0.5}, {0,-0.7,0.5}, {0.2,0.3,1}, {-0.2,0.3,1}, {0.2,-0.3,1}, {-0.2,-0.3,1}};
    const auto related = (*water)->RelatedPoints(points, 1e-8);
    if (!related) {std::println("{}", related.Error().message); return 1;}
    const SymmetryRelatedPoints& mesh = **related;
    for (std::size_t s=0; s<mesh.NumSets(); s++) std::println("point {} represents {}", mesh.Representatives()[s], mesh.SizeOfSet(s));

    rvec_t density{0.9, 0.5, 0.7, 0.1, 0.2, 0.3, 0.4};
    mesh.Average(density);
    std::println("in the plane it is now {:.2f}, off it {:.2f}", density[1], density[3]);

    // Without its last point the set does not have the symmetry, and no mean over it is the mean over the group.
    points.pop_back();
    const auto broken = (*water)->RelatedPoints(points, 1e-8);
    std::println("six points: {}", broken ? "symmetric" : broken.Error().message);
    return mesh.NumSets()==3 && std::abs(density[2]-0.6)<1e-12 && std::abs(density[6]-0.25)<1e-12 && !broken ? 0 : 1;
}
