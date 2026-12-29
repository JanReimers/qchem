// Averaging values on a set of points over the operations of a group.
import std;
import qchem.Symmetry.Lattice_3D.Fold;
using namespace qchem;
using namespace qchem::Symmetry::Lattice_3D;

int main()
{
    // The four quarter turns about z.
    std::vector<SymOp> turns;
    Matrix3D<double> W(1,0,0, 0,1,0, 0,0,1);
    const Matrix3D<double> quarter(0,-1,0, 1,0,0, 0,0,1);
    for (int i=0; i<4; i++) {turns.push_back({W, {0,0,0}}); W = quarter*W;}

    const std::vector<rvec3_t> points{{0,0,0}, {1,0,0}, {0,1,0}, {-1,0,0}, {0,-1,0}};
    const Fold fold = FoldPoints(points, turns, 1e-8);
    for (std::size_t s=0; s<fold.Reps(); s++) std::println("point {} stands for {} point(s)", fold.repRaw[s], fold.starSize[s]);

    std::vector<double> value{5, 1, 2, 3, 4};
    SymmetrizeValues(fold, value);                            // each value becomes the mean over its star
    std::println("{}", value);
    if (value!=std::vector<double>{5, 2.5, 2.5, 2.5, 2.5}) return 1;

    turns.pop_back();                                         // three of the four turns are not a group
    return IsClosedGroup(turns) ? 1 : 0;
}
