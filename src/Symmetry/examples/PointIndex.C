// Which points of a ring a quarter turn takes into each other.
import std;
import qchem.Symmetry.PointIndex;
import qchem.Matrix3D;
using namespace qchem;

int main()
{
    std::vector<rvec3_t> ring;
    for (int i=0; i<8; i++) ring.push_back({std::cos(i*std::numbers::pi/4), std::sin(i*std::numbers::pi/4), 0});
    const Symmetry::PointIndex index(ring, 1e-8);

    const Matrix3D<double> quarter(0,-1,0, 1,0,0, 0,0,1);
    for (int i=0; i<8; i++)
    {
        const long to = index.Find(quarter*ring[i]);              // the image is off by rounding, far less than the tolerance
        std::println("point {} goes to point {}", i, to);
        if (to!=(i+2)%8) return 1;
    }
    return index.Find({0,0,0})==-1 ? 0 : 1;                       // nothing near the centre
}
