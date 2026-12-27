// The angle and the normal of a water-like molecule, from its three positions.
import std;
import qchem.Vector3D;
using qchem::Vector3D;

int main()
{
    const Vector3D<double> O(0.0, 0.0, 0.0), H1(1.0, 1.0, 0.0), H2(-1.0, 1.0, 0.0);
    const auto a = H1 - O, b = H2 - O;

    const double angle = std::acos((a*b)/(norm(a)*norm(b)));     // a*b is the dot product
    const auto   normal = normalize(Cross(a, b));
    if (std::abs(angle - std::numbers::pi/2) > 1e-15 || normal != Vector3D<double>(0.0, 0.0, 1.0)) return 1;

    const Vector3D<double> close(1.0, 1.0, 1e-9);                // a different point from H1 ...
    return qchem::KeyString(close) != qchem::KeyString(H1) ? 0 : 2;   // ... so it needs a different cache key
}
