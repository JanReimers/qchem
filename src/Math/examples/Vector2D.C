// The nearest approach of a line to the origin.
import std;
import qchem.Vector2D;
using qchem::Vector2D;

int main()
{
    const Vector2D<double> start(0.0, 2.0), along = normalize(Vector2D<double>(1.0, -1.0));
    const auto nearest = start - (start*along)*along;            // * between two vectors is the dot product
    return std::abs(norm(nearest) - std::sqrt(2.0)) < 1e-15 ? 0 : 1;
}
