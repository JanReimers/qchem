// The overlap of two functions by a sum over 20000 points, taken in two ranges of rows.
import std;
import qchem.BlasProducts;
import qchem.Blaze;
using namespace qchem;

int main()
{
    const size_t points = 20000;
    const double h = 20.0/points;                // the midpoint rule on -10 < x < 10
    rmat_t phi(points, 2), wphi(points, 2);
    for (size_t g=0; g<points; g++)
    {
        const double x = -10.0 + (g+0.5)*h;
        phi(g,0) = std::exp(-0.5*x*x);
        phi(g,1) = x*phi(g,0);
        for (size_t i=0; i<2; i++) wphi(g,i) = h*phi(g,i);
    }

    rmat_t S(2, 2, 0.0);                         // the products are ADDED to S, so it starts at zero
    blasm::AddAdjointProduct(S, phi, wphi, 0, points/2);
    blasm::AddAdjointProduct(S, phi, wphi, points/2, points);

    const double root = std::sqrt(std::numbers::pi);
    return std::abs(S(0,0)-root) < 1e-12 && std::abs(S(1,1)-0.5*root) < 1e-12 && std::abs(S(0,1)) < 1e-12 ? 0 : 1;
}
