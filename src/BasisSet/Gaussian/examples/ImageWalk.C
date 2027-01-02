// Sum the overlap of two Gaussians over the images of a crystal cell.  eps decides how far the sum goes, and nobody chooses a radius.
import std;
import qchem.BasisSet.Gaussian.Lattice.ImageWalk;
import qchem.UnitCell;
import qchem.Types;
using namespace qchem;

int main()
{
    const UnitCell cell(Matrix3D<double>(8.4,4.2,4.2, 4.2,8.4,4.2, 4.2,4.2,8.4));   // oblique, lengths in bohr
    const rvec3_t Ra = cell.ToCartesian(rvec3_t(0.0,0.0,0.0)), Rb = cell.ToCartesian(rvec3_t(0.75,0.75,0.75));
    const double a = 0.2, b = 0.3, mu = a*b/(a+b);

    // The overlap of exp(-a r^2) at Ra with exp(-b r^2) at Rb+R falls as exp(-mu |Ra-Rb-R|^2).
    struct Sum { double value = 0.0; int images = 0; };
    auto overlap = [&](double eps)
    {
        const double reach = std::sqrt(-std::log(eps)/mu);      // past it every term is below eps (times the same prefactor)
        Sum s;
        BasisSet::Gaussian::ForEachImage(cell, Ra-Rb, reach, [&](const ivec3_t& n, const rvec3_t& R)
        {
            const double r = norm(Ra-Rb-R);
            s.value += std::exp(-mu*r*r);                       // at Bloch vector k, times the phase of cell n
            s.images++;
        });
        s.value *= std::pow(std::numbers::pi/(a+b), 1.5);
        return s;
    };
    const Sum loose = overlap(1e-6), tight = overlap(1e-12);
    std::cout << "eps 1e-6:  " << loose.images << " images, " << loose.value << "\n"
              << "eps 1e-12: " << tight.images << " images, " << tight.value << "\n";

    // A smaller eps only adds images, and what they add is small.
    const double added = tight.value - loose.value;
    return tight.images > loose.images && added > 0.0 && added < 1e-4 ? 0 : 1;
}
