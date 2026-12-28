// The Coulomb energy of three charges and the force on each, from one evaluation of the energy.
import std;
import qchem.AutoDiff.Jet;
using qchem::Vector3D;
using Jet = qchem::AutoDiff::Jet<double>;

int main()
{
    const std::vector<double>           q{1.0, -2.0, 1.0};
    const std::vector<Vector3D<double>> x{{0.0,0.0,0.0}, {0.0,0.0,1.5}, {0.0,2.0,1.5}};

    // Written as for plain numbers.  But each line computes a value AND its derivatives, by the rule named beside it.
    auto distance = [&](std::size_t a, std::size_t b)
    {
        Jet r2(0.0);                                             // a constant: [0], no derivatives
        const double xa[3]{x[a].x, x[a].y, x[a].z}, xb[3]{x[b].x, x[b].y, x[b].z};
        for (int k=0; k<3; k++)
        {
            const Jet d = Jet::Coordinate(a, k, xa[k]) - Jet::Coordinate(b, k, xb[k]);   // the start: variables a and b.  The sum rule.
            r2 += d*d;                                           // the product rule, [d d, d'd + d d'], then the sum rule
        }
        return sqrt(r2);                                         // the chain rule with h = sqrt: [r, r2'/(2r)], which is the unit vector from b to a
    };
    Jet E(0.0);
    for (std::size_t a=0; a<3; a++) for (std::size_t b=a+1; b<3; b++)
        E += q[a]*q[b]*Reciprocal(distance(a, b));               // the chain rule with h = 1/r: [1/r, -r'/r^2]; times a number; the sum rule

    // E now holds the energy and dE/dx for all three charges.
    std::vector<Vector3D<double>> force(3);
    E.AddWeightedTo(force, -1.0);                                // force = -dE/dx
    const Vector3D<double> total = force[0]+force[1]+force[2];   // no net force on the whole
    const double toward1 = 2.0/(1.5*1.5) - 1.5/(2.5*2.5*2.5);    // the z force on charge 0, by hand
    if (norm(total) > 1e-14 || std::abs(force[0].z - toward1) > 1e-14) return 1;
    return std::abs(E.Value() - (-2/1.5 - 2/2.0 + 1/2.5)) < 1e-14 ? 0 : 2;
}
