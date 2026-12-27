// The Coulomb energy of three charges and the force on each, from one evaluation of the energy.
import std;
import qchem.AD.Jet;
using qchem::Vector3D;
using Jet = qchem::AD::Jet<double>;

int main()
{
    const std::vector<double>           q{1.0, -2.0, 1.0};
    const std::vector<Vector3D<double>> x{{0.0,0.0,0.0}, {0.0,0.0,1.5}, {0.0,2.0,1.5}};

    auto distance = [&](std::size_t a, std::size_t b)            // written as for plain numbers, but on jets
    {
        Jet r2(0.0);
        const double xa[3]{x[a].x, x[a].y, x[a].z}, xb[3]{x[b].x, x[b].y, x[b].z};
        for (int k=0; k<3; k++)
        {
            const Jet d = Jet::Coordinate(a, k, xa[k]) - Jet::Coordinate(b, k, xb[k]);
            r2 += d*d;
        }
        return sqrt(r2);
    };
    Jet E(0.0);
    for (std::size_t a=0; a<3; a++) for (std::size_t b=a+1; b<3; b++) E += q[a]*q[b]*Reciprocal(distance(a, b));

    std::vector<Vector3D<double>> force(3);
    E.AddWeightedTo(force, -1.0);                                // force = -dE/dx
    const Vector3D<double> total = force[0]+force[1]+force[2];   // no net force on the whole
    const double toward1 = 2.0/(1.5*1.5) - 1.5/(2.5*2.5*2.5);    // the z force on charge 0, by hand
    if (norm(total) > 1e-14 || std::abs(force[0].z - toward1) > 1e-14) return 1;
    return std::abs(E.Value() - (-2/1.5 - 2/2.0 + 1/2.5)) < 1e-14 ? 0 : 2;
}
