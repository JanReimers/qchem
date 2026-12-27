// Solve x = g(x) for two unknowns.  For a linear g, three iterates and their errors g(x)-x give the solution at once.
import std;
import qchem.Math.DIIS;
import qchem.Blaze;
using namespace qchem;

rvec_t g(const rvec_t& x) {return rvec_t{0.9*x[0] - 0.3*x[1] + 1.0, 0.2*x[0] + 0.7*x[1] - 0.5};}

int main()
{
    std::vector<rvec_t> xs{rvec_t{0.0, 0.0}}, errors;
    for (int i=0; i<3; i++)
    {
        errors.push_back(g(xs[i]) - xs[i]);
        if (i<2) xs.push_back(g(xs[i]));
    }
    rsmat_t B(3, 0.0);
    for (size_t i=0; i<3; i++) for (size_t j=i; j<3; j++) B(i,j) = blazem::dot(errors[i], errors[j]);

    const rsmat_t system = Math::DIIS::Bordered(B);
    if (Math::DIIS::MinSV(system) < 1e-10) return 1;         // the errors are nearly dependent
    const rvec_t c = Math::DIIS::Coefficients(system);

    rvec_t x(2, 0.0);
    for (size_t i=0; i<3; i++) x += c[i]*xs[i];
    return blazem::norm(g(x) - x) < 1e-10 && std::abs(c[0]+c[1]+c[2]-1.0) < 1e-12 ? 0 : 2;
}
