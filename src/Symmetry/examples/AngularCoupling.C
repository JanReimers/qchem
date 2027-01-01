// The multipoles of the repulsion between two p electrons, without and with spin-orbit coupling.
import std;
import qchem.Symmetry.Atom.AngularCoupling;
import qchem.Symmetry.Factory;
import qchem.Constants;
using namespace qchem;

int main()
{
    const sym_t p = Symmetry::YFactory(1);
    const sym_t p12 = Symmetry::ΩFactory(1), p32 = Symmetry::ΩFactory(-2);            // kappa = 1 is p 1/2, kappa = -2 is p 3/2
    const rvec11_t J = Symmetry::Atom::DirectCoupling(*p, *p);                       // the whole level is a sphere: its charge has no other multipole than k = 0
    const rvec11_t K = Symmetry::Atom::ExchangeCoupling(*p, *p);
    const rvec11_t K12 = Symmetry::Atom::ExchangeCoupling(*p12, *p12), K32 = Symmetry::Atom::ExchangeCoupling(*p32, *p32);
    for (const int k : {0, 2})
        std::println("k = {}: direct {:.4f}, exchange {:.4f}; p 1/2 {:.4f}, p 3/2 {:.4f}", k, J[k]/Fourπ2, K[k]/Fourπ2, K12[k]/Fourπ2, K32[k]/Fourπ2);

    return J[2]==0 && std::abs(K[0]/Fourπ2-1.0/3)<1e-12 && std::abs(K12[2])<1e-12 ? 0 : 1;   // two p 1/2 electrons have no quadrupole between them
}
