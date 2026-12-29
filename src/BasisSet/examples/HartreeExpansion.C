// The exact Hartree energy of a density matrix: two s Gaussians on one atom, whose three products are Gaussians again.
import std;
import qchem.BasisSet.HartreeExpansion;
import qchem.Blaze;
using qchem::BasisSet::HartreeExpansion;

// The Coulomb integral of two unit charges spread as exp(-p r^2) and exp(-q r^2) about the same point.
double Repulsion(double p, double q) {return 2*std::sqrt(p*q/((p+q)*std::numbers::pi));}

// What a basis implements.  The density of D is a sum of three unit charges, one per product, each weighted by its share h of the electrons.
class TwoGaussians : public HartreeExpansion<double>
{
public:
    TwoGaussians(double a, double b) : itsExponents{2*a, a+b, 2*b}, itsOverlap(std::pow(2*std::sqrt(a*b)/(a+b), 1.5)) {}
    std::size_t size() const override {return 3;}
    rvec_t Expand(const hmat_t<double>& D) const override {return rvec_t{D(0,0), 2*D(0,1)*itsOverlap, D(1,1)};}
    SelfEnergy SelfRepulsion(const rvec_t& h, double) const override
    {
        SelfEnergy e;                                                        // three terms: nothing is worth leaving out
        for (std::size_t i = 0; i < 3; i++)
            for (std::size_t j = 0; j < 3; j++) e.E += 0.5*h[i]*h[j]*Repulsion(itsExponents[i], itsExponents[j]);
        return e;
    }
private:
    std::array<double,3> itsExponents;
    double               itsOverlap;
};

int main()
{
    const TwoGaussians basis(0.3, 1.2);
    rsmat_t up(2), down(2);
    up  (0,0) = 0.8; up  (0,1) = 0.1; up  (1,1) = 0.2;
    down(0,0) = 0.3; down(0,1) = 0.4; down(1,1) = 0.6;

    // The coefficients are linear in D: the spins (or a molecule's symmetry blocks) are expanded one by one and added.
    const rvec_t h = basis.Expand(up) + basis.Expand(down);
    const auto   e = basis.SelfRepulsion(h, 1e-8);                           // may leave out at most 1e-8 Ha, and reports its bound
    std::cout << "Hartree energy " << e.E << " Ha, at most " << e.dropped << " Ha left out\n";

    const rsmat_t total = up + down;
    return std::abs(basis.SelfRepulsion(basis.Expand(total), 1e-8).E - e.E) < 1e-14 && e.E > 0 ? 0 : 1;
}
