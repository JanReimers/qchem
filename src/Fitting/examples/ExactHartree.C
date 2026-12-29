// The exact Hartree energy of a density matrix: two hydrogen atoms far apart repel as two point charges.
import std;
import qchem.Fitting.ExactHartree;
import qchem.BasisSet;
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.Structure;
import qchem.Blaze;
using namespace qchem;

// One electron on each of the first `atoms` atoms, in that atom's first s function.
double HartreeEnergy(const BasisSet::Real_BS& basis, std::size_t atoms)
{
    const Fitting::ExactHartree exact(basis, 1e-10);                         // may leave out at most 1e-10 Ha
    for (auto block : basis.Iterate<BasisSet::Orbital_DFT_IBS<double,double>>())
    {
        const std::size_t n = block->GetNumFunctions();
        rsmat_t D(n);
        for (std::size_t i = 0; i < n; i++)
            for (std::size_t j = i; j < n; j++) D(i,j) = 0.0;
        for (std::size_t a = 0; a < atoms; a++) D(a*n/2, a*n/2) = 1.0;
        return exact.Energy(exact.Forward(*block).Forward(D));               // in a run the density does this itself: rho.Project(exact)
    }
    return 0;
}

int main()
{
    const double R = 40;
    Molecule h2;
    h2.Insert(Site{1, rvec3_t(0, 0, 0)});
    h2.Insert(Site{1, rvec3_t(0, 0, R)});
    const std::unique_ptr<BasisSet::Real_BS> basis(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::DZVP, &h2,
        BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    if (!Fitting::ExactHartree::CanMeasure(*basis)) return 1;                // a Gaussian basis can; a radial atom's cannot

    const double one = HartreeEnergy(*basis, 1), two = HartreeEnergy(*basis, 2);
    std::cout << "one atom " << one << " Ha, two " << two << " Ha; between them " << two - 2*one << " Ha, 1/R = " << 1/R << "\n";
    return std::abs(two - 2*one - 1/R) < 1e-9 ? 0 : 1;
}
