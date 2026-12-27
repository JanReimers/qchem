// Fit a charge density with four Gaussians: solve G c = p, where G holds the fit functions' Coulomb integrals and p those with the density.
import std;
import qchem.BasisSet.CoulombMetricSolver;
import qchem.Blaze;
using qchem::BasisSet::CoulombMetricSolver;

// The Coulomb integral of two unit charges spread as exp(-a r^2) and exp(-b r^2) about the same point.
double Repulsion(double a, double b) {return 2*std::sqrt(a*b/((a+b)*std::numbers::pi));}

rsmat_t Metric(const std::vector<double>& exponents)
{
    rsmat_t G(exponents.size());
    for (std::size_t i = 0; i < exponents.size(); i++)
        for (std::size_t j = i; j < exponents.size(); j++) G(i,j) = Repulsion(exponents[i], exponents[j]);
    return G;
}

int main()
{
    const std::vector<double> fit{0.25, 0.5, 1.0, 2.0};
    const double density = 0.7;                                              // the exponent of the density to fit
    rvec_t p(fit.size());
    for (std::size_t k = 0; k < fit.size(); k++) p[k] = Repulsion(fit[k], density);

    const auto solver = CoulombMetricSolver::Cholesky(Metric(fit));          // factored once, then used for every density
    if (!solver) return 1;
    const rvec_t c = solver.Value().Solve(p);
    double fitted = 0;
    for (std::size_t k = 0; k < fit.size(); k++) fitted += 0.5*c[k]*p[k];
    const double exact = 0.5*Repulsion(density, density);
    std::cout << "Coulomb energy " << exact << " Ha, fitted " << fitted << " Ha\n";

    // The same function twice: the fit has no unique answer, and the Outcome says so.
    const auto twice = CoulombMetricSolver::Cholesky(Metric({0.5, 0.5}));
    if (!twice) std::cout << "refused: " << twice.Error() << "\n";

    //! [modes]
    // Keep only the combinations the metric can tell apart.  Here that is one, (1,1)/sqrt(2), whose eigenvalue is 2 (0.5|0.5).
    const double w = 2*Repulsion(0.5, 0.5);
    const auto kept = CoulombMetricSolver::KeptModes(rmat_t(2, 1, 1/std::sqrt(2*w)));
    const rvec_t half = kept.Solve(rvec_t(2, Repulsion(0.5, 0.5)));   // that function itself, shared equally by its two copies
    //! [modes]

    const bool good = fitted <= exact && exact - fitted < 1e-5;              // a Coulomb fit approaches the energy from below
    return good && !twice && std::abs(half[0] - 0.5) < 1e-14 && std::abs(half[1] - 0.5) < 1e-14 ? 0 : 1;
}
