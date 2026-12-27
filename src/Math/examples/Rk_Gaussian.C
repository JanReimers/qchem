// The repulsion of two electrons in the same s Gaussian, (ss|ss) = 2 sqrt(a/pi) for the function exp(-a r^2).
import std;
import qchem.Math.Rk_Gaussian;

int main()
{
    const double a = 0.5;
    const double beta = 2*a;                                 // the density of the pair is N r^2 exp(-2 a r^2) ...
    const double N = 4*std::pow(beta, 1.5)/std::sqrt(std::numbers::pi);    // ... and holds one electron
    const double repulsion = N*N*qchem::Math::Rk_Gaussian(2, beta, 2, beta, 0);
    return std::abs(repulsion - 2*std::sqrt(a/std::numbers::pi)) < 1e-14 ? 0 : 1;
}
