// A short-ranged potential as a list of Gaussian terms,
// and its expectation value in an s Gaussian without any numerical integration.
import std;
import qchem.Math.Gaussian;
import qchem.Constants;
using qchem::Math::Gaussian;

double Value(const std::vector<Gaussian>& V, double r)
{
    double v = 0.0;
    for (const auto& [c, n, alpha] : V) v += c*std::pow(r, 2*n)*std::exp(-alpha*r*r);
    return v;
}
// <s|V|s> for the normalised s = N exp(-a r^2).
// The integral of r^{2n} exp(-p r^2) over all space is 2 pi Gamma(n+3/2)/p^{n+3/2}.
double Expectation(const std::vector<Gaussian>& V, double a)
{
    double sum = 0.0;
    for (const auto& [c, n, alpha] : V) sum += c*2*Pi*std::tgamma(n+1.5)/std::pow(2*a+alpha, n+1.5);
    return sum*std::pow(2*a/Pi, 1.5);
}

int main()
{
    const std::vector<Gaussian> V{{-4.0, 0, 1.0}, {0.5, 1, 1.0}};   // (-4 + r^2/2) exp(-r^2)
    return Value(V, 0.0) == -4.0 && std::abs(Expectation(V, 0.5) - (-4.0+0.5*0.75)/std::pow(2.0,1.5)) < 1e-14 ? 0 : 1;
}
