// The energy of a chain of atoms joined by springs, written for plain numbers, and the force on every atom from one call.
import std;
import qchem.AD.Enzyme;

struct Chain {std::size_t n; double k, length;};               // the constants: number of atoms, spring constant, rest length

double Energy(const double* x, const Chain* c)                 // x: the atoms' positions along a line
{
    double E = 0.0;
    for (std::size_t i=0; i+1<c->n; i++)
    {
        const double stretch = x[i+1]-x[i]-c->length;
        E += 0.5*c->k*stretch*stretch;
    }
    return E;
}
double Morse(double r, double a) {const double u = 1-std::exp(-a*(r-1)); return u*u;}

int main()
{
    namespace AD = qchem::AD;
    const Chain c{4, 2.0, 1.0};
    const std::vector<double> x{0.0, 1.1, 1.9, 3.2};           // stretches 0.1, -0.2, 0.3
    std::vector<double> dEdx(x.size(), 0.0);                   // the derivative is ADDED, so start from zero
    AD::ReverseInto<Energy>(AD::Active{x.data(), dEdx.data()}, c);

    const std::vector<double> byHand{-0.2, 0.6, -1.0, 0.6};    // -k s1, k(s1-s2), k(s2-s3), k s3
    double error = 0.0;
    for (std::size_t i=0; i<x.size(); i++) error = std::max(error, std::abs(dEdx[i]-byHand[i]));

    const double slope = AD::Derivative<Morse>(1.0, 1.3);      // a function of one number; 1.3 is held constant
    return error < 1e-14 && std::abs(slope) < 1e-15 ? 0 : 1;   // the Morse curve's minimum is at r = 1
}
