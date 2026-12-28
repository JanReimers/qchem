// The energy of a chain of atoms joined by springs, and the force on every atom from one line.
import std;
import qchem.AutoDiff.Enzyme;
namespace AutoDiff = qchem::AutoDiff;

// 1. THE FUNCTION: ordinary code.  Nothing here says that it will be differentiated.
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
double MorseSlope(double r, double a) {return AutoDiff::Partial<Morse, 0>(r, a);}   // dMorse/dr: argument 0, with a held constant

int main()
{
    const Chain c{4, 2.0, 1.0};
    const std::vector<double> x{0.0, 1.1, 1.9, 3.2};           // stretches 0.1, -0.2, 0.3
    std::vector<double> dEdx(x.size(), 0.0);                   // the derivative is ADDED to this, so start from zero

    // 2. THE DERIVATIVE.  This line is where it happens.  Compiling it makes Enzyme read Energy() above and write a new function that computes all the dE/dx_i;
    //    running it calls that function.  Active pairs the variables with the place for their derivatives; c is held constant.
    //! [gradient]
    AutoDiff::Gradient<Energy>(AutoDiff::Active{x.data(), dEdx.data()}, c);
    //! [gradient]

    const std::vector<double> byHand{-0.2, 0.6, -1.0, 0.6};    // -k s1, k(s1-s2), k(s2-s3), k s3
    double error = 0.0;
    for (std::size_t i=0; i<x.size(); i++) error = std::max(error, std::abs(dEdx[i]-byHand[i]));

    // A function of a few numbers needs no arrays.  The bottom of the Morse curve is at r = 1, with curvature 2 a^2.
    const auto   [dr, da]  = AutoDiff::Gradient<Morse>(1.0, 1.3);           // both derivatives
    const double curvature = AutoDiff::Partial<MorseSlope, 0>(1.0, 1.3);    // the derivative of a derivative
    if (std::abs(dr) > 1e-15 || std::abs(da) > 1e-15 || std::abs(curvature - 2*1.3*1.3) > 1e-14) return 1;
    return error < 1e-14 ? 0 : 2;
}
