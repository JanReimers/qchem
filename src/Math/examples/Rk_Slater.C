// The repulsion of the two electrons of a helium-like atom in the 1s function exp(-Z r) is 5 Z/8.
import std;
import qchem.Math.Rk_Slater;

int main()
{
    const double Z = 2.0;
    const double N = 4*Z*Z*Z;                                // the density N r^2 exp(-2 Z r) holds one electron
    const double repulsion = N*N*qchem::Math::Rk_Slater(2, 2*Z, 2, 2*Z, 0);
    return std::abs(repulsion - 5*Z/8) < 1e-14 ? 0 : 1;
}
