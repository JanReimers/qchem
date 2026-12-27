// The value of the Cartesian monomial x^2 y z^0 at a point, and an inverse sixth power.
import std;
import qchem.IntPow;

int main()
{
    const double x = 1.5, y = -2.0, z = 0.0;
    const double monomial = uintpow(x,2)*uintpow(y,1)*uintpow(z,0);   // z^0 is 1, even at z = 0
    const double r6 = intpow(2.0, -6);
    return monomial == -4.5 && r6 == 1.0/64 ? 0 : 1;
}
