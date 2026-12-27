// The norm of a Slater function: the integral of r^n exp(-a r) from 0 to infinity is n!/a^(n+1).
import std;
import qchem.Factorials;
import qchem.IntPow;

double SlaterNorm(int n, double a) {return qchem::Factorial(n)/intpow(a, n+1);}

int main()
{
    static_assert(qchem::Factorial(5) == 120.0);             // also at compile time
    bool refused = false;
    try {SlaterNorm(20, 1.0);} catch (const std::out_of_range&) {refused = true;}   // 20! is past the table
    return SlaterNorm(2, 2.0) == 0.25 && refused ? 0 : 1;
}
