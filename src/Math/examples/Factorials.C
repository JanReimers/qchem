// Two integrals from 0 to infinity: a Slater function's, r^n exp(-a r) -> n!/a^(n+1), and a Gaussian's, r^(2m) exp(-a r^2) -> (2m-1)!! sqrt(pi/a) / (2 (2a)^m).
import std;
import qchem.Factorials;
import qchem.Constants;
import qchem.IntPow;

double SlaterIntegral  (int n, double a) {return qchem::Factorial(n)/intpow(a, n+1);}
double GaussianIntegral(int m, double a) {return qchem::DoubleFactorial(2*m-1)*std::sqrt(π/a)/(2*intpow(2*a, m));}

int main()
{
    static_assert(qchem::Factorial(5) == 120.0 && qchem::DoubleFactorial(5) == 15.0);   // also at compile time
    if (SlaterIntegral(2, 2.0) != 0.25) return 1;
    if (std::abs(GaussianIntegral(1, 1.0) - π12/4) > 1e-15) return 2;

    bool refused = false;
    try {qchem::Factorial(171);} catch (const std::out_of_range&) {refused = true;}      // 171! is too large for a double
    return refused ? 0 : 3;
}
