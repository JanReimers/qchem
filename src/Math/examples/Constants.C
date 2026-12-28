// The norm of an s Gaussian: the integral of exp(-a r^2) over all space is (pi/a)^(3/2).
import std;
import qchem.Constants;

int main()
{
    constexpr double a = 4.0;
    constexpr double integral = π32/Cube(2.0);              // a^(3/2) = 2^3
    static_assert(Rad(180.0) == π);                         // known at compile time
    return std::abs(integral - std::pow(π/a, 1.5)) < 1e-15 ? 0 : 1;
}
