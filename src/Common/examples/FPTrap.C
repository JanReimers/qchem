// The NaN trap is on in every program before main starts: nothing to call.  Suspend it only around a library that makes its own NaNs.
import std;
import qchem.FPTrap;

// Stands in for a library that makes a NaN on purpose and cleans it up itself.
double ThirdPartyRatio(double a, double b)
{
    const double r = a/b;              // 0/0 is a NaN
    return std::isnan(r) ? 0.0 : r;
}

int main(int argc, char**)
{
    const double zero = argc - argc;
    double r;
    {
        const qchem::FPTrapSuspended quiet("ThirdPartyRatio makes 0/0 at an empty point and masks it itself");
        r = ThirdPartyRatio(zero, zero);
    }                                  // the trap is armed again here
    return r == 0.0 && qchem::FPTrapArmed() ? 0 : 1;
}
