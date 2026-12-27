// Stop the program at the instruction that makes a NaN (in a tree built with QCHEM_FPTRAP; elsewhere the trap does nothing).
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
    qchem::InstallFPTrap("example");   // once, in main, before any OpenMP region

    const double zero = argc - argc;
    double r;
    {
        const qchem::FPTrapSuspended quiet("ThirdPartyRatio makes 0/0 at an empty point and masks it itself");
        r = ThirdPartyRatio(zero, zero);
    }                                  // the trap is armed again here
    return r == 0.0 ? 0 : 1;
}
