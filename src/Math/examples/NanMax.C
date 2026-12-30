// The largest error over a table must not hide a NaN.
import std;
import qchem.FPTrap;
import qchem.NanMax;

int main()
{
    const qchem::FPTrapSuspended nanOnPurpose("this sample feeds a NaN on purpose");   // every program stops at a NaN otherwise
    const double nan = std::numeric_limits<double>::quiet_NaN();
    double kept = 0.0, lost = 0.0;
    for (double error : {1e-12, nan, 3e-13})
    {
        kept = qchem::NanMax(kept, std::abs(error));
        lost = std::max(lost, std::abs(error));
    }
    const bool lostPasses = lost < 1e-10, keptPasses = kept < 1e-10;   // std::max passes in spite of the NaN
    return lostPasses && !keptPasses ? 0 : 1;
}
