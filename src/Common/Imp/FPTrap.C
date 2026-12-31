// File: Imp/FPTrap.C  The NaN trap: is it armed, the scoped suspension (see qchem.FPTrap; the arming is FPTrapArm/FPTrapArm.C).
module;
#include <fenv.h>       // feenableexcept / fedisableexcept / fegetexcept (GNU extensions)
module qchem.FPTrap;
import std;

namespace qchem
{

bool FPTrapArmed() {return (::fegetexcept() & FE_INVALID)!=0;}

FPTrapSuspended::FPTrapSuspended(const char* why)
    : itsSavedMask(::fegetexcept())
{
    if (!why || !*why) throw std::logic_error("FPTrapSuspended needs a reason: name the third-party call and why its NaNs are its own");
    ::fedisableexcept(FE_INVALID);
}

FPTrapSuspended::~FPTrapSuspended()
{
    ::feclearexcept(FE_INVALID);   // the callee's NaNs stay its own: an unmasked flag left raised would trap at the next FP op
    if (itsSavedMask & FE_INVALID) ::feenableexcept(FE_INVALID);
}

} // namespace qchem
