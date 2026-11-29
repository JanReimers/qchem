// File: Calculation/Imp/XCRoutePolicy.C  Selector A's switch rule (the derivation is at the declaration).
module;
#include <iomanip>
#include <sstream>
#include <string>
module qchem.XCRoutePolicy;

namespace qchem::policy
{

UniformXCJudgement JudgeUniformXC(bool over, bool demandStalled, bool pilotEnds, double delivered, double target)
{
    if (!over) return {};
    auto sci=[](double v){std::ostringstream os; os<<std::scientific<<std::setprecision(3)<<v; return os.str();};
    const std::string reading="the uniform XC term delivers "+sci(delivered)+" Ha against the target "+sci(target)+" Ha";
    if (demandStalled) return {UniformXCVerdict::Stalled,  reading+" and raising L0, the uniform XC demand's one knob, did not reduce it"};
    if (pilotEnds)     return {UniformXCVerdict::EndsOver, reading+" and the pilot would end here NOT SETTLED on the uniform route"};
    return {};
}

} // namespace qchem::policy
