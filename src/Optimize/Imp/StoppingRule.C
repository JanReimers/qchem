// File: Optimize/Imp/StoppingRule.C  What a rule measures a gradient and a step by.
module qchem.Optimize.StoppingRule;
import std.compat;
import qchem.Blaze;
import qchem.NanMax;

namespace qchem::Optimize
{

double MaxAbs(const rvec_t& v) {double m=0.0; for (double x : v) m=NanMax(m, std::fabs(x)); return m;}   // a NaN component never reads as small (D-NAN-SWALLOW-PROD)
double RootMeanSquare(const rvec_t& v) {return v.size() ? blazem::norm(v)/std::sqrt(double(v.size())) : 0.0;}

} // namespace qchem::Optimize
