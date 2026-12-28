// A function with a gradient, and code that works for any such function.
import std;
import qchem.ScalarFunction;
using namespace qchem;

class HydrogenDensity : public DifferentiableFunction<double>    // exp(-2 r)/pi
{
public:
    using ScalarFunction<double>::operator();                    // f(points) and f(mesh) as well
    double  operator()(const rvec3_t& r) const override {return std::exp(-2*norm(r))/std::numbers::pi;}
    rvec3_t Gradient  (const rvec3_t& r) const override {return (-2*(*this)(r)/norm(r))*r;}
};

// |grad n|/n at one point: the argument's type says that a gradient is needed
double RelativeSlope(const DifferentiableFunction<double>& n, const rvec3_t& r) {return norm(n.Gradient(r))/n(r);}

int main()
{
    const HydrogenDensity n;
    rvec3vec_t points(2);
    points[0] = rvec3_t(0.0, 0.0, 0.5);
    points[1] = rvec3_t(1.0, 2.0, 2.0);
    const rvec_t v = n(points);                                  // both points at once
    return v[1] == n(points[1]) && std::abs(RelativeSlope(n, points[1]) - 2.0) < 1e-14 ? 0 : 1;
}
