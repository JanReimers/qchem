// Two s Gaussians as one vector function, and their overlap by a sum over a grid of points.
import std;
import qchem.VectorFunction;
import qchem.Blaze;
using namespace qchem;

class TwoGaussians : public VectorFunction<double>
{
public:
    using VectorFunction<double>::operator();                    // f(points) as well
    size_t     GetVectorSize() const override {return 2;}
    rvec_t     operator()(const rvec3_t& r) const override {return rvec_t{std::exp(-r*r), std::exp(-0.5*(r*r))};}
    rvec3vec_t Gradient  (const rvec3_t& r) const override
    {
        const rvec_t v = (*this)(r);
        rvec3vec_t g(2);
        g[0] = (-2.0*v[0])*r;
        g[1] = (-1.0*v[1])*r;
        return g;
    }
};

int main()
{
    const int n = 40;                            // a cube of side 16 bohr
    const double h = 16.0/n;
    rvec3vec_t points(n*n*n);
    for (int i=0, p=0; i<n; i++) for (int j=0; j<n; j++) for (int k=0; k<n; k++, p++)
        points[p] = h*rvec3_t(i+0.5-n/2, j+0.5-n/2, k+0.5-n/2);

    const TwoGaussians f;
    const rmat_t Phi = f(points);                // points x functions
    const rmat_t S   = (h*h*h)*(blazem::trans(Phi)*Phi);

    return std::abs(S(0,1) - std::pow(std::numbers::pi/1.5, 1.5)) < 1e-12 ? 0 : 1;
}
