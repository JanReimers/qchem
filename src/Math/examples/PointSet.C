// The same Fourier series on two kinds of points.
// The code that evaluates it is the same; each point set chooses its own method.
import std;
import qchem.PointSet;
import qchem.Constants;
import qchem.Types;
using namespace qchem;

const double L = 5.0;                            // a cubic cell

struct Scattered : PointSet                      // a set with no structure: the default method is right
{
    rvec3vec_t itsR{rvec3_t(0.3, 1.1, 4.0), rvec3_t(2.0, 2.0, 0.1)};
    const rvec3vec_t& Points() const override {return itsR;}
};
struct Raster : PointSet                         // the regular grid of the cell: it knows a better method
{
    rvec3vec_t itsR = rvec3vec_t(64);
    Raster()
    {
        for (int i=0, p=0; i<4; i++) for (int j=0; j<4; j++) for (int k=0; k<4; k++, p++)
            itsR[p] = (L/4)*rvec3_t(i+0.5, j+0.5, k+0.5);
    }
    const rvec3vec_t& Points() const override {return itsR;}
    std::unique_ptr<FourierSampler> MakeFourierSampler(const FourierBox& b, SamplingTarget*) const override
    {
        return MidpointRasterSampling({4,4,4}, {L,0,0}, {0,L,0}, {0,0,L}).Make(itsR, b);
    }
};

rvec_t Evaluate(const PointSet& points, const FourierBox& box, const FourierTerms& c)
{
    const auto sampler = points.MakeFourierSampler(box);
    sampler->Load(c);
    rvec_t f(points.Points().size());
    for (size_t p=0; p<f.size(); p++) f[p] = sampler->ValueAt(p);
    return f;
}

int main()
{
    const double g = 2*Pi/L;
    const FourierBox   box{{g,0,0}, {0,g,0}, {0,0,g}, {-1,0,0}, {1,0,0}};
    const FourierTerms cosine{{{1,0,0}, 0.5}, {{-1,0,0}, 0.5}};              // cos(2 pi x/L)

    const Scattered scattered;
    const Raster    raster;
    for (const PointSet* points : {static_cast<const PointSet*>(&scattered), static_cast<const PointSet*>(&raster)})
    {
        const rvec_t f = Evaluate(*points, box, cosine);
        for (size_t p=0; p<f.size(); p++) if (std::abs(f[p] - std::cos(g*points->Points()[p].x)) > 1e-12) return 1;
    }
    return 0;
}
