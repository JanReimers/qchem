// A short Fourier series at three scattered points, against the direct sum.
import std;
import qchem.NUFFT;
import qchem.Types;
import qchem.Constants;
using namespace qchem;

int main()
{
    const std::vector<std::pair<ivec3_t,dcmplx>> c{{{0,0,0}, 1.0}, {{3,-2,1}, dcmplx(0.4,0.1)}, {{-5,0,4}, -0.2}};
    double size = 0.0;
    for (const auto& [k, ck] : c) size += std::abs(ck);

    const NUFFT::Type2 plan({-5,-5,-5}, {5,5,5}, 1e-9);      // the box holds every k of the series
    const cvec_t grid = plan.Grid(c);                        // once for each set of coefficients
    for (const rvec3_t& s : {rvec3_t(0.1, 0.27, 0.93), rvec3_t(0.5, 0.0, 0.31), rvec3_t(-1.2, 2.4, 0.7)})
    {
        dcmplx direct(0.0);
        for (const auto& [k, ck] : c) direct += ck*std::polar(1.0, 2*Pi*(k.x*s.x + k.y*s.y + k.z*s.z));
        if (std::abs(plan.Interpolate(grid, s) - direct) > plan.Bound()*size) return 1;
    }
    return plan.Bound() < 1e-7 ? 0 : 2;
}
