// Find the frequencies in a sampled signal, then do the same for a small three-dimensional grid.
import std;
import qchem.FFT;
import qchem.Constants;
import qchem.Blaze;
using namespace qchem;

int main()
{
    const size_t n = FFT::Next5Smooth(43);                   // 45 = 3 x 3 x 5: a fast size with at least 43 points
    if (n != 45) return 1;

    cvec_t signal(n);
    for (size_t j=0; j<n; j++) signal[j] = 3.0*std::cos(2*Pi*7*double(j)/double(n));   // 1.5 e^{ix} + 1.5 e^{-ix}
    const cvec_t f = FFT::FFT1D(signal, -1);
    if (std::abs(f[7]/double(n) - 1.5) > 1e-13 || std::abs(f[8]) > 1e-12) return 2;
    if (std::abs(f[n-7]/double(n) - 1.5) > 1e-13) return 3;  // frequency -7 is stored at n-7

    const cvec_t back = FFT::FFT1D(f, +1);
    if (std::abs(back[4]/double(n) - signal[4]) > 1e-13) return 4;     // the caller divides by the number of points

    const ivec3_t m(4, 6, 7);                                // any size along each axis
    const size_t points = 4*6*7;
    cvec_t wave(points, dcmplx(0.0));
    wave[(1*6 + 2)*7 + 3] = 1.0;                             // one coefficient, at k = (1,2,3)
    const cvec_t g = FFT::FFT3D(wave, m, +1);                // so g is e^{2 pi i (j1/4 + 2 j2/6 + 3 j3/7)}
    return std::abs(g[(1*6 + 0)*7 + 0] - dcmplx(0.0, 1.0)) < 1e-14 ? 0 : 5;
}
