// A plane wave as a sum over spherical waves: exp(i q r cos t) = sum_l i^l (2l+1) j_l(q r) P_l(cos t).
import std;
import qchem.SpecialFunctions;
import qchem.Types;
using namespace qchem;

int main()
{
    const double qr = 3.0, cosine = 0.4;
    const int lmax = 25;
    const rvec_t j = SpecialFunctions::SphericalBessel(lmax, qr), P = SpecialFunctions::LegendreP(lmax, cosine);

    dcmplx sum(0.0), i_l(1.0);
    for (int l=0; l<=lmax; l++, i_l*=dcmplx(0.0, 1.0)) sum += i_l*((2*l+1)*j[l]*P[l]);
    if (std::abs(sum - std::polar(1.0, qr*cosine)) > 1e-14) return 1;

    const rvec_t dj = SpecialFunctions::SphericalBesselPrime(1, qr, j);
    return dj[0] == -j[1] && SpecialFunctions::SphericalBessel(2, 0.0)[0] == 1.0 ? 0 : 2;
}
