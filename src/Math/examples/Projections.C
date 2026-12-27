// Sum the projections of three blocks of a density, without knowing which form they have.
import std;
import qchem.Projections;
using namespace qchem;

Projections Sum(const std::vector<Projections>& blocks)
{
    Projections total;                           // empty: it takes the form of the first thing added to it
    for (const Projections& b : blocks) total += b;
    return total;
}

int main()
{
    const Projections empty;
    const Projections onGaussians = Sum({Projections(rvec_t{1.0, 2.0}), Projections(rvec_t{0.5, -4.0}), empty});
    if (onGaussians.MaxAbs() != 2.0 || onGaussians.Vector()[0] != 1.5) return 1;

    ΔG_Map a, b;                                 // coefficients of plane waves, by their integer triple
    a[ivec3_t(0,0,0)] = 2.0;
    b[ivec3_t(1,0,0)] = dcmplx(0.0, 3.0);
    const Projections onPlaneWaves = Sum({Projections(a), Projections(b)});
    if (onPlaneWaves.GMap().size() != 2) return 2;

    try {onPlaneWaves.Vector();} catch (const std::logic_error&) {return 0;}     // asking for the wrong form throws
    return 3;
}
