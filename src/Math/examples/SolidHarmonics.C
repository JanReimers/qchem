// The d harmonic 3z^2-r^2: its value in a direction, and the same value from its expansion in monomials.
import std;
import qchem.Math.SolidHarmonics;
import qchem.Types;
import qchem.IntPow;
using namespace qchem;

double Value(const std::vector<Math::CartTerm>& terms, const rvec3_t& r)
{
    double sum = 0.0;
    for (const auto& [p, c] : terms) sum += c*intpow(r.x, p.n)*intpow(r.y, p.l)*intpow(r.z, p.m);
    return sum;
}

int main()
{
    const rvec3_t r(0.4, -0.3, 1.2);
    const double  length = norm(r);
    const std::vector<Math::CartTerm> d0 = Math::YlmCartesian(2, 0);   // 2z^2 - x^2 - y^2, times a norm
    const double direct = length*length*Math::RealYlm(2, 0, r/length);
    if (d0.size() != 3 || std::abs(Value(d0, r) - direct) > 1e-14) return 1;

    const auto g = Math::SphericalLMultiplet(4);   // the nine g functions
    const auto r2d0 = Math::MultiplyR2(d0, 1);   // degree 4, but still a d function
    return g.size() == 9 && std::abs(Value(r2d0, r) - length*length*direct) < 1e-13 ? 0 : 2;
}
