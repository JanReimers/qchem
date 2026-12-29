// Turning the five d functions by an eighth of a turn.
import std;
import qchem.Symmetry.Molecule.SphericalRep;
import qchem.Symmetry.Molecule.PointGroup;
using namespace qchem::Symmetry::Molecule;

int main()
{
    // Each function as a sum of x^a y^b z^c, in the order the basis stores them.
    const HarmonicC2S d
    {
        {{{1,1,0}, 1.0}},                                    // xy
        {{{0,1,1}, 1.0}},                                    // yz
        {{{0,0,2}, 2.0}, {{2,0,0},-1.0}, {{0,2,0},-1.0}},    // 2zz-xx-yy
        {{{1,0,1}, 1.0}},                                    // xz
        {{{2,0,0}, 1.0}, {{0,2,0},-1.0}}                     // xx-yy
    };
    const auto D = SphericalLMultipletRep(d).Rep(Op::Cn({0,0,1}, 8).W);
    std::println("2zz-xx-yy keeps {:.3f} of itself, xx-yy keeps {:.3f} and becomes {:.3f} xy", D(2,2), D(4,4), D(0,4));
    return std::abs(D(2,2)-1)<1e-12 && std::abs(D(4,4))<1e-12 && std::abs(D(0,4)-2)<1e-12 ? 0 : 1;
}
