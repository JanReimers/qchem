// Turning x, y and z functions by a quarter turn.
import std;
import qchem.Symmetry.Molecule.CartesianRep;
import qchem.Symmetry.Molecule.PointGroup;
using namespace qchem::Symmetry::Molecule;

int main()
{
    const CartesianLMultipletRep p({{1,0,0},{0,1,0},{0,0,1}});     // the exponents of x, y and z
    const auto quarter = Op::Cn({0,0,1}, 4).W;                     // takes the x axis to the y axis
    const auto D = p.Rep(quarter);
    for (int b=0; b<3; b++) std::println("{:4.0f}{:4.0f}{:4.0f}", D(b,0), D(b,1), D(b,2));
    // Column 0 says what the function x becomes: y.
    return std::abs(D(1,0)-1)<1e-12 && std::abs(D(0,0))<1e-12 && p.L()==1 ? 0 : 1;
}
