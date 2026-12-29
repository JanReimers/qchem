// Code that turns a set of functions without knowing what kind they are.
import std;
import qchem.Symmetry.Molecule.LMultipletRep;
import qchem.Symmetry.Molecule.CartesianRep;
import qchem.Symmetry.Molecule.SphericalRep;
import qchem.Symmetry.Molecule.PointGroup;
using namespace qchem;
using namespace qchem::Symmetry::Molecule;

// The character of an operation: the trace of its matrix.
double Character(const LMultipletRep& functions, const Matrix3D<double>& R)
{
    const rmat_t D = functions.Rep(R);
    double trace = 0;
    for (std::size_t i=0; i<functions.nComponents(); i++) trace += D(i,i);
    return trace;
}

int main()
{
    const CartesianLMultipletRep six({{2,0,0},{0,2,0},{0,0,2},{1,1,0},{1,0,1},{0,1,1}});    // xx yy zz xy xz yz
    const SphericalLMultipletRep five({ {{{1,1,0},1.0}}, {{{0,1,1},1.0}}, {{{0,0,2},2.0},{{2,0,0},-1.0},{{0,2,0},-1.0}},
                                        {{{1,0,1},1.0}}, {{{2,0,0},1.0},{{0,2,0},-1.0}} });
    const auto quarter = Op::Cn({0,0,1}, 4).W;
    std::println("l = {}: {} functions, character {:.3f}", six.L(),  six.nComponents(),  Character(six,  quarter));
    std::println("l = {}: {} functions, character {:.3f}", five.L(), five.nComponents(), Character(five, quarter));
    // The sixth Cartesian function is xx+yy+zz, which no rotation changes: it adds 1.
    return std::abs(Character(six, quarter)-Character(five, quarter)-1)<1e-12 && std::abs(Character(five, quarter)+1)<1e-12 ? 0 : 1;
}
