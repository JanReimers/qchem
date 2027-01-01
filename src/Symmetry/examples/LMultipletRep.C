// The d functions of a basis, in both ways a basis can have them: six x^a y^b z^c, or five harmonics.
import std;
import qchem.Symmetry.Molecule.LMultipletRep;
using namespace qchem;
using namespace qchem::Symmetry::Molecule;

// The character of an operation: the trace of its matrix.  It needs the face only.
double Character(const LMultipletRep& functions, const Matrix3D<double>& R)
{
    const rmat_t D = functions.Rep(R);
    double trace = 0;
    for (std::size_t i=0; i<functions.nComponents(); i++) trace += D(i,i);
    return trace;
}

int main()
{
    const lrep_t six  = CartesianRepFactory({{2,0,0},{1,1,0},{1,0,1},{0,2,0},{0,1,1},{0,0,2}});    // the exponents, in the order of the basis
    const lrep_t five = SphericalRepFactory(2);
    const Matrix3D<double> quarter(0,-1,0, 1,0,0, 0,0,1);                              // a quarter turn about z
    for (const lrep_t& d : {six, five})
    {
        std::print("character {:4.1f}, functions", Character(*d, quarter));
        for (const std::string& name : d->Names()) std::print(" {}", name);
        std::println("");
    }
    // How the third harmonic is made of the six.
    const rmat_t H = six->Harmonics();
    std::println("z2 = {} xx + {} yy + {} zz", H(0,2), H(3,2), H(5,2));

    // The sixth Cartesian function is xx+yy+zz, which no rotation changes: it adds 1.
    return std::abs(Character(*six, quarter)-Character(*five, quarter)-1)<1e-12 && H(5,2)==1 && H(0,2)==-0.5 ? 0 : 1;
}
