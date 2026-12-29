// Two s functions that a mirror exchanges: how a density matrix and a Hamiltonian move, and why the energy does not.
import std;
import qchem.Symmetry.Representation;
import qchem.Blaze;
using namespace qchem;

// The set says what one operation does to its functions; the base class keeps that matrix and applies it.
struct TwoCentres : public Symmetry::DenseRepresentation<double>
{
    mat_t<double> MakeRepMatrix(const Symmetry::SymOp& g) const override
    {
        if (g.W(0,0)>0) return mat_t<double>{{1,0},{0,1}};
        return mat_t<double>{{0,1},{1,0}};                       // x -> -x exchanges the two centres
    }
};

double Trace(const mat_t<double>& a, const mat_t<double>& b)
{
    const mat_t<double> ab = a*b;
    return ab(0,0)+ab(1,1);
}

int main()
{
    const Symmetry::SymOp mirror{Matrix3D<double>(-1,0,0, 0,1,0, 0,0,1), {0,0,0}};
    hmat_t<double> D(2), H(2);
    D(0,0) = 1.5; D(1,1) = 0.5; D(0,1) = 0.3;
    H(0,0) = -1;  H(1,1) = -2;  H(0,1) = -0.4;

    const TwoCentres set;
    const mat_t<double> Dg = set.AdjointImage(mirror, D);        // the density, carried by the mirror
    const mat_t<double> Hg = set.Image(mirror, H);               // the Hamiltonian, carried the opposite way
    std::println("D(0,0) goes from {} to {}", double(D(0,0)), Dg(0,0));
    const double moved = Trace(Dg, mat_t<double>(H)), other = Trace(mat_t<double>(D), Hg);
    std::println("Tr(D' H) = {} = Tr(D H')", moved);
    return Dg(0,0)==0.5 && std::abs(moved-other)<1e-14 ? 0 : 1;
}
