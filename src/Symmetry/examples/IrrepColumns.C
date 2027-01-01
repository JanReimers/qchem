// Two equal levels held as one block: three functions at the corners of a triangle, and the pair of combinations that add up to zero.
import std;
import qchem.Symmetry.IrrepColumns;
import qchem.Blaze;
using namespace qchem;
using namespace qchem::Symmetry;

int main()
{
    const double a = 1/std::sqrt(6.0), b = 1/std::sqrt(2.0);
    const IrrepColumns<double> pair({rmat_t{{2*a},{-a},{-a}}, rmat_t{{0},{b},{-b}}});     // two partners, one function each

    rsmat_t H(3);                                                                         // each function's energy, and the coupling of two
    for (std::size_t i=0; i<3; i++) for (std::size_t j=i; j<3; j++) H(i,j) = i==j ? -0.5 : -0.1;
    const rsmat_t h = pair.Block(H);                                                      // 1x1: the level
    rsmat_t d(1); d(0,0) = 4;                                                             // four electrons fill it, two in each partner
    const rsmat_t D = pair.Unsorted(d);

    double energy = 0, electrons = 0;
    for (std::size_t i=0; i<3; i++) {electrons += D(i,i); for (std::size_t j=0; j<3; j++) energy += D(i,j)*H(j,i);}
    std::println("{} partners at {:.2f}: {:.2f} electrons with the energy {:.2f}", pair.NumPartners(), h(0,0), electrons, energy);
    return std::abs(h(0,0)+0.4)<1e-12 && std::abs(electrons-4)<1e-12 && std::abs(energy-4*h(0,0))<1e-12 ? 0 : 1;
}
