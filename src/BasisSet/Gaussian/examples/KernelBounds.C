// How far apart may two Gaussian functions be before their overlap, or their kinetic energy, is too small to matter?
import std;
import qchem.BasisSet.Gaussian.Lattice.KernelBounds;
import qchem.Types;
using namespace qchem;
using namespace qchem::BasisSet::Gaussian;

int main()
{
    // An s and a p contraction on one atom.  Only the distance matters here, so the centre does not.
    const FunctionList functions({{{0,0,0}, {0.6,0.2}, {0.4,0.3}, 0, {{0,0,0}},                   {}, {1.0}},
                                  {{0,0,0}, {0.5},     {0.7},     1, {{1,0,0},{0,1,0},{0,0,1}},   {}, {1.0,1.0,1.0}}});
    const KernelBounds bounds(functions);

    const double eps = 1e-10;
    const double overlap = bounds.Reach(SeriesKernel::Overlap, 0, 1, eps), kinetic = bounds.Reach(SeriesKernel::Kinetic, 0, 1, eps);
    std::cout << "s with p, eps 1e-10: the overlap reaches " << overlap << " bohr, the kinetic energy " << kinetic << " bohr\n"
              << "the Gaussian prefactor alone would say " << bounds.PrefactorReach(0, 1, eps) << " bohr\n";

    // Just past its reach every bound is below eps.
    std::vector<double> block;
    bounds.Block(SeriesKernel::Kinetic, 0, 1, 1.001*kinetic, block);   // 1 x 3 functions
    return block.size() == 3 && std::ranges::max(block) < eps && kinetic > overlap ? 0 : 1;
}
