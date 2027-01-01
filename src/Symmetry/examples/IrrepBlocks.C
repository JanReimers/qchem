// Three equal functions at the corners of a triangle: one level alone, and two equal ones.
import std;
import qchem.Symmetry.IrrepBlocks;
import qchem.Blaze;
using namespace qchem;
using namespace qchem::Symmetry;

int main()
{
    // Each operation of the triangle moves the corners: column j has its 1 where corner j goes.
    std::vector<rmat_t> operations;
    for (const auto& to : {std::array{0,1,2}, {1,2,0}, {2,0,1}, {0,2,1}, {2,1,0}, {1,0,2}})
    {
        rmat_t M(3,3,0.0);
        for (int j=0; j<3; j++) M(to[j],j) = 1;
        operations.push_back(M);
    }
    const IrrepBlocks<double> blocks(operations);

    const double E = -0.5, t = -0.1;                                  // a function's energy, and the coupling of two
    const rmat_t H{{E,t,t}, {t,E,t}, {t,t,E}};
    std::vector<double> levels;
    for (std::size_t i=0; i<blocks.NumBlocks(); i++)
    {
        const rmat_t& O = blocks.Columns(i).Partner(0);               // the first partner gives all the levels
        const rmat_t  h = blazem::trans(O)*H*O;                       // here a 1x1 block
        std::println("{} level(s) at {:.2f}", blocks.Columns(i).NumPartners(), h(0,0));
        levels.push_back(h(0,0));
    }
    return blocks.NumBlocks()==2 && blocks.Columns(1).NumPartners()==2 && std::abs(levels[0]-(E+2*t))<1e-12 && std::abs(levels[1]-(E-t))<1e-12 ? 0 : 1;
}
