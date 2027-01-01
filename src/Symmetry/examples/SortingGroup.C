// Water with seven functions, sorted into the irreps of C2v; then a smaller group by request, and the whole group of a linear molecule.
import std;
import qchem.Symmetry.Molecule.SortingGroup;
import qchem.Symmetry.Molecule.LMultipletRep;
using namespace qchem;
using namespace qchem::Symmetry::Molecule;

int main()
{
    const std::vector<int>     Z{8, 1, 1};
    const std::vector<rvec3_t> R{{0,0,0.2217}, {0,1.4309,-0.8867}, {0,-1.4309,-0.8867}};    // bohr

    const lrep_t s = CartesianRepFactory({{0,0,0}});
    const lrep_t p = CartesianRepFactory({{1,0,0},{0,1,0},{0,0,1}});
    const std::vector<AoLMultiplet> basis
    {
        {.lMultipletType=0, .center=R[0], .norm={1.0},         .offset=0, .rep=s, .exponents={}, .coefficients={}},    // O 1s
        {.lMultipletType=1, .center=R[0], .norm={1.0},         .offset=1, .rep=s, .exponents={}, .coefficients={}},    // O 2s
        {.lMultipletType=2, .center=R[0], .norm={1.0,1.0,1.0}, .offset=2, .rep=p, .exponents={}, .coefficients={}},    // O 2p
        {.lMultipletType=3, .center=R[1], .norm={1.0},         .offset=5, .rep=s, .exponents={}, .coefficients={}},
        {.lMultipletType=3, .center=R[2], .norm={1.0},         .offset=6, .rep=s, .exponents={}, .coefficients={}}
    };
    const SortingGroup group  = SortingGroup::Detect(Z, R, 1e-4);
    const auto         blocks = group.Sort(basis);
    std::size_t largest = 0;
    for (std::size_t i=0; i<blocks.NumBlocks(); i++)
    {
        const std::size_t n = blocks.Columns(i).NumFunctions();
        std::println("{} of {}: a {}x{} block instead of 7x7", group.Irreps()[i].name, group.Name(), n, n);
        largest = std::max(largest, n);
    }
    const auto mirrorOnly = SortingGroup::Stated({.name="Cs", .z={}, .x={}}, Z, R, 1e-4);
    std::println("{}: {} irreps", mirrorOnly->Name(), mirrorOnly->Irreps().size());
    const auto refused = SortingGroup::Stated({.name="D2h", .z={}, .x={}}, Z, R, 1e-4);
    std::println("D2h is refused: {}", refused.Error());
    const auto line = SortingGroup::Stated({.name="Cinfv", .z={}, .x={}, .highestL=1}, {6, 8}, {{0,0,0}, {0,0,2.13}}, 1e-4);   // CO with s and p functions
    for (const auto& irrep : line->Irreps()) std::println("{} of {}: {} equal orbitals in a level", irrep.name, line->Name(), irrep.partners);
    return line->Irreps()[2].partners==2 && group.Name()=="C2v" && largest==4 && mirrorOnly->Irreps().size()==2 && !refused ? 0 : 1;
}
