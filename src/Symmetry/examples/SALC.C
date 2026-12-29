// Water with seven functions, sorted into the irreps of C2v.
import std;
import qchem.Symmetry.Molecule.SALC;
import qchem.Symmetry.Molecule.CartesianRep;
using namespace qchem;
using namespace qchem::Symmetry::Molecule;

int main()
{
    const rvec3_t O(0,0,0.2217), H1(0,1.4309,-0.8867), H2(0,-1.4309,-0.8867);                      // bohr
    const std::vector<SymPoint> water{{8,O}, {1,H1}, {1,H2}};

    const auto s = std::make_shared<CartesianLMultipletRep>(std::vector<IVec3>{{0,0,0}});
    const auto p = std::make_shared<CartesianLMultipletRep>(std::vector<IVec3>{{1,0,0},{0,1,0},{0,0,1}});
    const std::vector<AoLMultiplet> basis
    {
        {.lMultipletType=0, .center=O,  .norm={1.0},         .offset=0, .rep=s, .exponents={}, .coefficients={}},    // O 1s
        {.lMultipletType=1, .center=O,  .norm={1.0},         .offset=1, .rep=s, .exponents={}, .coefficients={}},    // O 2s
        {.lMultipletType=2, .center=O,  .norm={1.0,1.0,1.0}, .offset=2, .rep=p, .exponents={}, .coefficients={}},    // O 2p
        {.lMultipletType=3, .center=H1, .norm={1.0},         .offset=5, .rep=s, .exponents={}, .coefficients={}},
        {.lMultipletType=3, .center=H2, .norm={1.0},         .offset=6, .rep=s, .exponents={}, .coefficients={}}
    };
    const SALCs salc = BuildSALCs(basis, BuildAbelianGroup(water, 1e-4), Centroid(water), 1e-4);

    std::map<std::string,int> size;
    for (const auto& irrep : salc.irrep) size[irrep]++;
    for (const auto& [irrep, n] : size) std::println("{}: a {}x{} block instead of 7x7", irrep, n, n);
    return size["A1"]==4 && size["B1"]+size["B2"]==3 && salc.group=="C2v" ? 0 : 1;
}
