// The orbitals of a crystal at four k points, and what its operations make of them.
import std;
import qchem.Symmetry.StructureSymmetry;
import qchem.Symmetry.Lattice_3D.BlochOperationRep;
import qchem.Symmetry.Factory;
using namespace qchem;
using namespace qchem::Symmetry;

// One s function on the atom at the origin of a tetragonal cell.  In a calculation the basis set answers.
struct OneS : OrbitalImageSource
{
    OneS(const rmat3_t& A, const rvec3_t& k) : cell(A), k(k) {}
    mat_t<dcmplx> OrbitalImage(const SymOp& g) const override
    {
        const std::vector<Molecule::AoLMultiplet> s{{.lMultipletType=0, .center={0,0,0}, .norm={1.0}, .offset=0, .rep=Molecule::SphericalRepFactory(0), .exponents={}, .coefficients={}}};
        return Lattice_3D::BuildBlochOperationRep(s, cell, g, k);
    }
    rmat3_t cell; rvec3_t k;
};

int main()
{
    const rmat3_t A(6,0,0, 0,6,0, 0,0,9);
    const auto crystal = StructureSymmetry::Detect(A, {14}, {{0,0,0}}, 1e-4);

    // The mesh 2 x 2 x 1.
    const ivec3_t mesh(2,2,1);
    const std::vector<ivec3_t> ks{{0,0,0}, {1,0,0}, {0,1,0}, {1,1,0}};
    std::vector<std::unique_ptr<OneS>> functions;
    std::vector<SymmetryRelatedOrbitals::Block> blocks;
    for (const auto& k : ks)
    {
        functions.push_back(std::make_unique<OneS>(A, rvec3_t(0.5*k.x, 0.5*k.y, 0)));
        blocks.push_back({Irrep(Spin::None, BlochFactory(mesh, k)), functions.back().get()});
    }

    // Which operations leave the block at (1/2, 0, 0) in place?  They are a group, and have a symmetry of their own.
    const auto related = crystal->RelatedOrbitals(blocks);
    std::vector<std::size_t> inPlace;
    for (std::size_t g=0; g<related->NumOps(); g++) if (related->ImageOf(g, 1)==1) inPlace.push_back(g);
    const auto little = crystal->Subgroup(inPlace);
    std::println("{} of {} operations keep the block: {}", inPlace.size(), related->NumOps(), little ? (*little)->PointGroupName() : little.Error());
    std::println("the last is {}", related->Describe(inPlace.back()));
    const auto M = related->Matrix(inPlace.back(), 1);
    return inPlace.size()==8 && little && M && std::abs((*M)(0,0)-1.0)<1e-12 ? 0 : 1;
}
