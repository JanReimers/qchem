// The symmetry of zincblende GaAs, and what it does to one atom and to one k point.
import std;
import qchem.Symmetry.Lattice_3D.SpaceGroup;
using namespace qchem;
using namespace qchem::Symmetry::Lattice_3D;

int main()
{
    const double h = 10.68/2;                                            // bohr
    const Matrix3D<double> cell(0,h,h, h,0,h, h,h,0);                    // the columns are the lattice vectors
    const std::vector<AtomSite> atoms{{31, {0,0,0}}, {33, {0.25,0.25,0.25}}};

    const SpaceGroup g = SpaceGroup::DetectWithin(cell, atoms, 1e-4);
    std::println("{} operations, {}", g.Order(), g.isSymmorphic() ? "none with a fractional translation" : "some with a fractional translation");
    std::println("{} of them leave the As atom in place", g.SiteStabilizer(atoms[1].f).size());
    std::println("{} of them leave the k point X in place", g.LittleGroup({0.5,0.5,0}).size());

    // Two atoms of one kind (diamond) have twice as many: the new ones exchange the atoms.
    const SpaceGroup diamond = SpaceGroup::DetectWithin(cell, {{14, {0,0,0}}, {14, {0.25,0.25,0.25}}}, 1e-4);
    return g.Order()==24 && g.SiteStabilizer(atoms[1].f).size()==24 && g.LittleGroup({0.5,0.5,0}).size()==8 && diamond.Order()==48 ? 0 : 1;
}
