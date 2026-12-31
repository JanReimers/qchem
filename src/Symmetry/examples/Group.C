// Asking a group what it holds: an atom's, a crystal's, and what the two have in common.
import std;
import qchem.Symmetry.Group;
using namespace qchem;

int main()
{
    const Symmetry::GroupTolerance tol{.length=1e-6, .angle=1e-6};
    const rvec3_t nucleus(0, 0, 0);
    const Matrix3D<double> E(1,0,0, 0,1,0, 0,0,1), quarter(0,-1,0, 1,0,0, 0,0,1);
    const Matrix3D<double> tetragonal(5,0,0, 0,5,0, 0,0,8);                       // the columns are the lattice vectors, in bohr

    const auto atom    = Symmetry::PointRotationGroup(nucleus, tol);              // every rotation about the nucleus
    const auto crystal = Symmetry::CrystalGroup({{E,{0,0,0}}, {quarter,{0,0,0}}, {quarter*quarter,{0,0,0}}, {quarter*quarter*quarter,{0,0,0}}}, tetragonal, tol);
    std::println("the atom:    {}\nthe crystal: {}", atom->Describe(), crystal->Describe());

    // A calculation may use a grid that is symmetric under all rotations for the atom, but not for the crystal.
    const auto grid = Symmetry::PointRotationGroup(nucleus, Symmetry::kExactTolerance);
    if (!atom->Contains(*grid) || crystal->Contains(*grid)) return 1;

    const auto both = atom->Intersect(*crystal);
    if (!both) {std::println("{}", both.Error()); return 1;}
    std::println("in common:   {}", both.Value()->Describe());
    return crystal->HasLattice() && !both.Value()->HasLattice() && atom->Contains(*both.Value()) && crystal->Contains(*both.Value()) ? 0 : 1;
}
