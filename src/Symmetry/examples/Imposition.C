// Two atoms with opposite moments: imposing the symmetry that exchanges the atoms and flips the spin.
import std;
import qchem.Symmetry.Imposition;
import qchem.Blaze;
using namespace qchem;

// One s function on each atom.  The inversion exchanges the atoms.
struct TwoAtoms : public Symmetry::DenseRepresentation<double>
{
    mat_t<double> MakeRepMatrix(const Symmetry::SymOp& g) const override
    {
        if (g.W(0,0)>0) return mat_t<double>{{1,0},{0,1}};
        return mat_t<double>{{0,1},{1,0}};
    }
};

struct Antiferromagnet : public Symmetry::SymmetryImposition
{
    std::vector<Symmetry::SymOp> ops
    {
        {Matrix3D<double>( 1,0,0, 0, 1,0, 0,0, 1), {0,0,0}, Symmetry::SpinAction::None},
        {Matrix3D<double>(-1,0,0, 0,-1,0, 0,0,-1), {0,0,0}, Symmetry::SpinAction::Flip}
    };
    const std::vector<Symmetry::SymOp>& SpinPairOps() const override {return ops;}
    std::shared_ptr<const Symmetry::StarGroup> DensityGroup() const override {return nullptr;}
};

int main()
{
    hmat_t<double> up(2), down(2);                       // slightly off: the moments are 0.80 and -0.70
    up  (0,0) = 0.90; up  (1,1) = 0.15; up  (0,1) = 0;
    down(0,0) = 0.10; down(1,1) = 0.85; down(0,1) = 0;

    Symmetry::ProjectSpinPair(Antiferromagnet(), TwoAtoms(), up, down);
    const double left = up(0,0)-down(0,0), right = up(1,1)-down(1,1);
    std::println("moments {:.3f} and {:.3f}, {:.3f} electrons", left, right, up(0,0)+up(1,1)+down(0,0)+down(1,1));
    return std::abs(left-0.75)<1e-14 && std::abs(left+right)<1e-14 ? 0 : 1;
}
