// What an antiferromagnet imposes: the density of one spin has half of the operations, and the pair of spins has them all.
import std;
import qchem.Symmetry.Imposition;
import qchem.Symmetry.StructureSymmetry;
using namespace qchem;
using namespace qchem::Symmetry;

class Antiferromagnet : public SymmetryImposition
{
public:
    explicit Antiferromagnet(StructureSymmetryPtr s) : itsSymmetry(std::move(s)) {}
    std::shared_ptr<const SpinPairGroup> PairGroup   () const override {return itsSymmetry->MakeSpinPairGroup();}
    std::shared_ptr<const StarGroup>     DensityGroup() const override {return itsSymmetry->SpinPreserving()->MakeStarGroup();}
private:
    StructureSymmetryPtr itsSymmetry;
};

int main()
{
    // Two iron atoms with opposite moments in a cubic cell.  The step from one to the other flips the spin, and so does the inversion about the point between them.
    const rmat3_t E{1,0,0, 0,1,0, 0,0,1}, I{-1,0,0, 0,-1,0, 0,0,-1}, cell{5.4,0,0, 0,5.4,0, 0,0,5.4};
    const rvec3_t step{0.5,0.5,0.5};
    const auto found = StructureSymmetry::Detect(cell, {26,26}, {{0,0,0}, step}, {{E, {}}, {I, {}}, {E, step, SpinAction::Flip}, {I, step, SpinAction::Flip}}, 1e-6);
    if (!found) {std::println("{}", found.Error()); return 1;}

    const Antiferromagnet run(*found);
    std::println("one spin: {} operations, the pair: {}", run.DensityGroup()->size(), run.PairGroup()->size());
    return run.DensityGroup()->size()==2 && run.PairGroup()->size()==4 ? 0 : 1;
}
