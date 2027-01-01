// The list of a crystal's operations.  Two readers may ask for it; all others ask the StructureSymmetry what the operations do.
import std;
import qchem.Symmetry.OperationsOf;
using namespace qchem;
using namespace qchem::Symmetry;

int main()
{
    const double h = 10.26/2;                                        // silicon, bohr
    const StructureSymmetryPtr silicon = StructureSymmetry::Detect(rmat3_t(0,h,h, h,0,h, h,h,0), {14, 14}, {{0,0,0}, {0.25,0.25,0.25}}, 1e-4);

    std::size_t moved = 0;                                           // operations with a translation of a quarter of the cell's diagonal
    for (const SymOp& op : OperationsOf(*silicon)) if (op.tau.x>0.1) moved++;
    std::println("{} operations, {} of them with a translation", silicon->NumOps(), moved);
    return OperationsOf(*silicon).size()==silicon->NumOps() && moved==24 ? 0 : 1;
}
