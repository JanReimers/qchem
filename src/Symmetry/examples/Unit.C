// The label of a calculation without symmetry: one block that holds every orbital.
import std;
import qchem.Symmetry.Unit;
import qchem.Symmetry.Irrep;
using namespace qchem;

int main()
{
    const Irrep all(Spin::None, std::make_shared<UnitQN>());
    std::println("\"{}\": {} electrons per orbital", all.Label(), all.GetDegeneracy());
    return all.GetDegeneracy()==2 && all.sym->IsReal() ? 0 : 1;
}
