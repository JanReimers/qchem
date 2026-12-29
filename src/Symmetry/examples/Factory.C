// One label of each family.
import std;
import qchem.Symmetry.Factory;
using namespace qchem;

int main()
{
    const std::vector<sym_t> labels
    {
        Symmetry::YFactory(2),                             // a d level: all five m
        Symmetry::YFactory(2, ivec_t{-1, 1}),              // two of the five
        Symmetry::ΩFactory(-1),                            // the relativistic s level, j = 1/2
        Symmetry::BlochFactory({2,2,2}, {1,0,0}, 0.125),   // one of the 8 k points of a 2x2x2 mesh
        Symmetry::UnitFactory()                            // no symmetry at all
    };
    for (const sym_t& s : labels) std::println("{:<12} degeneracy {}", s->GetLabel(), s->GetDegeneracy());

    bool refused = false;
    try                                  {Symmetry::YFactory(2, ivec_t{});}
    catch (const std::invalid_argument&) {refused = true;}    // a level with no m is no level
    return labels[0]->GetDegeneracy()==5 && labels[1]->GetDegeneracy()==2 && refused ? 0 : 1;
}
