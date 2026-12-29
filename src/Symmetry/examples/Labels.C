// Writing an atom's configuration.
import std;
import qchem.Symmetry.Labels;
using namespace qchem;

int main()
{
    struct Level {int n, l, electrons;};
    std::string carbon;
    for (const Level& a : {Level{1,0,2}, Level{2,0,2}, Level{2,1,2}})
        carbon += std::format("{}{}{} ", a.n, LLabel(a.l), Superscript(a.electrons));
    std::println("carbon: {}", carbon);
    std::println("the lower 2p level of a heavy atom has j = {}", JLabel(1));

    bool refused = false;
    try                              {(void)LLabel(8);}
    catch (const std::out_of_range&) {refused = true;}    // only s p d f g h i k have a letter here
    return carbon=="1s² 2s² 2p² " && JLabel(3)=="3/2" && refused ? 0 : 1;
}
