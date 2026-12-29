// Water's operations, one per column of the character table; then a smaller group by request.
import std;
import qchem.Symmetry.Molecule.AbelianGroup;
using namespace qchem::Symmetry::Molecule;

int main()
{
    const std::vector<SymPoint> water{{8, {0,0,0.2217}}, {1, {0,1.4309,-0.8867}}, {1, {0,-1.4309,-0.8867}}};    // bohr

    const AbelianGroup full = BuildAbelianGroup(water, 1e-4);
    std::print("{}:", full.table.symbol);
    for (const auto& tag : full.table.opTags) std::print(" {}", tag);
    std::println("");

    const AbelianChoice mirrorOnly{.group="Cs", .z={}, .x={}};
    const AbelianGroup smaller = BuildAbelianGroup(water, 1e-4, mirrorOnly);
    std::println("{}: {} operations", smaller.table.symbol, smaller.ops.size());

    const std::string why = WhyNotSubgroup(water, 1e-4, {.group="D2h", .z={}, .x={}});
    std::println("D2h is refused: {}", why);
    return full.table.symbol=="C2v" && full.ops.size()==4 && smaller.ops.size()==2 && !why.empty() ? 0 : 1;
}
