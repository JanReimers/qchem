// Naming a crystal, with either of the two programs that can find its operations.
import std;
import qchem.Symmetry.Lattice_3D.CrystalIdentifier;
using namespace qchem;
using namespace qchem::Symmetry::Lattice_3D;

int main()
{
    const double h = 10.26/2;                                                        // silicon, bohr
    const Matrix3D<double> cell(0,h,h, h,0,h, h,h,0);
    const std::vector<AtomSite> atoms{{14, {0,0,0}}, {14, {0.25,0.25,0.25}}};

    std::vector<CrystalIdentity> found;
    for (const auto& identifier : {std::shared_ptr<CrystalIdentifier>(MakeSpglibIdentifier()), std::shared_ptr<CrystalIdentifier>(MakeOwnIdentifier())})
    {
        const auto id = identifier->Identify(cell, atoms, 1e-5);
        if (!id) {std::println("{}", id.Error().details); return 1;}
        std::string why;
        const StandardSetting* standard = id.Value().RequireStandard(why);
        std::println("{}: {} operations, {}", identifier->Name(), id.Value().operations.size(),
                     standard ? std::format("{} (number {})", standard->international, standard->number) : why);
        found.push_back(id.Value());
    }
    return SameOperations(found[0], found[1], 1e-6) && found[0].standard->number==227 && !found[1].standard ? 0 : 1;
}
