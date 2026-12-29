// The two ways of running a calculation, and the spin channels each one holds.
import std;
import qchem.Symmetry.Spin;
using namespace qchem;

int main()
{
    int electrons[2] = {0, 0};
    for (SpinGroup g : {SpinGroup::UnPolarized, SpinGroup::Polarized})
        for (Spin s : SpinIrreps(g))
        {
            std::println("{}: channel \"{}\" holds {} electron(s) per orbital", g==SpinGroup::Polarized ? "polarized" : "unpolarized", SpinLabel(s), GetDegeneracy(s));
            electrons[g==SpinGroup::Polarized] += GetDegeneracy(s);
        }
    return electrons[0]==2 && electrons[1]==2 ? 0 : 1;    // two electrons per spatial orbital, either way
}
