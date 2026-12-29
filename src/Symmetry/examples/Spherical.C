// Reading the quantum numbers of an atom's label.
import std;
import qchem.Symmetry.Atom.Spherical;
import qchem.Symmetry.Factory;
import qchem.FaceMissing;
using namespace qchem;

int main()
{
    const sym_t d = Symmetry::YFactory(2);
    const sym_t d52 = Symmetry::ΩFactory(-3);          // relativistic: kappa = -3 is l = 2, j = 5/2
    std::println("{}: l = {}", d->GetLabel(), Symmetry::Atom::Getl(d));
    std::println("{}: l = {}, j = {}", d52->GetLabel(), Symmetry::Atom::Getl(d52), Symmetry::Atom::SphericalSpinor::j(Symmetry::Atom::Getκ(d52)));

    bool refused = false;
    try                        {(void)Symmetry::Atom::Getl(Symmetry::UnitFactory());}
    catch (const FaceMissing&) {refused = true;}       // a label that has no l says so
    return Symmetry::Atom::Getl(d)==2 && Symmetry::Atom::Getl(d52)==2 && d52->CarriesSpin() && refused ? 0 : 1;
}
