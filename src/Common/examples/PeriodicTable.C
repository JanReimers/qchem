// Look up an element's reference data.
import std;
import qchem.PeriodicTable;

int main()
{
    const qchem::PeriodicTable& pt = qchem::thePeriodicTable();              // the one shared table

    const std::size_t           Z      = pt.GetZ("Fe");                      // 26 (0 for a symbol it does not know)
    const std::string           symbol = pt.GetSymbol(8);                    // "O"
    const double                Ehf    = pt.GetEnergyHF(2);                  // the helium atom's Hartree-Fock energy, -2.8617 Ha
    const std::optional<double> radius = pt.GetBraggSlaterRadius(Z);         // in bohr
    const std::optional<double> none   = pt.GetBraggSlaterRadius(10);        // empty: the source gives no radius for neon

    return Z == 26 && symbol == "O" && std::abs(Ehf + 2.8617) < 1e-4 && radius && !none ? 0 : 1;
}
