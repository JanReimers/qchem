// Line up a table whose cells hold characters outside ASCII.
#include "tabulate/table.hpp"
import std;
import qchem.Strings;

int main()
{
    tabulate::Table t;
    t.add_row({"irrep", "occ"});
    t.add_row({"Γ₁",    "2"});
    qchem::MeasureDisplayWidth(t);               // after the last row: "Γ₁" is 2 columns wide, not 5 bytes
    std::cout << t << "\n";
    return t.shape().first == 15 ? 0 : 1;        // the table's width in columns
}
