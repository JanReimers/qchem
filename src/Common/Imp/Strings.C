// File: Common/Imp/Strings.C  The console tables' width probe, cell by cell.
module;
#include "tabulate/table.hpp"
module qchem.Strings;
import std.compat;

void qchem::MeasureDisplayWidth(tabulate::Table& t)
{
    t.format().multi_byte_characters(true);
    for (auto& row : t)
        for (auto& cell : row)
        {
            const std::string& s=cell.get_text();
            const bool ascii=std::all_of(s.begin(), s.end(), [](char c){ return (static_cast<unsigned char>(c) & 0x80u)==0; });
            // Stated on EVERY cell: tabulate snapshots a row's format the first time it is touched (a font colour, a border), so a row
            // styled before this call keeps the table's earlier multi_byte setting unless the cell states its own.
            if (ascii) cell.format().multi_byte_characters(false);
            else       cell.format().multi_byte_characters(true);
            // tabulate makes its cell's locale the global one while it prints the cell, several times a cell.  Unstated, that is the user's, looked up in the
            // environment each time (0.6e9 instructions in a molecule's Hartree-Fock run).  The cell's text is finished and the probe reads no locale, so "C" prints the same.
            cell.format().locale("C");
        }
}
