// File: BasisSet/Imp/FunctionLabels.C  The labels of a block built from atom-centred LMultiplets.
module qchem.BasisSet.FunctionLabels;
import std.compat;

namespace qchem::BasisSet
{

std::vector<FunctionLabel> LabelsFromAoLMultiplets(const std::vector<Symmetry::Molecule::AoLMultiplet>& lMultiplets)
{
    size_t n=0;
    for (const auto& sh : lMultiplets) n=std::max(n, sh.offset+sh.nComponents());
    std::vector<FunctionLabel> labels(n);
    for (const auto& sh : lMultiplets)
    {
        const std::vector<std::string> names=sh.rep->Names();
        for (size_t c=0;c<sh.nComponents();c++)
        {
            FunctionLabel& f=labels[sh.offset+c];
            f.centres  ={sh.center};
            f.l        =sh.rep->L();
            for (size_t k=0;k<sh.exponents.size();k++) f.exponents.push_back(sh.exponents[k]);   // by index: blaze iterators do not feed std ranges
            if (f.l>0) f.component=names[c];          // an s function: its l says it
        }
    }
    return labels;
}

}
