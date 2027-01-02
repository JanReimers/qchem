// File: BasisSet/Imp/FunctionLabels.C  The labels of a block built from atom-centred LMultiplets.
module qchem.BasisSet.FunctionLabels;
import std.compat;

namespace qchem::BasisSet
{

std::vector<FunctionLabel> LabelsFromAoLMultiplets(const std::vector<GaussianSeed>& lMultiplets)
{
    size_t n=0;
    for (const auto& sh : lMultiplets) n=std::max(n, sh.First()+sh.NumFunctions());
    std::vector<FunctionLabel> labels(n);
    for (const auto& sh : lMultiplets)
    {
        const std::vector<std::string> names=sh.Angular().Names();
        for (size_t c=0;c<sh.NumFunctions();c++)
        {
            FunctionLabel& f=labels[sh.First()+c];
            f.centres  ={sh.Centre()};
            f.l        =sh.L();
            for (size_t k=0;k<sh.Exponents().size();k++) f.exponents.push_back(sh.Exponents()[k]);   // by index: blaze iterators do not feed std ranges
            if (f.l>0) f.component=names[c];          // an s function: its l says it
        }
    }
    return labels;
}

}
