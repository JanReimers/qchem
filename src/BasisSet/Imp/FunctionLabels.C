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
        const auto mono=sh.rep->Monomials();      // Cartesian: the monomial names its component; spherical: empty, named by index
        for (size_t c=0;c<sh.nComponents();c++)
        {
            FunctionLabel& f=labels[sh.offset+c];
            f.centres  ={sh.center};
            f.l        =sh.rep->L();
            for (size_t k=0;k<sh.exponents.size();k++) f.exponents.push_back(sh.exponents[k]);   // by index: blaze iterators do not feed std ranges
            if (f.l==0) f.component="";
            else if (c<mono.size())
            {
                std::string s;
                const char axis[3]={'x','y','z'};
                for (int a=0;a<3;a++) for (int k=0;k<mono[c][a];k++) s+=axis[a];
                f.component=s;
            }
            else f.component="Y"+std::to_string(c);
        }
    }
    return labels;
}

}
