// File: BasisSet/Gaussian/PG_Cart/Imp/Orbital_IBS.C  Polarized Gaussian 2-centre fit integrals.
module;
#include <cassert>

module qchem.BasisSet.Gaussian.PG_Cart;
import std.compat;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import qchem.Parallel;   // OuterFor: the metric's rows

// The orbital 1E / 3C (DFT) / 4C (HF) integral building now lives entirely in the Molecule-generic,
// evaluator-templated mixins (qchem.BasisSet.Gaussian.Point.IBS), instantiated with PG_Evaluator.  Nothing
// PG-specific remains here for the orbital path.  Only the EFit_IBS 2-centre fit integrals stay below:
// they call the raw radials' named kernels directly, not the 1E/3C/4C evaluator concepts.
namespace qchem::BasisSet::Gaussian::PG_Cart
{
using namespace ::qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD;  // Cartesian glue moved out to PG_Cart_MnD

rsmat_t MakeOverlap2C(const PGData* ab)
{
    assert(ab);
    const size_t N=ab->size();
    rsmat_t s(N);
    for (size_t ia=0;ia<N;ia++)
        for (size_t ib=ia;ib<N;ib++)
            s(ia,ib)=ab->radials[ia]->Overlap2C(ab->Primitives(), *ab->radials[ib],ab->pols[ia],ab->pols[ib])*ab->ns[ia]*ab->ns[ib];

    return s;
}

rsmat_t MakeRepulsion2C(const NR_Evaluator& e)
{
    rsmat_t s(e.size());
    const auto ls=e.LMultipletRanges();
    // Row by row of LMultiplets, each item writing only its own elements: the same bits at any thread count.
    qchem::OuterFor(ls.size(), [&](size_t p)
    {
        const auto [a0,a1]=ls[p];
        std::vector<double> block;
        for (size_t q=p;q<ls.size();q++)
        {
            const auto [b0,b1]=ls[q];
            block.resize((a1-a0)*(b1-b0));
            e.radials[a0]->Repulsion2CBlock(*e.radials[b0], &e.pols[a0], a1-a0, &e.pols[b0], b1-b0, block.data());
            for (size_t a=a0;a<a1;a++) for (size_t b=std::max(a,b0);b<b1;b++)
                s(a,b)=block[(a-a0)*(b1-b0)+b-b0]*e.ns[a]*e.ns[b];
        }
    });
    return s;
}

rmat_t MakeRepulsion2C(const NR_Evaluator& ea, const NR_Evaluator& eb)
{
    rmat_t s(ea.size(),eb.size());
    const auto la=ea.LMultipletRanges(), lb=eb.LMultipletRanges();
    qchem::OuterFor(la.size(), [&](size_t p)
    {
        const auto [a0,a1]=la[p];
        std::vector<double> block;
        for (const auto& [b0,b1] : lb)
        {
            block.resize((a1-a0)*(b1-b0));
            ea.radials[a0]->Repulsion2CBlock(*eb.radials[b0], &ea.pols[a0], a1-a0, &eb.pols[b0], b1-b0, block.data());
            for (size_t a=a0;a<a1;a++) for (size_t b=b0;b<b1;b++)
                s(a,b)=block[(a-a0)*(b1-b0)+b-b0]*ea.ns[a]*eb.ns[b];
        }
    });
    return s;
}

} //namespace