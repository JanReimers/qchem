// File: BasisSet/Gaussian/Point/PG_Spherical/Imp/Orbital_IBS.C  Spherical-Gaussian 2-centre fit integrals.
//
// The orbital 1E / 3C (DFT) / 4C (HF) integral building lives entirely in the Molecule-generic,
// evaluator-templated mixins (qchem.BasisSet.Gaussian.Point.IBS), instantiated with the spherical NR_Evaluator.
// Only the EFit_IBS 2-centre fit integrals stay here -- they go through the evaluator's transform-summed
// Overlap/Repulsion2C kernels (the spherical analog of PG_Cart's raw-radial loops).
module;
#include <cassert>

module qchem.BasisSet.Gaussian.Point.PG_Spherical;
import std.compat;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Internal.HermiteDensity;   // the exact Hartree energy of a D

namespace qchem::BasisSet::Gaussian::PG_Spherical
{

rsmat_t MakeOverlap2C(const Sph::NR_Evaluator* ab)
{
    assert(ab);
    size_t N=ab->size();
    rsmat_t s(N);
    for (size_t ia=0;ia<N;ia++)
        for (size_t ib=ia;ib<N;ib++)
            s(ia,ib)=ab->Overlap(ia,ib);
    return s;
}

rsmat_t MakeRepulsion2C(const Sph::NR_Evaluator* ab)
{
    assert(ab);
    size_t N=ab->size();
    rsmat_t s(N);
    for (size_t ia=0;ia<N;ia++)
        for (size_t ib=ia;ib<N;ib++)
            s(ia,ib)=ab->Repulsion2C(ia,ib);
    return s;
}

bool Orbital_IBS::CanExpandHartree() const
{
    return std::ranges::all_of(itsLMultiplets, [&](const auto& m) {return m.cart.front().GetTotalL()<=Cart::HermiteDensity::MaxL;});
}
std::shared_ptr<const ::qchem::BasisSet::HartreeExpansion<double>> Orbital_IBS::MakeHartreeExpansion() const
{
    std::vector<Cart::HermiteDensity::Functions> f;
    for (const auto& m : itsLMultiplets)
    {
        Cart::HermiteDensity::Functions x{m.begin, m.end, m.radial, m.cart, m.S};
        const size_t nc=m.cart.size();
        for (size_t i=0;i<m.end-m.begin;i++) for (size_t c=0;c<nc;c++) x.S[i*nc+c]*=ns[m.begin+i];
        f.push_back(std::move(x));
    }
    return std::make_shared<const Cart::HermiteDensity>(f);
}

} //namespace
