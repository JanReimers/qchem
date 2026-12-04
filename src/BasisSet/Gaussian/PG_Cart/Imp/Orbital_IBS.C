// File: BasisSet/Gaussian/PG_Cart/Imp/Orbital_IBS.C  Polarized Gaussian 2-centre fit integrals.
module;
#include <cassert>

module qchem.BasisSet.Gaussian.PG_Cart;
import std.compat;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;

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

rsmat_t MakeRepulsion2C(const PGData* ab)
{
    assert(ab);
    const size_t N=ab->size();
    rsmat_t s(N);
    for (size_t ia=0;ia<N;ia++)
        for (size_t ib=ia;ib<N;ib++)
            s(ia,ib)=ab->radials[ia]->Repulsion2C(ab->Primitives(), *ab->radials[ib],ab->pols[ia],ab->pols[ib])*ab->ns[ia]*ab->ns[ib];

    return s;
}

} //namespace