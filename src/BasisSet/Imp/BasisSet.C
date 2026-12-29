// File: BasisSet/Imp/BasisSet.C  The one cast to a basis set's density-functional face.
module qchem.BasisSet;
import std.compat;
import qchem.FaceMissing;   // RequireFace

namespace qchem::BasisSet
{

template <class T> const BasisSet_DFT<T>& RequireDFT(const tBasisSet<T>* bs, std::string_view who)
{
    return RequireFace<BasisSet_DFT<T>>(bs, who, "a density fit was asked of this basis set",
        "state a basis that provides DFT integrals, or a Hartree-Fock model (the setup should have refused this run)");
}
template const BasisSet_DFT<double>& RequireDFT(const tBasisSet<double>*, std::string_view);
template const BasisSet_DFT<dcmplx>& RequireDFT(const tBasisSet<dcmplx>*, std::string_view);

} //namespace
