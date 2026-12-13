// File: ChargeDensity/Factory.C  Create some charge densitytypes.
module qchem.ChargeDensity.Factory;
import std.compat;
import qchem.ChargeDensity.Imp.IrrepCD;
import qchem.BasisSet.Orbital_DFT_IBS;   // the periodic-lineage probe (Orbital_DFT_IBS<T,dcmplx>)

namespace qchem::ChargeDensity
{

// TWO ORTHOGONAL AXES, ONE ENUM.
//
// THE LINEAGE DECISION (Step 3c-2b), made once, by capability: a basis carrying the G-space tensor face
// (Orbital_DFT_IBS<T,dcmplx> -- every Bloch block, real TRIM or complex; never a molecular basis, whose
// fit axis is <double,double>) gets the PERIODIC leaf; anything else the finite one.  The leaves' faces
// then tell the truth under every cross-cast probe -- no scalar⇔lineage conflation anywhere.  DERIVING it
// from the argument beats an enum: a caller cannot request a leaf inconsistent with the basis it passes.
//
// THE ROUTE DECISION is the caller's (\a route), because it is a pure COST choice with no argument to read
// it off.  FactoredRho<Leaf> composes with either leaf, so the two axes add rather than multiply.
template <class T> tDM_CD<T>* IrrepCD_Factory(hmat_t<T> dm,const tobs_t<T>* bs, ReadOnly<hmat_t<T>> S, Irrep qns, RhoRoute route)
{
    if (route==RhoRoute::EigenTrim)
        throw std::logic_error("IrrepCD_Factory: RhoRoute::EigenTrim is not wired.  Pivoted Cholesky "
                               "delivers factor, spectrum and rank in one call (its pivots ARE the "
                               "rank-revealing criterion), so the eigen route earns its place only for a D "
                               "that has left the PSD cone -- and no density does that today.");
    const bool factored = (route==RhoRoute::PivotedCholesky);
    if (dynamic_cast<const BasisSet::Orbital_DFT_IBS<T,dcmplx>*>(bs))
        return factored ? static_cast<tDM_CD<T>*>(new FactoredRho<PeriodicIrrepCD<T>>(std::move(dm),bs,std::move(S),qns))
                        : static_cast<tDM_CD<T>*>(new           PeriodicIrrepCD<T> (std::move(dm),bs,std::move(S),qns));
    if constexpr (std::is_same_v<T,double>)
        return factored ? static_cast<tDM_CD<T>*>(new FactoredRho<FiniteIrrepCD>(std::move(dm),bs,std::move(S),qns))
                        : static_cast<tDM_CD<T>*>(new           FiniteIrrepCD (std::move(dm),bs,std::move(S),qns));
    else
        // A finite complex density is not a thing, and since V1.32 it is not even SPELLABLE -- the leaf
        // is non-template, so this branch could not instantiate it if it tried.  The if-constexpr stays:
        // it is what keeps the un-instantiable name out of the dcmplx build in the first place.
        throw std::logic_error("IrrepCD_Factory: a complex block density requires a periodic (G-space) basis");
}
template tDM_CD<double>* IrrepCD_Factory<double>(hmat_t<double>,const tobs_t<double>*, ReadOnly<hmat_t<double>>, Irrep, RhoRoute);
template tDM_CD<dcmplx>* IrrepCD_Factory<dcmplx>(hmat_t<dcmplx>,const tobs_t<dcmplx>*, ReadOnly<hmat_t<dcmplx>>, Irrep, RhoRoute);

} //namespace