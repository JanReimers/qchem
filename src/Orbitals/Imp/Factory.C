// File: Imp/Factory.C  Create orbitals.
module qchem.Orbitals.Factory;
import qchem.Orbitals.Internal.OrbitalsImp;

namespace qchem::Orbitals
{
    TOrbitals<double>* Factory(const robs_t* bs, ReadOnly<hmat_t<double>> S, Spin ms, const ChargeDensity::DensityMaker& maker)
    {
        return new  TOrbitalsImp<double>(bs,std::move(S),ms,maker);
    }
    TOrbitals<dcmplx>* Factory(const tobs_t<dcmplx>* bs, ReadOnly<hmat_t<dcmplx>> S, Spin ms, const ChargeDensity::DensityMaker& maker)
    {
        return new  TOrbitalsImp<dcmplx>(bs,std::move(S),ms,maker);
    }
}


