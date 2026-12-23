// File: Orbitals/Factory.C  Create orbitals.
//! \file Orbitals/Factory.C
//! \brief Create orbitals.
//! \ingroup qcOrbitals
export module qchem.Orbitals.Factory;
import qchem.Orbitals.Types;
export import qchem.ChargeDensity.Factory;   // DensityMaker (its callers hand one in)
import qchem.Orbitals.Internal.OrbitalsImp;

export namespace qchem::Orbitals
{
    //! \a maker: the run's density maker (its setup's resolved rho route): every density these orbitals build is made by it.
    //! \a S: the block's overlap, a share of the basis's one cached S (\c tBasisSet::GetOverlap, user ruling Q1 2026-12-13), which the
    //! orbitals hand to every block density they make.
    TOrbitals<double>* Factory(const robs_t* bs, ReadOnly<hmat_t<double>> S, Spin ms, const ChargeDensity::DensityMaker& maker);
    TOrbitals<dcmplx>* Factory(const tobs_t<dcmplx>* bs, ReadOnly<hmat_t<dcmplx>> S, Spin ms, const ChargeDensity::DensityMaker& maker);   // plane-wave (complex) orbitals
}

