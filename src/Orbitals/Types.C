// File: Orbitals/Types.C  Define types used throughout the Orbitals module.
//! \file Orbitals/Types.C
//! \brief Define types used throughout the Orbitals module.
//! \ingroup qcOrbitals
module;

export module qchem.Orbitals.Types;

export import qchem.BasisSet.Orbital_1E_IBS;

export namespace qchem::Orbitals
{
    template <class T> using tobs_t=BasisSet::Orbital_1E_IBS<T>;
    using robs_t=tobs_t<double>;
}
