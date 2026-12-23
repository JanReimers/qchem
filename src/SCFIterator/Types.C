// File: SCFIterator/Types.C  Define types used throughout the SCFIterator module.
//! \file SCFIterator/Types.C
//! \brief Define types used throughout the SCFIterator module.
//! \ingroup qchem
module;

export module qchem.SCFIterator.Types;
export import qchem.BasisSet;

export namespace qchem::SCFIterator
{
    template <class T> using tbs_t=BasisSet::tBasisSet<T>;
    using rbs_t=tbs_t<double>;
}

