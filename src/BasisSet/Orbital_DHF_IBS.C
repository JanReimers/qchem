// File: BasisSet/Orbital_DHF_IBS.C Interface for a Dirac-Hartree-Fock (HF) Orbital Irrep Basis Set.
//! \file BasisSet/Orbital_DHF_IBS.C
//! \brief Interface for a Dirac-Hartree-Fock (HF) Orbital Irrep Basis Set.
//! \ingroup qcBasisSet
module;
export module qchem.BasisSet.Orbital_DHF_IBS;
export import qchem.BasisSet.IrrepBasisSet;
export import qchem.BasisSet.Orbital_1E_IBS;

export namespace qchem::BasisSet
{

//
//  Restricted Kinetic Balance (RKB) irrep basis set for DHF calculations.
//  Under the hood this will be implemented using large and small blocks.
//
template <class T> class Orbital_RKB_IBS
    : public virtual Orbital_1E_IBS<T>
    , public virtual IrrepBasisSet_IDs   // Name / BasisSetID identity face (neutral)
{
public:
    //! Rest mass \f$ \left\langle a\left|\left(\beta-\alpha\right)c^{2}\right|b\right\rangle =\left(\beta-\alpha\right)c^{2}\int d^{3}\vec{r}\:g_{a}\left(\vec{r}\right)g_{b}\left(\vec{r}\right) \f$
    //! Cached; pure here: the Dirac family implements it by listing the Internal CachedRestMass<T> (the parent's cache).
    virtual const smat_t<T>&     RestMass() const=0;
    virtual       smat_t<T>  MakeRestMass() const=0;   
};

typedef Orbital_RKB_IBS<double> Real_ORKB;

} //namespace