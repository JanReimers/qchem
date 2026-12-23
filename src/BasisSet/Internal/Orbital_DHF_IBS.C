// File: BasisSet/Orbital_DHF_IBS.C Interface for a Dirac-Hartree-Fock (HF) Orbital Irrep Basis Set.
//! \file BasisSet/Internal/Orbital_DHF_IBS.C
//! \brief Interface for a Dirac-Hartree-Fock (HF) Orbital Irrep Basis Set.
//! \ingroup qcBasisSet
module;
#include <cassert>
#include "forward.H"
export module qchem.BasisSet.Internal.Orbital_DHF_IBS;
import std.compat;
export import qchem.BasisSet.IrrepBasisSet;
export import qchem.BasisSet.Orbital_1E_IBS;
export import qchem.BasisSet.Internal.Orbital_ERI4_IBS;
export import qchem.BasisSet.Orbital_DHF_IBS;
export import qchem.BasisSet.Internal.CachedIntegrals;   // CacheSlot and the Cached* mixins
export import qchem.Structure;


export namespace qchem::BasisSet
{

template <class T> class Orbital_RKBS_IBS;
//  Large portion of an RKB irrep basis set for DHF calculations.
template <class T> class Orbital_RKBL_IBS
    : protected virtual CacheSlot   // the RKB cross term is cached in the parent's cache (non-public base first: the cross-cast trap)
    , public virtual Evaluatable_IBS<T>
    , public virtual Integrals_Overlap<T>
    , public virtual Integrals_Nuclear<T>
    , public virtual IrrepBasisSet_IDs   // Name / BasisSetID identity face (neutral)
{
public:
    //! RELATIVISTIC kinetic, L/S cross term (RKB).  Built from the \f$\langle p^2\rangle\f$ block (see
    //! BasisSet/Orbital_1E_IBS.C) dressed with \f$c_{light}\f$/2 factors in the RKB chain.
    //! \warning Those c_light / 2 factors (here, atom Orbital_RKBL_IBS::MakeKinetic, and
    //! Imp/Orbital_DHF_IBS.C) appear to cancel out to the right answer but are UNVERIFIED -- the
    //! literature conventions are inconsistent.  Defer to a dedicated relativistic-kinetic cleanup.
    virtual const mat_t<T>&     Kinetic(const Orbital_RKBS_IBS<T>& rkbs) const;
    virtual       mat_t<T>  MakeKinetic(const Orbital_RKBS_IBS<T>& rkbs) const=0;

};

//  Small portion of an RKB irrep basis set for DHF calculations.
template <class T> class Orbital_RKBS_IBS
    : public virtual Evaluatable_IBS<T>
    , public virtual Integrals_Overlap<T> //Also used for RestMass
    , public virtual Integrals_Nuclear<T>
    , public virtual IrrepBasisSet_IDs   // Name / BasisSetID identity face (neutral)
{
public:
    // virtual void Insert(const Orbital_RKBL_IBS<T>* rkbl)=0;
};

//! The cached rest mass: MakeRestMass() built once, in the parent's cache under this block's index (D-BASISCACHE-FANIN; see
//! Internal/CacheSlot.C).
template <class T> class CachedRestMass
    : protected virtual CacheSlot
    , public    virtual Orbital_RKB_IBS<T>
{
public:
    const smat_t<T>& RestMass() const override;
};

// Implement Orbital_RKB_IBS using pointers to Orbital_RKBL_IBS and Orbital_RKBS_IBS.
template <class T> class Orbital_RKB_IBS_Imp
    : public virtual CachedRestMass<T>   // the merged L/S Make* below, cached in the parent's cache (D-BASISCACHE-FANIN)
    , public virtual Orbital_RKB_IBS<T>
{
public:
    virtual smat_t<T> MakeOverlap () const override;
    virtual smat_t<T> MakeKinetic () const override;
    virtual smat_t<T> MakeNuclear (const Structure*) const override;
    // d/dR (GeometryOptimizationPlan §13.2): no geometry derivative in this family yet.
    virtual bool CanPullbackOverlap() const override {return false;}
    virtual Outcome<rvec3vec_t,AD::NoGradient> MakeOverlapPullback(const ::qchem::BasisSet::PairWeights&, const Structure*) const override
        {return ::qchem::BasisSet::NoGeometryDerivativeYet<rvec3vec_t>("the Dirac (RKB) block", "overlap pullback");}
    virtual bool CanPullbackKinetic() const override {return false;}
    virtual Outcome<rvec3vec_t,AD::NoGradient> MakeKineticPullback(const PairWeights&, const Structure*) const override
        {return ::qchem::BasisSet::NoGeometryDerivativeYet<rvec3vec_t>("the Dirac (RKB) block", "kinetic pullback");}
    virtual bool CanPullbackNuclear() const override {return false;}
    virtual Outcome<rvec3vec_t,AD::NoGradient> MakeNuclearPullback(const PairWeights&, const Structure*) const override
        {return ::qchem::BasisSet::NoGeometryDerivativeYet<rvec3vec_t>("the Dirac (RKB) block", "nuclear pullback");}
    virtual smat_t<T> MakeRestMass() const override;
    
    virtual size_t GetNumFunctions() const override {return itsRKBL->GetNumFunctions() + itsRKBS->GetNumFunctions(); }
    // d/dR, forward (GeometryOptimizationPlan §13.2): the gradient source awaits the user's ruling, so every family refuses for now.
    virtual Outcome<size_t,AD::NoGradient> Forward(const rvec3vec_t&, size_t, const Structure*, CentreJets<T>&) const override
        {return ::qchem::BasisSet::NoGeometryDerivativeYet<size_t>("the Dirac (RKB) block", "function jets");}
    virtual vec_t<T> operator() (const rvec3_t& r) const override 
    {
        vec_t<T> Lr=(*itsRKBL)(r), Sr=(*itsRKBS)(r);
        size_t N=Lr.size();
        assert(Sr.size()==N);
        vec_t<T> ret(2*N);
        for (size_t i:iv_t(0,N))
        {
            ret[i]=Lr[i];
            ret[i+N]=Sr[i];
        }

        return ret;
    };
    //! Stacked as operator() stacks the values: the large component's N gradients, then the small component's N.  (It ADDED the two,
    //! N gradients for 2N functions, until the hand-gradient audit of 2026-11-09.)
    virtual vec3vec_t<T> Gradient(const rvec3_t& r) const override
    {
        const vec3vec_t<T> Lg=itsRKBL->Gradient(r), Sg=itsRKBS->Gradient(r);
        const size_t N=Lg.size();
        assert(Sg.size()==N);
        vec3vec_t<T> ret(2*N);
        for (size_t i:iv_t(0,N))
        {
            ret[i]=Lg[i];
            ret[i+N]=Sg[i];
        }
        return ret;
    }

    // Neutral identity: compose from the L/S components' own BasisSetID (each an atom base whose id is
    // radial|angular).  This layer must NOT reach for atom RadialID/AngularID -- it is structure-neutral.
    virtual std::string BasisSetID() const override {return itsRKBL->BasisSetID()+"+"+itsRKBS->BasisSetID();}
    virtual std::string Name      () const override {return itsRKBL->Name();}

    virtual std::ostream& Write(std::ostream& os) const override
    {
        return os << "Orbital RKB IBS " << *itsRKBL;
    }

protected:
    friend class ::DiracIntegralTests; //Unit tests can use these
    Orbital_RKB_IBS_Imp(Orbital_RKBL_IBS<T>* rkbl,Orbital_RKBS_IBS<T>* rkbs);
    Orbital_RKBL_IBS<T>* itsRKBL;
    Orbital_RKBS_IBS<T>* itsRKBS;
private: 
    static smat_t<T> merge_diag(const smat_t<T>& l,const smat_t<T>& s);
    static smat_t<T> merge_off_diag(const mat_t<T>& ls);
};

//! \brief The RKB PAIR face (V1.10): what one RKB basis needs from another to build a 4-index block.
//!
//! The RKB ERI4 build is LLLL-only for now, so it needs the partner's LARGE component.  Reaching it used to
//! be `dynamic_cast<const Orbital_RKB_HF_IBS_Imp&>(_c)` followed by `c.itsRKBL` -- abstract to CONCRETE,
//! purely to take a private member.  Expressed instead as an operation the partner PERFORMS with its own
//! large component, so nothing is handed out and the cast becomes abstract->abstract.  Same move as R1.7's
//! substrate face and V1.8's CompleteDirectPair.
template <class T> class Orbital_RKB_Pair
{
public:
    virtual ~Orbital_RKB_Pair() = default;
    //! Build the large-component block against \a aL, the CALLER's large component.
    virtual ERI4 MakeDirectAgainstL  (const Orbital_ERI4_IBS<T>& aL) const=0;
    virtual ERI4 MakeExchangeAgainstL(const Orbital_ERI4_IBS<T>& aL) const=0;
};

template <class T> class Orbital_RKB_HF_IBS_Imp 
    : public virtual Orbital_ERI4_IBS<T>
    , public virtual Orbital_RKB_Pair<T>
    , public Orbital_RKB_IBS_Imp<T>
{

    virtual ERI4       MakeDirect  (const Orbital_ERI4_IBS<T>& c) const override;
    virtual ERI4       MakeExchange(const Orbital_ERI4_IBS<T>& c) const override;
    virtual ERI4       MakeDirectAgainstL  (const Orbital_ERI4_IBS<T>& aL) const override;
    virtual ERI4       MakeExchangeAgainstL(const Orbital_ERI4_IBS<T>& aL) const override;
public:
    // d/dR (GeometryOptimizationPlan §13.2): a Dirac (RKB) block is radial (one centre): no geometry to move.
    virtual bool CanPullbackERI4(const Orbital_HF_IBS<T>*) const override {return false;}
    virtual Outcome<rvec3vec_t,AD::NoGradient> MakeDirectPullback(const smat_t<T>&, const smat_t<T>&, const Orbital_HF_IBS<T>*, const Structure*) const override
        {return NoGeometryDerivativeYet<rvec3vec_t>("a Dirac (RKB) block", "Coulomb pullback");}
    virtual Outcome<rvec3vec_t,AD::NoGradient> MakeExchangePullback(const smat_t<T>&, const smat_t<T>&, const Orbital_HF_IBS<T>*, const Structure*) const override
        {return NoGeometryDerivativeYet<rvec3vec_t>("a Dirac (RKB) block", "exchange pullback");}
protected:
    Orbital_RKB_HF_IBS_Imp(Orbital_RKBL_IBS<T>* rkbl,Orbital_RKBS_IBS<T>* rkbs) : Orbital_RKB_IBS_Imp<T>(rkbl,rkbs) {};
private:
    using Orbital_RKB_IBS_Imp<T>::itsRKBL;
    using Orbital_RKB_IBS_Imp<T>::itsRKBS;
};


} //namespace