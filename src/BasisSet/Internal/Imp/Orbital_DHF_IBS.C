// File: BasisSet/Imp/Orbital_DHF_IBS.C
module;
#include <cassert>
module qchem.BasisSet.Internal.Orbital_DHF_IBS;
import std.compat;
import qchem.Constants;   // c_light
import qchem.BasisSet.BasisCache;
import qchem.Blaze;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem::BasisSet
{

// Cached RELATIVISTIC kinetic (RKB L/S cross term); see the \warning in
// BasisSet/Internal/Orbital_DHF_IBS.C re the c_light/2 factors.
template <class T> const mat_t<T>& Orbital_RKBL_IBS<T>::Kinetic(const Orbital_RKBS_IBS<T>& rkbs) const
{
    // Keyed by this (large) block alone: the small-component partner belongs to it (doc/IntegralCacheOwnershipPlan.md §2).
    return this->Cache().template GetRKBCross<T>(this->CacheIndex(), [this,&rkbs]{ return MakeKinetic(rkbs); });
}

template class Orbital_RKBL_IBS<double>;

template <class T> const smat_t<T>& CachedRestMass<T>::RestMass() const
{
    return *this->Cache().template Get<T>(BasisCache::Own::RestMass, this->CacheIndex(), [this]{ return this->MakeRestMass(); });
}
template class CachedRestMass<double>;
template class Orbital_RKBS_IBS<double>;


template <class T> Orbital_RKB_IBS_Imp<T>::Orbital_RKB_IBS_Imp(Orbital_RKBL_IBS<T>* rkbl,Orbital_RKBS_IBS<T>* rkbs) 
    : itsRKBL(rkbl)
    , itsRKBS(rkbs)
{
    assert(itsRKBL);
    assert(itsRKBS);
}

template <class T> smat_t<T> Orbital_RKB_IBS_Imp<T>::merge_diag(const smat_t<T>& l,const smat_t<T>& s)
{
    size_t Nl=l.rows();
    size_t Ns=s.rows();
    smat_t<T> ls(Nl+Ns, 0.0);
    for (auto i:iv_t(0,Nl))
        for (auto j:iv_t(i,Nl))
            ls(i,j)=l(i,j);
    for (auto i:iv_t(0,Ns))
        for (auto j:iv_t(i,Ns))
            ls(Nl+i,Nl+j)=s(i,j);
    return ls;
}
template <class T> smat_t<T> Orbital_RKB_IBS_Imp<T>::merge_off_diag(const mat_t<T>& ls)
{
    size_t Nl=ls.rows();
    size_t Ns=ls.columns();
    assert(Nl==Ns);
    smat_t<T> k(Nl+Ns, 0.0);
    for (auto i:iv_t(0,Nl))
        for (auto j:iv_t(0,Nl))
            k(i,Ns+j)=ls(i,j);
   
    return k;
}

// Do not call the cached versions itsRKBL->Overlap() from here.
template <class T> smat_t<T> Orbital_RKB_IBS_Imp<T>::MakeOverlap() const
{
    smat_t<T> ol=itsRKBL->MakeOverlap();
    smat_t<T> os=itsRKBS->MakeOverlap();
    return merge_diag(ol,os);
}
// Combined RKB kinetic ENERGY block (the Dirac \f$c\,\vec\sigma\cdot\vec p\f$ term), placed off-diagonal
// in the L/S 2x2 structure.  itsRKBL->MakeKinetic(rkbs) already carries a 1/(2 c_light); multiplying by
// c_light here leaves ~1/2*<p^2> -- the c_light factors cancel.  This is the override of the 1E
// MakeKinetic() virtual for a Dirac basis, so it means relativistic kinetic, NOT <p^2>.
// WARNING: factor placement UNVERIFIED (see BasisSet/Internal/Orbital_DHF_IBS.C); guarded by A_DHF.
template <class T> smat_t<T> Orbital_RKB_IBS_Imp<T>::MakeKinetic() const
{
    mat_t<T> kls=c_light*itsRKBL->MakeKinetic(*itsRKBS);
    return merge_off_diag(kls);
}
template <class T> smat_t<T> Orbital_RKB_IBS_Imp<T>::MakeNuclear(const Structure* c) const
{
    smat_t<T> nl=itsRKBL->MakeNuclear(c);
    smat_t<T> ns=itsRKBS->MakeNuclear(c);
    return merge_diag(nl,ns);
}
template <class T> smat_t<T> Orbital_RKB_IBS_Imp<T>::MakeRestMass() const
{
    smat_t<T> rs=itsRKBS->MakeOverlap();
    smat_t<T> rl(rs.rows(), 0.0);
    return merge_diag(rl,rs);
}

template <class T> ERI4 Orbital_RKB_HF_IBS_Imp<T>::MakeDirect  (const Orbital_ERI4_IBS<T>& _c) const
{
    // V1.10: ask the PARTNER to build against our large component, rather than casting it to the concrete
    // Imp and taking its itsRKBL.  Abstract->abstract, and nothing private leaves either object.
    auto& c=RequireFace<Orbital_RKB_Pair<T>>(_c, "Orbital_DHF_IBS", "the partner Dirac block");
    auto aLhf=&RequireFace<Orbital_ERI4_IBS<T>>(itsRKBL, "Orbital_DHF_IBS::MakeDirect", "the RKB large component");
    ERI4 LLLL=c.MakeDirectAgainstL(*aLhf);
    // ERI4 LLSS=itsRKBL->MakeDirect(*c->itsRKBS); 
    // ERI4 SSLL=itsRKBS->MakeDirect(*c->itsRKBL);
    // ERI4 SSSS=itsRKBS->MakeDirect(*c->itsRKBS);
    size_t Nab=LLLL.Nab(),Ncd=LLLL.Ncd();
    ERI4 J(2*Nab,2*Ncd);
    for (size_t a:iv_t(0,Nab))
        for (size_t b:iv_t(a,Nab))
        {
            rsmat_t Jcd(2*Ncd);
            blazem::submatrix(Jcd,0,0,Ncd,Ncd)=LLLL(a,b);
            J(a,b)=Jcd;
        }
    return J;
}
template <class T> ERI4 Orbital_RKB_HF_IBS_Imp<T>::MakeExchange(const Orbital_ERI4_IBS<T>& _c) const
{
    // V1.10: ask the PARTNER to build against our large component, rather than casting it to the concrete
    // Imp and taking its itsRKBL.  Abstract->abstract, and nothing private leaves either object.
    auto& c=RequireFace<Orbital_RKB_Pair<T>>(_c, "Orbital_DHF_IBS", "the partner Dirac block");
    auto aLhf=&RequireFace<Orbital_ERI4_IBS<T>>(itsRKBL, "Orbital_DHF_IBS::MakeExchange", "the RKB large component");
    ERI4 LLLL=c.MakeExchangeAgainstL(*aLhf);
    // ERI4 LLSS=itsRKBL->MakeDirect(*c->itsRKBS); 
    // ERI4 SSLL=itsRKBS->MakeDirect(*c->itsRKBL);
    // ERI4 SSSS=itsRKBS->MakeDirect(*c->itsRKBS);
    size_t Nab=LLLL.Nab(),Ncd=LLLL.Ncd();
    ERI4 K(2*Nab,2*Ncd);
    for (size_t a:iv_t(0,Nab))
        for (size_t b:iv_t(a,Nab))
        {
            rsmat_t Kcd(2*Ncd);
            blazem::submatrix(Kcd,0,0,Ncd,Ncd)=LLLL(a,b);
            K(a,b)=Kcd;
        }
    return K;
}

template class Orbital_RKB_IBS_Imp   <double>;
// The partner's half: build against the caller's large component using OUR own (V1.10).
template <class T> ERI4 Orbital_RKB_HF_IBS_Imp<T>::MakeDirectAgainstL(const Orbital_ERI4_IBS<T>& aL) const
{
    auto myL=&RequireFace<Orbital_ERI4_IBS<T>>(itsRKBL, "Orbital_DHF_IBS::MakeDirectAgainstL", "the RKB large component");
    return aL.MakeDirect(*myL);
}
template <class T> ERI4 Orbital_RKB_HF_IBS_Imp<T>::MakeExchangeAgainstL(const Orbital_ERI4_IBS<T>& aL) const
{
    auto myL=&RequireFace<Orbital_ERI4_IBS<T>>(itsRKBL, "Orbital_DHF_IBS::MakeExchangeAgainstL", "the RKB large component");
    return aL.MakeExchange(*myL);
}

template class Orbital_RKB_HF_IBS_Imp<double>;

}