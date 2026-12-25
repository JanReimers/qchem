// File: Imp/TOrbitals.C  
module;
#include <cassert>
module qchem.Orbitals.Internal.OrbitalsImp;
import std.compat;
import qchem.Orbitals.Internal.OrbitalImp;
import qchem.ChargeDensity.Factory;
import qchem.Symmetry;
import qchem.stl_io;
import qchem.Blaze;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem::Orbitals
{

//-----------------------------------------------------------------
//
//  Construction zone
//
template <class T> TOrbitalsImp<T>::
TOrbitalsImp(const tobs_t<T>* bs, ReadOnly<hmat_t<T>> S, Spin ms, const ChargeDensity::DensityMaker& maker)
    : itsBasisSet(bs)
    , itsS(std::move(S))
    , itsMaker(maker)
    , itsQNs(bs->GetIrrep(ms))
    , itsD(blazem::zeroH<T>( bs->GetNumFunctions()))
    , itsM(bs->GetNumFunctions())   // default m=n (no truncation); UpdateOrbitals corrects it from U'
{
    assert(itsBasisSet->GetNumFunctions()>0);
};

template <class T> TOrbitalsImp<T>::~TOrbitalsImp()
{
 
}

//-----------------------------------------------------------------
//
//  Orbitals stuff.
//
template <class T> size_t  TOrbitalsImp<T>::GetNumOrbitals() const
{
    return itsOrbitals.size();
}
template <class T> size_t  TOrbitalsImp<T>::GetNumOccOrbitals() const
{
    size_t  n=0;
    for (auto o:this->Iterate())
        if (o->IsOccupied())
            n++;

    return n;
}
template <class T> double TOrbitalsImp<T>::GetEigenValueChange(const Orbitals& og) const
{
    // No UT coverage
    // TODO: OrbitalGroup should return a vector of energies.
    double del=0;
    auto b2=og.Iterate().begin();
    for (auto b1:this->Iterate())
    {
        const Orbital* o2=*b2;
        del+=Square(b1->GetEigenEnergy()-o2->GetEigenEnergy());
        ++b2;
    }
    return sqrt(del);
}

template <class T> void TOrbitalsImp<T>::Save(StateSink& block) const
{
    const size_t n=itsBasisSet->GetNumFunctions(), nmo=itsOrbitals.size();
    mat_t<T> C(n, nmo);
    rvec_t eps(nmo), f(nmo);
    size_t i=0;
    for (const auto* o : this->template Iterate<TOrbital<T>>())
    {
        const vec_t<T>& c=o->GetCoeff();
        if (c.size()!=n)
            throw std::logic_error("TOrbitalsImp::Save: orbital "+std::to_string(i)+" of block "+itsQNs.Label()+" has "+std::to_string(c.size())
                                   +" coefficients on "+std::to_string(n)+" functions");
        for (size_t a=0;a<n;a++) C(a,i)=c[a];
        eps[i]=o->GetEigenEnergy();
        f[i]  =o->GetOccupation();
        i++;
    }
    block.SetAttr("nmo", std::int64_t(nmo));
    block.Write("C",   C);
    block.Write("eps", eps);
    block.Write("f",   f);
}

//
//  This is where the real SCF work gets done.
//
template <class T> void TOrbitalsImp<T>::UpdateOrbitals(const mat_t<T>& U, const mat_t<T>& UPrime, const rvec_t& e)
{
    itsOrbitals.clear();
    itsM = UPrime.rows();   // orthonormal-basis dim (n-k after truncation); sizes D' in BuildDensity
    size_t  n=e.size();
    //
    //  Strip out all the positron orbitals.
    //
    static const double e_positron=-c_light*c_light; //Max positron energy = -mc^2.
    size_t index=1;
    for (size_t  i=0; i<n; i++)
    {
 //               std::cout << "o=" << o->GetEigenEnergy() << std::endl;
        if (e[i]<=e_positron) continue; //Strip out all the positron orbitals.
        size_t principle_QN=itsQNs.sym->GetPrincipleOffset() + index++;
        Orbital* o=new TOrbitalImp<T>(itsBasisSet,blazem::column(U,i), blazem::column(UPrime,i), e[i],Orbital_QNs(principle_QN,itsQNs));
        itsOrbitals.push_back(std::unique_ptr<Orbital>(o));

    }
}
// The kT = 0 fill (both old TakeElectrons bodies, D-DEGEN-FILL 2026-11-08): the shared kernel decides each orbital's
// occupation -- whole levels in turn, a partly filled DEGENERATE level shared equally (the kT -> 0 Fermi limit, so D is
// invariant to a rotation inside the level); \a priority = the MOM ranking (empty = aufbau, by energy); \a levelTol <= 0 =
// orbital by orbital (a held fill).  \a ne left over (too few orbitals) is forwarded to the caller.
template <class T> typename TOrbitalsImp<T>::ds_t TOrbitalsImp<T>::TakeElectrons(double ne, const rvec_t& priority, double levelTol)
{
    const size_t n=itsOrbitals.size();
    assert(priority.size()==0 || priority.size()==n);
    rvec_t e(n), g(n);
    for (size_t i=0;i<n;++i) { e[i]=itsOrbitals[i]->GetEigenEnergy(); g[i]=itsOrbitals[i]->GetDegeneracy(); }
    const rvec_t occ=ShareDegenerateLevels(e, g, priority, ne, levelTol);
    double taken=0.0;
    for (size_t i=0;i<n;++i) { itsOrbitals[i]->SetOccupation(occ[i]); taken+=occ[i]; }
    const double left=ne-taken;   // > 0 only when the block has too few orbitals; roundoff in a share is not "left over"
    return BuildDensity(left>1e-12*std::max(1.0,ne) ? left : 0.0);
}

// THE fill primitive (V1.11 inc 4): dispatch the BlockFill spec -- the §5b occupancy×ranking product,
// produced by the OccupationPolicy -- onto the private realizations below (the five ex-face virtuals;
// they stopped being face members, not being code).
template <class T> typename TOrbitalsImp<T>::ds_t TOrbitalsImp<T>::Fill(const qchem::BlockFill& f)
{
    using Rule=qchem::BlockFill::Rule;
    switch (f.rule)
    {
        case Rule::Integer:   return TakeElectrons(f.budget, f.ranking, f.levelTol);
        case Rule::Smeared:     return TakeElectronsFermi(f.budget, f.smearing, f.ranking);
        case Rule::SmearedAtMu: return SetFermiOccupationsAtMu(f.mu, f.smearing, f.ranking);
    }
    assert(false && "TOrbitalsImp::Fill: unknown BlockFill rule");
    return {};
}

// A SMEARED fill (doc/GPWPlan1.md 4b; Methfessel-Paxton and cold smearing 2026-12-10): solve the chemical potential μ so
// Σ_i g_i f_i = ne (FermiLevel: bisection on a bracket), set occ_i = g_i f_i, build D/D', and return the generalised free-energy
// term −TS = Σ_i g_i σ w(y_i) in FillResult::minusTS (Smearing::MinusTS: the Mermin entropy for Fermi-Dirac).  The entropy NEVER
// touches H: f enters only D (the density build below is the SAME AddDensityMatrix path aufbau uses, which scales |C⟩⟨C| by occ --
// a NEGATIVE occ of Methfessel-Paxton included, so D need not be PSD; see doc/Pins.md pin 7 for who may factor it).
// The cure for near-gapless occupation flapping (NaF Ecut=160).
// TakeElectronsFermi = {solve THIS block's μ for its own nₑ} then {set the occupations at that μ}.  The split
// keeps SetFermiOccupationsAtMu callable directly so the composite cross-k fill can instead solve ONE global μ
// over the whole mesh and set every block at it (doc/GPWPlan1.md item 3).
template <class T> typename TOrbitalsImp<T>::ds_t
TOrbitalsImp<T>::TakeElectronsFermi(double ne, const Smearing& s, const rvec_t& eShift)
{
    assert(s.IsOn());
    assert(!itsOrbitals.empty());
    const size_t n=itsOrbitals.size();
    assert(eShift.size()==0 || eShift.size()==n);
    // Effective energies: bare ε_i + optional per-orbital shift (the MOM-overlap penalty that pushes low-
    // overlap ghosts UP so they stay empty by character; empty eShift == all zero == plain Fermi).
    rvec_t e(n), g(n);
    for (size_t i=0;i<n;++i)
    {
        e[i]=itsOrbitals[i]->GetEigenEnergy() + (eShift.size()? eShift[i] : 0.0);
        g[i]=itsOrbitals[i]->GetDegeneracy();
    }
    const double mu=FermiLevel(e,g,ne,s);         // this block's own chemical potential (Σ g_i f_i = ne)
    return SetFermiOccupationsAtMu(mu,s,eShift);   // then fill at it
}

// Set g_i·f_i at a GIVEN μ (no solve), accumulate this block's −TS, and build D/D'.  The composite global-μ
// fill calls this per block after solving one μ across the mesh (doc/GPWPlan1.md item 3).
template <class T> typename TOrbitalsImp<T>::ds_t
TOrbitalsImp<T>::SetFermiOccupationsAtMu(double mu, const Smearing& s, const rvec_t& eShift)
{
    itsMu=mu;              // the one funnel both fills pass through -- see GetChemicalPotential
    assert(s.IsOn());
    assert(!itsOrbitals.empty());
    const size_t n=itsOrbitals.size();
    assert(eShift.size()==0 || eShift.size()==n);
    double minusTS=0.0;
    for (size_t i=0;i<n;++i)
    {
        const double ei=itsOrbitals[i]->GetEigenEnergy() + (eShift.size()? eShift[i] : 0.0);
        const double g =itsOrbitals[i]->GetDegeneracy();
        itsOrbitals[i]->SetOccupation(g*s.Occupation(ei,mu));
        minusTS += g*s.MinusTS(ei,mu);
    }
    ds_t r=BuildDensity(0.0);                          // build D/D' from the fractional occupations
    r.minusTS=minusTS;                                 // named field: −TS, and electronsLeft stays 0 (μ absorbed it)
    return r;
}

// Build D (and the orthonormal-basis D') from the currently-occupied orbitals; shared by both
// TakeElectrons paths (energy-order and MOM-order).  \a ne = leftover electrons, forwarded to the caller.
template <class T> typename TOrbitalsImp<T>::ds_t TOrbitalsImp<T>::BuildDensity(double ne)
{
    itsD=blazem::zeroH<T>(itsD.rows());                  // AO density: full n x n
    hmat_t<T> DPrime(blazem::zeroH<T>(itsM));            // orthonormal density: m x m (m=n-k after truncation)
    for (auto o:Iterate<TOrbital<T>>()) o->AddDensityMatrix(itsD,DPrime);   // was hardcoded TOrbital<double>
    return {ne, 0.0, std::move(DPrime)};
}

// Occupation-weighted Mulliken gross population per AO function: P_i = (D S)_ii, with D the current AO density
// (rebuilt each fill, so it already folds in the occupations) and S this irrep's AO overlap.  Sum_i P_i =
// Tr(DS) = the irrep's electron count -- a basis-usage heat map (which primitives carry the density).
template <class T> rvec_t TOrbitalsImp<T>::GetBasisPopulations(const hmat_t<T>& S) const
{
    const size_t n = itsD.rows();
    assert(S.rows()==n && "GetBasisPopulations: overlap S must match the AO density D");
    rvec_t P(n);
    for (size_t i=0;i<n;i++)
    {
        T s=T(0);
        for (size_t j=0;j<n;j++) s += itsD(i,j)*S(j,i);   // (D S)_ii; Re() is exact for a real basis
        P[i]=std::real(s);
    }
    return P;
}

template <class T> std::unique_ptr<tDM_CD<T>> TOrbitalsImp<T>::MakeChargeDensity() const
{
    return MakeChargeDensity(itsD);
}

template <class T> std::unique_ptr<tDM_CD<T>> TOrbitalsImp<T>::MakeChargeDensity(const hmat_t<T>& D) const
{
    // Scale by the irrep's BZ weight (1 for atoms/molecules; w_k for a Bloch k-point) so the composite
    // density sums to the BZ average Sum_k w_k rho_k.  The orbitals' occupations stay physical (the
    // accelerator works on the unscaled D'); only the charge-density object carries the weight.
    double w=GetQNs().sym->GetWeight();
    hmat_t<T> Dw = (w==1.0) ? D : hmat_t<T>(w*D);
    return itsMaker.Make<T>(std::move(Dw),itsBasisSet,itsS,GetQNs());   // the run's route (its setup's maker); moved: one n×n copy, not two
}


template <class T>  Irrep TOrbitalsImp<T>::GetQNs() const
{
    return itsQNs;
}

// OrbitalView: the orthonormal-basis coefficient column, for the OccupationPolicy's MOM scores/capture.
template <class T> vec_t<T> TOrbitalsImp<T>::CoeffPrime(size_t i) const
{
    auto* o=&RequireFace<TOrbital<T>>(itsOrbitals[i].get(), "TOrbitalsImp::CoeffPrime", "orbital "+std::to_string(i));
    return o->GetCoeffPrime();
}


//-----------------------------------------------------------------
//
//  VectorFunction stuff.
//
template <class T> vec_t<T> TOrbitalsImp<T>::operator()(const rvec3_t& r) const
{
    vec_t<T> ret(GetNumOrbitals());
    auto i(ret.begin());
    // No UT coverage
    for (auto b:Iterate<TOrbital<T>>()) 
    {
        *i=(*b)(r);
        i++;
    }
    return ret;
}

template <class T> vec3vec_t<T> TOrbitalsImp<T>::Gradient(const rvec3_t& r) const
{
    // No UT coverage
    vec3vec_t<T> ret(GetNumOrbitals());
    auto i(ret.begin());
    for (auto b:Iterate<TOrbital<T>>()) 
    {
        *i=b->Gradient(r);
        i++;
    } 
    return ret;
}

//-----------------------------------------------------------------
//
//  Streamable stuff.
//
template <class T> std::ostream& TOrbitalsImp<T>::Write(std::ostream& os) const
{
    os << "        Orbital group with " << GetNumOrbitals() << " " << itsBasisSet->GetSymmetry() << "orbitals:" << std::endl;
    os << "            Occupation      Energy      Eigenvector" << std::endl;
    os << itsOrbitals;
    return os;
}

template class TOrbitalsImp<double>;
template class TOrbitalsImp<dcmplx>;

} //namespace