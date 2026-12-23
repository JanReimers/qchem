// File: BasisSet/Gaussian/Lattice/Imp/GPW_OrbitalCore.C  The orbital half of a GPW block (see the interface).
module;
#include <cassert>
module qchem.BasisSet.Gaussian.Lattice.GPW_OrbitalCore;
import std.compat;
import qchem.Blaze;                                    // blazem::zeroH<dcmplx>, mat_t
import qchem.Vector3D;                                 // KeyString (exact keys, never a printed double)
import qchem.Math.SolidHarmonics;                      // YlmCartesian, MultiplyR2 (the closed-Gaussian projector polynomials)
import qchem.Math.Angular;                             // Monomial / CartTerm
import qchem.Symmetry.Lattice_3D.BlochOperationRep;    // BlochPhase (exact ±1 at TRIM)
import qchem.Timing;                                   // report::Timed (the setup ledger's buckets)
import qchem.Parallel;                                 // InnerThreads (the KB columns' threaded overlaps)

namespace qchem::BasisSet::Gaussian
{
using Math::YlmCartesian;
using Math::MultiplyR2;
using Symmetry::Lattice_3D::BlochPhase;

std::vector<LatticeSum1E::GaussianFunction> GaussianYlmTerms(const rvec3_t& C, int l, int m, const std::vector<Math::Gaussian>& radial)
{
    auto ylm=YlmCartesian(l,m);
    std::vector<LatticeSum1E::GaussianFunction> gs;
    for (const auto& rt : radial)               // one function per radial term c r^{2n} e^{-ar^2}
    {
        LatticeSum1E::GaussianFunction g;
        g.center=C;
        g.alpha =rt.alpha;
        g.terms =MultiplyR2(ylm, rt.n);
        for (auto& t : g.terms) t.c*=rt.c;
        gs.push_back(std::move(g));
    }
    return gs;
}

namespace
{
template <class M> chmat_t Widen(const M& m)   // real symmetric -> complex Hermitian (zero imaginary part)
{
    const size_t n=m.rows();
    chmat_t c(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) c(i,j)=dcmplx(m(i,j),0.0);
    return c;
}
//! The content of a structure's sites, as a key: every site's Z and position, exactly.
std::string SitesKey(const Structure* cl)
{
    std::string s;
    for (const Site& at : cl->Sites()) s+="|"+std::to_string(at.Z)+KeyString(at.R);
    return s;
}
std::string GaussiansKey(const std::vector<Math::Gaussian>& gs)
{
    std::string s;
    for (const Math::Gaussian& g : gs) s+="["+KeyString(g.c)+","+std::to_string(g.n)+","+KeyString(g.alpha)+"]";
    return s;
}
std::set<int> SpeciesOf(const Structure* cl)
{
    std::set<int> Zs;
    for (const Site& at : cl->Sites()) Zs.insert(at.Z);
    return Zs;
}
} //anon

std::function<LatticeSum1E::GaussianFunction(int)> LocalShortOperator(const SpeciesRadialField_Gaussian* gauss)
{
    return [gauss](int Z)->LatticeSum1E::GaussianFunction
    {
        LatticeSum1E::GaussianFunction g;
        const auto terms=gauss->AsGaussians(Z,FieldRange::Short);
        g.alpha = terms.empty() ? 1.0 : terms[0].alpha;
        for (const auto& rt : terms)
        {
            assert(rt.alpha==g.alpha && "GPW short PP: a species' Gaussian terms must share one exponent (1/2 rloc^2)");
            auto mono=MultiplyR2({ qchem::Math::CartTerm{ qchem::Math::Monomial{0,0,0}, 1.0 } }, rt.n);
            for (auto& t : mono) { t.c*=rt.c; g.terms.push_back(t); }
        }
        return g;
    };
}

GPW_OrbitalCore::GPW_OrbitalCore(std::shared_ptr<const Real_BS> mol, const UnitCell& cell, const rvec3_t& k, bool kIsReal, bool homeOnly)
    : itsMol(std::move(mol)), itsCell(cell), itsk(k), itsTRIM(kIsReal), itsHomeOnly(homeOnly)
{
    if (!itsMol) throw std::invalid_argument("GPW_OrbitalCore: no molecular basis");
    for (auto ibs : itsMol->Iterate<Real_OIBS>())
    {
        if (itsOrb) throw std::invalid_argument("GPW_OrbitalCore: the molecular basis has more than one orbital block");
        itsOrb=ibs;
    }
    if (!itsOrb) throw std::invalid_argument("GPW_OrbitalCore: no orbital block in the molecular basis");
    itsLat=dynamic_cast<const Periodic_Gaussian_IBS*>(itsOrb);   // abstract -> abstract
    if (!itsLat) throw std::invalid_argument("GPW_OrbitalCore: the orbital basis is not a molecular Gaussian basis (no Gaussian::LatticeSum1E)");
    itsN=itsOrb->GetNumFunctions();
    itsIdentity=Identity(*itsMol, itsCell, itsk, itsHomeOnly);
}

std::string GPW_OrbitalCore::Identity(const Real_BS& mol, const UnitCell& cell, const rvec3_t& k, bool homeOnly)
{
    uint64_t serial=0;
    for (auto ibs : mol.Iterate<Real_OIBS>()) { serial=ibs->Instance().Serial(); break; }
    return "mol="+std::to_string(serial)+"|cell="+cell.KeyFragment()+"|k="+KeyString(k)+(homeOnly?"|home":"");
}

bool GPW_OrbitalCore::Serves(const Real_BS& mol, const UnitCell& cell, const rvec3_t& k, bool homeOnly) const
{
    return Identity(mol, cell, k, homeOnly)==itsIdentity;
}

LatticeSum1E::cellphase_t GPW_OrbitalCore::CellPhase() const
{
    const rvec3_t k=itsk;
    const bool trim=itsTRIM;                         // the irrep's exact fact; phases exactly +/-1 there (BlochPhase)
    return [k,trim](const ivec3_t& n)->dcmplx { return BlochPhase(k,n,trim); };
}

template <class V> GPW_OrbitalCore::Slot<V>& GPW_OrbitalCore::SlotFor(Slots<V>& slots, const std::string& key) const
{
    std::lock_guard<std::mutex> lock(itsMutex);
    auto& p=slots[key];
    if (!p) p=std::make_unique<Slot<V>>();
    return *p;
}

const chmat_t& GPW_OrbitalCore::Overlap() const
{
    std::call_once(itsSOnce, [&]
    {
        qchem::report::Timed t("setup: analytic 1E lattice sums (S,T,V)");
        itsS = itsHomeOnly ? Widen(itsMol->GetOverlap().Of<double>()[SpatialIrrep(itsOrb->GetSymt())].Ref()) : itsLat->MakeOverlap(CellPhase(),itsCell);
        ++itsTableBuilds;
    });
    return itsS;
}

const chmat_t& GPW_OrbitalCore::Kinetic() const
{
    std::call_once(itsTOnce, [&]
    {
        qchem::report::Timed t("setup: analytic 1E lattice sums (S,T,V)");
        itsT = itsHomeOnly ? Widen(itsMol->GetKinetic().Of<double>()[SpatialIrrep(itsOrb->GetSymt())].Ref()) : itsLat->MakeKinetic(CellPhase(),itsCell);
        ++itsTableBuilds;
    });
    return itsT;
}

chmat_t GPW_OrbitalCore::Nuclear(const Structure* cl) const
{
    Slot<chmat_t>& s=SlotFor(itsNuclear, SitesKey(cl));
    std::call_once(s.once, [&]
    {
        qchem::report::Timed t("setup: analytic 1E lattice sums (S,T,V)");
        s.value = itsHomeOnly ? Widen(itsOrb->MakeNuclear(cl)) : itsLat->MakeNuclear(CellPhase(),itsCell,cl);
        ++itsTableBuilds;
    });
    return s.value;
}

chmat_t GPW_OrbitalCore::LocalShort(const Structure* cl, const SpeciesRadialField& loc, const SpeciesRadialField_Gaussian& gauss) const
{
    // PERIODIC G=0 CONVENTION (the 5.7% wiring bug, 2026-07-22): the grid sweep's form-factor closure DROPS dG=0 -- the cell mean of
    // V_short is carried by the E_alphaZ term (PW_Pseudo, FormFactorG0Short), not the matrix.  The analytic lattice sum computes the FULL
    // integral including that mean, so subtract it (V-bar * S, with S this block's own Bloch overlap) or the mean would be DOUBLE-counted
    // against E_alphaZ.  A genuinely finite Structure keeps the full integral (no neutralising background, no E_alphaZ): the structure
    // answers its G=0 background 0, the same question PW_Pseudo asks (V-STRUCTURE-ISP F3).
    const double vbar=cl->G0Background([&loc](int Z){return loc.CellMeanQ(Z,FieldRange::Short);});
    std::string key=SitesKey(cl)+"|vbar="+KeyString(vbar);
    for (int Z : SpeciesOf(cl)) key+="|Z"+std::to_string(Z)+GaussiansKey(gauss.AsGaussians(Z,FieldRange::Short));
    Slot<chmat_t>& s=SlotFor(itsShort, key);
    std::call_once(s.once, [&]
    {
        chmat_t V;
        {
            qchem::report::Timed timed("setup: local-PP SHORT (analytic lattice sum)");
            const auto opForZ=LocalShortOperator(&gauss);
            V = itsHomeOnly ? itsLat->MakeLocalGaussian(cl, opForZ)
                            : itsLat->MakeLocalGaussian(CellPhase(), itsCell, cl, opForZ);
        }
        if (vbar!=0.0) V -= vbar*Overlap();   // Overlap() is its own slot: no lock is held here
        s.value=std::move(V);
        ++itsTableBuilds;
    });
    return s.value;
}

std::shared_ptr<const GPW_OrbitalCore::Channels> GPW_OrbitalCore::KBChannels(const Structure* cl, const SpeciesProjectorSet& sep,
                                                                             const SpeciesProjectorSet_Gaussian& gsep) const
{
    std::string key=SitesKey(cl);
    for (int Z : SpeciesOf(cl))
        for (size_t p=0; p<sep.Count(Z); p++)
            key+="|Z"+std::to_string(Z)+"p"+std::to_string(p)+"l"+std::to_string(sep.L(Z,p))+"w"+KeyString(sep.Weight(Z,p))
                +GaussiansKey(gsep.AsGaussians(Z,p));
    Slot<std::shared_ptr<const Channels>>& s=SlotFor(itsKB, key);
    std::call_once(s.once, [&]
    {
        s.value=std::make_shared<const Channels>(BuildKB(cl, sep, gsep));
        ++itsKBBuilds; ++itsTableBuilds;
    });
    return s.value;
}

// ANALYTIC KB (2026-07-15): a GTH/HGH projector is polynomial x Gaussian, so its Bloch projection is an ANALYTIC lattice-summed overlap,
// b_i = <chi_i^k | beta at tau> = Sum_n phase(n) <chi_i | g(.-tau-R_n)> -- the seam enumerates the series internally per (chi_i, g).
// beta Y_lm = Sum_t c_t r^{2n_t} e^{-alpha_t r^2} x [r^l Y_lm], r^l Y_lm a degree-l Cartesian polynomial (YlmCartesian) -- one
// GaussianFunction per radial term.  EXACT (no mesh).  Home-only mode: the single finite term <chi_i|g>.
// THREADED (lane S 2026-12-21): the independent unit is one (projector column (a,p,m), radial term t) lattice overlap, each task writing
// only its own slot; each column's b is then summed over its terms in TERM ORDER and the rank-1 updates folded in COLUMN ORDER, serially,
// so the channels are bit-identical at any thread count (the gate: GPW.SeparablePPIsBitIdenticalAcrossThreads).
GPW_OrbitalCore::Channels GPW_OrbitalCore::BuildKB(const Structure* cl, const SpeciesProjectorSet& sep, const SpeciesProjectorSet_Gaussian& gsep) const
{
    qchem::report::Timed timed("setup: separable PP (KB)");
    const size_t n=itsN;
    auto phase=CellPhase();
    struct Column { int l; double D; size_t first, count; };   // one projector column: its channel, weight and term tasks
    std::vector<Column> cols;
    std::vector<LatticeSum1E::GaussianFunction> terms;          // every column's radial terms, column by column, in order
    for (size_t a=0; a<cl->GetNumAtoms(); a++)
    {
        const Site& at=cl->Sites()[a];
        const int Z=at.Z;
        for (size_t p=0; p<sep.Count(Z); p++)
        {
            const int    l=sep.L(Z,p);
            const double D=sep.Weight(Z,p);
            const auto   radial=gsep.AsGaussians(Z,p);
            for (int m=-l; m<=l; m++)
            {
                const size_t first=terms.size();
                for (auto& g : GaussianYlmTerms(at.R, l, m, radial)) terms.push_back(std::move(g));
                cols.push_back({l, D, first, terms.size()-first});
            }
        }
    }
    std::vector<cvec_t> bt(terms.size());
    auto one=[&](size_t t) {bt[t] = itsHomeOnly ? itsLat->MakeOverlap(terms[t]) : itsLat->MakeOverlap(phase, itsCell, terms[t]);};
#ifdef QCHEM_OPENMP
    if (const int nthreads=qchem::InnerThreads(); nthreads>1 && terms.size()>1)
    {
        std::exception_ptr firstEx;
        #pragma omp parallel for schedule(dynamic,1) num_threads(nthreads)
        for (size_t t=0; t<terms.size(); t++)
        {
            try { one(t); }
            catch (...)
            {
                #pragma omp critical (gpw_separable_pp_throw)
                if (!firstEx) firstEx=std::current_exception();
            }
        }
        if (firstEx) std::rethrow_exception(firstEx);
    }
    else
#endif
        for (size_t t=0; t<terms.size(); t++) one(t);
    std::map<int,mat_t<dcmplx>> Vl;                  // one raw accumulator per projector channel l
    for (const Column& c : cols)                     // the in-order fold: column by column, term by term
    {
        cvec_t b(n, dcmplx(0.0));
        for (size_t t=c.first; t<c.first+c.count; t++) for (size_t i=0;i<n;i++) b[i]+=bt[t][i];
        auto it=Vl.find(c.l);
        if (it==Vl.end()) it=Vl.emplace(c.l, mat_t<dcmplx>(n,n,dcmplx(0.0))).first;
        mat_t<dcmplx>& V=it->second;
        for (size_t i=0;i<n;i++)
            for (size_t j=0;j<n;j++) V(i,j)+=c.D*b[i]*std::conj(b[j]);
    }
    Channels out;                                    // each channel projected to Hermitian (upper; real diagonal)
    for (auto& [l, V] : Vl)
    {
        chmat_t H=blazem::zeroH<dcmplx>(n);
        for (size_t i=0;i<n;i++)
        {
            H(i,i)=dcmplx(std::real(V(i,i)),0.0);
            for (size_t j=i+1;j<n;j++) H(i,j)=V(i,j);
        }
        out.emplace(l, std::move(H));
    }
    return out;
}

std::shared_ptr<const GPW_OrbitalCore> GPW_OrbitalCores::Get(std::shared_ptr<const Real_BS> mol, const UnitCell& cell, const rvec3_t& k,
                                                             bool kIsReal, bool homeOnly)
{
    ++itsAsks;
    const std::string id=GPW_OrbitalCore::Identity(*mol, cell, k, homeOnly);
    std::lock_guard<std::mutex> lock(itsMutex);
    auto& c=itsCores[id];
    if (!c) { c=std::make_shared<const GPW_OrbitalCore>(std::move(mol), cell, k, kIsReal, homeOnly); ++itsBuilds; }
    return c;
}

size_t GPW_OrbitalCores::KBBuilds() const
{
    std::lock_guard<std::mutex> lock(itsMutex);
    size_t n=0;
    for (const auto& [id, c] : itsCores) n+=c->KBBuilds();
    return n;
}

} // namespace qchem::BasisSet::Gaussian
