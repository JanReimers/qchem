// File: src/BasisSet/Internal/Imp/BasisSetImp.C  The whole-basis one-electron matrices (user rulings Q1/Q2/Q5, 2026-12-13).
module qchem.BasisSet.Internal.BasisSetImp;
import std.compat;
import qchem.Reporting;   // report::Accumulate: the nuclear build tally in the run's health record

namespace qchem::BasisSet
{

namespace
{
template <class> struct BlockScalar;
template <class U> struct BlockScalar<Orbital_1E_IBS<U>> {using type=U;};

//! Assemble a spin-free blocked matrix from every block's own table: \a table(b) for each child, in the real or the complex map by the
//! child's scalar, keyed by its spatial symmetry.  Two blocks of one basis with the same spatial symmetry are a broken invariant (each
//! symmetry is ONE block of a basis): THROWS, never rebinds.
//! A CACHED table reports itself as it fills, through the blocks' cache \a cache (\c cache.<kind>Bytes / Entries and the primitive store's
//! growth, as \c BasisCache's own tables do): \a kind names it; null for an uncached build (the nuclear matrix, which Ven holds).
template <class F> SpatialBlockedMatrix Assemble(const std::vector<ibs_child_t>& children, const char* what, const BasisCache& cache,
                                                 const char* kind, F&& table)
{
    SpatialBlockedMatrix M;
    for (const auto& c : children)
        std::visit([&](const auto& b)
        {
            using U=typename BlockScalar<std::remove_cvref_t<decltype(*b)>>::type;
            const SpatialIrrep g(b->GetSymt());
            if (M.Has(g)) throw std::logic_error(std::string("BasisSet::")+what+": two blocks share the spatial symmetry "+g.Label());
            M.template Of<U>()[g]=ReadOnly<hmat_t<U>>(kind ? cache.ReportedFill(kind, [&]{return hmat_t<U>(table(*b));}) : hmat_t<U>(table(*b)));
        }, c);
    return M;
}

//! A structure's VALUE, the key of the nuclear build count: (Z, R) per site, in site order.
std::vector<std::pair<int,rvec3_t>> SitesOf(const Structure& st)
{
    std::vector<std::pair<int,rvec3_t>> v;
    v.reserve(st.GetNumAtoms());
    st.ForEachSite([&](int Z, const rvec3_t& R, bool) {v.emplace_back(Z, R);});
    return v;
}
bool SameSites(const std::vector<std::pair<int,rvec3_t>>& a, const std::vector<std::pair<int,rvec3_t>>& b)
{
    return a.size()==b.size() && std::ranges::all_of(std::views::zip(a, b), [](const auto& ab)
    {
        const auto& [x, y]=ab;
        return x.first==y.first && x.second.x==y.second.x && x.second.y==y.second.y && x.second.z==y.second.z;
    });
}
} // namespace

template <class T> const SpatialBlockedMatrix& BasisSetImp<T>::GetOverlap() const
{
    std::call_once(itsOverlapOnce, [&]{itsOverlap=Assemble(itsBasisSets, "GetOverlap", *itsBlockCache, "overlap", [](const auto& b){return b.MakeOverlap();});});
    return itsOverlap;
}
template <class T> const SpatialBlockedSpectrum& BasisSetImp<T>::GetOverlapSpectrum() const
{
    std::call_once(itsSpectrumOnce, [&]
    {
        const SpatialBlockedMatrix& S=GetOverlap();
        for (const auto& c : itsBasisSets)
            std::visit([&](const auto& b)
            {
                using U=typename BlockScalar<std::remove_cvref_t<decltype(*b)>>::type;
                const SpatialIrrep g(b->GetSymt());
                itsSpectrum.template Add<U>(g, S.template Of<U>()[g]);   // a share: the spectrum's S is the cached S
            }, c);
    });
    return itsSpectrum;
}
template <class T> const SpatialBlockedMatrix& BasisSetImp<T>::GetKinetic() const
{
    std::call_once(itsKineticOnce, [&]{itsKinetic=Assemble(itsBasisSets, "GetKinetic", *itsBlockCache, "kinetic", [](const auto& b){return b.MakeKinetic();});});
    return itsKinetic;
}

// THE GUARD (user ruling Q2): count the call against the structure's value, then build.  Every call adds to the JSON tally
// basisHealth.makeNuclearCalls at the CALLER's cursor (so the trace shows where each build happened); a REPEAT -- a second call for the
// same structure value on this basis -- also adds to basisHealth.makeNuclearRepeats, rendered at the end of the run wherever it fired,
// so a glitch is seen and a healthy run prints nothing.  LIVE in production: a lock and a few-atom compare beside a whole-basis build.
template <class T> SpatialBlockedMatrix BasisSetImp<T>::MakeNuclear(const Structure& st) const
{
    bool repeat=false;
    {
        auto sites=SitesOf(st);
        std::lock_guard lock(itsNuclearMutex);
        auto it=std::ranges::find_if(itsNuclearCalls, [&](const NuclearCalls& n){return SameSites(n.sites, sites);});
        if (it==itsNuclearCalls.end()) itsNuclearCalls.push_back({std::move(sites), 1});
        else                         { it->calls++; repeat=true; }
    }
    report::Accumulate("basisHealth", "makeNuclearCalls", 1.0);
    if (repeat) report::Accumulate("basisHealth", "makeNuclearRepeats", 1.0, report::TallyConsole::AtRunEnd);
    return Assemble(itsBasisSets, "MakeNuclear", *itsBlockCache, nullptr, [&](const auto& b){return b.MakeNuclear(&st);});
}

template <class T> void BasisSetImp<T>::SaveBlock(const Irrep& irrep, StateSink& block) const
{
    for (const auto& c : itsBasisSets)
    {
        const bool saved=std::visit([&](const auto& b)
        {
            using U=typename BlockScalar<std::remove_cvref_t<decltype(*b)>>::type;
            const Irrep mine=b->GetIrrep(irrep.ms);
            if (mine<irrep || irrep<mine) return false;
            block.SetAttr("ms",     std::int64_t(int(irrep.ms)));
            block.SetAttr("irrep",  irrep.sym->GetLabel());
            block.SetAttr("weight", irrep.sym->GetWeight());
            block.SetAttr("real",   std::int64_t(std::is_same_v<U,double> ? 1 : 0));
            block.SetAttr("n",      std::int64_t(b->GetNumFunctions()));
            return true;
        }, c);
        if (saved) return;
    }
    throw std::logic_error("BasisSet::SaveBlock: this basis holds no block "+irrep.Label());
}

template <class T> size_t BasisSetImp<T>::NuclearBuilds(const Structure& st) const
{
    const auto sites=SitesOf(st);
    std::lock_guard lock(itsNuclearMutex);
    auto it=std::ranges::find_if(itsNuclearCalls, [&](const NuclearCalls& n){return SameSites(n.sites, sites);});
    return it==itsNuclearCalls.end() ? 0 : it->calls;
}

template <class T> Resolution BasisSetImp<T>::MakeResolution(double eps) const
{
    if (!(eps>0.0 && eps<1.0)) throw std::invalid_argument("BasisSetImp::MakeResolution: eps must lie in (0,1), got "+std::to_string(eps));
    if (itsBasisSets.empty()) throw std::logic_error("BasisSetImp::MakeResolution: a basis with no blocks has no resolution");
    Resolution r{.cutoff=0.0, .coarseCutoff=std::numeric_limits<double>::infinity(), .radius=0.0};
    for (auto&& [i, c] : std::views::enumerate(itsBasisSets))
    {
        // the child by its OWN scalar (a real TRIM block inside a complex set answers as itself): abstract -> abstract
        const GridResolution* g=std::visit([](const auto& b){return dynamic_cast<const GridResolution*>(b.get());}, c);
        if (!g) throw std::logic_error("BasisSetImp::MakeResolution: block "+std::to_string(i)+" has no GridResolution face");
        const Resolution b=g->MakeResolution(eps);
        r.cutoff      =std::max(r.cutoff,       b.cutoff);
        r.coarseCutoff=std::min(r.coarseCutoff, b.coarseCutoff);
        r.radius      =std::max(r.radius,       b.radius);
    }
    return r;
}

template class BasisSetImp<double>;
template class BasisSetImp<dcmplx>;

} // namespace qchem::BasisSet
