// File: BasisSet/Imp/BlockedPairProjection.C  The blocked <ab|f> tables: lookup, and the whole-run contractions with the k-folds.
module;
module qchem.BasisSet.BlockedPairProjection;
import qchem.Blaze;

namespace qchem::BasisSet
{

namespace {

//! The k-FOLDS of a list of tables, and the one place a lent D is opened for them.  Blocks whose tables name one fold domain (one lattice basis
//! at several k) are summed before the grid; a real block's D joins them widened.
struct TableFold : private FoldBorrower
{
    using Terms=std::vector<std::pair<const chmat_t*, const PairProjection<dcmplx>*>>;
    using Tables=std::vector<const PairProjection<dcmplx>*>;

    static chmat_t Widen(const hmat_t<double>& d)
    {
        const size_t n=d.rows();
        chmat_t c(n);
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) c(i,j)=dcmplx(d(i,j),0.0);
        return c;
    }
    //! The blocks grouped by fold domain, in block order: a block that cannot fold (\a can says no, or has no table on the complex axis) is a
    //! group of its own.
    template <class Can> static std::vector<std::vector<size_t>> Groups(const Tables& g, Can can)
    {
        auto folds=[&](size_t b){return g[b] && g[b]->FoldDomain()[0]!=0 && can(*g[b]);};
        std::vector<std::vector<size_t>> groups;
        std::vector<bool> done(g.size(), false);
        for (size_t b=0;b<g.size();b++)
        {
            if (done[b]) continue;
            done[b]=true;
            std::vector<size_t> grp{b};
            if (folds(b))
                for (size_t c=b+1;c<g.size();c++)
                    if (!done[c] && folds(c) && g[c]->FoldDomain()==g[b]->FoldDomain()) { grp.push_back(c); done[c]=true; }
            groups.push_back(std::move(grp));
        }
        return groups;
    }
    //! \a f(terms) on the group's D's, the real ones widened for the one call.
    template <class F> static auto OnTerms(const std::vector<size_t>& grp, const Tables& g, const std::vector<FoldBlockD>& Ds, const char* who, F f)
    {
        std::vector<chmat_t> widened; widened.reserve(grp.size());   // reserved, so the pointers below stay put
        Terms terms;
        for (size_t b : grp)
        {
            const Lent d=LentD(Ds[b]);
            if      (d.bloch) terms.push_back({d.bloch, g[b]});
            else if (d.real ) { widened.push_back(Widen(*d.real)); terms.push_back({&widened.back(), g[b]}); }
            else throw std::logic_error(std::string(who)+": block "+std::to_string(b)+" has no density matrix");
        }
        return f(terms);
    }
    //! \a f(D) on one block's D at its own scalar.  THROWS if the lent D is not on the block's scalar.
    template <class F> static auto OnD(const FoldBlockRef& block, const FoldBlockD& D, const char* who, F f)
    {
        return block.real ? f(LentMatrix<double>(D, who)) : f(LentMatrix<dcmplx>(D, who));
    }
};

template <class S> bool Realizes(const PairProjection<S>& g, ProjectionRoute r)
{
    if (r==ProjectionRoute::Raw   ) return bool(g.applyRaw);
    if (r==ProjectionRoute::Levels) return bool(g.applyLevels);
    return !g.dense.empty() || g.apply || !g.columns.empty();
}
bool Folds(const PairProjection<dcmplx>& g, ProjectionRoute r)
{
    return r==ProjectionRoute::Ball ? bool(g.applyFolded) : r==ProjectionRoute::Raw ? bool(g.applyRawFolded) : bool(g.applyLevelsFolded);
}
const char* NameOf(ProjectionRoute r)
{
    return r==ProjectionRoute::Ball ? "projections on the fit's functions" : r==ProjectionRoute::Raw ? "raw values at the fit's points" : "ladder levels";
}
Projections One(const PairProjection<dcmplx>& g, const chmat_t& D, ProjectionRoute r)
{
    if (r==ProjectionRoute::Raw   ) return Projections(g.applyRaw(D));
    if (r==ProjectionRoute::Levels) return Projections(g.applyLevels(D));
    return Projections(qchem::Contract(g, D));
}

} // anonymous namespace

template <class TFit> BlockedPairProjection<TFit>::BlockedPairProjection(std::shared_ptr<const IrrepBasisSet<TFit>> fit) : itsFit(std::move(fit))
{
    if (!itsFit) throw std::logic_error("BlockedPairProjection: no fit basis");
}

template <class TFit> template <class U, class S>
void BlockedPairProjection<TFit>::Insert(const Orbital_1E_IBS<U>& block, std::shared_ptr<const PairProjection<S>> table)
{
    const SpatialIrrep irr(block.GetSymt());
    if (!table) throw std::logic_error("BlockedPairProjection::Insert: no table for irrep "+irr.Label());
    if (Has(irr)) throw std::logic_error("BlockedPairProjection::Insert: irrep "+irr.Label()+" is already held");
    Entry e;
    e.block=block.Instance().Serial();
    e.template Of<S>()=std::move(table);
    if constexpr (std::is_same_v<U,double>) itsReal .emplace(irr, std::move(e));
    else                                    itsBloch.emplace(irr, std::move(e));
}

template <class TFit> bool BlockedPairProjection<TFit>::IsReal(const SpatialIrrep& irr) const
{
    if (!Has(irr)) throw std::logic_error("BlockedPairProjection::IsReal: no table for irrep "+irr.Label());
    return itsReal.contains(irr);
}

template <class TFit> template <class U> auto BlockedPairProjection<TFit>::Find(const Orbital_1E_IBS<U>& block) const -> const Entry&
{
    const SpatialIrrep irr(block.GetSymt());
    const auto it=Of<U>().find(irr);
    if (it==Of<U>().end())
        throw std::logic_error("BlockedPairProjection: no table for the "+std::string(std::is_same_v<U,double> ? "real" : "complex")+" block of irrep "
                               +irr.Label()+" against the fit basis '"+itsFit->Name()+"'");
    if (it->second.block!=block.Instance().Serial())
        throw std::logic_error("BlockedPairProjection: the block of irrep "+irr.Label()+" (#"+std::to_string(block.Instance().Serial())+") belongs to another "
                               "basis set: the tables against '"+itsFit->Name()+"' were built from block #"+std::to_string(it->second.block));
    return it->second;
}

template <class TFit> auto BlockedPairProjection<TFit>::Find(const FoldBlockRef& block, const char* who) const -> const Entry&
{
    if (block.real ) return Find(*block.real );
    if (block.bloch) return Find(*block.bloch);
    throw std::logic_error(std::string("BlockedPairProjection::")+who+": a block names no orbital block");
}

template <class TFit> template <class S, class U>
const std::shared_ptr<const PairProjection<S>>& BlockedPairProjection<TFit>::Handle(const Orbital_1E_IBS<U>& block) const
{
    const auto& h=Find(block).template Of<S>();
    if (!h) throw std::logic_error("BlockedPairProjection::Table: the table of irrep "+SpatialIrrep(block.GetSymt()).Label()+" against '"+itsFit->Name()
                                   +"' is "+(std::is_same_v<S,double> ? "complex, and a real one" : "real, and a complex one")+" was asked for");
    return h;
}

template <class TFit> auto BlockedPairProjection<TFit>::FindAll(const std::vector<FoldBlockRef>& blocks, const std::vector<FoldBlockD>& Ds, const char* who) const
    -> std::vector<const Entry*>
{
    if (blocks.size()!=Ds.size())
        throw std::logic_error(std::string("BlockedPairProjection::")+who+": "+std::to_string(Ds.size())+" density matrices for "+std::to_string(blocks.size())+" blocks");
    std::vector<const Entry*> e;
    for (const FoldBlockRef& b : blocks) e.push_back(&Find(b, who));
    return e;
}

template <class TFit> bool BlockedPairProjection<TFit>::Realizes(ProjectionRoute route, const std::vector<FoldBlockRef>& blocks) const
{
    return !blocks.empty() && std::ranges::all_of(blocks, [&](const FoldBlockRef& b)
    {
        const Entry& e=Find(b, "Realizes");
        return e.real ? qchem::BasisSet::Realizes(*e.real, route) : qchem::BasisSet::Realizes(*e.cplx, route);
    });
}

template <class TFit> Projections BlockedPairProjection<TFit>::Contract(const std::vector<FoldBlockRef>& blocks, const std::vector<FoldBlockD>& Ds,
                                                                        ProjectionRoute route) const
{
    const auto e=FindAll(blocks, Ds, "Contract");
    TableFold::Tables g;
    for (const Entry* x : e) g.push_back(x->cplx.get());
    const auto groups=TableFold::Groups(g, [&](const PairProjection<dcmplx>& t){return Folds(t, route);});
    Projections ro;
    auto folded=[&](const std::vector<size_t>& grp)
    {
        ro+=TableFold::OnTerms(grp, g, Ds, "BlockedPairProjection::Contract", [&](const TableFold::Terms& terms)
        {
            const PairProjection<dcmplx>& lead=*g[grp.front()];
            if (route==ProjectionRoute::Ball) return Projections(lead.applyFolded(terms));
            if (route==ProjectionRoute::Raw ) return Projections(lead.applyRawFolded(terms));
            return Projections(lead.applyLevelsFolded(terms));
        });
    };
    auto alone=[&](size_t b)
    {
        const Entry& x=*e[b];
        const bool can= x.real ? qchem::BasisSet::Realizes(*x.real, route) : qchem::BasisSet::Realizes(*x.cplx, route);
        if (!can) throw std::logic_error("BlockedPairProjection::Contract: block "+std::to_string(b)+"'s table against '"+itsFit->Name()+"' gives no "+NameOf(route));
        TableFold::OnD(blocks[b], Ds[b], "BlockedPairProjection::Contract", [&]<class M>(const M& D)
        {
            if constexpr (std::is_same_v<M,hmat_t<double>>)
            {
                if (x.cplx) {ro+=One(*x.cplx, TableFold::Widen(D), route); return;}
                const PairProjection<double>& t=*x.real;
                if      (route==ProjectionRoute::Raw)    ro+=Projections(t.applyRaw(D));
                else if (route==ProjectionRoute::Levels) ro+=Projections(t.applyLevels(D));
                else if (!t.dense.empty())               ro+=DensePairProjectionIntegrator<double>(t, rvec_t(t.dense.size(),0.0)).Forward(D);
                else                                     ro+=Projections(qchem::Contract(t, D));
            }
            else
            {
                if (!x.cplx) throw std::logic_error("BlockedPairProjection::Contract: a complex block with a real table");
                ro+=One(*x.cplx, D, route);
            }
        });
    };
    // The folds first, then the blocks that go alone: the order the k-fold forward has always summed in.
    for (const auto& grp : groups) if (grp.size()>1) folded(grp);
    for (const auto& grp : groups) if (grp.size()==1) alone(grp.front());
    return ro;
}

template <class TFit> SpatialBlockedMatrix BlockedPairProjection<TFit>::ContractAdjoint(const Projections& c) const
{
    auto one=[&]<class S>(const PairProjection<S>& g) -> hmat_t<S>
    {
        if (!g.dense.empty()   ) return DensePairProjectionIntegrator<S>(g, rvec_t(g.dense.size(),0.0)).Adjoint(c.Vector());
        if (g.applyRawAdjoint && !g.applyAdjoint) return g.applyRawAdjoint(c.Vector());
        if constexpr (std::is_same_v<S,dcmplx>)
        {
            const ΔG_Map& f=c.GMap();
            return qchem::ContractAdjoint(g, [&f](const ivec3_t& dm)->dcmplx {auto it=f.find(dm); return it==f.end() ? dcmplx(0.0) : it->second;});
        }
        else throw std::logic_error("BlockedPairProjection::ContractAdjoint: a real table with neither a dense nor a point adjoint");
    };
    SpatialBlockedMatrix H;
    for (const auto& [irr,e] : itsReal)
        H.template Of<double>()[irr]= e.real ? one(*e.real) : blazem::NarrowExact<double>(one(*e.cplx));
    for (const auto& [irr,e] : itsBloch)
    {
        if (!e.cplx) throw std::logic_error("BlockedPairProjection::ContractAdjoint: a complex block with a real table");
        H.template Of<dcmplx>()[irr]=one(*e.cplx);
    }
    return H;
}

template <class TFit> bool BlockedPairProjection<TFit>::CanPullback(const FoldBlockRef& block) const
{
    const Entry& e=Find(block, "CanPullback");
    return e.real ? RealisesAdjointPullback(*e.real) : RealisesAdjointPullback(*e.cplx);
}
template <class TFit> bool BlockedPairProjection<TFit>::CanVirial(const FoldBlockRef& block) const
{
    const Entry& e=Find(block, "CanVirial");
    return e.real ? RealisesAdjointVirial(*e.real) : RealisesAdjointVirial(*e.cplx);
}

namespace {
//! The two derivatives share the walk: \a can / \a fold / \a single / \a add are what differs.
template <class Res, class Can, class Fold, class Single, class Add> Outcome<Res,AutoDiff::NoGradient>
FoldedDerivative(const TableFold::Tables& g, const std::vector<FoldBlockRef>& blocks, const std::vector<FoldBlockD>& Ds, const char* who, const std::string& fit,
                 const char* what, Res total, Can can, Fold fold, Single single, Add add)
{
    using R=Outcome<Res,AutoDiff::NoGradient>;
    for (const auto& grp : TableFold::Groups(g, can))
    {
        if (grp.size()>1) {add(total, TableFold::OnTerms(grp, g, Ds, who, [&](const auto& terms){return fold(*g[grp.front()], terms);})); continue;}
        const size_t b=grp.front();
        if (!g[b] || !single(*g[b], nullptr, total))
            return R::Fail({"the block "+(blocks[b].real ? blocks[b].real->Name() : blocks[b].bloch->Name())+"'s table against the fit basis '"+fit+"' gives no "+what});
        TableFold::OnD(blocks[b], Ds[b], who, [&]<class M>(const M& D)
        {
            if constexpr (std::is_same_v<M,chmat_t>) single(*g[b], &D, total);
            else {const chmat_t Dc=TableFold::Widen(D); single(*g[b], &Dc, total);}
        });
    }
    return R::Ok(std::move(total));
}
std::function<dcmplx(const ivec3_t&)> Lookup(const ΔG_Map& f)
{
    return [&f](const ivec3_t& dm)->dcmplx {auto it=f.find(dm); return it==f.end() ? dcmplx(0.0) : it->second;};
}
} // anonymous namespace

template <class TFit> Outcome<rvec3vec_t,AutoDiff::NoGradient>
BlockedPairProjection<TFit>::ContractAdjointPullback(const Projections& c, const std::vector<FoldBlockRef>& blocks, const std::vector<FoldBlockD>& Ds,
                                                     const Structure* st) const
{
    TableFold::Tables g;
    for (const Entry* x : FindAll(blocks, Ds, "ContractAdjointPullback")) g.push_back(x->cplx.get());
    const auto f=Lookup(c.GMap());
    auto add=[](rvec3vec_t& F, const rvec3vec_t& x)
    {
        if (F.size()==0) { F=x; return; }
        if (x.size()!=F.size()) throw std::logic_error("BlockedPairProjection::ContractAdjointPullback: two blocks answered for different atom counts");
        for (size_t A=0;A<F.size();A++) F[A]+=x[A];
    };
    return FoldedDerivative<rvec3vec_t>(g, blocks, Ds, "BlockedPairProjection::ContractAdjointPullback", itsFit->Name(), "pullback", rvec3vec_t{},
        [](const PairProjection<dcmplx>& t){return bool(t.applyAdjointPullbackFolded);},
        [&](const PairProjection<dcmplx>& t, const auto& terms){return t.applyAdjointPullbackFolded(f, terms, st);},
        [&](const PairProjection<dcmplx>& t, const chmat_t* D, rvec3vec_t& F)
        {
            if (!D) return RealisesAdjointPullback(t);
            add(F, qchem::ContractAdjointPullback(t, f, *D, st));
            return true;
        }, add);
}

template <class TFit> Outcome<rmat3_t,AutoDiff::NoGradient>
BlockedPairProjection<TFit>::ContractAdjointVirial(const Projections& c, const std::vector<FoldBlockRef>& blocks, const std::vector<FoldBlockD>& Ds,
                                                   const Structure* st) const
{
    TableFold::Tables g;
    for (const Entry* x : FindAll(blocks, Ds, "ContractAdjointVirial")) g.push_back(x->cplx.get());
    const auto f=Lookup(c.GMap());
    auto add=[](rmat3_t& V, const rmat3_t& v){V+=v;};
    return FoldedDerivative<rmat3_t>(g, blocks, Ds, "BlockedPairProjection::ContractAdjointVirial", itsFit->Name(), "virial", rmat3_t(0,0,0, 0,0,0, 0,0,0),
        [](const PairProjection<dcmplx>& t){return bool(t.applyAdjointVirialFolded);},
        [&](const PairProjection<dcmplx>& t, const auto& terms){return t.applyAdjointVirialFolded(f, terms, st);},
        [&](const PairProjection<dcmplx>& t, const chmat_t* D, rmat3_t& V)
        {
            if (!D) return RealisesAdjointVirial(t);
            add(V, qchem::ContractAdjointVirial(t, f, *D, st));
            return true;
        }, add);
}

template class BlockedPairProjection<double>;
template class BlockedPairProjection<dcmplx>;
// (fit axis; block scalar, table scalar): molecule; a real TRIM block against a delta fit, and against a plane-wave fit; a Bloch block.
template void BlockedPairProjection<double>::Insert<double,double>(const Orbital_1E_IBS<double>&, std::shared_ptr<const PairProjection<double>>);
template const std::shared_ptr<const PairProjection<double>>& BlockedPairProjection<double>::Handle<double,double>(const Orbital_1E_IBS<double>&) const;
template void BlockedPairProjection<dcmplx>::Insert<double,double>(const Orbital_1E_IBS<double>&, std::shared_ptr<const PairProjection<double>>);
template const std::shared_ptr<const PairProjection<double>>& BlockedPairProjection<dcmplx>::Handle<double,double>(const Orbital_1E_IBS<double>&) const;
template void BlockedPairProjection<dcmplx>::Insert<double,dcmplx>(const Orbital_1E_IBS<double>&, std::shared_ptr<const PairProjection<dcmplx>>);
template const std::shared_ptr<const PairProjection<dcmplx>>& BlockedPairProjection<dcmplx>::Handle<dcmplx,double>(const Orbital_1E_IBS<double>&) const;
template void BlockedPairProjection<dcmplx>::Insert<dcmplx,dcmplx>(const Orbital_1E_IBS<dcmplx>&, std::shared_ptr<const PairProjection<dcmplx>>);
template const std::shared_ptr<const PairProjection<dcmplx>>& BlockedPairProjection<dcmplx>::Handle<dcmplx,dcmplx>(const Orbital_1E_IBS<dcmplx>&) const;

} //namespace
