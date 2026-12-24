// File: Imp/Blocked_CD.C  Composite charge density: ONE set of irrep block densities over the full Irrep.
module;
#include <cassert>
module qchem.Blocked_CD;
import std.compat;
import qchem.NanMax;                          // NanMax: the Δρ gate must not drop a NaN element (D-NAN-SWALLOW-PROD)
import qchem.BasisSet.G_RasterStarField; // the raster as a field my group star-averages
import qchem.Blaze;
import qchem.Parallel;                    // InnerThreads(): the batch op() threads over its points
import qchem.Reporting;                   // report::Max: the projection memo's peak bytes
import qchem.ChargeDensity.Types;
import qchem.ChargeDensity.Internal.FoldableBlock;   // the k-fold: which blocks join one forward

namespace qchem::ChargeDensity
{

//------------------------------------------------------------------------------------
//
//  Construction zone.
//
template <class T> tBlocked_CD<T>::tBlocked_CD(std::shared_ptr<const Symmetry::StarGroup> group)
    : itsGroup(std::move(group))
{};

// The VIEW ctor (V1.37): the parent's blocks, filtered by the caller, nothing owned.  Private -- only
// GetChannel builds one, and only over its own blocks, so a view can never outlive what it views.
template <class T> tBlocked_CD<T>::tBlocked_CD(std::vector<Block> blocks,
                                                   std::shared_ptr<const Symmetry::StarGroup> group)
    : itsBlocks(std::move(blocks))
    , itsGroup(std::move(group))
{};

template <class T> tBlocked_CD<T>::~tBlocked_CD() {}

template <class T> void tBlocked_CD<T>::Insert(std::unique_ptr<tDM_CD<double>> cd, const Irrep& qns)
{
    itsBlocks.push_back(Block{qns, cd_ref_t(cd.get())});
    itsOwned.push_back(cd_child_t(std::move(cd)));
    RebuildChannels();
}
template <class T> void tBlocked_CD<T>::Insert(std::unique_ptr<tDM_CD<dcmplx>> cd, const Irrep& qns)
{
    itsBlocks.push_back(Block{qns, cd_ref_t(cd.get())});
    itsOwned.push_back(cd_child_t(std::move(cd)));
    RebuildChannels();
}

// The spin GROUPS of the walk: maximal runs of same-spin blocks, in walk order.  The wave function builds
// its blocks one spin irrep at a time (SpinIrreps(g) order: Up then Down, or just None), so a polarized
// composite has exactly two groups and a spin-agnostic one exactly one.  Only the HF sweep needs them
// (exchange is same-spin, and its Fock blocks are per SPATIAL irrep); everything else is a plain sum.
template <class T> std::vector<typename tBlocked_CD<T>::Group> tBlocked_CD<T>::Groups() const
{
    std::vector<Group> gs;
    for (size_t i=0;i<itsBlocks.size();++i)
        if (gs.empty() || gs.back().s!=itsBlocks[i].qns.ms) gs.push_back(Group{itsBlocks[i].qns.ms,i,i+1});
        else                                                gs.back().end=i+1;
    return gs;
}

// The channel views: one per polarized spin present, and only when there is something to filter OUT --
// a composite whose blocks all share one spin IS that channel and answers itself (see GetChannel), which
// is also what keeps a view from building views of its own.
template <class T> void tBlocked_CD<T>::RebuildChannels()
{
    itsChannels.clear();
    const std::vector<Group> gs=Groups();
    if (gs.size()<2) return;
    for (const Group& g:gs)
    {
        if (!IsPolarized(g.s)) continue;
        std::vector<Block> mine;
        for (const Block& b:itsBlocks) if (b.qns.ms==g.s) mine.push_back(b);
        itsChannels[g.s].reset(new tBlocked_CD(std::move(mine), itsGroup));
    }
}

// THE GEOMETRY STEP (V-PES-ISP step 5b, user 2026-12-18 "1. yes, MoveOnto"): every block moves itself, or none does.
template <class T> template <class U> Outcome<size_t,MoveRefusal> tBlocked_CD<T>::MoveOntoBasis(const BasisSet::tBasisSet<U>& moved, CarryRule rule)
{
    using O=Outcome<size_t,MoveRefusal>;
    if (itsOwned.empty() && !itsBlocks.empty())
        throw std::logic_error("tBlocked_CD::MoveOnto: a channel VIEW owns no blocks -- move its total, which the view follows");
    // ALL OR NOTHING: the leaf's own lookup for every block before any block moves (a miss is a symmetry-changing move).
    for (const Block& b:itsBlocks)
    {
        const SpatialIrrep k(b.qns.sym);
        const bool found=std::visit([&]<class V>(tDM_CD<V>*){ return MovedBlock<V>(moved, k)!=nullptr; }, b.cd);
        if (!found) return O::Fail({"the moved basis has no block of irrep '"+k.Label()+"' at its scalar (a symmetry-changing move)"});
    }
    size_t n=0;
    for (const Block& b:itsBlocks)
        std::visit([&](auto* c)
        {
            auto r=c->MoveOnto(moved, rule);
            if (!r) throw std::logic_error("tBlocked_CD::MoveOnto: a block refused after the composite found its block: "+r.Error().why);
            n+=r.Value();
        }, b.cd);
    // The star-average group, as a fresh build takes it (Blocked_WF's DensityGroup): the one the moved basis was built under.
    const auto* imp=moved.GetImposition();
    itsGroup = imp ? imp->DensityGroup() : nullptr;
    for (auto& [s,view]:itsChannels) view->itsGroup=itsGroup;   // the views share the blocks, and the group with them
    return O::Ok(n);
}
template <class T> Outcome<size_t,MoveRefusal> tBlocked_CD<T>::MoveOnto(const BasisSet::Real_BS& moved, CarryRule rule)
{
    return MoveOntoBasis(moved, rule);
}
template <class T> Outcome<size_t,MoveRefusal> tBlocked_CD<T>::MoveOnto(const BasisSet::Complex_BS& moved, CarryRule rule)
{
    return MoveOntoBasis(moved, rule);
}

template <class T> void tBlocked_CD<T>::SaveBlock(const Irrep& irrep, StateSink& block) const
{
    for (const Block& b:itsBlocks)
        if (!(b.qns<irrep) && !(irrep<b.qns))
        {
            std::visit([&](const auto* c){ c->SaveBlock(irrep, block); }, b.cd);
            return;
        }
    throw std::logic_error("tBlocked_CD::SaveBlock: this density holds no block "+irrep.Label());
}

template <class T> const ρ* tBlocked_CD<T>::GetChannel(const Spin& s) const
{
    assert(IsPolarized(s) && "tBlocked_CD::GetChannel: ask for Up or Down, not the total");
    const std::vector<Group> gs=Groups();
    if (gs.size()==1 && gs.front().s==s) return this;          // a single-spin set IS its channel
    auto i=itsChannels.find(s);
    return i==itsChannels.end() ? nullptr : i->second.get();   // null: this density does not resolve s
}

// Same-scalar view of a child slot, for the T-TYPED operations (contract clients, block maps, Phi tables):
// the argument's scalar is the composite FACE's T, so only a same-T child can consume it.  The cross arm is
// UNREACHABLE today (children are built by the same-T wave function); it becomes reachable -- and gets a
// genuine narrowing implementation instead of this throw -- when RealComplexPlan Step 3 gives blocks their
// own basis type.  A throw, not an assert: a wiring error here must be loud in Release too.
template <class T> static tDM_CD<T>& SameT(const cd_ref_t& c)
{
    if (auto* p=std::get_if<tDM_CD<T>*>(&c)) return **p;
    throw std::logic_error("tBlocked_CD: a child block's scalar differs from the composite face -- "
                           "T-typed operations cannot cross scalars until RealComplexPlan Step 3 lands");
}

//-----------------------------------------------------------------------------
//
//  Total energy terms for a charge density.
//

// Whole-system Coulomb via ERI4 bra-ket symmetry (doc/ERI4Rework.md §4/§5.4).  Within ONE SPIN GROUP the
// composite holds one block per spatial irrep, and block k scatters into Jall[ITS SPATIAL IRREP] -- by key
// (SweepGroup), never by position.  ONE uniform loop over canonical pairs
// k<=l calls AccumulateDirectBoth, which handles the diagonal (k==l, self-pair -> single localized
// contraction) and the off-diagonal (ONE pass over the canonical J(k,l) scatters into BOTH k's and
// l's Fock blocks, so J(l,k) is never fetched/built/cached) -- see IrrepCD::AccumulateDirectBoth.  Densities stay
// encapsulated in the IrrepCD leaves (the pair helper reaches its partner by a same-class cast, as
// MixIn/GetChangeFrom already do).  A POLARIZED composite runs the sweep once per spin group into the same
// Fock blocks -- Coulomb sees the TOTAL density; exchange is SAME-SPIN, so a pair never crosses a group.
// Cross-cast a composite leaf to the exact-exchange PAIR face (V1.6).  Every leaf on the real path is one;
// a failure means a density kind reached the HF sweep that is not a bra-ket pair partner, which used to be a
// silent no-op under -DNDEBUG (a zeroed J and a wrong Fock) and is now a loud error.
template <class T> static const tHF_Pair_CD<T>& PairOf(const tDM_CD<T>& cd)
{
    const tHF_Pair_CD<T>* p=dynamic_cast<const tHF_Pair_CD<T>*>(&cd);
    if (!p) throw std::runtime_error("Composite HF sweep: a density block is not a bra-ket pair partner "
                                     "(only an irrep LEAF is one) -- the whole-system J/K cannot be built.");
    return *p;
}

// A density block's key in the HF Fock blocks: its SPATIAL irrep (the spin dropped), what the HF term keys its blocks by
// (\c GetIrrep(Spin::None)).  The two spin groups of a polarized total therefore sum into the same block, as RHF exchange wants.
static Irrep SpatialIrrep(const Irrep& qns) {return Irrep(Spin::None, qns.sym);}

// V1.31: the WHOLE-SYSTEM route.  A basis with no per-irrep-pair ERI4 blocks (the SALC decorator -- R1.7)
// builds one whole-AO Fock and slices it, so driving it with the canonical-PAIR loop below made it rebuild
// the SAME matrix once per irrep.  J and K are LINEAR in D, so summing the blocks' AO densities FIRST and
// building ONCE is not an approximation -- it is the identity sum(F(D_C)) == F(sum(D_C)) -- and it turns N
// whole-AO builds into one.  Returns false when no leaf has the route (every ERI4 basis), leaving the pair
// loop untouched.  The probe is answered by the BASIS, once, at the top of the sweep: nothing per-pair, and
// nothing to memoize (this is what retired SymFockCache and its elementwise density compare).
// \a cds is ONE spin group's blocks (begin..end of the walk); block k slices into ITS spatial irrep's Fock block.
template <class T, class Blocks> static bool WholeSystemAll(const Blocks& cds, size_t begin, size_t end,
                                                            tBlockedMatrixBuilder<T>& Fall, bool exchange)
{
    if (begin==end) return false;
    const BasisSet::WholeSystemFock_IBS<T>* ws0=SameT<T>(cds[begin].cd).WholeSystemFock();
    if (!ws0) return false;
    hmat_t<T> Dao=blazem::zeroH<T>(ws0->AODimension());
    for (size_t k=begin;k<end;++k)
    {
        assert(SameT<T>(cds[k].cd).WholeSystemFock() && "mixed whole-system/pair bases in one composite density");
        SameT<T>(cds[k].cd).AddAODensity(Dao);
    }
    const hmat_t<T> Fao=ws0->MakeAOFock(Dao,exchange);      // the ONE build
    for (size_t k=begin;k<end;++k)
        SameT<T>(cds[k].cd).WholeSystemFock()->SliceAOFock(Fall[SpatialIrrep(cds[k].qns)],Fao);
    return true;
}

// One spin group's sweep (Coulomb or exchange): the whole-system route if the basis has it, else the
// canonical-pair loop.  Density block k of the group scatters into Fall[its SPATIAL irrep] -- by key, never by position
// (V-BLOCKED-MATRIX step B): the caller's block order need not match this walk's, and a missing block THROWS.
template <class Comp> void Blocked_HFSystem<Comp>::SweepGroup(size_t begin, size_t end,
                                                                tBlockedMatrixBuilder<double>& Fall, bool exchange) const
{
    const auto& cds=self().itsBlocks;
    if (WholeSystemAll<double>(cds,begin,end,Fall,exchange)) return;   // V1.31: one AO build + N slices, no pair loop
    for (size_t k=begin;k<end;++k)
        for (size_t l=k;l<end;++l)                                      // l>=k : diagonal + off-diagonal
        {
            const tHF_Pair_CD<double>& pk=PairOf(SameT<double>(cds[k].cd));
            const tHF_Pair_CD<double>& pl=PairOf(SameT<double>(cds[l].cd));
            hmat_t<double>& Fk=Fall[SpatialIrrep(cds[k].qns)];
            hmat_t<double>& Fl=Fall[SpatialIrrep(cds[l].qns)];
            if (exchange) pk.AccumulateExchangeBoth(Fk,Fl,pl);
            else          pk.AccumulateDirectBoth  (Fk,Fl,pl);
        }
}

// The roundoff-bound twin of SweepGroup (OpenWork row 381): the canonical-pair loop with magnitudes.  The whole-system route (a SALC
// basis) has no per-pair integrals, so a group on it answers false: the bound is unavailable there, never zero.
template <class Comp> bool Blocked_HFSystem<Comp>::SweepGroupBound(size_t begin, size_t end, tBlockedMatrixBuilder<double>& Fall, bool exchange) const
{
    const auto& cds=self().itsBlocks;
    if (begin<end && SameT<double>(cds[begin].cd).WholeSystemFock()) return false;
    for (size_t k=begin;k<end;++k)
        for (size_t l=k;l<end;++l)
        {
            const tHF_Pair_CD<double>& pk=PairOf(SameT<double>(cds[k].cd));
            const tHF_Pair_CD<double>& pl=PairOf(SameT<double>(cds[l].cd));
            hmat_t<double>& Fk=Fall[SpatialIrrep(cds[k].qns)];
            hmat_t<double>& Fl=Fall[SpatialIrrep(cds[l].qns)];
            if (!(exchange ? pk.AccumulateExchangeBoundBoth(Fk,Fl,pl) : pk.AccumulateDirectBoundBoth(Fk,Fl,pl))) return false;
        }
    return true;
}
template <class Comp> bool Blocked_HFSystem<Comp>::AccumulateDirectBoundAll(tBlockedMatrixBuilder<double>& Jall) const
{
    for (const auto& g:self().Groups()) if (!SweepGroupBound(g.begin, g.end, Jall, false)) return false;
    return true;
}
template <class Comp> bool Blocked_HFSystem<Comp>::AccumulateExchangeBoundAll(tBlockedMatrixBuilder<double>& Kall) const
{
    for (const auto& g:self().Groups()) if (!SweepGroupBound(g.begin, g.end, Kall, true)) return false;
    return true;
}

template <class Comp> void Blocked_HFSystem<Comp>::AccumulateDirectAll(tBlockedMatrixBuilder<double>& Jall) const
{
    for (const auto& g:self().Groups()) SweepGroup(g.begin, g.end, Jall, false);
}

// Exchange counterpart of AccumulateDirectAll (same canonical-pair structure; K(i,j)=K(j,i)^T).  Driven on
// ONE spin's channel by the polarized exchange term (exchange is same-spin), on the total by the RHF one --
// where the two groups of a polarized total sum into the same blocks (= K[D_total], then the term's -1/2).
template <class Comp> void Blocked_HFSystem<Comp>::AccumulateExchangeAll(tBlockedMatrixBuilder<double>& Kall) const
{
    for (const auto& g:self().Groups()) SweepGroup(g.begin, g.end, Kall, true);
}

// The force twin of WholeSystemAll: a basis that builds ONE AO Fock (a SALC decorator) folds EVERY block's density up to AO and pulls back
// ONCE.  The pair pullback P(Dk,Dl) is bilinear, so Σ_kl P(Dk,Dl) = P(Σ Dk, Σ Dl): exact, and one whole-AO pullback where the pair loop
// would make N².  Returns false when no block has the route (every ERI4 basis), leaving the pair loop untouched.
template <class Blocks> static bool WholeSystemPullback(const Blocks& cds, const Structure* st, bool exchange, rvec3vec_t& F)
{
    if (cds.empty()) return false;
    const BasisSet::WholeSystemFock_IBS<double>* ws0=SameT<double>(cds[0].cd).WholeSystemFock();
    if (!ws0) return false;
    hmat_t<double> Dao=blazem::zeroH<double>(ws0->AODimension());
    for (const auto& b:cds)
    {
        if (!SameT<double>(b.cd).WholeSystemFock())
            throw std::logic_error("Blocked_HFSystem: mixed whole-system and pair bases in one composite density");
        SameT<double>(b.cd).AddAODensity(Dao);
    }
    const auto r=ws0->MakeAOPullback(Dao, exchange, st);    // the ONE pullback
    if (!r) throw std::logic_error("Blocked_HFSystem: "+r.Error().why+" (the HF term's MissingdE_dR() names it before a force is asked)");
    if (r->size()!=F.size()) throw std::logic_error("Blocked_HFSystem: the whole-system pullback differs in atom count");
    F=*r;
    return true;
}

// The sweeps' pullbacks (GeometryOptimizationPlan §13.2): ∂Tr(D X[D])/∂R over EVERY ordered pair of blocks, whatever their group -- the
// energy contracts the whole density against blocks every group summed into, so no pair is left out.  A whole-system basis (a SALC
// decorator) takes the one-pullback route above instead.
template <class Comp> rvec3vec_t Blocked_HFSystem<Comp>::PairPullback(const Structure* st, bool exchange) const
{
    if (!st) throw std::invalid_argument("Blocked_HFSystem: a geometry pullback needs the structure");
    const auto& cds=self().itsBlocks;
    if (rvec3vec_t W(st->GetNumAtoms(), rvec3_t(0,0,0)); WholeSystemPullback(cds, st, exchange, W)) return W;
    // The ordered pairs (k,l) and (l,k) give the SAME pullback: Σ D^k D^l over (ij|kl) and over its bra <-> ket image (Coulomb), or over
    // (ik|jl) and (ki|lj) (exchange), so the sweep visits k <= l and counts an off-diagonal pair twice (lane B 2026-12-16, OpenWork §4).
    rvec3vec_t F(st->GetNumAtoms(), rvec3_t(0,0,0));
    for (size_t k=0;k<cds.size();++k)
        for (size_t l=k;l<cds.size();++l)
        {
            const tHF_Pair_CD<double>& pk=PairOf(SameT<double>(cds[k].cd));
            const tHF_Pair_CD<double>& pl=PairOf(SameT<double>(cds[l].cd));
            const rvec3vec_t g = exchange ? pk.ExchangePullbackWith(pl, st) : pk.DirectPullbackWith(pl, st);
            if (g.size()!=F.size()) throw std::logic_error("Blocked_HFSystem: a pair pullback differs in atom count");
            const double twice = k<l ? 2.0 : 1.0;
            for (size_t A=0;A<F.size();++A) F[A]+=twice*g[A];
        }
    return F;
}
template <class Comp> rvec3vec_t Blocked_HFSystem<Comp>::DirectPullback  (const Structure* st) const {return PairPullback(st, false);}
template <class Comp> rvec3vec_t Blocked_HFSystem<Comp>::ExchangePullback(const Structure* st) const {return PairPullback(st, true);}

template <class T> double tBlocked_CD<T>::DM_ContractBlocks(const tBlockedMatrix<T>& blocks) const
{
    double ret=0.0;
    for (const Block& b:itsBlocks) ret+=SameT<T>(b.cd).DM_ContractBlocks(blocks);
    return ret;
}

// rho on the quadrature = the sum of the blocks' contributions (each block's D already carries its BZ
// weight, so this is the k-average -- same convention as GetFourierDensity).  MIXED-RUN aware for free
// (3c-3): each child asks the quadrature with its OWN scalar and gets the matching table back, which is
// what replaced the two threaded table maps.  A cross-scalar (real) child inside a complex run is served
// by the same call it would make in a real run.
template <class T> Projections tBlocked_CD<T>::Project(const BasisSet::PairProjector<double>& p) const
{
    Projections ro;   // the additive identity: the blocks' sum adopts their realization
    for (const Block& b:itsBlocks) std::visit([&](const auto* c){ ro+=c->Project(p); }, b.cd);
    return ro;
}
template <class T> std::vector<size_t> tBlocked_CD<T>::BlockVersions() const
{
    std::vector<size_t> v;
    v.reserve(itsBlocks.size());
    for (const Block& b:itsBlocks) v.push_back(std::visit([](const auto* c){return c->Version();}, b.cd));
    return v;
}
// THE CACHED PROJECTION (ProjectionMemo, user ruling 2026-12-05).  A hit returns the kept answer; a miss projects outside the lock and
// keeps the answer only if the density did not move meanwhile and no other thread filed the same key first.
template <class T> Projections tBlocked_CD<T>::Project(const BasisSet::PairProjector<dcmplx>& p) const
{
    const std::optional<BasisSet::ProjectionKey> key=p.ContentKey();
    if (!key) return ProjectNow(p);
    std::vector<size_t> v=BlockVersions();
    {
        std::lock_guard<std::mutex> lock(itsProjectionMemo.mutex);
        if (itsProjectionMemo.versions!=v) { itsProjectionMemo.entries.clear(); itsProjectionMemo.versions=v; }
        for (const auto& [k,proj] : itsProjectionMemo.entries)
            if (k==*key) return proj;
    }
    Projections ro=ProjectNow(p);
    double held=0.0;   // what the memo holds once this answer is kept (0: not kept)
    {
        std::lock_guard<std::mutex> lock(itsProjectionMemo.mutex);
        const bool stillMine=itsProjectionMemo.versions==v
            && std::none_of(itsProjectionMemo.entries.begin(), itsProjectionMemo.entries.end(), [&](const auto& e){return e.first==*key;});
        if (stillMine)
        {
            itsProjectionMemo.entries.emplace_back(*key, ro);
            for (const auto& [k,proj] : itsProjectionMemo.entries) held+=proj.HeldBytes();
        }
    }
    // RAM ACCOUNTING (CleanCode D-CACHE-BYTES-MATRIXFREE, controller ruling 2026-12-15 option B): the memo is density-sized and dies
    // with its density, so it is a PEAK, not a cache total: filed at STORE time in the scope open now, never at destruction.  Its own
    // object `cachePeak`, beside `cache`: a reader totals `cache` over the places it was filed (the GUI's cache line does), and a peak
    // summed that way would be wrong -- `cachePeak` is read as the MAX over places.
    if (held>0.0) report::Max("cachePeak", "densityProjectionBytes", held);
    return ro;
}
template <class T> Projections tBlocked_CD<T>::ProjectNow(const BasisSet::PairProjector<dcmplx>& p) const
{
    // THE WHOLE DENSITY PROJECTS ITSELF (the k-FOLD, user ruling 2026-11-22 "I agree A"): the blocks that can join hand the projector
    // their orbital blocks, it vends ONE forward for them, and I apply it to their D's -- so a basis whose k-blocks collocate the same
    // pair products (GPW) sums them before the grid, once.  A block that declines (zero, factored, not a D block) projects itself.
    std::vector<BasisSet::FoldBlockRef> fold;
    std::vector<BasisSet::FoldBlockD>   foldD;
    std::vector<const Block*>           alone;
    for (const Block& b:itsBlocks) std::visit([&](const auto* c)
    {
        const auto* f=dynamic_cast<const FoldableBlock*>(c);   // a cross-cast between abstract faces of one library's family
        if (!f || !f->JoinFold(p, fold, foldD)) alone.push_back(&b);
    }, b.cd);
    Projections ro;
    // A STAGE (lane G option A step 2, controller ruling 2026-12-06): when p is a finish of work another projector shares (GPW's ρ̃ and
    // raw raster both finish ONE level collocation), I project the stage -- kept in my memo under its own key -- and p finishes it.
    // The stage covers every block, so nothing is projected per block here.
    if (const BasisSet::PairProjector<dcmplx>* stage=p.Stage(fold))
        ro=p.Finish(Project(*stage));
    else
    {
        for (const Block* b:alone) std::visit([&](const auto* c){ ro+=c->Project(p); }, b->cd);
        if (!fold.empty()) ro+=p.ForwardBlocks(std::move(fold))->Forward(foldD);
    }
    // THE IBZ STAR-AVERAGE, ONCE, ON THE SUM (as GetFourierDensity always did).  I hold the group; the BASIS owns how its
    // functions transform under one op, so the projector wraps ro as a field the group averages (a no-op on a delta /
    // occupation axis: today's behaviour).
    if (itsGroup) p.StarAverage(ro, *itsGroup);
    return ro;
}

// The energy contractions, MIXED-AWARE (Step 3c-2b): a same-scalar child contracts natively; a REAL
// child inside a complex run contracts through the term's real-block contract clients -- the static one
// IS a tStatic_CC<double> (same signature), the dynamic one a tDynamic_CC<double> asked for the RUN's density (V1.35), which
// the real periodic leaf consumes via its RealBlockEnergy_CD capability.
template <class T> double tBlocked_CD<T>::DM_Contract(const tStatic_CC<T>* v) const
{
    double ret=0.0;
    for (const Block& blk:itsBlocks)
        ret+=std::visit([&](const auto* b)->double
        {
            using BT=std::remove_const_t<std::remove_pointer_t<std::decay_t<decltype(b)>>>;
            if constexpr (std::is_same_v<BT,tDM_CD<T>>) return b->DM_Contract(v);
            else if constexpr (std::is_same_v<T,dcmplx>)
            {
                auto* rc=dynamic_cast<const tStatic_CC<double>*>(v);
                if (!rc) throw std::logic_error("tBlocked_CD: a real child needs the term's real-block "
                                                "contract client (tStatic_CC<double>, RealComplexPlan 3c-1)");
                return b->DM_Contract(rc);
            }
            else throw std::logic_error("tBlocked_CD: a complex child inside a real-faced run is impossible");
        }, blk.cd);
    return ret;
}

// THE FORCE TWIN of the static contraction (GeometryOptimizationPlan §13.2): every block's pullback summed -- now asked ONCE (user ruling
// 2026-11-22 "yes"): the blocks that join (FoldableBlock::JoinPullback, a leaf's (basis, spin, D)) go to the term's PullbackBlocks in one
// list, so a term whose blocks share one real-space walk does it once; a block that declines answers through its own DM_Pullback.  MIXED-AWARE
// as DM_Contract is: a REAL child inside a complex run joins the list's real part (the term's tStatic_PC<double> face, in its default).
template <class T> rvec3vec_t tBlocked_CD<T>::DM_Pullback(const tStatic_PC<T>* v, const Structure* st) const
{
    rvec3vec_t F;
    auto add=[&](const rvec3vec_t& f)
    {
        if (F.size()==0) { F=f; return; }
        if (f.size()!=F.size()) throw std::logic_error("tBlocked_CD::DM_Pullback: two blocks answered for different atom counts");
        for (size_t A=0;A<F.size();A++) F[A]+=f[A];
    };
    WeightedBlocks<T> joined;
    for (const Block& blk:itsBlocks)
        std::visit([&](const auto* b)
        {
            using BT=std::remove_const_t<std::remove_pointer_t<std::decay_t<decltype(b)>>>;
            if (const auto* fb=dynamic_cast<const FoldableBlock*>(b); fb && fb->JoinPullback(joined)) return;
            if constexpr (std::is_same_v<BT,tDM_CD<T>>) add(b->DM_Pullback(v, st));
            else if constexpr (std::is_same_v<T,dcmplx>)
            {
                auto* rv=dynamic_cast<const tStatic_PC<double>*>(v);
                if (!rv) throw std::logic_error("tBlocked_CD::DM_Pullback: a real child needs the term's real-block pullback client "
                                                "(tStatic_PC<double>, GeometryOptimizationPlan §13.2)");
                add(b->DM_Pullback(rv, st));
            }
            else throw std::logic_error("tBlocked_CD::DM_Pullback: a complex child inside a real-faced run is impossible");
        }, blk.cd);
    if (!joined.blocks.empty() || !joined.real.empty()) add(v->PullbackBlocks(joined, st));
    return F;
}

// THE VIRIAL TWIN (CellHalf_Design §5): the blocks' virial, asked once through VirialBlocks as DM_Pullback asks PullbackBlocks.
template <class T> rmat3d_t tBlocked_CD<T>::DM_Virial(const tStatic_VC<T>* v, const Structure* st) const
{
    rmat3d_t V(0,0,0, 0,0,0, 0,0,0);
    WeightedBlocks<T> joined;
    for (const Block& blk:itsBlocks)
        std::visit([&](const auto* b)
        {
            using BT=std::remove_const_t<std::remove_pointer_t<std::decay_t<decltype(b)>>>;
            if (const auto* fb=dynamic_cast<const FoldableBlock*>(b); fb && fb->JoinPullback(joined)) return;
            if constexpr (std::is_same_v<BT,tDM_CD<T>>) V+=b->DM_Virial(v, st);
            else if constexpr (std::is_same_v<T,dcmplx>)
            {
                auto* rv=dynamic_cast<const tStatic_VC<double>*>(v);
                if (!rv) throw std::logic_error("tBlocked_CD::DM_Virial: a real child needs the term's real-block virial client "
                                                "(tStatic_VC<double>, CellHalf_Design §5)");
                V+=b->DM_Virial(rv, st);
            }
            else throw std::logic_error("tBlocked_CD::DM_Virial: a complex child inside a real-faced run is impossible");
        }, blk.cd);
    if (!joined.blocks.empty() || !joined.real.empty()) V+=v->VirialBlocks(joined, st);
    return V;
}

template <class T> double tBlocked_CD<T>::DM_Contract(const tDynamic_CC<T>* v,const tDM_CD<T>* cd) const
{
    double ret=0.0;
    for (const Block& blk:itsBlocks)
        ret+=std::visit([&](const auto* b)->double
        {
            using BT=std::remove_const_t<std::remove_pointer_t<std::decay_t<decltype(b)>>>;
            if constexpr (std::is_same_v<BT,tDM_CD<T>>) return b->DM_Contract(v,cd);
            else if constexpr (std::is_same_v<T,dcmplx>)
            {
                auto* rcv=dynamic_cast<const tDynamic_CC<double>*>(v);
                if (!rcv) throw std::logic_error("tBlocked_CD: a real child needs the term's real-block "
                                                 "energy client (tDynamic_CC<double>, RealComplexPlan 3c-2b)");
                auto* rb=dynamic_cast<const RealBlockEnergy_CD*>(b);
                if (!rb) throw std::logic_error("tBlocked_CD: a real child density must carry the "
                                                "RealBlockEnergy_CD capability (PeriodicIrrepCD<double>)");
                return rb->DM_ContractE(rcv, DensityID(cd));
            }
            else throw std::logic_error("tBlocked_CD: a complex child inside a real-faced run is impossible");
        }, blk.cd);
    return ret;
}

template <class T> bool tBlocked_CD<T>::HasNoFitComponent() const
{
    if (itsBlocks.empty()) return false;
    const bool first=std::visit([](const auto* c){return c->HasNoFitComponent();}, itsBlocks.front().cd);
    for (const Block& b:itsBlocks)
        if (std::visit([](const auto* c){return c->HasNoFitComponent();}, b.cd)!=first)
            throw std::logic_error("tBlocked_CD::HasNoFitComponent: my irrep blocks disagree on whether they are rho[D] (pin 28)");
    return first;
}

template <class T> double tBlocked_CD<T>::GetTotalCharge() const
{
    double ret=0.0;
    for (const Block& b:itsBlocks) ret+=std::visit([](const auto* c){return c->GetTotalCharge();}, b.cd);
    return ret;
}


//-------------------------------------------------------------------------
//
//  SCF convergence stuff.
//
template <class T> void tBlocked_CD<T>::ReScale(double factor)
{
    if (factor==1.0) return;   // exact identity: no mutation, no version bump
    for (const Block& b:itsBlocks) std::visit([&](auto* c){c->ReScale(factor);}, b.cd);
    this->AdvanceHead();   // mutated in place -> Version() moved; keep this density the lineage head
}

// ★ WHY THIS THROWS (R2.5's remainder, closed 2026-09-09; generalized from the polarized container by
// V1.37).  `Axpy` (hence `MixIn`)/`GetChangeFrom` are BINARY operations on a hierarchy: `this` and `cd` must be the SAME
// representation -- a composite over the same blocks, in the same order -- before the algebra means
// anything, and no single-dispatch signature can express that.  (Double dispatch would move the same
// run-time check into a visitor and buy nothing.)  So the cast stays and it is the mixer's LINEAGE
// contract -- one mixer, one density family -- that the message names.  A throw rather than an assert
// because an assert is compiled out under NDEBUG, i.e. in every production run and benchmark -- exactly
// where a mixer fed the wrong lineage would actually happen.  Abstract->abstract, the intended idiom.
template <class T> static const tBlocked_CD<T>& RequireBlockedPartner(const tMixableDensity<T>& cd, const char* who)
{
    const tBlocked_CD<T>* ecd=dynamic_cast<const tBlocked_CD<T>*>(&cd);
    if (!ecd)
        throw std::runtime_error(std::string(who)+": the partner density is not a COMPOSITE density.  Mixing "
            "and convergence are BINARY operations -- both operands must be the same representation before "
            "the algebra means anything -- so a mixer holding a composite (per-irrep block) density can only "
            "be handed another one.  Reaching here means a mixer was seeded from one density family and "
            "driven with another, which is a composition error, not a recoverable condition.");
    return *ecd;
}

template <class T> void tBlocked_CD<T>::Axpy(double f, const tMixableDensity<T>& cd)
{
    if (f==0.0) return;   // exact identity: no mutation, no version bump
    const tBlocked_CD& ecd=RequireBlockedPartner<T>(cd, "tBlocked_CD::Axpy");
    if (itsBlocks.size()!=ecd.itsBlocks.size())
        throw std::runtime_error("tBlocked_CD::Axpy: the two composites hold different block counts -- "
                                 "not the same irrep set (or the same imposed spin subgroup)");
    for (size_t i=0;i<itsBlocks.size();++i)
        std::visit([&](auto* mine, auto* theirs)
        {
            if constexpr (std::is_same_v<std::decay_t<decltype(mine)>,std::decay_t<decltype(theirs)>>)
                mine->Axpy(f,*theirs);
            else
                throw std::logic_error("tBlocked_CD::Axpy: the two composites' child scalars differ per block");
        }, itsBlocks[i].cd, ecd.itsBlocks[i].cd);
    this->AdvanceHead();   // mutated in place -> Version() moved; keep this density the lineage head
}

template <class T> double tBlocked_CD<T>::Dot(const tMixableDensity<T>& cd) const
{
    const tBlocked_CD& ecd=RequireBlockedPartner<T>(cd, "tBlocked_CD::Dot");
    if (itsBlocks.size()!=ecd.itsBlocks.size())
        throw std::runtime_error("tBlocked_CD::Dot: the two composites hold different block counts -- "
                                 "not the same irrep set (or the same imposed spin subgroup)");
    double ret=0;
    for (size_t i=0;i<itsBlocks.size();++i)
        ret += std::visit([&](const auto* mine, const auto* theirs) -> double
        {
            if constexpr (std::is_same_v<std::decay_t<decltype(mine)>,std::decay_t<decltype(theirs)>>)
                return mine->Dot(*theirs);
            else
                throw std::logic_error("tBlocked_CD::Dot: the two composites' child scalars differ per block");
        }, itsBlocks[i].cd, ecd.itsBlocks[i].cd);
    return ret;
}

template <class T> std::unique_ptr<tMixableDensity<T>> tBlocked_CD<T>::MakeCopy() const
{
    auto c=std::make_unique<tBlocked_CD<T>>(itsGroup);
    for (const Block& b : itsBlocks)
        std::visit([&](const auto* child)
        {
            using child_t = std::remove_cvref_t<decltype(*child)>;          // tDM_CD<U>
            auto copy=child->MakeCopy();                                     // unique_ptr<tMixableDensity<U>>
            auto* dm=dynamic_cast<child_t*>(copy.get());                     // abstract -> abstract
            if (!dm) throw std::logic_error("tBlocked_CD::MakeCopy: a block's copy is not a density-matrix density");
            copy.release();
            c->Insert(std::unique_ptr<child_t>(dm), b.qns);
        }, b.cd);
    return c;
}

template <class T> double tBlocked_CD<T>::GetChangeFrom(const tMixableDensity<T>& cd) const
{
    const tBlocked_CD& ecd=RequireBlockedPartner<T>(cd, "tBlocked_CD::GetChangeFrom");
    if (itsBlocks.size()!=ecd.itsBlocks.size())
        throw std::runtime_error("tBlocked_CD::GetChangeFrom: the two composites hold different block counts "
                                 "-- not the same irrep set (or the same imposed spin subgroup)");
    double ret=0;
    for (size_t i=0;i<itsBlocks.size();++i)
        ret += std::visit([&](const auto* mine, const auto* theirs) -> double
        {
            if constexpr (std::is_same_v<std::decay_t<decltype(mine)>,std::decay_t<decltype(theirs)>>)
                return mine->GetChangeFrom(*theirs);
            else
                throw std::logic_error("tBlocked_CD::GetChangeFrom: the two composites' child scalars differ per block");
        }, itsBlocks[i].cd, ecd.itsBlocks[i].cd);
    return ret;
}

// CP2K's measure: the LARGEST element change anywhere, so blocks (and spins) combine by max, not sum.
template <class T> double tBlocked_CD<T>::GetMaxChangeFrom(const tMixableDensity<T>& cd) const
{
    const tBlocked_CD& ecd=RequireBlockedPartner<T>(cd, "tBlocked_CD::GetMaxChangeFrom");
    if (itsBlocks.size()!=ecd.itsBlocks.size())
        throw std::runtime_error("tBlocked_CD::GetMaxChangeFrom: the two composites hold different block counts "
                                 "-- not the same irrep set (or the same imposed spin subgroup)");
    double ret=0;
    for (size_t i=0;i<itsBlocks.size();++i)
        // NanMax: a NaN block FAILS the gate, never dropped (D-NAN-SWALLOW-PROD)
        ret = NanMax(ret, std::visit([&](const auto* mine, const auto* theirs) -> double
        {
            if constexpr (std::is_same_v<std::decay_t<decltype(mine)>,std::decay_t<decltype(theirs)>>)
                return mine->GetMaxChangeFrom(*theirs);
            else
                throw std::logic_error("tBlocked_CD::GetMaxChangeFrom: the two composites' child scalars differ per block");
        }, itsBlocks[i].cd, ecd.itsBlocks[i].cd));
    return ret;
}

// Cross-cast a block to the distance face; a block that is not one is a density kind this measure was never built for.
template <class U> static double BlockSquaredDistance(const tDM_CD<U>& mine, const tDM_CD<U>& theirs)
{
    const auto* d=dynamic_cast<const tDensityMatrixDistance<U>*>(&mine);
    if (!d) throw std::logic_error("tBlocked_CD::SquaredDistanceTo: a density block has no S-metric distance");
    return d->SquaredDistanceTo(theirs);
}

// Block-diagonal D and S: the blocks' (and spins') squares add.
template <class T> double tBlocked_CD<T>::SquaredDistanceTo(const tMixableDensity<T>& cd) const
{
    const tBlocked_CD& ecd=RequireBlockedPartner<T>(cd, "tBlocked_CD::SquaredDistanceTo");
    if (itsBlocks.size()!=ecd.itsBlocks.size())
        throw std::runtime_error("tBlocked_CD::SquaredDistanceTo: the two composites hold different block counts "
                                 "-- not the same irrep set (or the same imposed spin subgroup)");
    double ret=0;
    for (size_t i=0;i<itsBlocks.size();++i)
        ret += std::visit([&](const auto* mine, const auto* theirs) -> double
        {
            if constexpr (std::is_same_v<std::decay_t<decltype(mine)>,std::decay_t<decltype(theirs)>>)
                return BlockSquaredDistance(*mine, *theirs);
            else
                throw std::logic_error("tBlocked_CD::SquaredDistanceTo: the two composites' child scalars differ per block");
        }, itsBlocks[i].cd, ecd.itsBlocks[i].cd);
    return ret;
}

//-------------------------------------------------------------------------
//
//  Real space function stuff.
//
template <class T> double tBlocked_CD<T>::operator()(const rvec3_t& r) const
{
    double ret=0.0;
    for (const Block& b:itsBlocks) ret+=std::visit([&](const auto* c){return c->operator()(r);}, b.cd);
    return ret;
}

// The batch op(): the pointwise op() above (every block at one point), threaded over the points -- bit-identical to it.  Points OUTER,
// blocks inner, as pointwise: block-outer (each block's own batch over all points) ran 1.7x slower serial on GPW NaF (lane G 2026-12-01).
template <class T> rvec_t tBlocked_CD<T>::operator()(const rvec3vec_t& rs) const
{
    rvec_t ret(rs.size());
#ifdef QCHEM_OPENMP
    #pragma omp parallel for schedule(dynamic, 256) num_threads(qchem::InnerThreads())
#endif
    for (size_t q=0; q<rs.size(); q++) ret[q]=(*this)(rs[q]);
    return ret;
}

template <class T> rvec3_t tBlocked_CD<T>::Gradient  (const rvec3_t& r) const
{
    // No UT coverage
    rvec3_t ret(0,0,0);
    for (const Block& b:itsBlocks) ret+=std::visit([&](const auto* c){return c->Gradient(r);}, b.cd);
    return ret;
}

template class Blocked_HFSystem<tBlocked_CD<double>>;
template class tBlocked_CD<double>;
template class tBlocked_CD<dcmplx>;

} //namespace
