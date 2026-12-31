// File: BasisSet/Gaussian/Evaluators/Imp/MnD_Engine.C  The McMurchie-Davidson engine: a call's lists become evaluators, and the loops run over those.
module qchem.BasisSet.Gaussian.MnD_Engine;
import std.compat;
import qchem.Blaze;
import qchem.Parallel;   // OuterFor: the metric's rows
import qchem.BasisSet.Internal.PrimitiveStore;
import qchem.BasisSet.Gaussian.Evaluators;                                 // the concepts
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Internal.Hermite;   // Hermite1::LMax
import qchem.BasisSet.Gaussian.Evaluators.PG_Spherical_MnD;

namespace qchem::BasisSet::Gaussian
{
namespace
{
using Cartesian=Evaluators::PG_Cart_MnD::NR_Evaluator;
using Spherical=Evaluators::PG_Spherical_MnD::NR_Evaluator;

//! f(evaluator type): the Cartesian one when every list of the call is Cartesian, else the transforming one, which takes both kinds.
template <class F, class... Lists> auto ForLists(F f, const Lists&... lists)
{
    const auto cartesian=[](const FunctionList& l) {return std::ranges::all_of(l.LMultiplets(), &LMultiplet::IsIdentity);};
    if ((cartesian(lists) && ...)) return f(std::type_identity<Cartesian>{});
    return f(std::type_identity<Spherical>{});
}

//! The symmetric matrix of \a kernel(evaluator, i, j).
template <class Kernel> rsmat_t ByElement(const FunctionList& a, const PairTable& pairs, Kernel kernel)
{
    return ForLists([&]<class E>(std::type_identity<E>)
    {
        const E e(a, pairs);
        rsmat_t S(e.size());
        for (auto i:e.indices()) for (auto j:e.indices(i)) S(i,j)=kernel(e,i,j);
        return S;
    }, a);
}

//! \a fill(task, scratch) over every task on \a nthreads workers, one scratch vector each.  The tasks write disjoint outputs, so the result has the same
//! bits at any thread count.  The first exception is rethrown.
template <class Task, class Fill> void RunTasks(const std::vector<Task>& tasks, int nthreads, Fill fill)
{
#ifdef QCHEM_OPENMP
    if (nthreads>1)
    {
        std::exception_ptr firstEx;
        #pragma omp parallel num_threads(nthreads)
        {
            std::vector<double> scratch;
            #pragma omp for schedule(dynamic,1)
            for (size_t i=0;i<tasks.size();i++)
            {
                try { fill(tasks[i], scratch); }
                catch (...)
                {
                    #pragma omp critical (mnd_engine_task_throw)
                    if (!firstEx) firstEx=std::current_exception();
                }
            }
        }
        if (firstEx) std::rethrow_exception(firstEx);
        return;
    }
#else
    (void)nthreads;
#endif
    std::vector<double> scratch;
    for (const Task& t : tasks) fill(t, scratch);
}

//! \brief A three-centre table, walked as triples of L-contraction groups: each group pair ga <= gb of \a aE against each group of \a cE, every member triple
//! from one call block(ga, gb, gc, out), which does the primitive integrals once for all of them.  Groups are consecutive contractions, so a member pair
//! sa <= sb visits every function pair ia <= ib once.
template <Evaluators::isLMultipletBlock_DFT_Evaluator E, class Block> PairProjection<double> ThreeCentre(const E& aE, const E& cE, Block block)
{
    const size_t Na=aE.size(), Nc=cE.size();
    PairProjection<double> s3;
    s3.dense.assign(Nc, rsmat_t(Na));
    const auto SA=aE.LMultipletRanges(), SC=cE.LMultipletRanges();
    const auto& GA=aE.LContractionGroups(); const auto& GC=cE.LContractionGroups();
    auto width=[](const std::vector<std::pair<size_t,size_t>>& S, size_t s){return S[s].second-S[s].first;};
    struct Task { size_t ga, gb, gc; };
    std::vector<Task> tasks;
    for (size_t gb=0;gb<GA.size();gb++) for (size_t ga=0;ga<=gb;ga++) for (size_t gc=0;gc<GC.size();gc++) tasks.push_back({ga,gb,gc});
    RunTasks(tasks, E::GroupBlockThreads(), [&](const Task& t, std::vector<double>& blk)
    {
        const auto [ga,gb,gc]=t;
        const size_t ma=GA[ga].second-GA[ga].first, mb=GA[gb].second-GA[gb].first, mc=GC[gc].second-GC[gc].first;
        const size_t na=width(SA,GA[ga].first), nb=width(SA,GA[gb].first), nc=width(SC,GC[gc].first), n=na*nb*nc;
        blk.resize(ma*mb*mc*n);
        block(ga, gb, gc, blk.data());
        for (size_t ia=0;ia<ma;ia++) for (size_t ib=0;ib<mb;ib++)
        {
            const size_t sa=GA[ga].first+ia, sb=GA[gb].first+ib;
            if (sb<sa) continue;   // the pair's other orientation (same group): its functions are written by (sb, sa)
            for (size_t ic=0;ic<mc;ic++)
            {
                const double* o=&blk[((ia*mb+ib)*mc+ic)*n];
                const size_t a0=SA[sa].first, b0=SA[sb].first, c0=SC[GC[gc].first+ic].first;
                for (size_t a=0;a<na;a++) for (size_t b=0;b<nb;b++)
                {
                    if (b0+b<a0+a) continue;
                    for (size_t c=0;c<nc;c++) s3.dense[c0+c](a0+a,b0+b)=o[(a*nb+b)*nc+c];
                }
            }
        }
    });
    return s3;
}

//! Contraction q of a Coulomb metric against contraction p of \a ea: \a row(a, b, value) for every function pair.
template <class Put> void CoulombBlock(const Cartesian& ea, std::pair<size_t,size_t> p, const Cartesian& eb, std::pair<size_t,size_t> q, std::vector<double>& block, Put put)
{
    const auto [a0,a1]=p;
    const auto [b0,b1]=q;
    block.resize((a1-a0)*(b1-b0));
    ea.radials[a0]->Repulsion2CBlock(*eb.radials[b0], &ea.pols[a0], a1-a0, &eb.pols[b0], b1-b0, block.data());
    for (size_t a=a0;a<a1;a++) for (size_t b=b0;b<b1;b++) put(a, b, block[(a-a0)*(b1-b0)+b-b0]*ea.ns[a]*eb.ns[b]);
}

// The Cartesian metrics go by contraction pairs and keep NO table of primitive pairs: a store keeps one entry per pair, half a gigabyte on TeF6 with a
// generated set (doc/Records/GeneratedFitBasis.md §5c).  Each row writes only its own elements: the same bits at any thread count.
rsmat_t Metric(const Cartesian& e)
{
    rsmat_t s(e.size());
    const auto ls=e.LMultipletRanges();
    qchem::OuterFor(ls.size(), [&](size_t p)
    {
        std::vector<double> block;
        for (size_t q=p;q<ls.size();q++) CoulombBlock(e, ls[p], e, ls[q], block, [&s](size_t a, size_t b, double v) {if (b>=a) s(a,b)=v;});
    });
    return s;
}
rmat_t Metric(const Cartesian& ea, const Cartesian& eb)
{
    rmat_t s(ea.size(),eb.size());
    const auto la=ea.LMultipletRanges(), lb=eb.LMultipletRanges();
    qchem::OuterFor(la.size(), [&](size_t p)
    {
        std::vector<double> block;
        for (const auto& q : lb) CoulombBlock(ea, la[p], eb, q, block, [&s](size_t a, size_t b, double v) {s(a,b)=v;});
    });
    return s;
}
rsmat_t Metric(const Spherical& e)
{
    rsmat_t s(e.size());
    for (auto i:e.indices()) for (auto j:e.indices(i)) s(i,j)=e.Repulsion2C(i,j);
    return s;
}
rmat_t Metric(const Spherical& ea, const Spherical& eb)
{
    rmat_t s(ea.size(),eb.size());
    for (auto i:ea.indices()) for (auto j:eb.indices()) s(i,j)=ea.Repulsion2C(i,eb,j);
    return s;
}
} // anonymous namespace

rsmat_t MnD_Engine::Overlap(const FunctionList& a, const PairTable& pairs) const
{
    return ByElement(a, pairs, [](const auto& e, size_t i, size_t j) {return e.Overlap(i,j);});
}
rsmat_t MnD_Engine::Kinetic(const FunctionList& a, const PairTable& pairs) const
{
    return ByElement(a, pairs, [](const auto& e, size_t i, size_t j) {return e.Grad2(i,j);});
}
rsmat_t MnD_Engine::Nuclear(const FunctionList& a, const PairTable& pairs, const Structure* nuclei) const
{
    return ByElement(a, pairs, [nuclei](const auto& e, size_t i, size_t j) {return e.Nuclear(i,j,nuclei);});
}

rsmat_t MnD_Engine::Coulomb2C(const FunctionList& f) const
{
    return ForLists([&]<class E>(std::type_identity<E>) {return Metric(E(f, MakePairTable()));}, f);
}
rmat_t MnD_Engine::Coulomb2C(const FunctionList& f, const FunctionList& g) const
{
    return ForLists([&]<class E>(std::type_identity<E>) {return Metric(E(f, MakePairTable()), E(g, MakePairTable()));}, f, g);
}

// A fit's functions belong to another owner, so their pairs go to a table that dies with the call.
PairProjection<double> MnD_Engine::Overlap3C(const FunctionList& a, const PairTable& pairs, const FunctionList& f) const
{
    return ForLists([&]<class E>(std::type_identity<E>)
    {
        const E aE(a, pairs), cE(f, MakePairTable());
        return ThreeCentre(aE, cE, [&](size_t ga, size_t gb, size_t gc, double* out) {aE.OverlapThreeCGroupBlock(ga, aE, gb, cE, gc, out);});
    }, a, f);
}
PairProjection<double> MnD_Engine::Coulomb3C(const FunctionList& a, const PairTable& pairs, const FunctionList& f) const
{
    return ForLists([&]<class E>(std::type_identity<E>)
    {
        const E aE(a, pairs), cE(f, MakePairTable());
        const auto pairΩ=aE.MakeGroupPairΩ();   // looked up here, once: the workers only read it
        return ThreeCentre(aE, cE, [&](size_t ga, size_t gb, size_t gc, double* out) {aE.RepulsionThreeCGroupBlock(pairΩ, ga, gb, cE, gc, out);});
    }, a, f);
}
EngineHandle MakeMnD_Engine() {return std::make_shared<const MnD_Engine>();}

int MnD_Engine::MaxCoulombL() const {return Evaluators::PG_Cart_MnD::Hermite1::LMax;}

} // namespace qchem::BasisSet::Gaussian
