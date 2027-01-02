// File: BasisSet/Gaussian/Evaluators/Imp/MnD_Engine.C  The McMurchie-Davidson engine: a call's lists become evaluators, and the loops run over those.
module qchem.BasisSet.Gaussian.MnD_Engine;
import std.compat;
import qchem.Blaze;
import qchem.Parallel;   // OuterFor: the metric's rows.  InnerThreads: the point charges' chunks
import qchem.BasisSet.Internal.PrimitiveStore;
import qchem.BasisSet.Internal.ERI4;
import qchem.BasisSet.Gaussian.Evaluators;                                 // the concepts
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Internal.Hermite;   // Hermite1::LMax
import qchem.BasisSet.Gaussian.Evaluators.PG_Spherical_MnD;
import qchem.BasisSet.Gaussian.Lattice.GPWTolerances;   // SeriesKernel

namespace qchem::BasisSet::Gaussian
{
namespace
{
using Cartesian=Evaluators::PG_Cart_MnD::NR_Evaluator;
using Spherical=Evaluators::PG_Spherical_MnD::NR_Evaluator;

bool IsCartesian(const FunctionList& l) {return std::ranges::all_of(l.LMultiplets(), &LMultiplet::IsIdentity);}
//! The Cartesian evaluator of \a a, for what only that one can do.  THROWS when \a a is not Cartesian.
Cartesian CartesianOnly(const FunctionList& a, const PairTable& pairs, const char* what)
{
    if (!IsCartesian(a)) throw std::invalid_argument(std::string("McMurchie-Davidson engine: ")+what+" takes Cartesian functions only");
    return Cartesian(a, pairs);
}
Cartesian ToDifferentiate(const FunctionList& a) {return CartesianOnly(a, MakePairTable(), "a derivative");}

//! f(evaluator type): the Cartesian one when every list of the call is Cartesian, else the transforming one, which takes both kinds.
template <class F, class... Lists> auto ForLists(F f, const Lists&... lists)
{
    if ((IsCartesian(lists) && ...)) return f(std::type_identity<Cartesian>{});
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

//! Every (a|b) of group \a ga of \a ea against group \a gb of \a eb: \a put(a, b, value).
template <Evaluators::isLMultipletBlock_DFT_Evaluator E, class Put> void CoulombBlock(const E& ea, size_t ga, const E& eb, size_t gb, Put put)
{
    const auto SA=ea.LMultipletRanges(), SB=eb.LMultipletRanges();
    const auto [a0,a1]=ea.LContractionGroups()[ga];
    const auto [b0,b1]=eb.LContractionGroups()[gb];
    std::vector<double> block((SA[a1-1].second-SA[a0].first)*(SB[b1-1].second-SB[b0].first));
    ea.RepulsionTwoCGroupBlock(ga, eb, gb, block.data());
    const double* v=block.data();
    for (size_t p=a0;p<a1;p++) for (size_t q=b0;q<b1;q++)
        for (size_t a=SA[p].first;a<SA[p].second;a++) for (size_t b=SB[q].first;b<SB[q].second;b++) put(a, b, *v++);
}

// The metrics go by pairs of L-contraction groups and keep NO table of primitive pairs: a store keeps one entry per pair, half a gigabyte on TeF6 with a
// generated set (doc/Records/GeneratedFitBasis.md §5c).  Each group pair writes only its own elements: the same bits at any thread count.
template <class E> rsmat_t Metric(const E& e)
{
    rsmat_t s(e.size());
    std::vector<std::pair<size_t,size_t>> pairs;
    for (size_t p=0;p<e.LContractionGroups().size();p++) for (size_t q=p;q<e.LContractionGroups().size();q++) pairs.push_back({p,q});
    qchem::OuterFor(pairs.size(), [&](size_t k)
    {
        CoulombBlock(e, pairs[k].first, e, pairs[k].second, [&s](size_t a, size_t b, double v) {if (b>=a) s(a,b)=v;});
    });
    return s;
}
template <class E> rmat_t Metric(const E& ea, const E& eb)
{
    rmat_t s(ea.size(),eb.size());
    const size_t na=ea.LContractionGroups().size(), nb=eb.LContractionGroups().size();
    qchem::OuterFor(na*nb, [&](size_t k) {CoulombBlock(ea, k/nb, eb, k%nb, [&s](size_t a, size_t b, double v) {s(a,b)=v;});});
    return s;
}

//! The table of quartets (a a'|b b'), a group quartet at a time: \f$J(a,a')_{bb'}\f$.  One task per bra group pair writes only its own J(a,a').
template <Evaluators::isLMultipletBlock_HF_Evaluator E> ERI4 DirectTable(const E& aE, const E& cE)
{
    ERI4 J(aE.size(),cE.size());
    const auto SA=aE.LMultipletRanges(), SC=cE.LMultipletRanges();
    const auto& GA=aE.LContractionGroups(); const auto& GC=cE.LContractionGroups();
    const auto abΩ=aE.MakeGroupPairΩ(aE,aE), cdΩ=aE.MakeGroupPairΩ(cE,cE);   // looked up here, once: the workers only read them
    std::vector<std::pair<size_t,size_t>> tasks;
    for (size_t ga=0;ga<GA.size();ga++) for (size_t gb=ga;gb<GA.size();gb++) tasks.push_back({ga,gb});
    RunTasks(tasks, E::GroupBlockThreads(), [&](const std::pair<size_t,size_t>& t, std::vector<double>& blk)
    {
        const auto [ga,gb]=t;
        for (size_t gc=0;gc<GC.size();gc++) for (size_t gd=gc;gd<GC.size();gd++)
        {
            const size_t ma=GA[ga].second-GA[ga].first, mb=GA[gb].second-GA[gb].first, mc=GC[gc].second-GC[gc].first, md=GC[gd].second-GC[gd].first;
            const size_t na=SA[GA[ga].first].second-SA[GA[ga].first].first, nb=SA[GA[gb].first].second-SA[GA[gb].first].first;
            const size_t nc=SC[GC[gc].first].second-SC[GC[gc].first].first, nd=SC[GC[gd].first].second-SC[GC[gd].first].first;
            const size_t n=na*nb*nc*nd;
            blk.resize(ma*mb*mc*md*n);
            aE.FourCGroupBlock(abΩ[ga*GA.size()+gb], ga, aE, gb, cE, gc, cE, gd, cdΩ[gc*GC.size()+gd], blk.data());
            size_t m=0;
            for (size_t ia=0;ia<ma;ia++) for (size_t ib=0;ib<mb;ib++) for (size_t ic=0;ic<mc;ic++) for (size_t id=0;id<md;id++,m++)
            {
                const size_t sa=GA[ga].first+ia, sb=GA[gb].first+ib, sc=GC[gc].first+ic, sd=GC[gd].first+id;
                if (sb<sa || sd<sc) continue;
                const size_t a0=SA[sa].first, b0=SA[sb].first, c0=SC[sc].first, d0=SC[sd].first;
                const double* o=&blk[m*n];
                for (size_t a=0;a<na;a++) for (size_t b=0;b<nb;b++)
                {
                    if (b0+b<a0+a) continue;
                    rsmat_t& Jab=J(a0+a,b0+b);
                    for (size_t c=0;c<nc;c++) for (size_t d=0;d<nd;d++)
                        if (d0+d>=c0+c) Jab(c0+c,d0+d)=o[((a*nb+b)*nc+c)*nd+d];
                }
            }
        }
    });
    return J;
}

//! The table of quartets (a b|a' b'): \f$K(a,a')_{bb'}\f$, each entry the mean of the two orders of b and b'.  One task per group pair ga <= gc writes only its
//! own K(a,a'), and in it the halves are added in one order: the same bits at any thread count.
template <Evaluators::isLMultipletBlock_HF_Evaluator E> ERI4 ExchangeTable(const E& aE, const E& bE)
{
    ERI4 K(aE.size(),bE.size());
    const auto SA=aE.LMultipletRanges(), SB=bE.LMultipletRanges();
    const auto& GA=aE.LContractionGroups(); const auto& GB=bE.LContractionGroups();
    const auto abΩ=aE.MakeGroupPairΩ(aE,bE);   // looked up here, once: both the bra and the ket read it
    std::vector<std::pair<size_t,size_t>> tasks;
    for (size_t ga=0;ga<GA.size();ga++) for (size_t gc=ga;gc<GA.size();gc++) tasks.push_back({ga,gc});
    RunTasks(tasks, E::GroupBlockThreads(), [&](const std::pair<size_t,size_t>& t, std::vector<double>& gblk)
    {
        const auto [ga,gc]=t;
        for (size_t gb=0;gb<GB.size();gb++) for (size_t gd=0;gd<GB.size();gd++)
        {
            const size_t ma=GA[ga].second-GA[ga].first, mc=GA[gc].second-GA[gc].first, mb=GB[gb].second-GB[gb].first, md=GB[gd].second-GB[gd].first;
            const size_t na=SA[GA[ga].first].second-SA[GA[ga].first].first, nc=SA[GA[gc].first].second-SA[GA[gc].first].first;
            const size_t nb=SB[GB[gb].first].second-SB[GB[gb].first].first, nd=SB[GB[gd].first].second-SB[GB[gd].first].first;
            const size_t n=na*nb*nc*nd;
            gblk.resize(ma*mb*mc*md*n);
            aE.FourCGroupBlock(abΩ[ga*GB.size()+gb], ga, bE, gb, aE, gc, bE, gd, abΩ[gc*GB.size()+gd], gblk.data());
            for (size_t xa=0;xa<ma;xa++) for (size_t xb=0;xb<mb;xb++) for (size_t xc=0;xc<mc;xc++) for (size_t xd=0;xd<md;xd++)
            {
                const size_t sa=GA[ga].first+xa, sc=GA[gc].first+xc, sb=GB[gb].first+xb, sd=GB[gd].first+xd;
                if (sc<sa) continue;
                const size_t a0=SA[sa].first, c0=SA[sc].first, b0=SB[sb].first, d0=SB[sd].first;
                const double* blk=&gblk[(((xa*mb+xb)*mc+xc)*md+xd)*n];
                for (size_t a=0;a<na;a++) for (size_t c=0;c<nc;c++)
                {
                    const size_t ia=a0+a, ic=c0+c;
                    if (ic<ia) continue;
                    rsmat_t& Kac=K(ia,ic);
                    for (size_t b=0;b<nb;b++) for (size_t d=0;d<nd;d++)
                    {
                        const size_t ib=b0+b, id=d0+d;
                        const double v=blk[((a*nb+b)*nc+c)*nd+d];
                        if (ib==id)      Kac(ib,id) = v;
                        else if (ib<id)  Kac(ib,id)+= 0.5*v;
                        else             Kac(id,ib)+= 0.5*v;
                    }
                }
            }
        }
    });
    return K;
}

//! add(i, j, (ij|e^{-alpha|r-c|^2})) for every i <= j and every charge.  The Cartesian route reads one table of primitive pairs for all of them.
template <class Add> void ForCharges(const Cartesian& e, const std::vector<CentredCharge>& qs, Add add)
{
    const auto pairs=e.MakeGroupPairΩ();
    for (const auto& q : qs) e.ForRepulsionThreeC(pairs, q.center, q.alpha, [&](size_t i, size_t j, double v) {add(i,j,q.weight*v);});
}
template <class Add> void ForCharges(const Spherical& e, const std::vector<CentredCharge>& qs, Add add)
{
    for (const auto& q : qs) e.ForRepulsionThreeC(q.center, q.alpha, [&](size_t i, size_t j, double v) {add(i,j,q.weight*v);});
}

//! \brief The point charges' integrals, computed when they are applied.  The points go in fixed chunks, whatever the number of threads, and the chunks' partial
//! sums are added in order: the same bits at any thread count.
class PointCharges
{
public:
    PointCharges(Cartesian e, const rvec3vec_t& pts) : itsE(std::move(e)), itsPairs(itsE.MakeGroupPairΩ()), itsPts(pts) {}
    //! \f$\sum_{ab}D_{ab}(ab|\delta_g)\f$
    rvec_t Forward(const hmat_t<double>& D) const
    {
        if (D.rows()!=itsE.size()) throw std::invalid_argument("PointCoulomb forward: D is "+std::to_string(D.rows())+" square for "+std::to_string(itsE.size())+" functions");
        const mat_t<double> Dm(D);
        rvec_t v(itsPts.size(), 0.0);
        ForChunks([&](size_t, size_t p0, size_t p1)   // a pair a < b comes once, so it counts twice
        {
            itsE.PointCoulombPass(itsPairs, itsPts, p0, p1, [&](size_t g, size_t a, size_t b, double val) {v[g] += (a==b ? 1.0 : 2.0)*Dm(a,b)*val;});
        });
        return v;
    }
    //! \f$\sum_gq_g(ab|\delta_g)\f$
    hmat_t<double> Adjoint(const rvec_t& q) const
    {
        if (q.size()!=itsPts.size()) throw std::invalid_argument("PointCoulomb adjoint: "+std::to_string(q.size())+" charges for "+std::to_string(itsPts.size())+" points");
        const size_t n=itsE.size();
        std::vector<mat_t<double>> part(NumChunks());
        ForChunks([&](size_t c, size_t p0, size_t p1)
        {
            mat_t<double>& M=part[c];
            M=mat_t<double>(n, n, 0.0);
            itsE.PointCoulombPass(itsPairs, itsPts, p0, p1, [&](size_t g, size_t a, size_t b, double val) {if (q[g]!=0.0) M(a,b) += q[g]*val;});
        });
        hmat_t<double> V(n);
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
        {
            double s=0.0;
            for (const auto& M : part) if (M.rows()==n) s+=M(i,j);
            V(i,j)=s;
        }
        return V;
    }
private:
    size_t NumChunks() const {return std::min<size_t>(64, itsPts.size());}
    template <class F> void ForChunks(F f) const
    {
        const size_t npts=itsPts.size(), nchunk=NumChunks(), per=nchunk ? (npts+nchunk-1)/nchunk : 0;
        std::vector<size_t> chunks(nchunk);
        std::iota(chunks.begin(), chunks.end(), size_t(0));
        RunTasks(chunks, qchem::InnerThreads(), [&](size_t c, std::vector<double>&) {if (const size_t p0=c*per, p1=std::min(npts,p0+per); p0<p1) f(c,p0,p1);});
    }
    Cartesian             itsE;
    Cartesian::GroupPairΩ itsPairs;
    rvec3vec_t            itsPts;
};

template <class Pullback> rvec3vec_t SumOver(size_t n, const std::vector<size_t>& on, const Structure* sites, Pullback pullback)
{
    if (!sites) throw std::invalid_argument("McMurchie-Davidson engine: a derivative needs the structure");
    if (on.size()!=n) throw std::invalid_argument("McMurchie-Davidson engine: "+std::to_string(on.size())+" sites for "+std::to_string(n)+" Gaussians");
    rvec3vec_t F(sites->GetNumAtoms(), rvec3_t(0,0,0));
    for (size_t k=0;k<n;k++)
    {
        const rvec3vec_t f=pullback(k);
        for (size_t A=0;A<F.size();A++) F[A]+=f[A];
    }
    return F;
}
//! \a kernel(A, i, image of b's radial, b's component) for every function pair of every entry of \a which, the norms applied here.  A chunk of entries
//! writes its own blocks: the same bits at any thread count.
template <class Kernel> std::vector<double> ImageBlocks(const FunctionList& a, const FunctionList& b, const ImageList& which, Kernel kernel)
{
    const Cartesian A=CartesianOnly(a, MakePairTable(), "a lattice sum"), B=CartesianOnly(b, MakePairTable(), "a lattice sum");
    const auto &MA=a.LMultiplets(), &MB=b.LMultiplets();
    std::vector<size_t> first{0};   // of each entry's block; one past the end last
    first.reserve(which.entries.size()+1);
    for (const auto& e : which.entries)
    {
        if (e.a>=MA.size() || e.b>=MB.size() || e.offset>=which.offsets.size())
            throw std::out_of_range("McMurchie-Davidson engine: an entry of an image list names no contraction or no offset");
        first.push_back(first.back()+MA[e.a].size()*MB[e.b].size());
    }
    std::vector<double> out(first.back());
    constexpr size_t chunk=64;   // entries for one thread at a time
    std::vector<size_t> tasks;
    for (size_t t=0;t<which.entries.size();t+=chunk) tasks.push_back(t);
    RunTasks(tasks, Cartesian::GroupBlockThreads(), [&](size_t t, std::vector<double>&)
    {
        for (size_t k=t;k<std::min(t+chunk,which.entries.size());k++)
        {
            const auto& e=which.entries[k];
            const LMultiplet &ma=MA[e.a], &mb=MB[e.b];
            const auto image=B.radials[mb.begin]->AtCenter(b.Centre(e.b)+which.offsets[e.offset]);
            double* v=&out[first[k]];
            for (size_t i=ma.begin;i<ma.end;i++) for (size_t j=mb.begin;j<mb.end;j++) *v++=kernel(A,i,image,B.pols[j])*(A.ns[i]*B.ns[j]);
        }
    });
    return out;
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

std::vector<double> MnD_Engine::Overlap(const FunctionList& a, const FunctionList& b, const ImageList& which) const
{
    return ImageBlocks(a, b, which, [](const Cartesian& A, size_t i, const auto& image, const auto& pb)
    {
        const PrimitiveStore pairs;   // an image belongs to no basis set, so its pairs die with the integral
        return A.radials[i]->Overlap2C(pairs, image, A.pols[i], pb);
    });
}
std::vector<double> MnD_Engine::Kinetic(const FunctionList& a, const FunctionList& b, const ImageList& which) const
{
    return ImageBlocks(a, b, which, [](const Cartesian& A, size_t i, const auto& image, const auto& pb)
    {
        const PrimitiveStore pairs;   // an image belongs to no basis set, so its pairs die with the integral
        return A.radials[i]->Grad2(pairs, image, A.pols[i], pb);
    });
}
std::vector<double> MnD_Engine::Nuclear(const FunctionList& a, const FunctionList& b, const ImageList& which, const Structure* nuclei) const
{
    if (!nuclei) throw std::invalid_argument("McMurchie-Davidson engine: a nuclear attraction needs nuclei");
    return ImageBlocks(a, b, which, [nuclei](const Cartesian& A, size_t i, const auto& image, const auto& pb)
    {
        const PrimitiveStore pairs;   // an image belongs to no basis set, so its pairs die with the integral
        return A.radials[i]->Nuclear(pairs, image, A.pols[i], pb, nuclei);
    });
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
IntegralHandles MakeMnD_Engine() {return HandlesOf(std::make_shared<const MnD_Engine>());}

int MnD_Engine::MaxL() const {return Evaluators::PG_Cart_MnD::Hermite1::LMax;}

std::shared_ptr<const UniqueQuartets> MnD_Engine::Quartets(const FunctionList& a, const PairTable& pairs) const
{
    return ForLists([&]<class E>(std::type_identity<E>)
    {
        const E e(a, pairs);
        const auto pairΩ=e.MakeGroupPairΩ();   // looked up here, once: the workers only read it
        auto q=std::make_shared<UniqueQuartets>(e.LMultipletRanges(), e.LContractionGroups());
        RunTasks(q->Tasks(), E::GroupBlockThreads(), [&](const UniqueQuartets::Task& t, std::vector<double>& block)
        {
            block.resize(q->BlockSize(t));
            e.FourCGroupBlock(pairΩ, t.ga, t.gb, t.gc, t.gd, block.data());
            q->Put(t, block.data());
        });
        return std::shared_ptr<const UniqueQuartets>(q);
    }, a);
}
ERI4 MnD_Engine::Direct(const FunctionList& a, const FunctionList& b, const PairTable& pairs) const
{
    return ForLists([&]<class E>(std::type_identity<E>) {return DirectTable(E(a,pairs), E(b,pairs));}, a, b);
}
ERI4 MnD_Engine::Exchange(const FunctionList& a, const FunctionList& b, const PairTable& pairs) const
{
    return ForLists([&]<class E>(std::type_identity<E>) {return ExchangeTable(E(a,pairs), E(b,pairs));}, a, b);
}
ERI4Block MnD_Engine::Coulomb4C(const FunctionList& a, const PairTable& pairs, const std::vector<size_t>& columns) const
{
    return ForLists([&]<class E>(std::type_identity<E>)
    {
        const E e(a, pairs);
        const size_t m=columns.size();
        ERI4Block eri(m);
        for (size_t p=0;p<m;p++) for (size_t q=p;q<m;q++)
            for (size_t r=0;r<m;r++) for (size_t s=r;s<m;s++)
            {
                if (p*m+q > r*m+s) continue;   // (pq|rs) = (rs|pq)
                const double v=e.FourC(columns[p], e, columns[q], e, columns[r], e, columns[s]);
                eri(p,q,r,s)=eri(q,p,r,s)=eri(p,q,s,r)=eri(q,p,s,r)=v;
                eri(r,s,p,q)=eri(s,r,p,q)=eri(r,s,q,p)=eri(s,r,q,p)=v;
            }
        return eri;
    }, a);
}

// A pseudopotential's Gaussians belong to no basis, so nothing about them enters a table of pairs.
rsmat_t MnD_Engine::GaussianField(const FunctionList& a, const std::vector<Math::CartGaussian>& gs) const
{
    return ForLists([&]<class E>(std::type_identity<E>)
    {
        const E e(a, MakePairTable());
        rsmat_t V(e.size());
        for (const auto& g : gs) e.ForOperatorThreeC(g, [&V](size_t i, size_t j, double v) {V(i,j)+=v;});
        return V;
    }, a);
}
rsmat_t MnD_Engine::GaussianCharges(const FunctionList& a, const std::vector<CentredCharge>& qs) const
{
    return ForLists([&]<class E>(std::type_identity<E>)
    {
        const E e(a, MakePairTable());
        rsmat_t V(e.size());
        ForCharges(e, qs, [&V](size_t i, size_t j, double v) {V(i,j)+=v;});
        return V;
    }, a);
}
rmat_t MnD_Engine::OverlapWith(const FunctionList& a, const std::vector<Math::CartGaussian>& gs) const
{
    return ForLists([&]<class E>(std::type_identity<E>)
    {
        const E e(a, MakePairTable());
        rmat_t B(e.size(), gs.size());
        for (size_t k=0;k<gs.size();k++) for (auto i:e.indices()) B(i,k)=e.OverlapWith(i,gs[k]);
        return B;
    }, a);
}

bool MnD_Engine::CanPointCoulomb(const FunctionList& a) const {return IsCartesian(a);}
PairProjection<double> MnD_Engine::PointCoulomb(const FunctionList& a, const PairTable& pairs, const rvec3vec_t& points) const
{
    const auto charges=std::make_shared<const PointCharges>(CartesianOnly(a, pairs, "a point charge"), points);
    PairProjection<double> out;
    out.applyRaw       =[charges](const hmat_t<double>& D) {return charges->Forward(D);};
    out.applyRawAdjoint=[charges](const rvec_t& q)         {return charges->Adjoint(q);};
    return out;
}

bool MnD_Engine::CanDifferentiate(const FunctionList& a) const {return IsCartesian(a);}
rvec3vec_t MnD_Engine::OverlapPullback(const FunctionList& a, const PairWeights& w, const Structure* sites) const
{
    return ToDifferentiate(a).MolecularOneElectronPullback(SeriesKernel::Overlap, w, sites);
}
rvec3vec_t MnD_Engine::KineticPullback(const FunctionList& a, const PairWeights& w, const Structure* sites) const
{
    return ToDifferentiate(a).MolecularOneElectronPullback(SeriesKernel::Kinetic, w, sites);
}
rvec3vec_t MnD_Engine::NuclearPullback(const FunctionList& a, const PairWeights& w, const Structure* sites) const
{
    return ToDifferentiate(a).MolecularNuclearPullback(w, sites);
}
rvec3vec_t MnD_Engine::Coulomb2CPullback(const FunctionList& f, const rsmat_t& w, const Structure* sites) const
{
    return ToDifferentiate(f).RepulsionTwoCPullback(w, sites);
}
rvec3vec_t MnD_Engine::Coulomb3CPullback(const FunctionList& a, const FunctionList& f, const rmat_t& D, const rvec_t& c, const Structure* sites) const
{
    return ToDifferentiate(a).RepulsionThreeCPullback(ToDifferentiate(f), D, c, sites);
}
namespace
{
//! The evaluator takes the shorter 8-fold walk when both sides are one object, so a list against itself must be one.
rvec3vec_t FourCentrePullback(const FunctionList& a, const FunctionList& b, const rsmat_t& Da, const rsmat_t& Db, bool exchange, const Structure* sites)
{
    const Cartesian eA=ToDifferentiate(a);
    const bool isAgainstItself = a.SameFunctions(b) && a.Offset()==b.Offset();
    if (isAgainstItself) return eA.ERI4Pullback(eA, Da, Db, exchange, sites);
    return eA.ERI4Pullback(ToDifferentiate(b), Da, Db, exchange, sites);
}
} // anonymous namespace
rvec3vec_t MnD_Engine::DirectPullback(const FunctionList& a, const FunctionList& b, const rsmat_t& Da, const rsmat_t& Db, const Structure* sites) const
{
    return FourCentrePullback(a, b, Da, Db, false, sites);
}
rvec3vec_t MnD_Engine::ExchangePullback(const FunctionList& a, const FunctionList& b, const rsmat_t& Da, const rsmat_t& Db, const Structure* sites) const
{
    return FourCentrePullback(a, b, Da, Db, true, sites);
}
rvec3vec_t MnD_Engine::GaussianFieldPullback(const FunctionList& a, const std::vector<Math::CartGaussian>& g, const std::vector<size_t>& on, const rmat_t& D, const Structure* sites) const
{
    const Cartesian e=ToDifferentiate(a);
    return SumOver(g.size(), on, sites, [&](size_t k) {return e.OperatorThreeCPullback(g[k], on[k], D, sites);});
}
rvec3vec_t MnD_Engine::GaussianChargesPullback(const FunctionList& a, const std::vector<CentredCharge>& q, const std::vector<size_t>& on, const rmat_t& D, const Structure* sites) const
{
    const Cartesian e=ToDifferentiate(a);
    return SumOver(q.size(), on, sites, [&](size_t k)
    {
        rvec3vec_t f=e.GaussianRepulsionPullback(on[k], q[k].alpha, D, sites);
        for (size_t A=0;A<f.size();A++) f[A]=q[k].weight*f[A];
        return f;
    });
}
rvec3vec_t MnD_Engine::OverlapWithPullback(const FunctionList& a, const std::vector<Math::CartGaussian>& g, const std::vector<size_t>& on, const rmat_t& w, const Structure* sites) const
{
    const bool oneWeightForEach = w.rows()==a.size() && w.columns()==g.size();
    if (!oneWeightForEach) throw std::invalid_argument("McMurchie-Davidson engine: the overlaps' weights are "+std::to_string(w.rows())+" by "+std::to_string(w.columns()));
    const Cartesian e=ToDifferentiate(a);
    return SumOver(g.size(), on, sites, [&](size_t k)
    {
        rvec_t wk(a.size());
        for (size_t i=0;i<wk.size();i++) wk[i]=w(i,k);
        return e.OverlapWithPullback(g[k], on[k], wk, sites);
    });
}

} // namespace qchem::BasisSet::Gaussian
