// File: BasisSet/Gaussian/Evaluators/Imp/MnD_Engine.C  The McMurchie-Davidson engine: a call's lists become evaluators, and the loops run over those.
module qchem.BasisSet.Gaussian.MnD_Engine;
import std.compat;
import qchem.Blaze;
import qchem.Diagnostics;
import qchem.Reporting;
import qchem.Parallel;   // OuterFor: the metric's rows.  InnerThreads: the point charges' chunks
import qchem.BasisSet.Internal.PrimitiveStore;
import qchem.BasisSet.Internal.ERI4;
import qchem.BasisSet.Gaussian.Evaluators;                                 // the concepts
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;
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
//! Where each entry's block begins; one past the end last.  \a nb functions stand behind number b of the second list.  THROWS on an entry that names nothing.
template <class Count> std::vector<size_t> BlockStarts(const FunctionList& a, size_t numB, Count nb, const ImageList& which)
{
    const auto& MA=a.LMultiplets();
    std::vector<size_t> first{0};
    first.reserve(which.entries.size()+1);
    for (const auto& e : which.entries)
    {
        if (e.a>=MA.size() || e.b>=numB || e.offset>=which.offsets.size())
            throw std::out_of_range("McMurchie-Davidson engine: an entry of an image list names no contraction or no offset");
        first.push_back(first.back()+MA[e.a].size()*nb(e.b));
    }
    return first;
}
//! f(k, scratch) for k = 0..n-1, in chunks of \a chunk, each on one thread.
template <class F> void InChunks(size_t n, size_t chunk, F f)
{
    std::vector<size_t> tasks;
    for (size_t t=0;t<n;t+=chunk) tasks.push_back(t);
    RunTasks(tasks, Cartesian::GroupBlockThreads(), [&](size_t t, std::vector<double>& scratch) {for (size_t k=t;k<std::min(t+chunk,n);k++) f(k,scratch);});
}
//! \a kernel(a's radial, b's radial, where the image puts it, a's components, their number, b's, their number, scratch, out) for every entry of \a which,
//! the norms applied here.  An entry writes its own block: the same bits at any thread count.
template <class Kernel> std::vector<double> ImageBlocks(const FunctionList& a, const FunctionList& b, const ImageList& which, Kernel kernel)
{
    const Cartesian A=CartesianOnly(a, MakePairTable(), "a lattice sum"), B=CartesianOnly(b, MakePairTable(), "a lattice sum");
    const auto &MA=a.LMultiplets(), &MB=b.LMultiplets();
    const std::vector<size_t> first=BlockStarts(a, MB.size(), [&MB](size_t n) {return MB[n].size();}, which);
    std::vector<double> out(first.back());
    InChunks(which.entries.size(), 64, [&](size_t k, std::vector<double>& scratch)
    {
        const auto& e=which.entries[k];
        const LMultiplet &ma=MA[e.a], &mb=MB[e.b];
        double* v=&out[first[k]];
        kernel(*A.radials[ma.begin], *B.radials[mb.begin], b.Centre(e.b)+which.offsets[e.offset], &A.pols[ma.begin], ma.size(), &B.pols[mb.begin], mb.size(),
               scratch, v);
        for (size_t i=ma.begin;i<ma.end;i++) for (size_t j=mb.begin;j<mb.end;j++) *v++ *= A.ns[i]*B.ns[j];
    });
    return out;
}
//! A Gaussian that belongs to no basis, as the kernels take it: a radial and its polynomial.
struct LooseGaussian
{
    std::unique_ptr<const Evaluators::PG_Cart_MnD::GaussianRF> radial;
    std::vector<Evaluators::PG_Cart_MnD::Polarization>         pols;
    std::vector<double>                                        c;
};
std::vector<LooseGaussian> Loose(const std::vector<Math::CartGaussian>& gs)
{
    std::vector<LooseGaussian> r;
    for (const auto& g : gs)
    {
        LooseGaussian x;
        int L=0;
        for (const auto& t : g.terms) {x.pols.emplace_back(t.p); x.c.push_back(t.c); L=std::max(L, t.p.n+t.p.l+t.p.m);}
        x.radial=std::make_unique<const Evaluators::PG_Cart_MnD::GaussianRF>(g.alpha, g.center, L);
        r.push_back(std::move(x));
    }
    return r;
}
//! Where each run of a field's entries begins; one past the end last.  A run is consecutive entries with one offset, one field list and one pair of
//! ExponentSets.  THROWS when the lists do not fit the entries or the \a numG Gaussians.
std::vector<size_t> FieldRuns(const FunctionList& a, const FunctionList& b, const ImageList& which, const FieldLists& fields, size_t numG)
{
    const auto& E=which.entries;
    const bool listsFit = fields.of.size()==E.size() && std::ranges::all_of(fields.of, [&fields](unsigned l) {return l+1<fields.first.size();})
                       && std::ranges::all_of(fields.gaussians, [numG](unsigned k) {return k<numG;});
    if (!listsFit) throw std::out_of_range("McMurchie-Davidson engine: the field lists do not fit the image list or the Gaussians");
    std::vector<size_t> runs;
    for (size_t k=0;k<E.size();k++)
    {
        const bool sameRun = k>0 && E[k].offset==E[k-1].offset && fields.of[k]==fields.of[k-1]
                          && a.Sets().SetOf(E[k].a)==a.Sets().SetOf(E[k-1].a) && b.Sets().SetOf(E[k].b)==b.Sets().SetOf(E[k-1].b);
        if (!sameRun) runs.push_back(k);
    }
    runs.push_back(E.size());
    return runs;
}
void RequireOneWeightEach(size_t weights, size_t integrals)
{
    if (weights!=integrals)
        throw std::invalid_argument("McMurchie-Davidson engine: "+std::to_string(weights)+" weights for "+std::to_string(integrals)+" lattice integrals");
}
//! The weights of one entry with the functions' norms in them.  False when all are zero.
bool WithNorms(const double* w, const double* na, size_t ni, const double* nb, size_t nj, std::vector<double>& W)
{
    W.resize(ni*nj);
    bool any=false;
    for (size_t i=0;i<ni;i++) for (size_t j=0;j<nj;j++)
    {
        const double x=w[i*nj+j];
        W[i*nj+j]=x*na[i]*nb[j];
        any = any || x!=0.0;
    }
    return any;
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

static auto TwoCentreAt(Evaluators::PG_Cart_MnD::GaussianRF::TwoCentre K)
{
    return [K](const auto& ra, const auto& rb, const rvec3_t& B, auto&&... rest) {ra.TwoCentreBlockAt(K, rb, B, rest...);};
}
std::vector<double> MnD_Engine::Overlap(const FunctionList& a, const FunctionList& b, const ImageList& which) const
{
    return ImageBlocks(a, b, which, TwoCentreAt(Evaluators::PG_Cart_MnD::GaussianRF::TwoCentre::Overlap));
}
std::vector<double> MnD_Engine::Kinetic(const FunctionList& a, const FunctionList& b, const ImageList& which) const
{
    return ImageBlocks(a, b, which, TwoCentreAt(Evaluators::PG_Cart_MnD::GaussianRF::TwoCentre::Grad2));
}
std::vector<double> MnD_Engine::Nuclear(const FunctionList& a, const FunctionList& b, const ImageList& which, const Structure* nuclei) const
{
    if (!nuclei) throw std::invalid_argument("McMurchie-Davidson engine: a nuclear attraction needs nuclei");
    return ImageBlocks(a, b, which, [nuclei](const auto& ra, const auto& rb, const rvec3_t& B, auto&&... rest) {ra.NuclearBlockAt(*nuclei, rb, B, rest...);});
}

// A run is computed together: each primitive triple's Hermite table is built once for all of its contractions.
std::vector<double> MnD_Engine::GaussianField(const FunctionList& a, const FunctionList& b, const ImageList& which, const std::vector<Math::CartGaussian>& g,
                                              const FieldLists& fields) const
{
    using Evaluators::PG_Cart_MnD::GaussianRF;
    using Evaluators::PG_Cart_MnD::Polarization;
    const Cartesian A=CartesianOnly(a, MakePairTable(), "a lattice sum"), B=CartesianOnly(b, MakePairTable(), "a lattice sum");
    const auto &MA=a.LMultiplets(), &MB=b.LMultiplets();
    const auto& E=which.entries;
    const std::vector<size_t> first=BlockStarts(a, MB.size(), [&MB](size_t n) {return MB[n].size();}, which);
    const std::vector<size_t> runs=FieldRuns(a, b, which, fields, g.size());
    const size_t numRuns=runs.size()-1;
    const std::vector<LooseGaussian> G=Loose(g);
    const bool census=qchem::Diagnostics::Enabled("collocate_census");
    std::atomic<size_t> visits{0}, builds{0}, triples{0};
    //! The contractions of one side of a run, as Overlap3CSetBlock takes them.
    struct Side
    {
        std::vector<unsigned> member;
        std::vector<const GaussianRF*> radials;
        std::vector<const Polarization*> pols;
        std::vector<size_t> n, start;
        size_t N=0;
        size_t Find(unsigned c) const {return size_t(std::ranges::find(member,c)-member.begin());}
        void Add(unsigned c, const LMultiplet& m, const Cartesian& e)
        {
            if (Find(c)<member.size()) return;
            member.push_back(c); radials.push_back(e.radials[m.begin]); pols.push_back(&e.pols[m.begin]); n.push_back(m.size()); start.push_back(N);
            N+=m.size();
        }
    };
    std::vector<double> out(first.back());
    InChunks(numRuns, 4, [&](size_t r, std::vector<double>& block)
    {
        Side sa, sb;
        for (size_t k=runs[r];k<runs[r+1];k++) {sa.Add(E[k].a, MA[E[k].a], A); sb.Add(E[k].b, MB[E[k].b], B);}
        const rvec3_t Rb=b.Centre(E[runs[r]].b)+which.offsets[E[runs[r]].offset];
        std::vector<GaussianRF> image;
        image.reserve(sb.radials.size());
        for (const GaussianRF*& x : sb.radials) {image.push_back(x->AtCenter(Rb)); x=&image.back();}
        block.assign(sa.N*sb.N, 0.0);
        for (unsigned k : fields.List(fields.of[runs[r]]))
        {
            const size_t built=GaussianRF::Overlap3CSetBlock(sa.radials.data(), sa.pols.data(), sa.n.data(), sa.radials.size(),
                                                             sb.radials.data(), sb.pols.data(), sb.n.data(), sb.radials.size(),
                                                             *G[k].radial, G[k].pols.data(), G[k].c.data(), G[k].c.size(), block.data());
            if (census) {++visits; builds+=built; triples+=sa.radials[0]->GetExponents().size()*sb.radials[0]->GetExponents().size();}
        }
        for (size_t k=runs[r];k<runs[r+1];k++)
        {
            const LMultiplet &ma=MA[E[k].a], &mb=MB[E[k].b];
            const size_t a0=sa.start[sa.Find(E[k].a)], b0=sb.start[sb.Find(E[k].b)];
            double* v=&out[first[k]];
            for (size_t i=0;i<ma.size();i++) for (size_t j=0;j<mb.size();j++) *v++=block[(a0+i)*sb.N+b0+j]*(A.ns[ma.begin+i]*B.ns[mb.begin+j]);
        }
    });
    if (census)
    {
        std::cout<<"[local-Gaussian census] "<<numRuns<<" runs of "<<E.size()<<" blocks; "<<visits.load()<<" (run, Gaussian) visits; "<<builds.load()
                 <<" Hermite3 builds for "<<triples.load()<<" primitive triples"<<std::endl;
        if (qchem::report::Depth()>0)
            qchem::report::Set("localGaussianCensus", qchem::report::json{{"runs",(long)numRuns},{"blocks",(long)E.size()},{"visits",(long)visits.load()},
                {"hermite3Builds",(long)builds.load()},{"primitiveTriples",(long)triples.load()}});
    }
    return out;
}
std::vector<double> MnD_Engine::OverlapWith(const FunctionList& a, const std::vector<Math::CartGaussian>& g, const ImageList& which) const
{
    const Cartesian A=CartesianOnly(a, MakePairTable(), "a lattice sum");
    const auto& MA=a.LMultiplets();
    const std::vector<size_t> first=BlockStarts(a, g.size(), [](size_t) {return size_t(1);}, which);
    const std::vector<LooseGaussian> G=Loose(g);
    std::vector<double> out(first.back());
    InChunks(which.entries.size(), 64, [&](size_t k, std::vector<double>& scratch)
    {
        const auto& e=which.entries[k];
        const LMultiplet& m=MA[e.a];
        const LooseGaussian& x=G[e.b];
        std::vector<double> block(m.size()*x.c.size());
        A.radials[m.begin]->TwoCentreBlockAt(Evaluators::PG_Cart_MnD::GaussianRF::TwoCentre::Overlap, *x.radial, g[e.b].center+which.offsets[e.offset],
                                             &A.pols[m.begin], m.size(), x.pols.data(), x.pols.size(), scratch, block.data());
        for (size_t i=0;i<m.size();i++)
        {
            double s=0.0;
            for (size_t t=0;t<x.c.size();t++) s+=block[i*x.c.size()+t]*x.c[t];
            out[first[k]+i]=s*A.ns[m.begin+i];
        }
    });
    return out;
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

static std::vector<rvec3_t> ImagePullback(const FunctionList& a, const FunctionList& b, const ImageList& which, const std::vector<double>& w,
                                          Evaluators::PG_Cart_MnD::GaussianRF::TwoCentre kernel)
{
    const Cartesian A=ToDifferentiate(a), B=ToDifferentiate(b);
    const auto &MA=a.LMultiplets(), &MB=b.LMultiplets();
    const std::vector<size_t> first=BlockStarts(a, MB.size(), [&MB](size_t n) {return MB[n].size();}, which);
    RequireOneWeightEach(w.size(), first.back());
    std::vector<rvec3_t> out(which.entries.size(), rvec3_t(0,0,0));
    InChunks(which.entries.size(), 64, [&](size_t k, std::vector<double>& W)
    {
        const auto& e=which.entries[k];
        const LMultiplet &ma=MA[e.a], &mb=MB[e.b];
        if (!WithNorms(&w[first[k]], &A.ns[ma.begin], ma.size(), &B.ns[mb.begin], mb.size(), W)) return;
        out[k]=A.radials[ma.begin]->KetGradient(kernel, *B.radials[mb.begin], b.Centre(e.b)+which.offsets[e.offset], &A.pols[ma.begin], ma.size(),
                                                &B.pols[mb.begin], mb.size(), W.data());
    });
    return out;
}
std::vector<rvec3_t> MnD_Engine::OverlapPullback(const FunctionList& a, const FunctionList& b, const ImageList& which, const std::vector<double>& w) const
{
    return ImagePullback(a, b, which, w, Evaluators::PG_Cart_MnD::GaussianRF::TwoCentre::Overlap);
}
std::vector<rvec3_t> MnD_Engine::KineticPullback(const FunctionList& a, const FunctionList& b, const ImageList& which, const std::vector<double>& w) const
{
    return ImagePullback(a, b, which, w, Evaluators::PG_Cart_MnD::GaussianRF::TwoCentre::Grad2);
}
std::vector<rvec3_t> MnD_Engine::OverlapWithPullback(const FunctionList& a, const std::vector<Math::CartGaussian>& g, const ImageList& which,
                                                     const std::vector<double>& w) const
{
    const Cartesian A=ToDifferentiate(a);
    const auto& MA=a.LMultiplets();
    const std::vector<size_t> first=BlockStarts(a, g.size(), [](size_t) {return size_t(1);}, which);
    RequireOneWeightEach(w.size(), first.back());
    const std::vector<LooseGaussian> G=Loose(g);
    std::vector<rvec3_t> out(which.entries.size(), rvec3_t(0,0,0));
    InChunks(which.entries.size(), 64, [&](size_t k, std::vector<double>& W)
    {
        const auto& e=which.entries[k];
        const LMultiplet& m=MA[e.a];
        const LooseGaussian& x=G[e.b];
        const size_t nt=x.c.size();
        W.resize(m.size()*nt);
        for (size_t i=0;i<m.size();i++) for (size_t t=0;t<nt;t++) W[i*nt+t]=w[first[k]+i]*A.ns[m.begin+i]*x.c[t];
        out[k]=A.radials[m.begin]->KetGradient(Evaluators::PG_Cart_MnD::GaussianRF::TwoCentre::Overlap, *x.radial, g[e.b].center+which.offsets[e.offset],
                                               &A.pols[m.begin], m.size(), x.pols.data(), nt, W.data());
    });
    return out;
}
// Each run keeps its own sums for its Gaussians, and they are added in order afterwards: the same bits at any thread count.
FieldGradients MnD_Engine::GaussianFieldPullback(const FunctionList& a, const FunctionList& b, const ImageList& which, const std::vector<Math::CartGaussian>& g,
                                                 const FieldLists& fields, const std::vector<double>& w) const
{
    using Evaluators::PG_Cart_MnD::GaussianRF;
    const Cartesian A=ToDifferentiate(a), B=ToDifferentiate(b);
    const auto &MA=a.LMultiplets(), &MB=b.LMultiplets();
    const auto& E=which.entries;
    const std::vector<size_t> first=BlockStarts(a, MB.size(), [&MB](size_t n) {return MB[n].size();}, which);
    RequireOneWeightEach(w.size(), first.back());
    const std::vector<size_t> runs=FieldRuns(a, b, which, fields, g.size());
    const size_t numRuns=runs.size()-1;
    const std::vector<LooseGaussian> G=Loose(g);
    std::vector<size_t> at{0};   // where each run's Gaussians begin in ofRun
    for (size_t r=0;r<numRuns;r++) at.push_back(at.back()+fields.List(fields.of[runs[r]]).size());
    std::vector<rvec3_t> ofRun(at.back(), rvec3_t(0,0,0));
    FieldGradients out{std::vector<rvec3_t>(E.size(),rvec3_t(0,0,0)), std::vector<rvec3_t>(E.size(),rvec3_t(0,0,0)), std::vector<rvec3_t>(g.size(),rvec3_t(0,0,0))};
    InChunks(numRuns, 4, [&](size_t r, std::vector<double>& W)
    {
        const auto list=fields.List(fields.of[runs[r]]);
        for (size_t k=runs[r];k<runs[r+1];k++)
        {
            const LMultiplet &ma=MA[E[k].a], &mb=MB[E[k].b];
            if (!WithNorms(&w[first[k]], &A.ns[ma.begin], ma.size(), &B.ns[mb.begin], mb.size(), W)) continue;
            const GaussianRF image=B.radials[mb.begin]->AtCenter(b.Centre(E[k].b)+which.offsets[E[k].offset]);
            for (size_t x=0;x<list.size();x++)
            {
                const LooseGaussian& h=G[list[x]];
                rvec3_t da, db, dg;
                h.radial->ThreeCentreGradient(GaussianRF::ThreeCentre::Overlap, *A.radials[ma.begin], image, &A.pols[ma.begin], ma.size(),
                                              &B.pols[mb.begin], mb.size(), h.pols.data(), h.c.data(), h.c.size(), W.data(), da, db, dg);
                out.a[k]+=da;
                out.b[k]+=db;
                ofRun[at[r]+x]+=dg;
            }
        }
    });
    for (size_t r=0;r<numRuns;r++)
    {
        const auto list=fields.List(fields.of[runs[r]]);
        for (size_t x=0;x<list.size();x++) out.gaussians[list[x]]+=ofRun[at[r]+x];
    }
    return out;
}

} // namespace qchem::BasisSet::Gaussian
