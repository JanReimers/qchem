// File: BasisSet/Gaussian/Evaluators/Internal/Imp/UniqueQuartets.C
module qchem.BasisSet.Gaussian.Internal.UniqueQuartets;
import std.compat;
import qchem.Blaze;

namespace qchem::BasisSet::Gaussian
{
// THE PAIR ORDER: pairs of contractions are ranked by their pair of groups first, then by themselves.  A stored quartet is one whose bra pair ranks no higher
// than its ket pair.  So a group quartet with bra group pair < ket group pair holds only stored members, one with > holds none, and Tasks() covers every
// stored quartet once: no group quartet is computed in both orientations.
UniqueQuartets::UniqueQuartets(Ranges contractions, Ranges groups) : itsContractions(std::move(contractions)), itsGroups(std::move(groups))
{
    const size_t nS=itsContractions.size(), nP=nS*(nS+1)/2;
    for (size_t k=0;k<nS;k++)
        for (size_t f=itsContractions[k].first;f<itsContractions[k].second;f++)
        {
            itsContractionOf.push_back(k);
            itsPlaceIn.push_back(f-itsContractions[k].first);
        }
    std::vector<size_t> groupOf(nS);
    for (size_t g=0;g<itsGroups.size();g++) for (size_t k=itsGroups[g].first;k<itsGroups[g].second;k++) groupOf.at(k)=g;
    std::vector<std::pair<size_t,size_t>> order;   // (group pair, pair)
    for (size_t t=0;t<nS;t++) for (size_t s=0;s<=t;s++) order.push_back({Pair(groupOf[s],groupOf[t]), Pair(s,t)});
    std::sort(order.begin(), order.end());
    itsRank.assign(nP,0);
    for (size_t r=0;r<nP;r++) itsRank[order[r].second]=r;
    itsBlockStart.assign(nP*(nP+1)/2, 0);
    size_t n=0;
    for (size_t sb=0;sb<nS;sb++) for (size_t sa=0;sa<=sb;sa++)
        for (size_t sd=0;sd<nS;sd++) for (size_t sc=0;sc<=sd;sc++)
        {
            const size_t bra=Rank(sa,sb), ket=Rank(sc,sd);
            if (ket<bra) continue;
            itsBlockStart[Pair(bra,ket)]=n;
            n+=Width(sa)*Width(sb)*Width(sc)*Width(sd);
        }
    itsValues.resize(n);
}

std::vector<UniqueQuartets::Task> UniqueQuartets::Tasks() const
{
    const size_t nG=itsGroups.size();
    std::vector<Task> tasks;
    for (size_t gb=0;gb<nG;gb++) for (size_t ga=0;ga<=gb;ga++)
        for (size_t gd=0;gd<nG;gd++) for (size_t gc=0;gc<=gd;gc++)
            if (Pair(gc,gd)>=Pair(ga,gb)) tasks.push_back({ga,gb,gc,gd});
    return tasks;
}

size_t UniqueQuartets::BlockSize(const Task& t) const
{
    size_t n=1;
    for (size_t g : {t.ga, t.gb, t.gc, t.gd}) n*=Members(g)*Width(itsGroups[g].first);
    return n;
}

void UniqueQuartets::Put(const Task& t, const double* block)
{
    const size_t ma=Members(t.ga), mb=Members(t.gb), mc=Members(t.gc), md=Members(t.gd);
    const size_t n=Width(itsGroups[t.ga].first)*Width(itsGroups[t.gb].first)*Width(itsGroups[t.gc].first)*Width(itsGroups[t.gd].first);
    size_t m=0;
    for (size_t ia=0;ia<ma;ia++) for (size_t ib=0;ib<mb;ib++) for (size_t ic=0;ic<mc;ic++) for (size_t id=0;id<md;id++,m++)
    {
        const size_t sa=itsGroups[t.ga].first+ia, sb=itsGroups[t.gb].first+ib, sc=itsGroups[t.gc].first+ic, sd=itsGroups[t.gd].first+id;
        if (sb<sa || sd<sc) continue;   // the other orientation of a same-group pair
        const size_t bra=Rank(sa,sb), ket=Rank(sc,sd);
        if (ket<bra) continue;          // only inside a group quartet whose bra and ket are the same group pair
        std::copy(block+m*n, block+(m+1)*n, &itsValues[itsBlockStart[Pair(bra,ket)]]);
    }
}

UniqueQuartets::View UniqueQuartets::At(size_t sa, size_t sb, size_t sc, size_t sd) const
{
    const bool swapBra=sa>sb, swapKet=sc>sd;
    if (swapBra) std::swap(sa,sb);
    if (swapKet) std::swap(sc,sd);
    size_t bra=Rank(sa,sb), ket=Rank(sc,sd);
    const bool swapPairs=bra>ket;
    if (swapPairs) { std::swap(bra,ket); std::swap(sa,sc); std::swap(sb,sd); }
    View v;
    v.values=&itsValues[itsBlockStart[Pair(bra,ket)]];
    v.dd=1; v.dc=Width(sd); v.db=v.dc*Width(sc); v.da=v.db*Width(sb);   // the stored order; then the swaps are undone
    if (swapPairs) { std::swap(v.da,v.dc); std::swap(v.db,v.dd); }
    if (swapBra)   std::swap(v.da,v.db);
    if (swapKet)   std::swap(v.dc,v.dd);
    return v;
}

double UniqueQuartets::operator()(size_t a, size_t b, size_t c, size_t d) const
{
    const View v=At(itsContractionOf[a], itsContractionOf[b], itsContractionOf[c], itsContractionOf[d]);
    return v.values[itsPlaceIn[a]*v.da+itsPlaceIn[b]*v.db+itsPlaceIn[c]*v.dc+itsPlaceIn[d]*v.dd];
}

// Both tables look a block up once for its four contractions, not once for each number.
ERI4 UniqueQuartets::Direct() const
{
    const size_t N=itsContractionOf.size(), nS=itsContractions.size();
    ERI4 J(N,N);
    for (size_t a=0;a<N;a++) for (size_t b=a;b<N;b++)
    {
        rsmat_t& Jab=J(a,b);
        for (size_t sc=0;sc<nS;sc++) for (size_t sd=sc;sd<nS;sd++)
        {
            const View v=At(itsContractionOf[a], itsContractionOf[b], sc, sd);
            const double* ab=v.values+itsPlaceIn[a]*v.da+itsPlaceIn[b]*v.db;
            const size_t c0=itsContractions[sc].first, d0=itsContractions[sd].first;
            for (size_t c=0;c<Width(sc);c++) for (size_t d=(sc==sd ? c : 0);d<Width(sd);d++) Jab(c0+c,d0+d)=ab[c*v.dc+d*v.dd];
        }
    }
    return J;
}
ERI4 UniqueQuartets::Exchange() const
{
    const size_t N=itsContractionOf.size(), nS=itsContractions.size();
    ERI4 K(N,N);
    for (size_t a=0;a<N;a++) for (size_t c=a;c<N;c++)
    {
        rsmat_t& Kac=K(a,c);
        for (size_t sb=0;sb<nS;sb++) for (size_t sd=sb;sd<nS;sd++)
        {
            const View v=At(itsContractionOf[a], sb, itsContractionOf[c], sd), w=At(itsContractionOf[a], sd, itsContractionOf[c], sb);
            const double* ac=v.values+itsPlaceIn[a]*v.da+itsPlaceIn[c]*v.dc;   // (ab|cd)
            const double* ca=w.values+itsPlaceIn[a]*w.da+itsPlaceIn[c]*w.dc;   // (ad|cb)
            const size_t b0=itsContractions[sb].first, d0=itsContractions[sd].first;
            for (size_t b=0;b<Width(sb);b++) for (size_t d=(sb==sd ? b : 0);d<Width(sd);d++)
                Kac(b0+b,d0+d)=0.5*ac[b*v.db+d*v.dd]+0.5*ca[d*w.db+b*w.dd];
        }
    }
    return K;
}
} // namespace qchem::BasisSet::Gaussian
