// File: BasisSet/Gaussian/Evaluators/PG_Spherical_MnD/Imp/Evaluator.C
module qchem.BasisSet.Gaussian.Evaluators.PG_Spherical_MnD;
import std.compat;
import qchem.Parallel;   // InnerThreads: the group-block fill's worker count

namespace qchem::BasisSet::Gaussian::Evaluators::PG_Spherical_MnD
{

// Per-component normalisation: 1/sqrt(<chi_i|chi_i>), the raw spherical self-overlap assembled from the
// Cartesian overlap of the component's monomials.
void SphData::Init(std::shared_ptr<const PrimitiveStore> store)
{
    if (!store) throw std::invalid_argument("SphData::Init: no PrimitiveStore (a host passes its parent's)");
    itsStore=std::move(store);
    ns.resize(comps.size());
    for (size_t i=0;i<comps.size();++i)
    {
        double raw = 0.0;
        for (const auto& ta : comps[i].terms)
            for (const auto& tb : comps[i].terms)
                raw += ta.c * tb.c * comps[i].radial->Overlap2C(Primitives(), *comps[i].radial, ta.p, tb.p);
        ns[i] = 1.0/sqrt(raw);
    }
    BuildLMultiplets();
}

void SphData::Init(const FunctionList& list, std::shared_ptr<const PrimitiveStore> store)
{
    if (!store) throw std::invalid_argument("SphData::Init: no PrimitiveStore");
    itsStore=std::move(store);
    ns=list.Norms();
    for (const auto& [k, m] : std::views::enumerate(list.LMultiplets()))
    {
        itsOwnRadials.push_back(std::make_shared<const Cart::GaussianRF>(
            Cart::GaussianRF::FromNormedCoeffs(m.coefficients, list.Exponents(size_t(k)), list.Centre(size_t(k)), m.radialL)));
        const size_t nm=m.monomials.size();
        for (size_t f=0;f<m.size();f++)
        {
            Component c{itsOwnRadials.back().get(), {}};
            for (size_t x=0;x<nm;x++)
                if (const double s=m.IsIdentity() ? double(f==x) : m.S[f*nm+x]; s!=0.0) c.terms.push_back({m.monomials[x], s});
            comps.push_back(std::move(c));
        }
    }
    BuildLMultiplets();
}

// The LMultiplets (runs of components on one radial), each with the degree-l monomial list in the Cartesian evaluator's order and the
// solid-harmonic matrix from the components' own expansions; then the function list, one entry per LMultiplet.
void SphData::BuildLMultiplets()
{
    itsLMultiplets.clear();
    // A new LMultiplet at every change of radial OR degree: one radial may carry several l (a contraction read with an Ls list, e.g. SP).
    auto degree=[this](size_t i)
    {
        if (comps[i].terms.empty()) throw std::logic_error("SphData: a spherical component with no Cartesian terms");
        const auto& p=comps[i].terms[0].p; return p.n+p.l+p.m;
    };
    for (size_t i=0;i<comps.size();i++)
    {
        if (itsLMultiplets.empty() || comps[i].radial!=itsLMultiplets.back().radial || degree(i)!=degree(itsLMultiplets.back().begin))
            itsLMultiplets.push_back({i,i+1,comps[i].radial,{},{}});
        else itsLMultiplets.back().end=i+1;
    }
    for (LMultipletData& L : itsLMultiplets)
    {
        const int l=degree(L.begin);
        for (int n=l;n>=0;n--) for (int m1=l-n;m1>=0;m1--) L.cart.push_back(Cart::Polarization(qchem::Math::Monomial{n,m1,l-n-m1}));
        const size_t nc=L.cart.size();
        L.S.assign((L.end-L.begin)*nc, 0.0);
        for (size_t x=L.begin;x<L.end;x++)
            for (const auto& t : comps[x].terms)
            {
                if (t.p.n+t.p.l+t.p.m!=l) throw std::logic_error("SphData: an LMultiplet's components are not of one degree");
                size_t a=0;
                while (a<nc && !(L.cart[a]==Cart::Polarization(t.p))) a++;
                if (a==nc) throw std::logic_error("SphData: a component's monomial is not in its LMultiplet's list");
                L.S[(x-L.begin)*nc+a]+=t.c;
            }
    }
    std::vector<FunctionList::Input> in;
    for (const LMultipletData& L : itsLMultiplets)
    {
        const Cart::GaussianRF& rf=*L.radial;
        FunctionList::Input x{rf.GetCenter(), rf.GetExponents(), rf.GetCoeffs(), rf.GetL(), {L.cart.begin(), L.cart.end()}, L.S, rvec_t(L.end-L.begin)};
        for (size_t i=L.begin;i<L.end;i++) x.norms[i-L.begin]=ns[i];
        in.push_back(std::move(x));
    }
    itsFunctions=FunctionList(std::move(in));
}

std::vector<std::pair<size_t,size_t>> NR_Evaluator::LMultipletRanges() const
{
    std::vector<std::pair<size_t,size_t>> r;
    for (const LMultipletData& L : itsLMultiplets) r.push_back({L.begin,L.end});
    return r;
}

int NR_Evaluator::GroupBlockThreads()
{
#ifdef QCHEM_OPENMP
    return qchem::InnerThreads();
#else
    return 1;
#endif
}

auto NR_Evaluator::MakeGroupPairΩ() const -> GroupPairΩ
{
    GroupPairΩ t(LContractionGroups().size()*(LContractionGroups().size()+1)/2);
    for (size_t gb=0;gb<LContractionGroups().size();gb++) for (size_t ga=0;ga<=gb;ga++)
        t[gb*(gb+1)/2+ga]=Cart::GaussianRF::PairTable(Primitives(), *itsLMultiplets[LContractionGroups()[ga].first].radial, *itsLMultiplets[LContractionGroups()[gb].first].radial);
    return t;
}

// The Cartesian group triple over the members' full monomial lists, then per member triple the three solid-harmonic contractions (c, then b,
// then a) and the three norms in ThreeCSum's order.
template <class Raw> void NR_Evaluator::SphGroupTriple(size_t gA,const NR_Evaluator& eB,size_t gB,const NR_Evaluator& eC,size_t gC,double* out, Raw raw) const
{
    auto members=[](const NR_Evaluator& e, size_t g)
    {
        std::vector<const LMultipletData*> m;
        for (size_t s=e.LContractionGroups().at(g).first;s<e.LContractionGroups().at(g).second;s++) m.push_back(&e.itsLMultiplets[s]);
        return m;
    };
    const auto MA=members(*this,gA), MB=members(eB,gB), MC=members(eC,gC);
    std::vector<const Cart::GaussianRF*> ra, rb, rc;
    for (auto* x : MA) ra.push_back(x->radial);
    for (auto* x : MB) rb.push_back(x->radial);
    for (auto* x : MC) rc.push_back(x->radial);
    const LMultipletData &A=*MA[0], &B=*MB[0], &C=*MC[0];
    const size_t ca=A.cart.size(), cb=B.cart.size(), cc=C.cart.size(), nCart=ca*cb*cc;
    const size_t ha=A.end-A.begin, hb=B.end-B.begin, hc=C.end-C.begin, n=ha*hb*hc;
    const size_t ma=MA.size(), mb=MB.size(), mc=MC.size();
    std::vector<double> T(ma*mb*mc*nCart);
    raw(ra.data(),ma, rb.data(),mb, rc.data(),mc, A.cart.data(),ca, B.cart.data(),cb, C.cart.data(),cc, T.data());
    std::vector<double> U1(ca*cb*hc), U2(ca*hb*hc);
    for (size_t ia=0;ia<ma;ia++) for (size_t ib=0;ib<mb;ib++) for (size_t ic=0;ic<mc;ic++)
    {
        const size_t m=(ia*mb+ib)*mc+ic;
        const double* t=&T[m*nCart];
        std::fill(U1.begin(),U1.end(),0.0); std::fill(U2.begin(),U2.end(),0.0);
        for (size_t a=0;a<ca;a++) for (size_t b=0;b<cb;b++) for (size_t z=0;z<hc;z++)
        {   double s=0.0; for (size_t c=0;c<cc;c++) s+=C.S[z*cc+c]*t[(a*cb+b)*cc+c]; U1[(a*cb+b)*hc+z]=s; }
        for (size_t a=0;a<ca;a++) for (size_t y=0;y<hb;y++) for (size_t z=0;z<hc;z++)
        {   double s=0.0; for (size_t b=0;b<cb;b++) s+=B.S[y*cb+b]*U1[(a*cb+b)*hc+z]; U2[(a*hb+y)*hc+z]=s; }
        double* o=&out[m*n];
        for (size_t x=0;x<ha;x++) for (size_t y=0;y<hb;y++) for (size_t z=0;z<hc;z++)
        {
            double s=0.0; for (size_t a=0;a<ca;a++) s+=A.S[x*ca+a]*U2[(a*hb+y)*hc+z];
            o[(x*hb+y)*hc+z]=s*ns[MA[ia]->begin+x]*eB.ns[MB[ib]->begin+y]*eC.ns[MC[ic]->begin+z];
        }
    }
}

void NR_Evaluator::RepulsionThreeCGroupBlock(size_t gA,const NR_Evaluator& eB,size_t gB,const NR_Evaluator& eC,size_t gC,double* out) const
{
    SphGroupTriple(gA,eB,gB,eC,gC,out,[this](auto... a){ Cart::GaussianRF::Repulsion3CGroupBlock(Primitives(), a...); });
}
void NR_Evaluator::RepulsionThreeCGroupBlock(const GroupPairΩ& t,size_t gA,size_t gB,const NR_Evaluator& eC,size_t gC,double* out) const
{
    if (gB<gA) throw std::invalid_argument("PG_Spherical_MnD::RepulsionThreeCGroupBlock(table): a group pair out of order");
    const Cart::PrimitivePairTable& ab=t.at(gB*(gB+1)/2+gA);
    SphGroupTriple(gA,*this,gB,eC,gC,out,[&ab](auto ra,auto ma,auto rb,auto mb,auto rc,auto mc,auto pa,auto na,auto pb,auto nb,auto pc,auto nc,double* T)
                   { Cart::GaussianRF::Repulsion3CGroupBlock(ra,ma,rb,mb,rc,mc,pa,na,pb,nb,pc,nc,ab,T); });
}
void NR_Evaluator::OverlapThreeCGroupBlock(size_t gA,const NR_Evaluator& eB,size_t gB,const NR_Evaluator& eC,size_t gC,double* out) const
{
    SphGroupTriple(gA,eB,gB,eC,gC,out,[](auto... a){ Cart::GaussianRF::Overlap3CGroupBlock(a...); });
}

auto NR_Evaluator::GroupMembers(const NR_Evaluator& e, size_t g) -> std::vector<const LMultipletData*>
{
    if (g>=e.LContractionGroups().size())
        throw std::out_of_range("PG_Spherical_MnD group block: group "+std::to_string(g)+" of "+std::to_string(e.LContractionGroups().size()));
    std::vector<const LMultipletData*> m;
    for (size_t s=e.LContractionGroups()[g].first;s<e.LContractionGroups()[g].second;s++) m.push_back(&e.itsLMultiplets[s]);
    return m;
}

void NR_Evaluator::RepulsionTwoCGroupBlock(size_t gA,const NR_Evaluator& eB,size_t gB,double* out) const
{
    const auto MA=GroupMembers(*this,gA), MB=GroupMembers(eB,gB);
    std::vector<const Cart::GaussianRF*> ra, rb;
    for (auto* x : MA) ra.push_back(x->radial);
    for (auto* x : MB) rb.push_back(x->radial);
    const LMultipletData &A=*MA[0], &B=*MB[0];
    const size_t ca=A.cart.size(), cb=B.cart.size(), ha=A.end-A.begin, hb=B.end-B.begin;
    std::vector<double> T(ra.size()*rb.size()*ca*cb), U(ca*hb);
    Cart::GaussianRF::Repulsion2CGroupBlock(ra.data(),ra.size(), rb.data(),rb.size(), A.cart.data(),ca, B.cart.data(),cb, T.data());
    const double* t=T.data();
    for (const LMultipletData* a : MA) for (const LMultipletData* b : MB)
    {
        for (size_t u=0;u<ca;u++) for (size_t y=0;y<hb;y++)
        {   double s=0.0; for (size_t v=0;v<cb;v++) s+=B.S[y*cb+v]*t[u*cb+v]; U[u*hb+y]=s; }
        for (size_t x=0;x<ha;x++) for (size_t y=0;y<hb;y++)
        {   double s=0.0; for (size_t u=0;u<ca;u++) s+=A.S[x*ca+u]*U[u*hb+y]; *out++=s*ns[a->begin+x]*eB.ns[b->begin+y]; }
        t+=ca*cb;
    }
}

// The Cartesian group quartet over the members' full monomial lists, then per member quartet the four solid-harmonic contractions (d, c,
// b, then a) and the four norms in FourC's order.
template <class Raw> void NR_Evaluator::SphQuartet(const std::vector<const LMultipletData*>& MA,const NR_Evaluator& eB,const std::vector<const LMultipletData*>& MB,
                                                   const NR_Evaluator& eC,const std::vector<const LMultipletData*>& MC,
                                                   const NR_Evaluator& eD,const std::vector<const LMultipletData*>& MD,double* out, Raw raw) const
{
    std::vector<const Cart::GaussianRF*> ra, rb, rc, rd;
    for (auto* x : MA) ra.push_back(x->radial);
    for (auto* x : MB) rb.push_back(x->radial);
    for (auto* x : MC) rc.push_back(x->radial);
    for (auto* x : MD) rd.push_back(x->radial);
    const LMultipletData &A=*MA[0], &B=*MB[0], &C=*MC[0], &D=*MD[0];
    const size_t ca=A.cart.size(), cb=B.cart.size(), cc=C.cart.size(), cd=D.cart.size(), nCart=ca*cb*cc*cd;
    const size_t ha=A.end-A.begin, hb=B.end-B.begin, hc=C.end-C.begin, hd=D.end-D.begin, n=ha*hb*hc*hd;
    const size_t ma=MA.size(), mb=MB.size(), mc=MC.size(), md=MD.size();
    std::vector<double> T(ma*mb*mc*md*nCart);
    raw(ra.data(),ma, rb.data(),mb, rc.data(),mc, rd.data(),md, A.cart.data(),ca, B.cart.data(),cb, C.cart.data(),cc, D.cart.data(),cd, T.data());
    std::vector<double> U1(ca*cb*cc*hd), U2(ca*cb*hc*hd), U3(ca*hb*hc*hd);
    for (size_t ia=0;ia<ma;ia++) for (size_t ib=0;ib<mb;ib++) for (size_t ic=0;ic<mc;ic++) for (size_t id=0;id<md;id++)
    {
        const size_t m=((ia*mb+ib)*mc+ic)*md+id;
        const double* t=&T[m*nCart];
        for (size_t abc=0;abc<ca*cb*cc;abc++) for (size_t w=0;w<hd;w++)
        {   double s=0.0; for (size_t d=0;d<cd;d++) s+=D.S[w*cd+d]*t[abc*cd+d]; U1[abc*hd+w]=s; }
        for (size_t ab=0;ab<ca*cb;ab++) for (size_t z=0;z<hc;z++) for (size_t w=0;w<hd;w++)
        {   double s=0.0; for (size_t c=0;c<cc;c++) s+=C.S[z*cc+c]*U1[(ab*cc+c)*hd+w]; U2[(ab*hc+z)*hd+w]=s; }
        for (size_t a=0;a<ca;a++) for (size_t y=0;y<hb;y++) for (size_t zw=0;zw<hc*hd;zw++)
        {   double s=0.0; for (size_t b=0;b<cb;b++) s+=B.S[y*cb+b]*U2[(a*cb+b)*hc*hd+zw]; U3[(a*hb+y)*hc*hd+zw]=s; }
        double* o=&out[m*n];
        for (size_t x=0;x<ha;x++) for (size_t y=0;y<hb;y++) for (size_t z=0;z<hc;z++) for (size_t w=0;w<hd;w++)
        {
            double s=0.0; for (size_t a=0;a<ca;a++) s+=A.S[x*ca+a]*U3[((a*hb+y)*hc+z)*hd+w];
            o[((x*hb+y)*hc+z)*hd+w]=s*(ns[MA[ia]->begin+x]*eB.ns[MB[ib]->begin+y]*eC.ns[MC[ic]->begin+z]*eD.ns[MD[id]->begin+w]);
        }
    }
}

void NR_Evaluator::FourCBlock(size_t a0,size_t na,const NR_Evaluator& eB,size_t b0,size_t nb,
                              const NR_Evaluator& eC,size_t c0,size_t nc,const NR_Evaluator& eD,size_t d0,size_t nd,double* out) const
{
    auto one=[](const NR_Evaluator& e, size_t f0, size_t nf)
    {
        for (const LMultipletData& L : e.itsLMultiplets)
            if (L.begin==f0)
            {
                if (L.end-L.begin!=nf) break;
                return std::vector<const LMultipletData*>{&L};
            }
        throw std::invalid_argument("PG_Spherical_MnD::FourCBlock: functions ["+std::to_string(f0)+", "+std::to_string(f0+nf)+") are not one LMultiplet");
    };
    SphQuartet(one(*this,a0,na), eB,one(eB,b0,nb), eC,one(eC,c0,nc), eD,one(eD,d0,nd), out,
               [this](auto... a){ Cart::GaussianRF::Repulsion4CGroupBlock(Primitives(), a...); });
}
void NR_Evaluator::FourCGroupBlock(size_t gA,const NR_Evaluator& eB,size_t gB,const NR_Evaluator& eC,size_t gC,const NR_Evaluator& eD,size_t gD,double* out) const
{
    SphQuartet(GroupMembers(*this,gA), eB,GroupMembers(eB,gB), eC,GroupMembers(eC,gC), eD,GroupMembers(eD,gD), out,
               [this](auto... a){ Cart::GaussianRF::Repulsion4CGroupBlock(Primitives(), a...); });
}
void NR_Evaluator::FourCGroupBlock(const GroupPairΩ& t,size_t gA,size_t gB,size_t gC,size_t gD,double* out) const
{
    if (gB<gA || gD<gC) throw std::invalid_argument("PG_Spherical_MnD::FourCGroupBlock(table): a group pair out of order");
    FourCGroupBlock(t.at(gB*(gB+1)/2+gA), gA,*this,gB, *this,gC, *this,gD, t.at(gD*(gD+1)/2+gC), out);
}
auto NR_Evaluator::MakeGroupPairΩ(const NR_Evaluator& eA,const NR_Evaluator& eB) const -> GroupPairΩ
{
    const size_t nA=eA.LContractionGroups().size(), nB=eB.LContractionGroups().size();
    GroupPairΩ t(nA*nB);
    for (size_t ga=0;ga<nA;ga++) for (size_t gb=0;gb<nB;gb++)
        t[ga*nB+gb]=Cart::GaussianRF::PairTable(Primitives(), *eA.itsLMultiplets[eA.LContractionGroups()[ga].first].radial,
                                                              *eB.itsLMultiplets[eB.LContractionGroups()[gb].first].radial);
    return t;
}
void NR_Evaluator::FourCGroupBlock(const Cart::PrimitivePairTable& ab,size_t gA,const NR_Evaluator& eB,size_t gB,const NR_Evaluator& eC,size_t gC,
                                   const NR_Evaluator& eD,size_t gD,const Cart::PrimitivePairTable& cd,double* out) const
{
    SphQuartet(GroupMembers(*this,gA), eB,GroupMembers(eB,gB), eC,GroupMembers(eC,gC), eD,GroupMembers(eD,gD), out,
               [&ab,&cd](auto ra,auto ma,auto rb,auto mb,auto rc,auto mc,auto rd,auto md,auto pa,auto na,auto pb,auto nb,auto pc,auto nc,auto pd,auto nd,double* T)
               { Cart::GaussianRF::Repulsion4CGroupBlock(ra,ma,rb,mb,rc,mc,rd,md,pa,na,pb,nb,pc,nc,pd,nd,ab,cd,T); });
}

// Geometry-aware cache identity: radial @ centre : monomial expansion, per component -- two geometries
// with the same spherical basis must not collide (overlap/kinetic/ERIs are all orientation-dependent).
// The "PGSph" tag keeps every key distinct from the Cartesian PG basis so the global matrix cache never
// confuses the two (the underlying primitive/Omega caches ARE shared -- that is correct/desirable).
std::string SphData::BasisSetID() const
{
    std::ostringstream os;
    os << " PGSph { ";
    for (const auto& c : comps)
    {
        // EXACT (2026-11-12): TypeID + KeyString, as PGData::BasisSetID -- never a streamed double.
        os << c.radial->TypeID() << "@" << KeyString(c.radial->GetCenter()) << ":[";
        for (const auto& t : c.terms) os << KeyString(t.c) << "*" << t.p << " ";
        os << "] ";
    }
    os << "}";
    return os.str();
}

} //namespace
