// File: BasisSet/Gaussian/Lattice/Imp/LatticeSums.C  Which images, then the engine's integrals over them, then the phases.
module qchem.BasisSet.Gaussian.Lattice.LatticeSums;
import std.compat;
import qchem.BasisSet.Gaussian.Lattice.ImageWalk;
import qchem.Blaze;

namespace qchem::BasisSet::Gaussian
{
LatticeSums::LatticeSums(const FunctionList& functions, const LatticeIntegrals& integrals, size_t perCall)
    : itsFunctions(functions), itsIntegrals(integrals), itsPerCall(perCall), itsBounds(functions)
{
    if (perCall==0) throw std::invalid_argument("LatticeSums: a call must return at least one integral");
}
void LatticeSums::BindScreen(double eps)
{
    if (eps==itsEps) return;
    itsEps=eps;
    itsSeries.clear();
}

LatticeSums::Key LatticeSums::KeyOf(Operator op, const UnitCell& cell, const Structure* atoms)
{
    Key key{double(op)};
    for (const rvec3_t& e : {rvec3_t(1,0,0),rvec3_t(0,1,0),rvec3_t(0,0,1)})
    {
        const rvec3_t a=cell.ToCartesian(e);
        key.insert(key.end(), {a.x,a.y,a.z});
    }
    if (atoms) for (const Site& s : atoms->Sites()) key.insert(key.end(), {double(s.Z),s.R.x,s.R.y,s.R.z});
    return key;
}
const LatticeSums::Series& LatticeSums::Get(const Key& key, const std::function<Series()>& build) const
{
    std::lock_guard<std::mutex> lock(itsLock.m);   // concurrent k blocks wait for the one build they all need
    auto it=itsSeries.find(key);
    if (it==itsSeries.end()) it=itsSeries.emplace(key, std::make_shared<const Series>(build())).first;
    return *it->second;
}

class LatticeSums::Collector
{
public:
    //! \a ask(images) computes the blocks of the images' entries; \a who is asked, for a message.
    Collector(size_t perCall, std::string who, std::function<std::vector<double>(const ImageList&)> ask)
        : itsPerCall(perCall), itsWho(std::move(who)), itsAsk(std::move(ask)) {}
    //! The number of cell \a n, moved by \a R.
    unsigned Cell(const ivec3_t& n, const rvec3_t& R)
    {
        const auto [it,isNew]=itsNumber.try_emplace({n.x,n.y,n.z}, unsigned(itsSeries.cells.size()));
        if (isNew) {itsSeries.cells.push_back(n); itsWhich.offsets.push_back(R);}
        return it->second;
    }
    //! One entry more, of \a block integrals.  True when enough are waiting for a call.
    bool Add(unsigned a, unsigned b, unsigned cell, size_t block)
    {
        itsSeries.entries.push_back({a,b,cell});
        itsWhich.entries.push_back({a,b,cell});
        itsWaiting+=block;
        return itsWaiting>=itsPerCall;
    }
    void Ask()
    {
        if (itsWhich.entries.empty()) return;
        const std::vector<double> v=itsAsk(itsWhich);
        if (v.size()!=itsWaiting)
            throw std::logic_error("LatticeSums: "+itsWho+" returned "+std::to_string(v.size())+" integrals for "+std::to_string(itsWaiting));
        itsSeries.values.append_range(v);
        itsWhich.entries.clear();
        itsWaiting=0;
    }
    //! The last call, and everything collected.
    Series Finish() {Ask(); return std::move(itsSeries);}
private:
    size_t      itsPerCall, itsWaiting=0;
    std::string itsWho;
    std::function<std::vector<double>(const ImageList&)> itsAsk;
    std::map<std::array<int,3>,unsigned> itsNumber;
    ImageList   itsWhich;
    Series      itsSeries;
};

LatticeSums::Series LatticeSums::Build(Operator op, const UnitCell& cell, const Structure* nuclei) const
{
    const LatticeOneElectronIntegrals& engine=Provided(itsIntegrals.oneElectron, "LatticeSums");
    const auto& M=itsFunctions.LMultiplets();
    Collector c(itsPerCall, engine.Name(), [&](const ImageList& which)
    {
        return op==Operator::Overlap ? engine.Overlap(itsFunctions,itsFunctions,which)
             : op==Operator::Kinetic ? engine.Kinetic(itsFunctions,itsFunctions,which) : engine.Nuclear(itsFunctions,itsFunctions,which,nuclei);
    });
    for (size_t a=0;a<M.size();a++) for (size_t b=a;b<M.size();b++)
    {
        const double reach = op==Operator::Overlap ? itsBounds.Reach(SeriesKernel::Overlap,a,b,itsEps)
                           : op==Operator::Kinetic ? itsBounds.Reach(SeriesKernel::Kinetic,a,b,itsEps) : itsBounds.PrefactorReach(a,b,itsEps);
        ForEachImage(cell, itsFunctions.Centre(a)-itsFunctions.Centre(b), reach, [&](const ivec3_t& n, const rvec3_t& R)
        {
            if (c.Add(unsigned(a), unsigned(b), c.Cell(n,R), M[a].size()*M[b].size())) c.Ask();
        });
    }
    return c.Finish();
}

// The walk goes by pairs of ExponentSets: the contractions of a pair of sets reach the same images of each other and of the field, and an engine computes
// them together when they stand next to each other in the list.
LatticeSums::Series LatticeSums::BuildField(const UnitCell* cell, const Structure* atoms, const field_t& ofZ) const
{
    const LatticePseudopotentialIntegrals& engine=Provided(itsIntegrals.pseudopotential, "LatticeSums");
    const auto& M=itsFunctions.LMultiplets();
    const auto& sets=itsFunctions.Sets();
    const double lne=-std::log(itsEps);
    std::vector<Math::CartGaussian> field;
    for (KernelBounds::FieldImage& x : itsBounds.FieldImages(*atoms, ofZ, cell, itsEps)) field.push_back(std::move(x.g));
    FieldLists lists;
    Collector c(itsPerCall, engine.Name(), [&](const ImageList& which)
    {
        std::vector<double> v=engine.GaussianField(itsFunctions,itsFunctions,which,field,lists);
        lists=FieldLists{};
        return v;
    });
    std::vector<unsigned> near;
    for (size_t x=0;x<sets.NumSets();x++) for (size_t y=0;y<sets.NumSets();y++)
    {
        const auto &X=sets.Members()[x], &Y=sets.Members()[y];
        if (Y.back()<X.front()) continue;   // no pair a <= b
        const rvec3_t Ra=itsFunctions.Centre(X.front()), Rb=itsFunctions.Centre(Y.front());
        const double ea=itsBounds.MinExponent(X.front()), eb=itsBounds.MinExponent(Y.front());
        auto image=[&](const ivec3_t& n, const rvec3_t& R)
        {
            near.clear();
            for (size_t k=0;k<field.size();k++)
                if (ThreeGaussianExponent(ea, Ra, eb, Rb+R, field[k].alpha, field[k].center)<=lne) near.push_back(unsigned(k));
            if (near.empty()) return;
            const unsigned list=lists.Add(near), number=c.Cell(n,R);
            bool isFull=false;
            for (size_t a : X) for (size_t b : Y)
            {
                if (b<a) continue;
                lists.of.push_back(list);
                isFull=c.Add(unsigned(a), unsigned(b), number, M[a].size()*M[b].size());
            }
            if (isFull) c.Ask();
        };
        if (cell) ForEachImage(*cell, Ra-Rb, itsBounds.PrefactorReach(X.front(),Y.front(),itsEps), image);
        else      image(ivec3_t(0,0,0), rvec3_t(0,0,0));
    }
    return c.Finish();
}

template <class F> void LatticeSums::ForEntries(const Series& s, F f) const
{
    const auto& M=itsFunctions.LMultiplets();
    const double* v=s.values.data();
    for (const Series::Entry& e : s.entries) {f(e,v); v+=M[e.a].size()*M[e.b].size();}
}
chmat_t LatticeSums::Sum(const Series& s, const cellphase_t& phase) const
{
    const auto& M=itsFunctions.LMultiplets();
    std::vector<dcmplx> phases;
    phases.reserve(s.cells.size());
    for (const ivec3_t& n : s.cells) phases.push_back(phase(n));
    const size_t N=itsFunctions.size();
    mat_t<dcmplx> full(N,N,dcmplx(0.0));
    ForEntries(s, [&](const Series::Entry& p, const double* v)
    {
        const dcmplx f=phases[p.cell];
        for (size_t i=M[p.a].begin;i<M[p.a].end;i++) for (size_t j=M[p.b].begin;j<M[p.b].end;j++) full(i,j)+=f*(*v++);
    });
    chmat_t out(N);
    for (size_t i=0;i<N;i++)
    {
        out(i,i)=dcmplx(std::real(full(i,i)),0.0);   // real, because the images of (i,i) come in pairs n, -n
        for (size_t j=i+1;j<N;j++) out(i,j)=full(i,j);
    }
    return out;
}

chmat_t LatticeSums::Overlap(const cellphase_t& phase, const UnitCell& cell) const
{
    return Sum(Get(KeyOf(Operator::Overlap,cell,nullptr), [&]{return Build(Operator::Overlap,cell,nullptr);}), phase);
}
chmat_t LatticeSums::Kinetic(const cellphase_t& phase, const UnitCell& cell) const
{
    return Sum(Get(KeyOf(Operator::Kinetic,cell,nullptr), [&]{return Build(Operator::Kinetic,cell,nullptr);}), phase);
}
chmat_t LatticeSums::Nuclear(const cellphase_t& phase, const UnitCell& cell, const Structure* nuclei) const
{
    if (!nuclei) throw std::invalid_argument("LatticeSums::Nuclear: no nuclei");
    return Sum(Get(KeyOf(Operator::Nuclear,cell,nuclei), [&]{return Build(Operator::Nuclear,cell,nuclei);}), phase);
}
static dcmplx AtHome(const ivec3_t&) {return 1.0;}   // the phase of a finite form
chmat_t LatticeSums::Field(const cellphase_t& phase, const UnitCell& cell, const Structure* atoms, const field_t& ofZ) const
{
    if (!atoms) throw std::invalid_argument("LatticeSums::Field: no atoms");
    Key key=KeyOf(Operator::Field,cell,atoms);
    for (const Site& s : atoms->Sites())
    {
        const Math::CartGaussian g=ofZ(s.Z);
        key.insert(key.end(), {g.alpha,double(g.terms.size())});
        for (const auto& t : g.terms) key.insert(key.end(), {t.c,double(t.p.n),double(t.p.l),double(t.p.m)});
    }
    return Sum(Get(key, [&]{return BuildField(&cell,atoms,ofZ);}), phase);
}
chmat_t LatticeSums::Field(const Structure* atoms, const field_t& ofZ) const
{
    if (!atoms) throw std::invalid_argument("LatticeSums::Field: no atoms");
    return Sum(BuildField(nullptr,atoms,ofZ), AtHome);
}

//! \f$\sum_n\varphi(n)\langle a|g(\cdot-R_n)\rangle\f$ for every function of \a f.  \a images(contraction, c) gives c each image of \a g to take.
template <class Images> static cvec_t SumWith(const LatticePseudopotentialIntegrals& engine, const FunctionList& f, const Math::CartGaussian& g,
                                              const LatticeSums::cellphase_t& phase, Images images)
{
    ImageList which;
    std::vector<dcmplx> phases;
    std::map<std::array<int,3>,unsigned> number;
    for (size_t a=0;a<f.LMultiplets().size();a++) images(a, [&](const ivec3_t& n, const rvec3_t& R)
    {
        const auto [it,isNew]=number.try_emplace({n.x,n.y,n.z}, unsigned(phases.size()));
        if (isNew) {phases.push_back(phase(n)); which.offsets.push_back(R);}
        which.entries.push_back({unsigned(a),0u,it->second});
    });
    const std::vector<double> v=engine.OverlapWith(f,{g},which);
    size_t due=0, at=0;
    for (const auto& e : which.entries) due+=f.LMultiplets()[e.a].size();
    if (v.size()!=due) throw std::logic_error("LatticeSums: "+engine.Name()+" returned "+std::to_string(v.size())+" integrals for "+std::to_string(due));
    cvec_t b(f.size(), dcmplx(0.0));
    for (const auto& e : which.entries)
    {
        const LMultiplet& m=f.LMultiplets()[e.a];
        for (size_t i=m.begin;i<m.end;i++) b[i]+=phases[e.offset]*v[at++];
    }
    return b;
}
static const auto theHomeCell=[](size_t, const auto& c) {c(ivec3_t(0,0,0), rvec3_t(0,0,0));};
//! \a g as functions: one contraction for each degree of its polynomial, the coefficients as the norms.
static FunctionList AsFunctions(const Math::CartGaussian& g)
{
    std::map<int,FunctionList::Input> byDegree;
    std::map<int,std::vector<double>> c;
    for (const auto& t : g.terms)
    {
        const int l=t.p.n+t.p.l+t.p.m;
        byDegree[l].monomials.push_back(t.p);
        c[l].push_back(t.c);
    }
    std::vector<FunctionList::Input> in;
    for (auto& [l, x] : byDegree)
    {
        x.centre=g.center;
        x.exponents=rvec_t{g.alpha};
        x.coefficients=rvec_t{1.0};
        x.radialL=l;
        x.norms.resize(c[l].size());
        for (const auto& [i, v] : std::views::enumerate(c[l])) x.norms[size_t(i)]=v;
        in.push_back(std::move(x));
    }
    return FunctionList(std::move(in));
}
cvec_t LatticeSums::Overlap(const cellphase_t& phase, const UnitCell& cell, const Math::CartGaussian& g) const
{
    return SumWith(Provided(itsIntegrals.pseudopotential, "LatticeSums"), itsFunctions, g, phase, [&](size_t a, const auto& c)
    {
        ForEachImage(cell, itsFunctions.Centre(a)-g.center, itsBounds.Reach(a,g,itsEps), c);
    });
}
cvec_t LatticeSums::Overlap(const Math::CartGaussian& g) const
{
    return SumWith(Provided(itsIntegrals.pseudopotential, "LatticeSums"), itsFunctions, g, AtHome, theHomeCell);
}
static dcmplx Total(const cvec_t& b)
{
    dcmplx s(0.0);
    for (const dcmplx& x : b) s+=x;
    return s;
}
dcmplx LatticeSums::Overlap(const cellphase_t& phase, const UnitCell& cell, const Math::CartGaussian& g, const Math::CartGaussian& h) const
{
    const double reach=ReachOf(g,h,itsEps);
    return Total(SumWith(Provided(itsIntegrals.pseudopotential, "LatticeSums"), AsFunctions(g), h, phase,
                         [&](size_t, const auto& c) {ForEachImage(cell, g.center-h.center, reach, c);}));
}
double LatticeSums::Overlap(const Math::CartGaussian& g, const Math::CartGaussian& h) const
{
    return std::real(Total(SumWith(Provided(itsIntegrals.pseudopotential, "LatticeSums"), AsFunctions(g), h, AtHome, theHomeCell)));
}
double LatticeSums::OverlapTrace(const PairWeights& w, const UnitCell& cell) const
{
    if (w.NumFunctions()!=itsFunctions.size())
        throw std::invalid_argument("LatticeSums::OverlapTrace: pair weights on "+std::to_string(w.NumFunctions())+" functions for "+std::to_string(itsFunctions.size()));
    const Series& s=Get(KeyOf(Operator::Overlap,cell,nullptr), [&]{return Build(Operator::Overlap,cell,nullptr);});
    const auto& M=itsFunctions.LMultiplets();
    std::vector<double> W;
    double tr=0.0;
    ForEntries(s, [&](const Series::Entry& p, const double* v)
    {
        const size_t i0=M[p.a].begin, ni=M[p.a].size(), j0=M[p.b].begin, nj=M[p.b].size();
        W.resize(ni*nj);
        w.Fill(i0, ni, j0, nj, s.cells[p.cell], W.data());
        double t=0.0;
        for (size_t i=0;i<ni;i++) for (size_t j=0;j<nj;j++) if (j0+j>=i0+i) t+=(i0+i==j0+j ? 1.0 : 2.0)*W[i*nj+j]*v[i*nj+j];
        tr+=t;
    });
    return tr;
}
} // namespace qchem::BasisSet::Gaussian
