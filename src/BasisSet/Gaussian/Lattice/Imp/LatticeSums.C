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

struct LatticeSums::Package
{
    ImageList            which;
    std::vector<ivec3_t> cells;        //!< of which.offsets, number by number.  Both only grow from one package to the next
    size_t               integrals=0;
};
class LatticeSums::Collector
{
public:
    Collector(size_t perCall, std::function<void(const Package&)> compute) : itsPerCall(perCall), itsCompute(std::move(compute)) {}
    //! The number of cell \a n, moved by \a R.
    unsigned Cell(const ivec3_t& n, const rvec3_t& R)
    {
        const auto [it,isNew]=itsNumber.try_emplace({n.x,n.y,n.z}, unsigned(itsPackage.cells.size()));
        if (isNew) {itsPackage.cells.push_back(n); itsPackage.which.offsets.push_back(R);}
        return it->second;
    }
    //! One entry more, of \a block integrals.  True when enough are waiting for a call.
    bool Add(unsigned a, unsigned b, unsigned cell, size_t block)
    {
        itsPackage.which.entries.push_back({a,b,cell});
        itsPackage.integrals+=block;
        return itsPackage.integrals>=itsPerCall;
    }
    void Compute()
    {
        if (itsPackage.which.entries.empty()) return;
        itsCompute(itsPackage);
        itsPackage.which.entries.clear();
        itsPackage.integrals=0;
    }
private:
    size_t                               itsPerCall;
    std::function<void(const Package&)>  itsCompute;
    std::map<std::array<int,3>,unsigned> itsNumber;
    Package                              itsPackage;
};

void LatticeSums::EachPackage(Operator op, const UnitCell& cell, const std::function<void(const Package&)>& compute) const
{
    const auto& M=itsFunctions.LMultiplets();
    Collector c(itsPerCall, compute);
    for (size_t a=0;a<M.size();a++) for (size_t b=a;b<M.size();b++)
    {
        const double reach = op==Operator::Overlap ? itsBounds.Reach(SeriesKernel::Overlap,a,b,itsEps)
                           : op==Operator::Kinetic ? itsBounds.Reach(SeriesKernel::Kinetic,a,b,itsEps) : itsBounds.PrefactorReach(a,b,itsEps);
        ForEachImage(cell, itsFunctions.Centre(a)-itsFunctions.Centre(b), reach, [&](const ivec3_t& n, const rvec3_t& R)
        {
            if (c.Add(unsigned(a), unsigned(b), c.Cell(n,R), M[a].size()*M[b].size())) c.Compute();
        });
    }
    c.Compute();
}
// The walk goes by pairs of ExponentSets: the contractions of a pair of sets reach the same images of each other and of the field, and an engine computes
// them together when they stand next to each other in the list.
void LatticeSums::EachFieldPackage(const UnitCell* cell, const std::vector<Math::CartGaussian>& field,
                                   const std::function<void(const Package&, const FieldLists&)>& compute) const
{
    const auto& M=itsFunctions.LMultiplets();
    const auto& sets=itsFunctions.Sets();
    const double lne=-std::log(itsEps);
    FieldLists lists;
    Collector c(itsPerCall, [&](const Package& p) {compute(p,lists); lists=FieldLists{};});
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
            if (isFull) c.Compute();
        };
        if (cell) ForEachImage(*cell, Ra-Rb, itsBounds.PrefactorReach(X.front(),Y.front(),itsEps), image);
        else      image(ivec3_t(0,0,0), rvec3_t(0,0,0));
    }
    c.Compute();
}

static void RequireAll(size_t got, size_t due, const IntegralEngine& engine)
{
    if (got!=due) throw std::logic_error("LatticeSums: "+engine.Name()+" returned "+std::to_string(got)+" results for "+std::to_string(due));
}
LatticeSums::Series LatticeSums::Build(Operator op, const UnitCell& cell, const Structure* nuclei) const
{
    const LatticeOneElectronIntegrals& engine=Provided(itsIntegrals.oneElectron, "LatticeSums");
    Series s;
    EachPackage(op, cell, [&](const Package& p)
    {
        const std::vector<double> v = op==Operator::Overlap ? engine.Overlap(itsFunctions,itsFunctions,p.which)
                                    : op==Operator::Kinetic ? engine.Kinetic(itsFunctions,itsFunctions,p.which)
                                    :                         engine.Nuclear(itsFunctions,itsFunctions,p.which,nuclei);
        RequireAll(v.size(), p.integrals, engine);
        s.cells=p.cells;
        s.entries.append_range(p.which.entries);
        s.values.append_range(v);
    });
    return s;
}
LatticeSums::Series LatticeSums::BuildField(const UnitCell* cell, const Structure* atoms, const field_t& ofZ) const
{
    const LatticePseudopotentialIntegrals& engine=Provided(itsIntegrals.pseudopotential, "LatticeSums");
    std::vector<Math::CartGaussian> field;
    for (KernelBounds::FieldImage& x : itsBounds.FieldImages(*atoms, ofZ, cell, itsEps)) field.push_back(std::move(x.g));
    Series s;
    EachFieldPackage(cell, field, [&](const Package& p, const FieldLists& lists)
    {
        const std::vector<double> v=engine.GaussianField(itsFunctions,itsFunctions,p.which,field,lists);
        RequireAll(v.size(), p.integrals, engine);
        s.cells=p.cells;
        s.entries.append_range(p.which.entries);
        s.values.append_range(v);
    });
    return s;
}

template <class F> void LatticeSums::ForEntries(const Series& s, F f) const
{
    const auto& M=itsFunctions.LMultiplets();
    const double* v=s.values.data();
    for (const ImageList::Entry& e : s.entries) {f(e,v); v+=M[e.a].size()*M[e.b].size();}
}
chmat_t LatticeSums::Sum(const Series& s, const cellphase_t& phase) const
{
    const auto& M=itsFunctions.LMultiplets();
    std::vector<dcmplx> phases;
    phases.reserve(s.cells.size());
    for (const ivec3_t& n : s.cells) phases.push_back(phase(n));
    const size_t N=itsFunctions.size();
    mat_t<dcmplx> full(N,N,dcmplx(0.0));
    ForEntries(s, [&](const ImageList::Entry& p, const double* v)
    {
        const dcmplx f=phases[p.offset];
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

namespace
{
//! The images of one Gaussian that the contractions of a list reach.
struct GaussianImages { ImageList which; std::vector<ivec3_t> cells; };
//! \a images(contraction, c) gives c each image to take.
template <class Images> GaussianImages CollectImages(const FunctionList& f, Images images)
{
    GaussianImages r;
    std::map<std::array<int,3>,unsigned> number;
    for (size_t a=0;a<f.LMultiplets().size();a++) images(a, [&](const ivec3_t& n, const rvec3_t& R)
    {
        const auto [it,isNew]=number.try_emplace({n.x,n.y,n.z}, unsigned(r.cells.size()));
        if (isNew) {r.cells.push_back(n); r.which.offsets.push_back(R);}
        r.which.entries.push_back({unsigned(a),0u,it->second});
    });
    return r;
}
//! Those of \a g in a crystal, as far as the overlap's bound reaches.
GaussianImages ImagesOf(const Math::CartGaussian& g, const FunctionList& f, const UnitCell& cell, const KernelBounds& bounds, double eps)
{
    return CollectImages(f, [&](size_t a, const auto& c) {ForEachImage(cell, f.Centre(a)-g.center, bounds.Reach(a,g,eps), c);});
}
std::vector<dcmplx> Phases(const LatticeSums::cellphase_t& phase, const std::vector<ivec3_t>& cells)
{
    std::vector<dcmplx> r;
    for (const ivec3_t& n : cells) r.push_back(phase(n));
    return r;
}
//! \f$\sum_n\varphi(n)\langle a|g(\cdot-R_n)\rangle\f$ for every function of \a f, over \a images.
cvec_t SumWith(const LatticePseudopotentialIntegrals& engine, const FunctionList& f, const Math::CartGaussian& g, const LatticeSums::cellphase_t& phase,
               const GaussianImages& images)
{
    const std::vector<dcmplx> phases=Phases(phase, images.cells);
    const std::vector<double> v=engine.OverlapWith(f,{g},images.which);
    size_t due=0, at=0;
    for (const auto& e : images.which.entries) due+=f.LMultiplets()[e.a].size();
    RequireAll(v.size(), due, engine);
    cvec_t b(f.size(), dcmplx(0.0));
    for (const auto& e : images.which.entries)
    {
        const LMultiplet& m=f.LMultiplets()[e.a];
        for (size_t i=m.begin;i<m.end;i++) b[i]+=phases[e.offset]*v[at++];
    }
    return b;
}
}
static GaussianImages AtHomeOnly(const FunctionList& f) {return CollectImages(f, [](size_t, const auto& c) {c(ivec3_t(0,0,0), rvec3_t(0,0,0));});}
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
    return SumWith(Provided(itsIntegrals.pseudopotential, "LatticeSums"), itsFunctions, g, phase,
                   ImagesOf(g, itsFunctions, cell, itsBounds, itsEps));
}
cvec_t LatticeSums::Overlap(const Math::CartGaussian& g) const
{
    return SumWith(Provided(itsIntegrals.pseudopotential, "LatticeSums"), itsFunctions, g, AtHome, AtHomeOnly(itsFunctions));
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
    const FunctionList f=AsFunctions(g);
    return Total(SumWith(Provided(itsIntegrals.pseudopotential, "LatticeSums"), f, h, phase,
                         CollectImages(f, [&](size_t, const auto& c) {ForEachImage(cell, g.center-h.center, reach, c);})));
}
double LatticeSums::Overlap(const Math::CartGaussian& g, const Math::CartGaussian& h) const
{
    const FunctionList f=AsFunctions(g);
    return std::real(Total(SumWith(Provided(itsIntegrals.pseudopotential, "LatticeSums"), f, h, AtHome, AtHomeOnly(f))));
}
void LatticeSums::CheckWeights(const PairWeights& w, const char* who) const
{
    if (w.NumFunctions()!=itsFunctions.size())
        throw std::invalid_argument(std::string("LatticeSums::")+who+": pair weights on "+std::to_string(w.NumFunctions())+" functions for "
                                    +std::to_string(itsFunctions.size()));
}
//! The weights of one block, \a w's as they are: twice off the diagonal, none below it.
static void UpperOnly(size_t i0, size_t ni, size_t j0, size_t nj, double* W)
{
    for (size_t i=0;i<ni;i++) for (size_t j=0;j<nj;j++) W[i*nj+j]*= j0+j<i0+i ? 0.0 : i0+i==j0+j ? 1.0 : 2.0;
}
double LatticeSums::OverlapTrace(const PairWeights& w, const UnitCell& cell) const
{
    CheckWeights(w, "OverlapTrace");
    const Series& s=Get(KeyOf(Operator::Overlap,cell,nullptr), [&]{return Build(Operator::Overlap,cell,nullptr);});
    const auto& M=itsFunctions.LMultiplets();
    std::vector<double> W;
    double tr=0.0;
    ForEntries(s, [&](const ImageList::Entry& p, const double* v)
    {
        const size_t i0=M[p.a].begin, ni=M[p.a].size(), j0=M[p.b].begin, nj=M[p.b].size();
        W.resize(ni*nj);
        w.Fill(i0, ni, j0, nj, s.cells[p.offset], W.data());
        UpperOnly(i0, ni, j0, nj, W.data());
        double t=0.0;
        for (size_t k=0;k<ni*nj;k++) t+=W[k]*v[k];
        tr+=t;
    });
    return tr;
}

// THE DERIVATIVES.
std::vector<double> LatticeSums::Weights(const Package& p, const PairWeights& w) const
{
    const auto& M=itsFunctions.LMultiplets();
    std::vector<double> W(p.integrals);
    size_t at=0;
    for (const ImageList::Entry& e : p.which.entries)
    {
        const LMultiplet &a=M[e.a], &b=M[e.b];
        w.Fill(a.begin, a.size(), b.begin, b.size(), p.cells[e.offset], &W[at]);
        UpperOnly(a.begin, a.size(), b.begin, b.size(), &W[at]);
        at+=a.size()*b.size();
    }
    return W;
}
std::vector<size_t> LatticeSums::SitesOf(const Structure* sites, const char* who) const
{
    if (!sites) throw std::invalid_argument(std::string("LatticeSums::")+who+": no structure");
    std::vector<size_t> r;
    for (size_t c=0;c<itsFunctions.LMultiplets().size();c++)
    {
        const rvec3_t R=itsFunctions.Centre(c);
        std::optional<size_t> site;
        for (const auto& [A, s] : std::views::enumerate(sites->Sites())) if (const rvec3_t d=s.R-R; !site && d*d<=1e-20) site=size_t(A);
        if (!site) throw std::logic_error(std::string("LatticeSums::")+who+": contraction "+std::to_string(c)+" sits on no site of the structure");
        r.push_back(*site);
    }
    return r;
}
namespace
{
//! Gathers the derivatives of the centres, each from where it stands.
class Gatherer
{
public:
    explicit Gatherer(const Structure& sites) : itsGradient(sites.GetNumAtoms(), rvec3_t(0,0,0)) {}
    //! \a d: the derivative with respect to a centre of site \a site that stands at \a X.
    void Add(size_t site, const rvec3_t& d, const rvec3_t& X) {itsGradient[site]+=d; AddVirial(d,X);}
    //! Two centres with opposite derivatives, \a d that of the second, which stands at \a x from the first.
    void AddPair(size_t first, size_t second, const rvec3_t& d, const rvec3_t& x) {itsGradient[first]-=d; itsGradient[second]+=d; AddVirial(d,x);}
    LatticeSums::GeometryPullback Result() const
    {
        const auto& V=itsVirial;
        return {itsGradient, rmat3_t(V[0],V[1],V[2], V[3],V[4],V[5], V[6],V[7],V[8])};
    }
private:
    void AddVirial(const rvec3_t& d, const rvec3_t& X)
    {
        const std::array<double,3> dd{d.x,d.y,d.z}, xx{X.x,X.y,X.z};
        for (size_t u=0;u<3;u++) for (size_t v=0;v<3;v++) itsVirial[3*u+v]+=dd[u]*xx[v];
    }
    rvec3vec_t           itsGradient;
    std::array<double,9> itsVirial{};
};
}
LatticeSums::GeometryPullback LatticeSums::OneElectronPullback(Operator op, const PairWeights& w, const UnitCell& cell, const Structure* sites) const
{
    const char* who = op==Operator::Overlap ? "OverlapPullback" : "KineticPullback";
    CheckWeights(w, who);
    const std::vector<size_t> on=SitesOf(sites, who);
    const LatticeOneElectronGradients& engine=Provided(itsIntegrals.oneElectronGradients, "LatticeSums");
    Gatherer sum(*sites);
    EachPackage(op, cell, [&](const Package& p)
    {
        const std::vector<double>  W=Weights(p,w);
        const std::vector<rvec3_t> d = op==Operator::Overlap ? engine.OverlapPullback(itsFunctions,itsFunctions,p.which,W)
                                                             : engine.KineticPullback(itsFunctions,itsFunctions,p.which,W);
        RequireAll(d.size(), p.which.entries.size(), engine);
        for (const auto& [e, x] : std::views::zip(p.which.entries, d))
            sum.AddPair(on[e.a], on[e.b], x, itsFunctions.Centre(e.b)+p.which.offsets[e.offset]-itsFunctions.Centre(e.a));
    });
    return sum.Result();
}
LatticeSums::GeometryPullback LatticeSums::OverlapPullback(const PairWeights& w, const UnitCell& cell, const Structure* sites) const
{
    return OneElectronPullback(Operator::Overlap, w, cell, sites);
}
LatticeSums::GeometryPullback LatticeSums::KineticPullback(const PairWeights& w, const UnitCell& cell, const Structure* sites) const
{
    return OneElectronPullback(Operator::Kinetic, w, cell, sites);
}
LatticeSums::GeometryPullback LatticeSums::FieldPullback(const PairWeights& w, const UnitCell& cell, const Structure* atoms, const field_t& ofZ) const
{
    CheckWeights(w, "FieldPullback");
    const std::vector<size_t> on=SitesOf(atoms, "FieldPullback");
    const LatticePseudopotentialGradients& engine=Provided(itsIntegrals.pseudopotentialGradients, "LatticeSums");
    std::vector<Math::CartGaussian> field;
    std::vector<size_t> fieldSite;
    for (KernelBounds::FieldImage& x : itsBounds.FieldImages(*atoms, ofZ, &cell, itsEps)) {field.push_back(std::move(x.g)); fieldSite.push_back(x.site);}
    Gatherer sum(*atoms);
    EachFieldPackage(&cell, field, [&](const Package& p, const FieldLists& lists)
    {
        const FieldGradients d=engine.GaussianFieldPullback(itsFunctions,itsFunctions,p.which,field,lists,Weights(p,w));
        RequireAll(d.a.size(), p.which.entries.size(), engine);
        RequireAll(d.b.size(), p.which.entries.size(), engine);
        RequireAll(d.gaussians.size(), field.size(), engine);
        for (const auto& [e, da, db] : std::views::zip(p.which.entries, d.a, d.b))
        {
            sum.Add(on[e.a], da, itsFunctions.Centre(e.a));
            sum.Add(on[e.b], db, itsFunctions.Centre(e.b)+p.which.offsets[e.offset]);
        }
        for (size_t k=0;k<field.size();k++) sum.Add(fieldSite[k], d.gaussians[k], field[k].center);
    });
    return sum.Result();
}
LatticeSums::GeometryPullback LatticeSums::OverlapPullback(const cellphase_t& phase, const UnitCell& cell, const Math::CartGaussian& g, size_t on,
                                                           const cvec_t& ubar, const Structure* sites) const
{
    const std::vector<size_t> site=SitesOf(sites, "OverlapPullback");
    if (ubar.size()!=itsFunctions.size())
        throw std::invalid_argument("LatticeSums::OverlapPullback: "+std::to_string(ubar.size())+" weights for "+std::to_string(itsFunctions.size())+" functions");
    if (on>=sites->GetNumAtoms()) throw std::invalid_argument("LatticeSums::OverlapPullback: the Gaussian's site is not in the structure");
    const LatticePseudopotentialGradients& engine=Provided(itsIntegrals.pseudopotentialGradients, "LatticeSums");
    const GaussianImages images=ImagesOf(g, itsFunctions, cell, itsBounds, itsEps);
    const std::vector<dcmplx> phases=Phases(phase, images.cells);
    std::vector<double> W;
    for (const ImageList::Entry& e : images.which.entries)
    {
        const LMultiplet& m=itsFunctions.LMultiplets()[e.a];
        for (size_t i=m.begin;i<m.end;i++) W.push_back(std::real(std::conj(ubar[i])*phases[e.offset]));
    }
    const std::vector<rvec3_t> d=engine.OverlapWithPullback(itsFunctions,{g},images.which,W);
    RequireAll(d.size(), images.which.entries.size(), engine);
    Gatherer sum(*sites);
    for (const auto& [e, x] : std::views::zip(images.which.entries, d))
        sum.AddPair(site[e.a], on, x, g.center+images.which.offsets[e.offset]-itsFunctions.Centre(e.a));
    return sum.Result();
}
} // namespace qchem::BasisSet::Gaussian
