// File: BasisSet/Gaussian/Evaluators/Imp/LibCint_Engine.C  The libcint engine: a call's lists become libcint's basis table, and its blocks become our functions.
//
// libcint's basis entry ("shell") is one l on one exponent list, with several columns of coefficients.  Its Cartesian functions are x^i y^j z^k with i, then j,
// descending, its spherical ones a fixed linear map of those.  It multiplies every integral by a constant for each s and p entry (CINTcommon_fac_sp), which the
// coefficients handed over here divide out.  In a block the first index runs fastest, and in an entry the component runs faster than the contraction.
module;
extern "C" {
#include "cint_funcs.h"
// In the library but not in that header:
CINTIntegralFunction int2c2e_cart;
CINTIntegralFunction int2c2e_sph;
CINTIntegralFunction int3c1e_cart;
CINTIntegralFunction int3c1e_sph;
CINTIntegralFunction int3c2e_cart;
CINTIntegralFunction int3c2e_sph;
CINTIntegralFunction int3c2e_sph_ssc;   // the first two functions spherical, the third Cartesian
double CINTcommon_fac_sp(FINT l);
}
module qchem.BasisSet.Gaussian.LibCint_Engine;
import std.compat;
import qchem.Blaze;
import qchem.Math.SolidHarmonics;   // Monomial
import qchem.Parallel;              // OuterFor

namespace qchem::BasisSet::Gaussian
{
namespace
{
constexpr double kMinusLaplacian=2.0;   // <-∇²> from libcint's <-∇²/2>

size_t NumMonomials(int l) {return size_t((l+1)*(l+2)/2);}
//! The place of a monomial among libcint's of the same degree.
size_t Place(const Math::Monomial& p) {const size_t yz=size_t(p.l+p.m); return yz*(yz+1)/2+size_t(p.m);}

//! The functions of one contraction, each a combination of libcint's components.
struct Form
{
    size_t numComponents=0;
    std::vector<std::vector<std::pair<size_t,double>>> rows;   // per function: (component, factor)
};

//! libcint's spherical functions of one l over its Cartesian ones, row by row.
std::vector<double> SphericalMap(int l)
{
    const size_t nc=NumMonomials(l), ns=size_t(2*l+1);
    std::vector<double> unit(nc*nc,0.0), out(nc*ns,0.0), map(ns*nc);
    for (size_t c=0;c<nc;c++) unit[c*nc+c]=1.0;
    const double* t=CINTc2s_bra_sph(out.data(), int(nc), unit.data(), l);   // for s and p it returns its input
    for (size_t c=0;c<nc;c++) for (size_t p=0;p<ns;p++) map[p*nc+c]=t[c*ns+p];
    return map;
}
//! The same functions from libcint's spherical ones, when each is one of those up to a factor.
std::optional<Form> InSphericalFunctions(const Form& cartesian, int l)
{
    const size_t nc=NumMonomials(l), ns=size_t(2*l+1);
    const std::vector<double> map=SphericalMap(l);
    Form f{ns, {}};
    for (const auto& row : cartesian.rows)
    {
        std::vector<double> s(nc,0.0);
        for (const auto& [c, factor] : row) s[c]=factor;
        double largest=0.0;
        for (double x : s) largest=std::max(largest, std::fabs(x));
        bool found=false;
        for (size_t p=0;p<ns && !found;p++)
        {
            const double* m=&map[p*nc];
            const double factor=std::inner_product(s.begin(), s.end(), m, 0.0)/std::inner_product(m, m+nc, m, 0.0);
            double off=0.0;
            for (size_t c=0;c<nc;c++) off=std::max(off, std::fabs(s[c]-factor*m[c]));
            found = off<=1e-14*largest;   // roundoff of two tables of the same numbers
            if (found) f.rows.push_back({{p,factor}});
        }
        if (!found) return std::nullopt;
    }
    return f;
}

//! One entry of libcint's table: consecutive contractions of one l on one exponent list, whose functions are [begin, begin+size()) of the list, contraction by
//! contraction.
struct Entry
{
    size_t              begin=0, members=0, width=0;
    int                 l=0;
    rvec3_t             centre;
    rvec_t              exponents;
    std::vector<double> coefficients;   // member by member
    std::vector<double> norms;          // one for each function
    Form                cartesian;
    std::optional<Form> spherical;
    int                 id=-1;          // its place in the call's table

    size_t size() const {return members*width;}
};

//! A contraction's functions, cut where the degree changes (an SP contraction's s and p).
struct Part { size_t first, last; int l; Form form; };
std::vector<Part> ByDegree(const LMultiplet& m)
{
    std::vector<Part> parts;
    const size_t nc=m.monomials.size();
    for (size_t r=0;r<m.size();r++)
    {
        std::vector<std::pair<size_t,double>> row;
        std::optional<int> degree;
        for (size_t c=0;c<nc;c++)
        {
            const double factor = m.IsIdentity() ? (r==c ? 1.0 : 0.0) : m.S[r*nc+c];
            if (factor==0.0) continue;
            const auto& p=m.monomials[c];
            const int l=p.n+p.l+p.m;
            if (degree && *degree!=l) throw std::invalid_argument("libcint engine: a function mixes monomials of degree "+std::to_string(*degree)+" and "+std::to_string(l));
            degree=l;
            row.push_back({Place(p),factor});
        }
        if (!degree) throw std::invalid_argument("libcint engine: a function without monomials");
        if (parts.empty() || parts.back().l!=*degree) parts.push_back({r, r, *degree, {NumMonomials(*degree),{}}});
        parts.back().last=r+1;
        parts.back().form.rows.push_back(std::move(row));
    }
    return parts;
}

std::vector<Entry> Entries(const FunctionList& list)
{
    std::vector<Entry> out;
    const auto& contractions=list.LMultiplets();
    for (const auto& [first, last] : list.Sets().LContractionGroups())   // one exponent list, one set of monomials and one S
    {
        const auto parts=ByDegree(contractions[first]);
        const rvec_t& exponents=list.Exponents(first);
        if (exponents.size()>NPRIM_MAX) throw std::invalid_argument("libcint engine: a contraction of "+std::to_string(exponents.size())+" primitives; libcint takes "+std::to_string(NPRIM_MAX));
        // An entry's functions are consecutive in the list, so an SP contraction makes its own two.
        const size_t atOnce = parts.size()==1 ? NCTR_MAX : 1;
        for (size_t k=first;k<last;k+=atOnce) for (const Part& part : parts)
        {
            if (part.l>ANG_MAX) throw std::invalid_argument("libcint engine: l="+std::to_string(part.l)+"; libcint goes to "+std::to_string(ANG_MAX));
            Entry e;
            e.begin=contractions[k].begin+part.first; e.members=std::min(atOnce, last-k); e.width=part.last-part.first;
            e.l=part.l; e.centre=list.Centre(k); e.exponents=exponents;
            for (size_t m=k;m<k+e.members;m++) for (double c : contractions[m].coefficients) e.coefficients.push_back(c/CINTcommon_fac_sp(part.l));
            e.norms.assign(&list.Norms()[e.begin], &list.Norms()[e.begin]+e.size());
            e.cartesian=part.form; e.spherical=InSphericalFunctions(part.form, part.l);
            out.push_back(std::move(e));
        }
    }
    return out;
}

//! Gaussians that belong to no basis and share centre, exponent and degree, as one entry of norm 1.  Its function r goes to column into[r].
struct FieldEntry
{
    Entry               entry;
    std::vector<size_t> into;
};
//! Every Gaussian of \a gs, cut by degree.  Those for which \a columnOf gives one column are summed in one function.
template <class ColumnOf> std::vector<FieldEntry> FieldEntries(const std::vector<Math::CartGaussian>& gs, ColumnOf columnOf)
{
    std::vector<FieldEntry> out;
    for (const auto& [k, g] : std::views::enumerate(gs)) for (const auto& t : g.terms)
    {
        const int l=t.p.n+t.p.l+t.p.m;
        if (l>ANG_MAX) throw std::invalid_argument("libcint engine: a field Gaussian of degree "+std::to_string(l)+"; libcint goes to "+std::to_string(ANG_MAX));
        auto f=std::find_if(out.begin(), out.end(), [&](const FieldEntry& x)
        {
            const rvec3_t& C=x.entry.centre;
            return x.entry.l==l && x.entry.exponents[0]==g.alpha && C.x==g.center.x && C.y==g.center.y && C.z==g.center.z;
        });
        if (f==out.end())
        {
            Entry e;
            e.members=1; e.l=l; e.centre=g.center; e.exponents={g.alpha}; e.coefficients={1.0/CINTcommon_fac_sp(l)};
            e.cartesian.numComponents=NumMonomials(l);
            f=out.insert(out.end(), {std::move(e), {}});
        }
        auto&        rows  =f->entry.cartesian.rows;
        const size_t column=columnOf(size_t(k));
        const size_t r     =size_t(std::find(f->into.begin(), f->into.end(), column)-f->into.begin());
        if (r==rows.size()) {rows.emplace_back(); f->into.push_back(column);}
        auto&      row =rows[r];
        const auto same=std::find_if(row.begin(), row.end(), [&t](const auto& x) {return x.first==Place(t.p);});
        if (same==row.end()) row.push_back({Place(t.p),t.c}); else same->second+=t.c;
    }
    for (FieldEntry& f : out)
    {
        Entry& e=f.entry;
        e.width=f.into.size(); e.norms.assign(e.width, 1.0); e.spherical=InSphericalFunctions(e.cartesian, e.l);
    }
    return out;
}
//! Charges that share a centre, as one s function: their sum, in as few entries as libcint's number of primitives allows.
std::vector<FieldEntry> FieldEntries(const std::vector<CentredCharge>& qs)
{
    std::vector<std::vector<CentredCharge>> groups;
    for (const CentredCharge& q : qs)
    {
        auto g=std::find_if(groups.begin(), groups.end(), [&q](const auto& x)
        {
            const rvec3_t& C=x[0].center;
            return x.size()<NPRIM_MAX && C.x==q.center.x && C.y==q.center.y && C.z==q.center.z;
        });
        if (g==groups.end()) g=groups.insert(groups.end(), std::vector<CentredCharge>{});
        g->push_back(q);
    }
    std::vector<FieldEntry> out;
    for (const auto& g : groups)
    {
        Entry e;
        e.members=e.width=1; e.centre=g[0].center; e.norms={1.0};
        e.exponents=rvec_t(g.size());
        for (const auto& [k, q] : std::views::enumerate(g)) {e.exponents[size_t(k)]=q.alpha; e.coefficients.push_back(q.weight/CINTcommon_fac_sp(0));}
        e.cartesian={1, {{{0,1.0}}}}; e.spherical=e.cartesian;
        out.push_back({std::move(e), {0}});
    }
    return out;
}

//! libcint's three arrays for the entries of one call.
class Table
{
public:
    explicit Table(std::initializer_list<std::vector<Entry>*> lists, const Structure* nuclei=nullptr) : itsEnv(PTR_ENV_START, 0.0)
    {
        if (nuclei) for (const Site& s : nuclei->Sites()) Atom(s.R, s.Z);
        for (std::vector<Entry>* list : lists) for (Entry& e : *list) Add(e);
    }
    Table(std::vector<Entry>& functions, std::vector<FieldEntry>& field) : Table({&functions}) {for (FieldEntry& f : field) Add(f.entry);}
    void Compute(CINTIntegralFunction* f, int* ids, double* out) const
    {
        // libcint's signatures lack the const: it only reads the three arrays.
        f(out, nullptr, ids, const_cast<int*>(itsAtm.data()), int(itsCentres.size()), const_cast<int*>(itsBas.data()), int(itsBas.size()/BAS_SLOTS),
          const_cast<double*>(itsEnv.data()), nullptr, nullptr);
    }
private:
    void Add(Entry& e)
    {
        e.id=int(itsBas.size()/BAS_SLOTS);
        itsBas.resize(itsBas.size()+BAS_SLOTS, 0);
        int* b=&itsBas[size_t(e.id)*BAS_SLOTS];
        b[ATOM_OF]=AtomAt(e.centre); b[ANG_OF]=e.l; b[NPRIM_OF]=int(e.exponents.size()); b[NCTR_OF]=int(e.members);
        b[PTR_EXP]  =int(itsEnv.size()); itsEnv.insert(itsEnv.end(), e.exponents.begin(),    e.exponents.end());
        b[PTR_COEFF]=int(itsEnv.size()); itsEnv.insert(itsEnv.end(), e.coefficients.begin(), e.coefficients.end());
    }
    int Atom(const rvec3_t& R, int Z)
    {
        itsAtm.resize(itsAtm.size()+ATM_SLOTS, 0);
        int* a=&itsAtm[itsCentres.size()*ATM_SLOTS];
        a[CHARGE_OF]=Z; a[PTR_COORD]=int(itsEnv.size());
        for (double x : {R.x, R.y, R.z}) itsEnv.push_back(x);
        itsCentres.push_back(R);
        return int(itsCentres.size()-1);
    }
    int AtomAt(const rvec3_t& R)
    {
        for (const auto& [i, C] : std::views::enumerate(itsCentres)) if (C.x==R.x && C.y==R.y && C.z==R.z) return int(i);
        return Atom(R, 0);
    }
    std::vector<rvec3_t> itsCentres;
    std::vector<int>     itsAtm, itsBas;
    std::vector<double>  itsEnv;
};

//! One kind of integral: libcint's function for Cartesian entries, for spherical ones, and (null = none) for a Cartesian third beside two spherical.
struct Kind { CINTIntegralFunction *cartesian, *spherical, *cartesianThird=nullptr; };
constexpr Kind kOverlap  {int1e_ovlp_cart, int1e_ovlp_sph}, kKinetic  {int1e_kin_cart, int1e_kin_sph}, kNuclear{int1e_nuc_cart, int1e_nuc_sph};
constexpr Kind kCoulomb2C{int2c2e_cart,    int2c2e_sph},    kOverlap3C{int3c1e_cart,   int3c1e_sph},   kCoulomb3C{int3c2e_cart, int3c2e_sph, int3c2e_sph_ssc};
constexpr Kind kCoulomb4C{int2e_cart,      int2e_sph};

//! The integrals over the functions of N entries, norms included: value(i0,i1,...) at i0+n0*(i1+n1*(...)).
template <size_t N> std::vector<double> Block(const Table& table, const Kind& kind, const std::array<const Entry*,N>& e)
{
    std::array<const Form*,N> form;
    std::array<int,N>         ids;
    auto spherical=[&e](size_t n) {return std::all_of(e.begin(), e.begin()+n, [](const Entry* x) {return x->spherical.has_value();});};
    const bool allSpherical=spherical(N), sphericalBesideCartesian=!allSpherical && kind.cartesianThird && spherical(N-1);
    size_t n=1;
    for (size_t s=0;s<N;s++)
    {
        form[s] = allSpherical || (sphericalBesideCartesian && s+1<N) ? &*e[s]->spherical : &e[s]->cartesian;
        ids[s]=e[s]->id;
        n*=e[s]->members*form[s]->numComponents;
    }
    std::vector<double> v(n), w;
    table.Compute(allSpherical ? kind.spherical : sphericalBesideCartesian ? kind.cartesianThird : kind.cartesian, ids.data(), v.data());

    // Components to functions, an index at a time.
    size_t inner=1;
    for (size_t s=0;s<N;s++)
    {
        const size_t M=e[s]->members, C=form[s]->numComponents, R=e[s]->width, outer=v.size()/(inner*M*C);
        w.assign(inner*M*R*outer, 0.0);
        for (size_t o=0;o<outer;o++) for (size_t m=0;m<M;m++) for (size_t r=0;r<R;r++)
        {
            double* to=&w[inner*(R*(m+M*o)+r)];
            for (const auto& [c, factor] : form[s]->rows[r])
            {
                const double* from=&v[inner*(C*(m+M*o)+c)];
                const double  f=factor*e[s]->norms[m*R+r];
                for (size_t i=0;i<inner;i++) to[i]+=f*from[i];
            }
        }
        std::swap(v, w);
        inner*=M*R;
    }
    return v;
}

//! All pairs i <= j < n.
std::vector<std::pair<size_t,size_t>> Pairs(size_t n)
{
    std::vector<std::pair<size_t,size_t>> p;
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) p.push_back({i,j});
    return p;
}

// In every loop below a task writes only its own elements, so the numbers have the same bits at any thread count.

rsmat_t SymmetricMatrix(const FunctionList& a, const Kind& kind, double factor=1.0, const Structure* nuclei=nullptr)
{
    std::vector<Entry> E=Entries(a);
    const Table table({&E}, nuclei);
    const auto  pairs=Pairs(E.size());
    rsmat_t s(a.size());
    OuterFor(pairs.size(), [&](size_t k)
    {
        const Entry &x=E[pairs[k].first], &y=E[pairs[k].second];
        const auto v=Block<2>(table, kind, {&x,&y});
        for (size_t j=0;j<y.size();j++) for (size_t i=0;i<x.size();i++)
            if (y.begin+j>=x.begin+i) s(x.begin+i,y.begin+j)=factor*v[i+x.size()*j];
    });
    return s;
}

PairProjection<double> ThreeCentre(const FunctionList& a, const FunctionList& f, const Kind& kind)
{
    std::vector<Entry> A=Entries(a), F=Entries(f);
    const Table table({&A,&F});
    const auto  pairs=Pairs(A.size());
    PairProjection<double> t;
    t.dense.assign(f.size(), rsmat_t(a.size()));
    OuterFor(pairs.size()*F.size(), [&](size_t k)
    {
        const Entry &x=A[pairs[k/F.size()].first], &y=A[pairs[k/F.size()].second], &z=F[k%F.size()];
        const auto v=Block<3>(table, kind, {&x,&y,&z});
        const double* p=v.data();
        for (size_t c=0;c<z.size();c++)
        {
            rsmat_t& m=t.dense[z.begin+c];
            for (size_t j=0;j<y.size();j++) for (size_t i=0;i<x.size();i++,p++)
                if (y.begin+j>=x.begin+i) m(x.begin+i,y.begin+j)=*p;
        }
    });
    return t;
}

//! The sum over the one-function entries of \a field, between the functions of \a a.
rsmat_t FieldMatrix(const FunctionList& a, std::vector<FieldEntry> field, const Kind& kind)
{
    std::vector<Entry> E=Entries(a);
    const Table table(E, field);
    const auto  pairs=Pairs(E.size());
    rsmat_t V(a.size(), 0.0);
    OuterFor(pairs.size(), [&](size_t k)
    {
        const Entry &x=E[pairs[k].first], &y=E[pairs[k].second];
        for (const FieldEntry& f : field)
        {
            const auto v=Block<3>(table, kind, {&x,&y,&f.entry});
            for (size_t j=0;j<y.size();j++) for (size_t i=0;i<x.size();i++)
                if (y.begin+j>=x.begin+i) V(x.begin+i,y.begin+j)+=v[i+x.size()*j];
        }
    });
    return V;
}
} // anonymous namespace

rsmat_t LibCint_Engine::Overlap(const FunctionList& a, const PairTable&) const {return SymmetricMatrix(a, kOverlap);}
rsmat_t LibCint_Engine::Kinetic(const FunctionList& a, const PairTable&) const {return SymmetricMatrix(a, kKinetic, kMinusLaplacian);}
rsmat_t LibCint_Engine::Nuclear(const FunctionList& a, const PairTable&, const Structure* nuclei) const
{
    if (!nuclei) throw std::invalid_argument("libcint engine: the nuclear attraction needs the structure");
    return SymmetricMatrix(a, kNuclear, 1.0, nuclei);
}

rsmat_t LibCint_Engine::Coulomb2C(const FunctionList& f) const {return SymmetricMatrix(f, kCoulomb2C);}
rmat_t  LibCint_Engine::Coulomb2C(const FunctionList& f, const FunctionList& g) const
{
    std::vector<Entry> F=Entries(f), G=Entries(g);
    const Table table({&F,&G});
    rmat_t s(f.size(), g.size());
    OuterFor(F.size()*G.size(), [&](size_t k)
    {
        const Entry &x=F[k/G.size()], &y=G[k%G.size()];
        const auto v=Block<2>(table, kCoulomb2C, {&x,&y});
        for (size_t j=0;j<y.size();j++) for (size_t i=0;i<x.size();i++) s(x.begin+i,y.begin+j)=v[i+x.size()*j];
    });
    return s;
}
PairProjection<double> LibCint_Engine::Overlap3C(const FunctionList& a, const PairTable&, const FunctionList& f) const {return ThreeCentre(a, f, kOverlap3C);}
PairProjection<double> LibCint_Engine::Coulomb3C(const FunctionList& a, const PairTable&, const FunctionList& f) const {return ThreeCentre(a, f, kCoulomb3C);}

std::shared_ptr<const UniqueQuartets> LibCint_Engine::Quartets(const FunctionList& a, const PairTable&) const
{
    std::vector<Entry> E=Entries(a);
    const Table table({&E});
    UniqueQuartets::Ranges contractions, groups;
    for (const Entry& e : E)
    {
        groups.push_back({contractions.size(), contractions.size()+e.members});
        for (size_t m=0;m<e.members;m++) contractions.push_back({e.begin+m*e.width, e.begin+(m+1)*e.width});
    }
    auto q=std::make_shared<UniqueQuartets>(contractions, groups);
    const auto tasks=q->Tasks();
    OuterFor(tasks.size(), [&](size_t k)
    {
        const auto& t=tasks[k];
        const Entry &x=E[t.ga], &y=E[t.gb], &z=E[t.gc], &w=E[t.gd];
        const auto v=Block<4>(table, kCoulomb4C, {&x,&y,&z,&w});
        // Into the store's order: the member contractions of the four first, then their functions, the last index fastest in both.
        std::vector<double> ordered(q->BlockSize(t));
        size_t n=0;
        for (size_t ma=0;ma<x.members;ma++) for (size_t mb=0;mb<y.members;mb++) for (size_t mc=0;mc<z.members;mc++) for (size_t md=0;md<w.members;md++)
            for (size_t i=0;i<x.width;i++) for (size_t j=0;j<y.width;j++) for (size_t l=0;l<z.width;l++) for (size_t m=0;m<w.width;m++)
                ordered[n++]=v[ma*x.width+i+x.size()*(mb*y.width+j+y.size()*(mc*z.width+l+z.size()*(md*w.width+m)))];
        q->Put(t, ordered.data());
    });
    return q;
}

ERI4 LibCint_Engine::Direct(const FunctionList& a, const FunctionList& b, const PairTable&) const
{
    std::vector<Entry> A=Entries(a), B=Entries(b);
    const Table table({&A,&B});
    const auto  bras=Pairs(A.size()), kets=Pairs(B.size());
    ERI4 J(a.size(), b.size());
    OuterFor(bras.size(), [&](size_t k)
    {
        const Entry &x=A[bras[k].first], &y=A[bras[k].second];
        for (const auto& [c, d] : kets)
        {
            const Entry &z=B[c], &w=B[d];
            const auto v=Block<4>(table, kCoulomb4C, {&x,&y,&z,&w});
            for (size_t i=0;i<x.size();i++) for (size_t j=0;j<y.size();j++)
            {
                if (y.begin+j<x.begin+i) continue;
                rsmat_t& Jij=J(x.begin+i,y.begin+j);
                for (size_t l=0;l<z.size();l++) for (size_t m=0;m<w.size();m++)
                    if (w.begin+m>=z.begin+l) Jij(z.begin+l,w.begin+m)=v[i+x.size()*(j+y.size()*(l+z.size()*m))];
            }
        }
    });
    return J;
}
ERI4 LibCint_Engine::Exchange(const FunctionList& a, const FunctionList& b, const PairTable&) const
{
    std::vector<Entry> A=Entries(a), B=Entries(b);
    const Table table({&A,&B});
    const auto  pairs=Pairs(A.size());
    ERI4 K(a.size(), b.size());
    OuterFor(pairs.size(), [&](size_t k)
    {
        const Entry &x=A[pairs[k].first], &z=A[pairs[k].second];
        for (const Entry& y : B) for (const Entry& w : B)
        {
            const auto v=Block<4>(table, kCoulomb4C, {&x,&y,&z,&w});
            for (size_t i=0;i<x.size();i++) for (size_t l=0;l<z.size();l++)
            {
                if (z.begin+l<x.begin+i) continue;
                rsmat_t& Kil=K(x.begin+i,z.begin+l);
                for (size_t j=0;j<y.size();j++) for (size_t m=0;m<w.size();m++)
                {
                    const size_t p=y.begin+j, q=w.begin+m;
                    const double u=v[i+x.size()*(j+y.size()*(l+z.size()*m))];
                    if (p==q) Kil(p,p)=u;
                    else      Kil(std::min(p,q),std::max(p,q))+=0.5*u;   // the mean of the two orders
                }
            }
        }
    });
    return K;
}

ERI4Block LibCint_Engine::Coulomb4C(const FunctionList& a, const PairTable&, const std::vector<size_t>& columns) const
{
    std::vector<Entry> E=Entries(a);
    const Table table({&E});
    // Per entry: the asked functions in it, as (place in columns, place in the entry).
    std::vector<std::vector<std::pair<size_t,size_t>>> asked(E.size());
    for (size_t p=0;p<columns.size();p++)
    {
        if (columns[p]>=a.size()) throw std::out_of_range("libcint engine: function "+std::to_string(columns[p])+" of "+std::to_string(a.size()));
        for (size_t k=0;k<E.size();k++) if (columns[p]>=E[k].begin && columns[p]<E[k].begin+E[k].size()) asked[k].push_back({p,columns[p]-E[k].begin});
    }
    std::vector<size_t> used;
    for (size_t k=0;k<E.size();k++) if (!asked[k].empty()) used.push_back(k);
    ERI4Block eri(columns.size());
    for (size_t ka : used) for (size_t kb : used) for (size_t kc : used) for (size_t kd : used)
    {
        const Entry &x=E[ka], &y=E[kb], &z=E[kc], &w=E[kd];
        const auto v=Block<4>(table, kCoulomb4C, {&x,&y,&z,&w});
        for (auto [p,i] : asked[ka]) for (auto [q,j] : asked[kb]) for (auto [r,l] : asked[kc]) for (auto [s,m] : asked[kd])
            eri(p,q,r,s)=v[i+x.size()*(j+y.size()*(l+z.size()*m))];
    }
    return eri;
}

rsmat_t LibCint_Engine::GaussianField(const FunctionList& a, const std::vector<Math::CartGaussian>& g) const
{
    return FieldMatrix(a, FieldEntries(g, [](size_t) {return size_t(0);}), kOverlap3C);
}
rsmat_t LibCint_Engine::GaussianCharges(const FunctionList& a, const std::vector<CentredCharge>& q) const {return FieldMatrix(a, FieldEntries(q), kCoulomb3C);}
rmat_t  LibCint_Engine::OverlapWith(const FunctionList& a, const std::vector<Math::CartGaussian>& g) const
{
    std::vector<Entry>      E=Entries(a);
    std::vector<FieldEntry> G=FieldEntries(g, std::identity{});
    const Table table(E, G);
    rmat_t s(a.size(), g.size(), 0.0);
    OuterFor(E.size(), [&](size_t k)   // a Gaussian of several degrees adds to its column more than once, so a task has whole rows
    {
        const Entry& x=E[k];
        for (const FieldEntry& f : G)
        {
            const auto v=Block<2>(table, kOverlap, {&x,&f.entry});
            for (size_t r=0;r<f.into.size();r++) for (size_t i=0;i<x.size();i++) s(x.begin+i,f.into[r])+=v[i+x.size()*r];
        }
    });
    return s;
}

IntegralHandles MakeLibCint_Engine() {return HandlesOf(std::make_shared<const LibCint_Engine>());}

} // namespace qchem::BasisSet::Gaussian
