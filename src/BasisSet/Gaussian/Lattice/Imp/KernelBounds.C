// File: BasisSet/Gaussian/Lattice/Imp/KernelBounds.C  The bounds on the one-electron integrals, and the reaches that follow from them.
module qchem.BasisSet.Gaussian.Lattice.KernelBounds;
import std.compat;
import qchem.BasisSet.Gaussian.Lattice.ImageWalk;
import qchem.Blaze;
import qchem.Math.SolidHarmonics;   // Monomial
import qchem.Types;

namespace qchem::BasisSet::Gaussian
{
namespace
{
constexpr int kMaxMoment=63;
//! \f$M_k(p)\f$ for k = 0..K, by the exact recurrence \f$M_{k+2}=M_k(k+1)/2p\f$ from \f$M_0=\sqrt{\pi/p}\f$ and \f$M_1=1/p\f$.  No tgamma and no pow: this runs
//! inside the bisection, for each pair of primitives, axis and step.
std::array<double,kMaxMoment+1> AbsMoments(int K, double p)
{
    if (K>kMaxMoment)   // checked once per bound, never per moment
        throw std::out_of_range("KernelBounds: moment order "+std::to_string(K)+" past the table's "+std::to_string(kMaxMoment));
    std::array<double,kMaxMoment+1> M;
    M[0]=std::sqrt(std::numbers::pi/p);
    if (K>=1) M[1]=1.0/p;
    for (int k=2;k<=K;k++) M[k]=M[k-2]*double(k-1)/(2.0*p);
    return M;
}
double Binomial(int n, int k) {double r=1.0; for (int t=1;t<=k;t++) r=r*double(n-k+t)/double(t); return r;}
double Power(double x, int n) {double r=1.0; for (int k=0;k<n;k++) r*=x; return r;}
//! \f$J_{lm}(r)\f$: one axis of \f$\langle\nabla a|\nabla b\rangle\f$.
double AxisGradBound(int l, int m, double a, double b, double r)
{
    return l*m*AxisBound(l-1,m-1,a,b,r) + 2.0*a*m*AxisBound(l+1,m-1,a,b,r)
         + 2.0*b*l*AxisBound(l-1,m+1,a,b,r) + 4.0*a*b*AxisBound(l+1,m+1,a,b,r);
}
}

double AxisBound(int l, int m, double a, double b, double r)
{
    if (l<0 || m<0) return 0.0;
    const double p=a+b, dA=b/p*r, dB=a/p*r;
    const std::array<double,kMaxMoment+1> M=AbsMoments(l+m, p);
    double s=0.0;
    for (int i=0;i<=l;i++) for (int j=0;j<=m;j++) s+=Binomial(l,i)*Binomial(m,j)*Power(dA,l-i)*Power(dB,m-j)*M[size_t(i+j)];
    return s;
}
double ReachOf(const std::function<double(double)>& f, double rStar, double eps)
{
    double lo=rStar, hi=rStar;
    if (f(lo)>=eps)
    {
        hi=2.0*lo;
        while (f(hi)>=eps) {lo=hi; hi*=2.0;}
        for (int it=0;it<80 && hi-lo>1e-9*hi;it++) {const double mid=0.5*(lo+hi); (f(mid)>=eps ? lo : hi)=mid;}
    }
    return hi;
}

KernelBounds::KernelBounds(const FunctionList& functions) : itsFunctions(functions)
{
    for (const auto& [k, m] : std::views::enumerate(functions.LMultiplets()))
        if (!m.IsIdentity()) throw std::invalid_argument("KernelBounds: contraction "+std::to_string(k)+" is not Cartesian");
}
double KernelBounds::MinExponent(size_t a) const 
{
    const rvec_t& e=itsFunctions.Exponents(a);
    double least=e[0];
    for (double x : e) least=std::min(least,x);
    return least;
}
double KernelBounds::DecreasesPast(size_t a, size_t b) const
{
    const double ea=MinExponent(a), eb=MinExponent(b), mu=ea*eb/(ea+eb);
    return std::sqrt(double(itsFunctions.LMultiplets()[a].MaxDegree()+itsFunctions.LMultiplets()[b].MaxDegree()+2)/(2.0*mu));
}
KernelBounds::Key KernelBounds::TypeOf(size_t a) const
{
    const LMultiplet& m=itsFunctions.LMultiplets()[a];
    const rvec_t& e=itsFunctions.Exponents(a);
    Key k{double(e.size()), double(m.size())};
    for (double x : e)              k.push_back(x);
    for (double x : m.coefficients) k.push_back(x);
    for (const auto& p : m.monomials) k.insert(k.end(), {double(p.n),double(p.l),double(p.m)});
    for (size_t i=m.begin;i<m.end;i++) k.push_back(itsFunctions.Norms()[i]);
    return k;
}

void KernelBounds::Block(SeriesKernel K, size_t a, size_t b, double r, std::vector<double>& out) const
{
    const LMultiplet &ma=itsFunctions.LMultiplets()[a], &mb=itsFunctions.LMultiplets()[b];
    const rvec_t &ea=itsFunctions.Exponents(a), &eb=itsFunctions.Exponents(b), &norms=itsFunctions.Norms();
    const int la=ma.MaxDegree()+1, lb=mb.MaxDegree()+1;
    out.assign(ma.size()*mb.size(), 0.0);
    std::vector<double> I(size_t(la*lb)), J(size_t(la*lb));   // the axes' bounds, shared by the functions
    for (size_t p=0;p<ea.size();p++) for (size_t q=0;q<eb.size();q++)
    {
        const double x=ea[p], y=eb[q], w=std::abs(ma.coefficients[p]*mb.coefficients[q])*std::exp(-x*y/(x+y)*r*r);
        for (int l=0;l<la;l++) for (int m=0;m<lb;m++)
        {
            I[size_t(l*lb+m)]=AxisBound(l,m,x,y,r);
            if (K==SeriesKernel::Kinetic) J[size_t(l*lb+m)]=AxisGradBound(l,m,x,y,r);
        }
        size_t n=0;
        for (size_t i=0;i<ma.size();i++) for (size_t j=0;j<mb.size();j++,n++)
        {
            const Math::Monomial &pa=ma.monomials[i], &pb=mb.monomials[j];
            const size_t u=size_t(pa.n*lb+pb.n), v=size_t(pa.l*lb+pb.l), z=size_t(pa.m*lb+pb.m);
            out[n]+=w*norms[ma.begin+i]*norms[mb.begin+j]*(K==SeriesKernel::Overlap ? I[u]*I[v]*I[z] : J[u]*I[v]*I[z]+I[u]*J[v]*I[z]+I[u]*I[v]*J[z]);
        }
    }
}
double KernelBounds::Reach(SeriesKernel K, size_t a, size_t b, double eps) const
{
    Key key{K==SeriesKernel::Overlap ? 0.0 : 1.0, eps};
    key.append_range(TypeOf(a));
    key.append_range(TypeOf(b));
    {
        std::lock_guard<std::mutex> lock(itsLock.m);
        if (const auto it=itsReaches.find(key); it!=itsReaches.end()) return it->second;
    }
    std::vector<double> block;
    const double reach=ReachOf([&](double r) {Block(K,a,b,r,block); return std::ranges::max(block);}, DecreasesPast(a,b), eps);
    std::lock_guard<std::mutex> lock(itsLock.m);
    return itsReaches.emplace(std::move(key),reach).first->second;
}
double KernelBounds::PrefactorReach(size_t a, size_t b, double eps) const
{
    return std::sqrt(-std::log(eps)*(1.0/MinExponent(a)+1.0/MinExponent(b)));
}

DroppedSeries KernelBounds::Dropped(SeriesKernel K, const UnitCell& cell, double eps) const
{
    struct Table { double reach=0.0, h=0.0; size_t n=0; std::vector<double> b; double End() const {return reach+h*double(b.size()/n);} };
    struct Pair  { size_t a, b; const Table* t; };
    const auto& M=itsFunctions.LMultiplets();
    std::map<Key,Table> tables;   // node-stable, so a Pair may point into it
    std::vector<Pair> pairs;
    double rMax=0.0;
    for (size_t a=0;a<M.size();a++) for (size_t b=a;b<M.size();b++)   // the bound is symmetric
    {
        Key key=TypeOf(a);
        key.append_range(TypeOf(b));
        const auto [it,isNew]=tables.try_emplace(std::move(key));
        Table& t=it->second;
        if (isNew)
        {
            std::vector<double> c;
            auto f=[&](double r) {Block(K,a,b,r,c); return std::ranges::max(c);};
            const double ea=MinExponent(a), eb=MinExponent(b);
            t.reach=Reach(K,a,b,eps)*(1.0-1e-7);      // a hair shorter than the series' own: an image on the edge counts as left out
            t.h=0.1/(ea*eb/(ea+eb)*t.reach);          // e^{-mu r^2} falls by about e^{-0.2} across a bin at the reach
            t.n=M[a].size()*M[b].size();
            for (double r=t.reach; f(r)>=1e-8*eps; r+=t.h) t.b.append_range(c);
            if (t.b.empty()) t.b.assign(t.n,0.0);
        }
        rMax=std::max(rMax,t.End());
        pairs.push_back({a,b,&t});
    }
    std::map<std::array<double,3>,std::vector<double>> separations;   // per centre difference (by value), every image's distance <= rMax, sorted
    const double half = K==SeriesKernel::Kinetic ? 0.5 : 1.0;         // the integrals carry no 1/2, and the result is in Ha
    std::vector<double> row(itsFunctions.size(),0.0), count;
    DroppedSeries out;
    for (const Pair& p : pairs)
    {
        const rvec3_t d=itsFunctions.Centre(p.a)-itsFunctions.Centre(p.b);
        const auto [it,isNew]=separations.try_emplace({d.x,d.y,d.z});
        std::vector<double>& ds=it->second;
        if (isNew)
        {
            ForEachImage(cell, d, rMax, [&](const ivec3_t&, const rvec3_t& R) {ds.push_back(norm(d-R));});
            std::ranges::sort(ds);
        }
        const Table& t=*p.t;
        const size_t nBins=t.b.size()/t.n;
        count.assign(nBins,0.0);
        for (auto r=std::ranges::lower_bound(ds,t.reach); r!=ds.end(); ++r)
        {
            const size_t k=size_t((*r-t.reach)/t.h);
            if (k>=nBins) break;
            count[k]+=1.0;
        }
        size_t n=0;
        for (size_t i=M[p.a].begin;i<M[p.a].end;i++) for (size_t j=M[p.b].begin;j<M[p.b].end;j++,n++)
        {
            double B=0.0;
            for (size_t k=0;k<nBins;k++) B+=count[k]*t.b[k*t.n+n];
            B*=half;
            out.element=std::max(out.element,B);
            row[i]+=B;
            if (p.a!=p.b) row[j]+=B;
        }
    }
    out.norm=std::ranges::max(row);
    return out;
}
} // namespace qchem::BasisSet::Gaussian
