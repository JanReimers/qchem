// File: BasisSet/Gaussian/Evaluators/PG_Cart_MnD/Imp/HermiteDensity.C  A density in Hermite Gaussians, and its exact self-repulsion.
module qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.HermiteDensity;
import std.compat;
import qchem.BasisSet.Gaussian.Evaluators.Internal.Boys.AuxillaryFJ;
import qchem.Blaze;
import qchem.Constants;   // π
import qchem.Parallel;    // InnerThreads

namespace qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD
{
namespace
{
using Internal::Boys::AuxillaryFJ;

constexpr int    LPairMax=8;                    //!< one distribution's highest degree: g x g (the Boys table serves 16 for the two together)
constexpr size_t NHermite(int L) {return size_t(L+1)*(L+2)*(L+3)/6;}

//! The Hermite indices (t,u,v) by rising degree, so a degree-L set is a prefix of every larger one, and what the kernels read off them.
struct HermiteTable
{
    struct Index {int t, u, v;};
    struct Step  {int axis; unsigned one, two; double n;};   //!< R[k] = d[axis] R'[one] + n R'[two]
    std::vector<Index>  idx;
    std::vector<Step>   step;
    std::vector<unsigned> sum;    //!< [j*NHermite(LPairMax)+i]: the index of idx[i]+idx[j]
    int at[2*LPairMax+1][2*LPairMax+1][2*LPairMax+1]={};
    HermiteTable()
    {
        for (int L=0;L<=2*LPairMax;L++) for (int t=L;t>=0;t--) for (int u=L-t;u>=0;u--)
        {
            at[t][u][L-t-u]=int(idx.size());
            idx.push_back({t,u,L-t-u});
        }
        for (const auto& [t,u,v] : idx)
        {
            if      (t>0) step.push_back({0, unsigned(at[t-1][u][v]), t>1 ? unsigned(at[t-2][u][v]) : 0u, double(t-1)});
            else if (u>0) step.push_back({1, unsigned(at[t][u-1][v]), u>1 ? unsigned(at[t][u-2][v]) : 0u, double(u-1)});
            else if (v>0) step.push_back({2, unsigned(at[t][u][v-1]), v>1 ? unsigned(at[t][u][v-2]) : 0u, double(v-1)});
            else          step.push_back({0,0u,0u,0.0});
        }
        const size_t n=NHermite(LPairMax);
        sum.resize(n*n);
        for (size_t j=0;j<n;j++) for (size_t i=0;i<n;i++)
            sum[j*n+i]=unsigned(at[idx[i].t+idx[j].t][idx[i].u+idx[j].u][idx[i].v+idx[j].v]);
    }
};
//! A fixed table of index arithmetic, built once (thread-safe by the language) and never written again: CLAUDE.md's cache of a pure function.
const HermiteTable& Table() {static const HermiteTable t; return t;}

//! One worker's scratch: the Boys values and two layers of the recursion.
struct Scratch
{
    double Fj[2*LPairMax+1];
    std::array<double,NHermite(2*LPairMax)> w[2];
};
//! \c AuxillaryFJ writes through size() and []: a fixed buffer seen that way.
struct BoysView {double* p; size_t n; size_t size() const {return n;} double& operator[](size_t i) {return p[i];}};

//! \f$R_{tuv}\f$, t+u+v <= L (McMurchie-Davidson 4.6-4.8), for reduced exponent \a alpha and separation \a d: layer by layer over the index table.
//! \c Internal::MnD::RNLM is the same recursion for one table at a time; this one shares \c HermiteTable's order, so a whole pair of distributions
//! contracts by a table read.  Gated against the four-centre J.
const double* HermiteCoulombTable(const HermiteTable& T, int L, double alpha, const rvec3_t& d, Scratch& s)
{
    BoysView F{s.Fj, size_t(L+1)};
    AuxillaryFJ(L).GetFjAt(alpha*(d*d), F);
    double f=1.0;
    for (int m=0;m<=L;m++) {s.Fj[m]*=f; f*=-2.0*alpha;}
    const double x[3]={d.x,d.y,d.z};
    double *cur=s.w[0].data(), *next=s.w[1].data();
    cur[0]=s.Fj[L];
    for (int m=L-1;m>=0;m--)
    {
        next[0]=s.Fj[m];
        const size_t n=NHermite(L-m);
        for (size_t k=1;k<n;k++) {const auto& q=T.step[k]; next[k]=x[q.axis]*cur[q.one]+q.n*cur[q.two];}
        std::swap(cur,next);
    }
    return cur;
}

//! \f$(\mu|\nu)\f$ of two distributions with coefficients \a hA, \a hB.
double Repulsion(const HermiteTable& T, double p, const rvec3_t& P, int LA, const double* hA, double q, const rvec3_t& Q, int LB, const double* hB, Scratch& s)
{
    const double* R=HermiteCoulombTable(T, LA+LB, p*q/(p+q), P-Q, s);
    const size_t na=NHermite(LA), nb=NHermite(LB), stride=NHermite(LPairMax);
    double e=0.0;
    for (size_t j=0;j<nb;j++)
    {
        const unsigned* at=&T.sum[j*stride];
        double v=0.0;
        for (size_t i=0;i<na;i++) v+=hA[i]*R[at[i]];
        const auto& [t,u,w]=T.idx[j];
        e+=(((t+u+w)&1) ? -hB[j] : hB[j])*v;
    }
    return e*2.0*std::pow(π,2.5)/(p*q*std::sqrt(p+q));
}

//! \f$E^{ij}_t\f$, one axis, i <= la, j <= lb, t <= i+j (McMurchie-Davidson 2.20-2.22), without the pair's Gaussian factor.
struct HermiteE
{
    double e[LPairMax/2+1][LPairMax/2+1][LPairMax+2]={};
    HermiteE(int la, int lb, double p, double PA, double PB)
    {
        e[0][0][0]=1.0;
        for (int i=0;i<=la;i++) for (int j=0;j<=lb;j++)
        {
            if (i+j==0) continue;
            const double* from=i>0 ? e[i-1][j] : e[i][j-1];
            const double  x   =i>0 ? PA : PB;
            for (int t=0;t<=i+j;t++) e[i][j][t]=(t>0 ? from[t-1]/(2.0*p) : 0.0)+x*from[t]+(t+1)*from[t+1];
        }
    }
};
} //anon namespace

HermiteDensity::HermiteDensity(const std::vector<Functions>& basis)
{
    for (const Functions& f : basis)
    {
        if (!f.radial || f.cart.empty()) throw std::invalid_argument("HermiteDensity: an LMultiplet with no radial or no monomials");
        const int l=f.cart.front().GetTotalL();   // not the radial's: one radial may carry several l (an SP contraction)
        if (2*l>LPairMax)
            throw std::out_of_range("HermiteDensity: an orbital of l="+std::to_string(l)+" (the table holds l <= "+std::to_string(LPairMax/2)+")");
        if (f.S.size()!=(f.end-f.begin)*f.cart.size()) throw std::invalid_argument("HermiteDensity: a transform that is not functions x monomials");
        itsBasis.push_back({f.begin, f.end, l, f.radial->GetCenter(), f.radial->GetExponents(), f.radial->GetCoeffs(), f.cart, f.S});
        itsFunctions=std::max(itsFunctions,f.end);
    }
    // One distribution per (exponent, centre).  The key is rounded far below what the energy sees and far above a sum's roundoff: two pairs a
    // rounding edge keeps apart are two distributions, a longer sum with the same value.
    auto key=[](double x){return std::llround(x*1e11);};
    std::map<std::array<long long,4>,unsigned> seen;
    for (unsigned A=0;A<itsBasis.size();A++) for (unsigned B=0;B<=A;B++)
    {
        const Contraction &a=itsBasis[A], &b=itsBasis[B];
        ContractionPair pair{A,B,{}};
        const rvec3_t AB=a.R-b.R;
        const double  r2=AB*AB;
        for (unsigned i=0;i<a.a.size();i++) for (unsigned j=0;j<b.a.size();j++)
        {
            const double p=a.a[i]+b.a[j], gauss=std::exp(-a.a[i]*b.a[j]/p*r2);
            if (gauss==0.0) continue;   // underflow: the product is zero in double; every smaller truncation is SelfRepulsion's counted one
            const rvec3_t P=(a.a[i]*a.R+b.a[j]*b.R)/p;
            const auto [it,isNew]=seen.try_emplace({key(std::log(p)),key(P.x),key(P.y),key(P.z)}, unsigned(itsDist.size()));
            if (isNew) itsDist.push_back({p,P,a.l+b.l,0});
            itsDist[it->second].L=std::max(itsDist[it->second].L, a.l+b.l);
            pair.prims.push_back({i,j,it->second,a.c[i]*b.c[j]*gauss});
        }
        if (!pair.prims.empty()) itsPairs.push_back(std::move(pair));
    }
    for (Distribution& d : itsDist) {d.at=itsSize; itsSize+=NHermite(d.L);}
}

rvec_t HermiteDensity::Expand(const hmat_t<double>& D) const
{
    if (D.rows()<itsFunctions) throw std::invalid_argument("HermiteDensity: a D of "+std::to_string(D.rows())+" for "+std::to_string(itsFunctions)+" functions");
    const HermiteTable& T=Table();
    rvec_t h(itsSize,0.0);
    std::vector<double> half, M;
    for (const ContractionPair& pair : itsPairs)
    {
        const Contraction &a=itsBasis[pair.A], &b=itsBasis[pair.B];
        const size_t na=a.cart.size(), nb=b.cart.size(), fa=a.end-a.begin, fb=b.end-b.begin;
        // M = twice (once on the diagonal) Sᵀ_a D S_b: the block of D on the Cartesian monomials
        half.assign(fa*nb,0.0); M.assign(na*nb,0.0);
        const double twice=pair.A==pair.B ? 1.0 : 2.0;
        for (size_t f=0;f<fa;f++) for (size_t g=0;g<fb;g++)
        {
            const double d=twice*D(a.begin+f,b.begin+g);
            for (size_t y=0;y<nb;y++) half[f*nb+y]+=d*b.S[g*nb+y];
        }
        double biggest=0.0;
        for (size_t f=0;f<fa;f++) for (size_t x=0;x<na;x++) if (const double s=a.S[f*na+x]; s!=0.0)
            for (size_t y=0;y<nb;y++) M[x*nb+y]+=s*half[f*nb+y];
        for (double m : M) if (!(std::fabs(m)<=biggest)) biggest=std::fabs(m);
        if (biggest==0.0) continue;   // a pair of another symmetry
        for (const PrimitivePair& q : pair.prims)
        {
            const Distribution& d=itsDist[q.mu];
            const rvec3_t PA=d.P-a.R, PB=d.P-b.R;
            const HermiteE X(a.l,b.l,d.p,PA.x,PB.x), Y(a.l,b.l,d.p,PA.y,PB.y), Z(a.l,b.l,d.p,PA.z,PB.z);
            double* out=&h[d.at];
            for (size_t x=0;x<na;x++) for (size_t y=0;y<nb;y++)
            {
                const double w=q.w*M[x*nb+y];
                if (w==0.0) continue;
                const Polarization &pa=a.cart[x], &pb=b.cart[y];
                for (int t=0;t<=pa.n+pb.n;t++) for (int u=0;u<=pa.l+pb.l;u++)
                {
                    const double e=w*X.e[pa.n][pb.n][t]*Y.e[pa.l][pb.l][u];
                    for (int v=0;v<=pa.m+pb.m;v++) out[T.at[t][u][v]]+=e*Z.e[pa.m][pb.m][v];
                }
            }
        }
    }
    return h;
}

HermiteDensity::SelfEnergy HermiteDensity::SelfRepulsion(const rvec_t& h, double tolerance) const
{
    if (h.size()!=itsSize) throw std::invalid_argument("HermiteDensity: "+std::to_string(h.size())+" coefficients for "+std::to_string(itsSize));
    if (!(tolerance>0.0))  throw std::invalid_argument("HermiteDensity: the self-repulsion needs a tolerance > 0");
    const HermiteTable& T=Table();
    struct Loud {double q, self; unsigned mu;};
    std::vector<Loud> loud;
    {
        Scratch s;
        for (unsigned mu=0;mu<itsDist.size();mu++)
        {
            const Distribution& d=itsDist[mu];
            const double self=Repulsion(T, d.p,d.P,d.L,&h[d.at], d.p,d.P,d.L,&h[d.at], s);
            loud.push_back({std::sqrt(std::max(0.0,self)), self, mu});
        }
    }
    std::stable_sort(loud.begin(),loud.end(),[](const Loud& a, const Loud& b){return a.q>b.q;});
    const size_t n=loud.size();
    std::vector<double> tail(n+1,0.0);   // Σ_{k>=i} q_k
    for (size_t i=n;i-->0;) tail[i]=tail[i+1]+loud[i].q;
    // keep[i] = how many partners j < i pass q_i q_j >= level; the left-out bound of a level, two pointers
    std::vector<size_t> keep(n);
    auto dropped=[&](double level)
    {
        double sum=0.0;
        size_t j=0;
        for (size_t i=n;i-->0;)   // q_i rises, so its partners' limit moves down the list
        {
            while (j<n && loud[i].q*loud[j].q>=level) j++;
            keep[i]=std::min(i,j);
            sum+=loud[i].q*(tail[keep[i]]-tail[i]);
        }
        return sum;
    };
    // the largest level (to 10 %) whose left-out bounds sum to at most the tolerance; level 0 leaves nothing out
    double lo=0.0, hi=n>0 ? loud[0].q*loud[0].q*2.0 : 0.0;
    if (dropped(hi)>tolerance)
    {
        double at=hi;
        while (at>hi*1e-40 && dropped(at)>tolerance) at*=0.1;
        lo=at>hi*1e-40 ? at : 0.0;
        for (double f : {2.0,1.5,1.25,1.1}) if (lo>0.0 && dropped(lo*f)<=tolerance) lo*=f;
    }
    else lo=hi;
    const double left=dropped(lo);   // and fills keep
    std::vector<double> e(n,0.0);
    auto row=[&](size_t i, Scratch& s)
    {
        const Distribution& a=itsDist[loud[i].mu];
        double v=0.5*loud[i].self;
        for (size_t j=0;j<keep[i];j++)
        {
            const Distribution& b=itsDist[loud[j].mu];
            v+=Repulsion(T, a.p,a.P,a.L,&h[a.at], b.p,b.P,b.L,&h[b.at], s);
        }
        e[i]=v;
    };
#ifdef QCHEM_OPENMP
    #pragma omp parallel num_threads(qchem::InnerThreads())
    {
        Scratch s;
        #pragma omp for schedule(dynamic,8)
        for (size_t i=0;i<n;i++) row(i,s);
    }
#else
    Scratch s;
    for (size_t i=0;i<n;i++) row(i,s);
#endif
    return {std::accumulate(e.begin(),e.end(),0.0), left};
}

} //namespace
