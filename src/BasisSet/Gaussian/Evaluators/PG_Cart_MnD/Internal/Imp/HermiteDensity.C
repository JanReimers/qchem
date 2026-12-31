// File: BasisSet/Gaussian/Evaluators/PG_Cart_MnD/Internal/Imp/HermiteDensity.C  A density in Hermite Gaussians, and its exact self-repulsion.
module qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Internal.HermiteDensity;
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

constexpr int    LPairMax=2*HermiteDensity::MaxL;                  //!< one distribution's highest degree: g x g (the Boys table serves 16 for the two together)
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

//! Partners evaluated together: every step of the kernel is a loop over this many lanes, which the compiler vectorizes.
constexpr size_t W=8;
typedef std::array<double,W> lanes_t;

//! One worker's scratch: two layers of the recursion, and one partner's Boys values.
struct Scratch
{
    double Fj[2*LPairMax+1];
    std::array<lanes_t,2*LPairMax+1>           F;
    std::array<lanes_t,NHermite(2*LPairMax)>   R[2];
    std::array<lanes_t,NHermite(LPairMax)>     hB;
};
//! \c AuxillaryFJ writes through size() and []: a fixed buffer seen that way.
struct BoysView {double* p; size_t n; size_t size() const {return n;} double& operator[](size_t i) {return p[i];}};

//! \f$F_j(T)\f$, j <= L.  From T = 34 the asymptote is exact in double (what it leaves out is below \f$e^{-T}\f$) and needs no exponential.
void Boys(const AuxillaryFJ& table, int L, double T, double* F)
{
    if (T<34.0) {BoysView v{F, size_t(L+1)}; table.GetFjAt(T, v); return;}
    F[0]=0.5*std::sqrt(π/T);
    for (int j=0;j<L;j++) F[j+1]=(2*j+1)*F[j]/(2.0*T);
}

//! One distribution as the kernel reads it.
struct Side {double p; rvec3_t P; const double* h;};

//! \f$\sum_\nu(\mu|\nu)\f$ over \a n <= W partners \a B, all of degree \a LB.  \f$R_{tuv}\f$ (McMurchie-Davidson 4.6-4.8) goes layer by layer
//! over \c HermiteTable; \c Internal::MnD::RNLM is the same recursion for one table at a time.  Gated against the four-centre J.
double Repulsion(const HermiteTable& T, const Side& A, int LA, const Side* const* B, size_t n, int LB, Scratch& s)
{
    static const double prefactor=2.0*std::pow(π,2.5);   // a constant; std::pow is not constexpr
    const int L=LA+LB;
    const AuxillaryFJ table(L);
    lanes_t x[3], c;
    for (size_t w=0;w<W;w++)
    {
        const Side& b=*B[std::min(w,n-1)];
        const double p=A.p, q=b.p, alpha=p*q/(p+q);
        const rvec3_t d=A.P-b.P;
        x[0][w]=d.x; x[1][w]=d.y; x[2][w]=d.z;
        c[w]=w<n ? prefactor/(p*q*std::sqrt(p+q)) : 0.0;   // an idle lane repeats the last partner at weight zero
        if (w<n) Boys(table, L, alpha*(d*d), s.Fj);
        double f=1.0;
        for (int m=0;m<=L;m++) {s.F[m][w]=s.Fj[m]*f; f*=-2.0*alpha;}
    }
    lanes_t *cur=s.R[0].data(), *next=s.R[1].data();
    cur[0]=s.F[L];
    for (int m=L-1;m>=0;m--)
    {
        next[0]=s.F[m];
        const size_t nk=NHermite(L-m);
        for (size_t k=1;k<nk;k++)
        {
            const auto& q=T.step[k];
            const lanes_t &d=x[q.axis], &one=cur[q.one], &two=cur[q.two];
            for (size_t w=0;w<W;w++) next[k][w]=d[w]*one[w]+q.n*two[w];
        }
        std::swap(cur,next);
    }
    const size_t na=NHermite(LA), nb=NHermite(LB), stride=NHermite(LPairMax);
    for (size_t w=0;w<W;w++) {const double* h=B[std::min(w,n-1)]->h; for (size_t j=0;j<nb;j++) s.hB[j][w]=h[j];}
    lanes_t e{};
    for (size_t j=0;j<nb;j++)
    {
        const unsigned* at=&T.sum[j*stride];
        lanes_t v{};
        for (size_t i=0;i<na;i++) {const lanes_t& r=cur[at[i]]; const double h=A.h[i]; for (size_t w=0;w<W;w++) v[w]+=h*r[w];}
        const auto& [t,u,m]=T.idx[j];
        const double sign=((t+u+m)&1) ? -1.0 : 1.0;
        for (size_t w=0;w<W;w++) e[w]+=sign*s.hB[j][w]*v[w];
    }
    double sum=0.0;
    for (size_t w=0;w<n;w++) sum+=c[w]*e[w];
    return sum;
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

bool HermiteDensity::Holds(const FunctionList& basis)
{
    return std::ranges::all_of(basis.LMultiplets(), [](const LMultiplet& m) {return m.MaxDegree()<=MaxL;});
}

HermiteDensity::HermiteDensity(const FunctionList& basis) : itsFunctions(basis.size())
{
    for (auto&& [i, m] : std::views::enumerate(basis.LMultiplets()))
    {
        const int l=m.MaxDegree();   // not the radial's: a spherical SP contraction is two entries on one radial
        if (l>MaxL) throw std::out_of_range("HermiteDensity: an orbital of l="+std::to_string(l)+" (the table holds l <= "+std::to_string(MaxL)+")");
        const size_t nc=m.monomials.size();
        std::vector<double> S=m.S;
        if (m.IsIdentity()) {S.assign(nc*nc,0.0); for (size_t c=0;c<nc;c++) S[c*nc+c]=1.0;}
        for (size_t f=0;f<m.size();f++) for (size_t c=0;c<nc;c++) S[f*nc+c]*=basis.Norms()[m.begin+f];
        itsBasis.push_back({m.begin, m.end, l, basis.Centre(size_t(i)), basis.Exponents(size_t(i)), m.coefficients, {m.monomials.begin(), m.monomials.end()}, std::move(S)});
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
            const Side  me{d.p,d.P,&h[d.at]};
            const Side* partner=&me;
            const double self=Repulsion(T, me, d.L, &partner, 1, d.L, s);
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
    std::vector<Side> side(n);
    std::array<std::vector<unsigned>,LPairMax+1> ofL;   // the ranks of each degree, louder first: a batch of partners shares its degree
    for (size_t i=0;i<n;i++)
    {
        const Distribution& d=itsDist[loud[i].mu];
        side[i]={d.p,d.P,&h[d.at]};
        ofL[d.L].push_back(unsigned(i));
    }
    std::vector<double> e(n,0.0);
    auto row=[&](size_t i, Scratch& s)
    {
        double v=0.5*loud[i].self;
        const int LA=itsDist[loud[i].mu].L;
        for (int LB=0;LB<=LPairMax;LB++)
        {
            const Side* batch[W];
            size_t m=0;
            for (unsigned j : ofL[LB])
            {
                if (j>=keep[i]) break;
                batch[m++]=&side[j];
                if (m==W) {v+=Repulsion(T, side[i], LA, batch, m, LB, s); m=0;}
            }
            if (m>0) v+=Repulsion(T, side[i], LA, batch, m, LB, s);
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
