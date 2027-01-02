// File: BasisSet/Gaussian/Evaluators/PG_Cart_MnD/Imp/PGData.C
module;
// R1.9: <sstream> (and the <ostream> it pulls in) MUST be included here even though the code below
// compiled without it.  ostream::operator<<(const void*) is a MEMBER and is always found; the one for
// const char* is a FREE FUNCTION TEMPLATE in <ostream>, and a C++20 module does not export the free
// operators a header-including TU happens to have seen.  Without this include every string literal
// below silently printed as a hex ADDRESS -- and BasisSetID() is a cache key.
module qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.PGData;
import std.compat;
import qchem.Blaze;

namespace qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD
{
    void PGData::Init(std::vector<const Block*>& blocks, std::shared_ptr<const PrimitiveStore> store)
{
    if (!store) throw std::invalid_argument("PGData::Init: no PrimitiveStore (a host passes its parent's)");
    itsStore=std::move(store);
     for (auto bl:blocks)
        for (auto p:bl->itsPols)
        {
            radials.push_back(bl->itsRadial);
            pols.push_back(p);
        }
   
    
    size_t N=radials.size();
    ns.resize(N);
    for (size_t i=0;i<N;i++)
        ns[i]=radials[i]->Overlap2C(Primitives(), *radials[i],pols[i],pols[i]);
    ns=1.0/blazem::sqrt(ns);
    BuildReaches();          // eager: the pointwise screen must be ready before any threaded sweep
    // The function list (eager, as the reaches): one contraction per run of consecutive functions on one radial, each function its own monomial.
    std::vector<FunctionList::Input> in;
    for (size_t i=0;i<N;)
    {
        const GaussianRF& rf=*radials[i];
        FunctionList::Input x{rf.GetCenter(), rf.GetExponents(), rf.GetCoeffs(), rf.GetL(), {}, {}, {}};
        const size_t begin=i;
        for (; i<N && radials[i]==&rf; i++) x.monomials.push_back(pols[i]);
        x.norms.resize(i-begin);
        for (size_t f=begin;f<i;f++) x.norms[f-begin]=ns[f];
        in.push_back(std::move(x));
    }
    itsFunctions=FunctionList(std::move(in));
}

void PGData::Init(const FunctionList& list, std::shared_ptr<const PrimitiveStore> store)
{
    if (!store) throw std::invalid_argument("PGData::Init: no PrimitiveStore");
    itsStore=std::move(store);
    itsFunctions=list;
    ns=list.Norms();
    for (const auto& [k, m] : std::views::enumerate(list.LMultiplets()))
    {
        if (!m.IsIdentity()) throw std::invalid_argument("PGData::Init: contraction "+std::to_string(k)+" is not Cartesian");
        itsOwnRadials.push_back(std::make_shared<const GaussianRF>(GaussianRF::FromNormedCoeffs(m.coefficients, list.Exponents(size_t(k)), list.Centre(size_t(k)), m.radialL)));
        for (const auto& p : m.monomials)
        {
            radials.push_back(itsOwnRadials.back().get());
            pols.push_back(Polarization(p));
        }
    }
}

// The per-function magnitude-screen radius (see the interface doc).  Scanned, not solved: a CONTRACTED
// radial is a sum of Gaussians and need not be monotone, so we walk out and keep the LAST radius whose
// bound still exceeds eps -- never the first one below it.  One-time and cheap (~1200 radial evaluations
// per function, against the millions of image evaluations it screens).
void PGData::BuildReaches()
{
    const double eps=1e-10;    // the house pointwise magnitude floor (BetaSupportRadius uses the same)
    const double h=0.05, rmax=60.0;
    itsReach.resize(size());
    for (size_t i=0;i<size();i++)
    {
        const GaussianRF& rf=*radials[i];
        const rvec3_t     c =rf.GetCenter();
        const int         L =pols[i].GetTotalL();
        double last=0.0;
        for (double d=0.0; d<=rmax; d+=h)
        {
            // |chi_i| <= ns * d^L * |R(d)|: R is spherically symmetric and |x^a y^b z^c| <= d^L over
            // every direction, so one radial ray bounds the whole sphere.
            const double bound=std::fabs(ns[i])*std::pow(d,double(L))*std::fabs(rf(c+rvec3_t(d,0,0)));
            if (bound>eps) last=d;
        }
        itsReach[i]=last+2.0*h;   // a small margin past the last significant radius
    }
}

// THE LATTICE SCREEN (lane S 2026-12-14; the bound is at ImageTailBound's declaration).  Per (radial, L) the UNIT envelope
// d^L |R(d)| is tabulated once, on the same h = 0.05 bohr ray as BuildReaches and with the same caveat: the table's running maximum from
// the right is the envelope at the samples, and a contracted radial could rise between two samples by a sliver the step cannot see (the
// pointwise floor's scan has carried that since 2026-08-20).  A function's T is |ns| x its unit T, so it asks the unit table at
// tau/|ns|.
namespace
{
constexpr double kScreenStep=0.05;    // bohr: BuildReaches' ray step
constexpr double kTailFloor =1e-45;   // e^{-amin t^2} at the table's end: times d^L <= 1e6 and the radial's coefficients, still far below any tau

double At(const std::vector<double>& bHat, double h, double x)
{
    if (x<=0.0) return bHat.empty() ? 0.0 : bHat[0];
    const size_t k=size_t(x/h);
    return k<bHat.size() ? bHat[k] : 0.0;
}
}

double ImageTailBound(const std::vector<double>& bHat, double h, const std::vector<double>& latticeNorms, double delta, double rho)
{
    double T=0.0;
    for (auto it=std::upper_bound(latticeNorms.begin(), latticeNorms.end(), rho-delta); it!=latticeNorms.end(); ++it)
    {
        const double b=At(bHat, h, std::max(rho, *it-delta));
        if (b==0.0 && *it-delta>=rho) break;   // sorted norms: every farther image reads past the table too
        T+=b;
    }
    return T;
}

double ImageTailReach(const std::vector<double>& bHat, double h, const std::vector<double>& latticeNorms, double delta, double tau)
{
    if (!(tau>0.0)) throw std::invalid_argument("ImageTailReach: tau must be > 0");
    size_t lo=0, hi=bHat.size();   // T(hi h) = 0 <= tau: every image past the table reads 0
    while (lo<hi)
    {
        const size_t mid=(lo+hi)/2;
        if (ImageTailBound(bHat, h, latticeNorms, delta, double(mid)*h)<=tau) hi=mid; else lo=mid+1;
    }
    return double(lo)*h;
}

double PGData::TailTableRadius() const
{
    double amin=1e300;
    for (const GaussianRF* rf : radials) for (double a : rf->GetExponents()) amin=std::min(amin,a);
    return radials.empty() ? 0.0 : std::sqrt(-std::log(kTailFloor)/amin);   // e^{-amin t^2} = 1e-45: x d^L and the coefficients stays far below any tau
}

double PGData::MaxReach() const
{
    double r=0.0;
    for (double x : itsReach) r=std::max(r,x);
    return r;
}

void PGData::BindLatticeScreen(const std::vector<double>& latticeNorms, double delta, double tau)
{
    if (!std::is_sorted(latticeNorms.begin(), latticeNorms.end())) throw std::invalid_argument("PGData::BindLatticeScreen: the lattice norms must be sorted");
    if (!(delta>=0.0)) throw std::invalid_argument("PGData::BindLatticeScreen: delta (the cell's circumradius) must be >= 0");
    itsScreenTau = tau>0.0 ? tau : 0.0;
    if (itsScreenTau==0.0) {BuildReaches(); return;}
    const double rmax=TailTableRadius();
    if (!latticeNorms.empty() && latticeNorms.back()<rmax+delta-1e-9)
        throw std::invalid_argument("PGData::BindLatticeScreen: the lattice norms stop at "+std::to_string(latticeNorms.back())
                                    +" bohr, short of the table radius + delta "+std::to_string(rmax+delta));
    // One unit table per RUN of consecutive functions on one radial (Init flattens an LMultiplet's components consecutively over the same
    // GaussianRF, one L per LMultiplet): the hoist operator() uses, so no lookup by pointer.
    std::vector<double> b;
    const GaussianRF* last=nullptr;
    itsReach.resize(size());
    for (size_t i=0;i<size();i++)
    {
        const GaussianRF& rf=*radials[i];
        const int L=pols[i].GetTotalL();
        if (&rf!=last)
        {
            last=&rf;
            const rvec3_t c=rf.GetCenter();
            const size_t K=size_t(rmax/kScreenStep)+1;
            b.assign(K, 0.0);
            for (size_t k=0;k<K;k++)
            {
                const double d=double(k)*kScreenStep;
                b[k]=std::pow(d,double(L))*std::fabs(rf(c+rvec3_t(d,0,0)));
            }
            for (size_t k=K-1;k-->0;) b[k]=std::max(b[k],b[k+1]);   // the running maximum from the right: non-increasing
        }
        else if (L!=pols[i-1].GetTotalL()) throw std::logic_error("PGData::BindLatticeScreen: two L on one radial run (Init's layout changed)");
        const double n=std::fabs(ns[i]);
        itsReach[i] = n==0.0 ? 0.0 : ImageTailReach(b, kScreenStep, latticeNorms, delta, itsScreenTau/n);
    }
}

// Geometry-aware cache identity of the whole molecular basis.  An atom's radial x angular is a
// complete key (centre pinned at the nucleus), but a molecule also needs the centres: overlap,
// kinetic and the 2-electron ERIs are all orientation-dependent, so two geometries with the same
// basis must not collide.  We fold radial, centre and polarization per function into one string.
std::string PGData::BasisSetID() const
{
    std::ostringstream os;
    os << " PG { ";   // distinct from PG so the global integral cache never serves PG's
                       // matrices to PG (and vice-versa): each tree computes independently.
    // EXACT (2026-11-12, OpenWork §3): the radial's L, exponents AND coefficients (TypeID) and its centre (KeyString), never a streamed
    // double -- operator<< printed 6 significant digits and no coefficients, so geometries 3e-6 bohr apart shared every integral.
    for (size_t i=0;i<radials.size();++i)
        os << radials[i]->TypeID() << "@" << KeyString(radials[i]->GetCenter()) << ":" << pols[i] << " ";
    os << "}";
    return os.str();
}

std::vector<size_t> PGData::ComponentSites(const Structure* st, const char* who) const
{
    std::vector<rvec3_t> R; st->ForEachSite([&](int, const rvec3_t& r, bool){ R.push_back(r); });
    std::vector<size_t> atom(size());
    for (size_t i=0;i<size();i++)
    {
        const rvec3_t c=radials[i]->GetCenter();
        size_t best=R.size(); double d2=0.0;
        for (size_t a=0;a<R.size();a++) { const rvec3_t d=R[a]-c; const double e=d*d; if (best==R.size() || e<d2) {best=a; d2=e;} }
        if (best==R.size() || d2>1e-20)
            throw std::logic_error(std::string(who)+": function "+std::to_string(i)+" sits on no site of the structure");
        atom[i]=best;
    }
    return atom;
}

}