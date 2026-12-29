// File: readonlybench.C  V-CACHED-TABLE-RETURN prototype: the hot loops a cached-table client runs, through today's
// `const rsmat_t&` and through the owning read-only handle `ReadOnly<rsmat_t>` (qchem.Blaze), on
// Fit_IBS::Repulsion()-sized tables.  The real accessor (a ReadOnly since V-CACHED-TABLE-RETURN batch 1) is copied once into both faces.
//
//   OPENBLAS_NUM_THREADS=1 build/Release/CLIapps/readonlybench          (serial: the honest comparison)
//
// Each provider is reached through a VIRTUAL face, as a hub accessor is.  Loops:
//   elem/get-once   one Get, then sum_ij G(i,j) x_i y_j through the inline op(i,j)            (the common client)
//   elem/get-per-col  a Get per column (n Gets)                                                (a careless client)
//   elem/get-per-elem a Get per ELEMENT (n^2 Gets): the worst case, all Get overhead
//   gemv            y = G x as a Blaze expression (rsmat_t& vs ReadOnly::Ref())
//   gemm            Y = G X, X n x 16
//   deep-copy       option (2), plain T by value: what a caching realization would pay per Get
// Time per call = best of 7 trials, each repeated until >= 40 ms.
#include <chrono>
#include <cstdio>
#include <functional>
#include <memory>
#include <string>
#include <vector>
import qchem.BasisSet;                          // Real_BS
import qchem.BasisSet.Orbital_DFT_IBS;          // FIT_CD_NonOrtho (the Repulsion() face)
import qchem.BasisSet.Gaussian.Point.Factory;   // Gaussian::Factory
import qchem.Structure;
import qchem.Types;
import qchem.Blaze;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

using namespace qchem;

namespace
{
struct RefFace { virtual ~RefFace()=default; virtual const rsmat_t&  Repulsion() const=0; };   // today
struct ROFace  { virtual ~ROFace() =default; virtual ReadOnly<rsmat_t> Repulsion() const=0; };   // the prototype
struct RefSource : RefFace
{
    explicit RefSource(const rsmat_t& g) : itsG(g) {}
    const rsmat_t& Repulsion() const override {return itsG;}
    const rsmat_t& itsG;
};
struct ROSource : ROFace   // the CACHING realization: keeps shared_ptr<const rsmat_t>, hands out shares
{
    explicit ROSource(std::shared_ptr<const rsmat_t> g) : itsG(std::move(g)) {}
    ReadOnly<rsmat_t> Repulsion() const override {return ReadOnly<rsmat_t>(itsG);}
    std::shared_ptr<const rsmat_t> itsG;
};
struct CopySource { virtual ~CopySource()=default; virtual rsmat_t Repulsion() const {return itsG;} rsmat_t itsG; };

double Seconds(const std::function<double()>& f, double& sink)
{
    using clk=std::chrono::steady_clock;
    double best=1e300;
    for (int t=0;t<7;t++)
    {
        size_t reps=0; const auto t0=clk::now(); double el=0.0;
        do { sink+=f(); reps++; el=std::chrono::duration<double>(clk::now()-t0).count(); } while (el<0.04);
        best=std::min(best, el/double(reps));
    }
    return best;
}
rsmat_t Synthetic(size_t n)
{
    rsmat_t S(n);
    for (size_t i=0;i<n;i++) for (size_t j=0;j<=i;j++) S(i,j)=1.0/(1.0+0.01*double(i-j)*double(i-j))+(i==j ? 1.0 : 0.0);
    return S;
}
//! The real accessor, wrapped: k water molecules (DZVP orbital basis, its CD fit basis), Fit_IBS::Repulsion() copied ONCE
//! into the caching realization's shared storage.
rsmat_t WaterRepulsion(int k)
{
    Molecule m;
    for (int w=0; w<k; w++)
    {
        const rvec3_t o(6.0*(w%3), 6.0*((w/3)%3), 6.0*(w/9));
        m.Insert(Site{8, o});
        m.Insert(Site{1, o+rvec3_t( 1.43042, 1.10715, 0.0)});
        m.Insert(Site{1, o+rvec3_t(-1.43042, 1.10715, 0.0)});
    }
    using namespace BasisSet::Gaussian;
    std::unique_ptr<BasisSet::Real_BS> bs(Factory(BasisSetData::DZVP, &m, Engine::MnD, Angular::Cartesian));
    std::unique_ptr<const BasisSet::rFIT_CD_ABS> fit(qchem::BasisSet::RequireDFT(&*bs, "test").CreateCDFitBasisSet(&m, {}));
    return RequireFace<BasisSet::FIT_CD_NonOrtho>(*fit, "readonlybench", "the density fit").Repulsion().Ref();   // the hub accessor (a ReadOnly since batch 1), copied once
}

void Bench(const std::string& name, const rsmat_t& G)
{
    const size_t n=G.rows();
    const RefSource ref(G);
    const ROSource  ro(std::make_shared<const rsmat_t>(G));
    CopySource cp; cp.itsG=G;
    const RefFace& R=ref; const ROFace& V=ro;
    rvec_t x(n), y(n); for (size_t i=0;i<n;i++) { x[i]=std::sin(0.1*i); y[i]=std::cos(0.07*i); }
    rmat_t X(n, 16); for (size_t i=0;i<n;i++) for (size_t c=0;c<16;c++) X(i,c)=std::sin(0.03*i+c);
    double sink=0.0;
    auto row=[&](const char* loop, double tRef, double tRO, double cRef, double cRO)
    {
        std::printf("%-12s n=%5zu  %-18s const&: %10.3e s  ReadOnly: %10.3e s  ratio %6.3f   (sums %.12e / %.12e)\n",
                    name.c_str(), n, loop, tRef, tRO, tRO/tRef, cRef, cRO);
    };
    auto elemRef=[&]{ const rsmat_t& g=R.Repulsion(); double s=0; for (size_t j=0;j<n;j++) for (size_t i=0;i<n;i++) s+=g(i,j)*x[i]*y[j]; return s; };
    auto elemRO =[&]{ const ReadOnly<rsmat_t> g=V.Repulsion(); double s=0; for (size_t j=0;j<n;j++) for (size_t i=0;i<n;i++) s+=g(i,j)*x[i]*y[j]; return s; };
    row("elem/get-once", Seconds(elemRef, sink), Seconds(elemRO, sink), elemRef(), elemRO());
    auto colRef=[&]{ double s=0; for (size_t j=0;j<n;j++) { const rsmat_t& g=R.Repulsion(); for (size_t i=0;i<n;i++) s+=g(i,j)*x[i]*y[j]; } return s; };
    auto colRO =[&]{ double s=0; for (size_t j=0;j<n;j++) { const ReadOnly<rsmat_t> g=V.Repulsion(); for (size_t i=0;i<n;i++) s+=g(i,j)*x[i]*y[j]; } return s; };
    row("elem/get-per-col", Seconds(colRef, sink), Seconds(colRO, sink), colRef(), colRO());
    auto pelRef=[&]{ double s=0; for (size_t j=0;j<n;j++) for (size_t i=0;i<n;i++) s+=R.Repulsion()(i,j)*x[i]*y[j]; return s; };
    auto pelRO =[&]{ double s=0; for (size_t j=0;j<n;j++) for (size_t i=0;i<n;i++) s+=V.Repulsion()(i,j)*x[i]*y[j]; return s; };
    row("elem/get-per-elem", Seconds(pelRef, sink), Seconds(pelRO, sink), pelRef(), pelRO());
    auto gemvRef=[&]{ const rvec_t z=R.Repulsion()*x; return z[n/2]; };
    auto gemvRO =[&]{ const ReadOnly<rsmat_t> g=V.Repulsion(); const rvec_t z=g.Ref()*x; return z[n/2]; };
    row("gemv", Seconds(gemvRef, sink), Seconds(gemvRO, sink), gemvRef(), gemvRO());
    auto gemmRef=[&]{ const rmat_t Z=R.Repulsion()*X; return Z(n/2, 7); };
    auto gemmRO =[&]{ const ReadOnly<rsmat_t> g=V.Repulsion(); const rmat_t Z=g.Ref()*X; return Z(n/2, 7); };
    row("gemm n x 16", Seconds(gemmRef, sink), Seconds(gemmRO, sink), gemmRef(), gemmRO());
    const CopySource& C=cp;
    auto copyGet=[&]{ const rsmat_t g=C.Repulsion(); return g(n/2, n/3); };
    auto roGet  =[&]{ const ReadOnly<rsmat_t> g=V.Repulsion(); return g(n/2, n/3); };
    auto refGet =[&]{ const rsmat_t& g=R.Repulsion(); return g(n/2, n/3); };
    const double tc=Seconds(copyGet, sink), tr=Seconds(roGet, sink), tf=Seconds(refGet, sink);
    std::printf("%-12s n=%5zu  %-18s const&: %10.3e s  ReadOnly: %10.3e s  T by value (deep copy): %10.3e s\n",
                name.c_str(), n, "one Get", tf, tr, tc);
    if (sink==42.0) std::printf("(sink)\n");
}
} // namespace

int main()
{
    for (int k : {1, 4, 12})
    {
        const rsmat_t G=WaterRepulsion(k);
        Bench("water x"+std::to_string(k), G);
    }
    for (size_t n : {800, 2000})
        Bench("synthetic", Synthetic(n));
    return 0;
}
