// File: src/Hamiltonian/Internal/Imp/Libxc_GGA.C  One GGA functional (exchange OR correlation) from libxc.
module;
#include <src/xc.h>
module qchem.Hamiltonian.Internal.Libxc_GGA;
import std.compat;
import qchem.Parallel;   // InnerThreads: the point chunks share the run's threads (1 inside an outer loop)

namespace qchem::Hamiltonian
{

Libxc_GGA::Libxc_GGA(int id)
{
    // THROWS, not an assert: the id is user-reachable (XCFunctional), and an assert is dead in Release.
    if (xc_func_init(&itsPol, id, XC_POLARIZED)!=0)
        throw std::invalid_argument("Libxc_GGA: libxc has no functional with id "+std::to_string(id)+" (or cannot initialise it spin-polarized)");
    if (itsPol.info->family!=XC_FAMILY_GGA)
    {
        const std::string name=itsPol.info->name;
        xc_func_end(&itsPol);
        throw std::invalid_argument("Libxc_GGA: libxc functional id "+std::to_string(id)+" ("+name+") is not a pure GGA -- an LDA, a "
                                    "hybrid (exact exchange) or a meta-GGA needs another evaluator");
    }
}

Libxc_GGA::~Libxc_GGA() {xc_func_end(&itsPol);}

bool Libxc_GGA::IsExchangeCorrelation() const {return itsPol.info->kind==XC_EXCHANGE_CORRELATION;}

TermRoles Libxc_GGA::Role() const
{
    switch (itsPol.info->kind)
    {
        case XC_EXCHANGE            : return TermRole::Exchange;
        case XC_CORRELATION         : return TermRole::Correlation;
        case XC_EXCHANGE_CORRELATION: return {TermRole::Exchange, TermRole::Correlation};
    }
    throw std::logic_error("Libxc_GGA::Role: libxc functional "+std::string(itsPol.info->name)+" is neither exchange nor correlation");
}

// THE POINTS IN CHUNKS, CONCURRENTLY (OpenWork §4 "A Becke-route GGA SCF iteration ran ~2/3 serial", fix 3, lane A 2026-12-17): libxc
// is pointwise (each point's e, v_rho, v_sigma read that point alone) and its work functions only read the shared, const func record, so
// the chunks are independent: every output is the serial one, bit for bit, at ANY thread count -- no sum is split.  The chunk size is a
// fixed count (a partition by npts alone), sized so a chunk's five input and five output arrays stay in L2 (~4096 x 15 doubles = 480 kB).
// LiCoO2 PBE+U k222 DZVP, ~340k Becke points: the call was ~0.25 s of a 2.57 s iteration, serial.
constexpr size_t kLibxcChunk=4096;
template <class F> static void ForEachChunk(size_t n, F&& fn)
{
    const size_t nchunk=(n+kLibxcChunk-1)/kLibxcChunk;
    auto one=[&](size_t c){ fn(c*kLibxcChunk, std::min(n, (c+1)*kLibxcChunk)); };
#ifdef QCHEM_OPENMP
    if (const int nt=qchem::InnerThreads(); nt>1 && nchunk>1)
    {
        std::exception_ptr first;
        #pragma omp parallel for schedule(dynamic,1) num_threads(nt)
        for (size_t c=0; c<nchunk; c++)
        {
            try { one(c); }
            catch (...)
            {
                #pragma omp critical (libxc_gga_chunk_throw)
                if (!first) first=std::current_exception();
            }
        }
        if (first) std::rethrow_exception(first);
        return;
    }
#endif
    for (size_t c=0; c<nchunk; c++) one(c);
}

// libxc's polarized layout: rho[2g+s], sigma[3g+{uu,ud,dd}], zk[g] (per PARTICLE of the total), vrho[2g+s], vsigma[3g+{uu,ud,dd}].
void Libxc_GGA::Evaluate(const GGAInput& in, GGAOutput& out) const
{
    const size_t n=in.size();
    if (n==0) return;
    ForEachChunk(n, [&](size_t lo, size_t hi)
    {
        const size_t m=hi-lo;
        std::vector<double> rho(2*m), sigma(3*m), zk(m), vrho(2*m), vsigma(3*m);
        for (size_t i=0;i<m;++i)
        {
            const size_t g=lo+i;
            rho[2*i  ]=in.up[g]>0.0 ? in.up[g] : 0.0;
            rho[2*i+1]=in.dn[g]>0.0 ? in.dn[g] : 0.0;
            sigma[3*i  ]=in.sigUU[g];
            sigma[3*i+1]=in.sigUD[g];
            sigma[3*i+2]=in.sigDD[g];
        }
        xc_gga_exc_vxc(&itsPol, m, rho.data(), sigma.data(), zk.data(), vrho.data(), vsigma.data());
        for (size_t i=0;i<m;++i)
        {
            const size_t g=lo+i;
            out.e   [g]+=zk[i]*(rho[2*i]+rho[2*i+1]);   // per particle -> per unit volume
            out.vUp [g]+=vrho[2*i  ];
            out.vDn [g]+=vrho[2*i+1];
            out.vsUU[g]+=vsigma[3*i  ];
            out.vsUD[g]+=vsigma[3*i+1];
            out.vsDD[g]+=vsigma[3*i+2];
        }
    });
}

// libxc's polarized second-derivative layout: v2rho2[3g+{uu,ud,dd}], v2rhosigma[6g+3s+c], v2sigma2[6g+{uu_uu,uu_ud,uu_dd,ud_ud,ud_dd,dd_dd}]
// -- the GGAKernel layout, so the copy is index for index.
void Libxc_GGA::EvaluateKernel(const GGAInput& in, GGAKernel& out) const
{
    if (!(itsPol.info->flags & XC_FLAGS_HAVE_FXC))
        throw std::invalid_argument(std::string("Libxc_GGA: libxc has no second derivative (fxc) for ")+itsPol.info->name);
    const size_t n=in.size();
    if (n==0) return;
    ForEachChunk(n, [&](size_t lo, size_t hi)
    {
        const size_t m=hi-lo;
        std::vector<double> rho(2*m), sigma(3*m), v2rr(3*m), v2rs(6*m), v2ss(6*m);
        for (size_t j=0;j<m;++j)
        {
            const size_t g=lo+j;
            rho[2*j  ]=in.up[g]>0.0 ? in.up[g] : 0.0;
            rho[2*j+1]=in.dn[g]>0.0 ? in.dn[g] : 0.0;
            sigma[3*j  ]=in.sigUU[g];
            sigma[3*j+1]=in.sigUD[g];
            sigma[3*j+2]=in.sigDD[g];
        }
        xc_gga_fxc(&itsPol, m, rho.data(), sigma.data(), v2rr.data(), v2rs.data(), v2ss.data());
        for (size_t j=0;j<m;++j)
        {
            const size_t g=lo+j;
            for (size_t i=0;i<3;i++) out.rr[i][g]+=v2rr[3*j+i];
            for (size_t i=0;i<6;i++) {out.rs[i][g]+=v2rs[6*j+i]; out.ss[i][g]+=v2ss[6*j+i];}
        }
    });
}

std::ostream& Libxc_GGA::Write(std::ostream& os) const
{
    return os << itsPol.info->name << " (libxc thresholds: density " << itsPol.dens_threshold << ", sigma " << itsPol.sigma_threshold << ")";
}

} //namespace
