// File: Math/Imp/NUFFT.C  The type-2 NUFFT plan's bodies (moved out of the interface, qcMath review M6).  Interpolate is per point
// and now one call each: beside its w^3 (up to 4096) multiply-adds, negligible.
module;
#include <cassert>
module qchem.NUFFT;
import std.compat;
import qchem.Constants;   // Pi
import qchem.NanMax;      // an error maximum keeps a NaN

namespace qchem::NUFFT
{
namespace
{
//! Component \a a of a fixed 3-vector (Vector3D has no indexing).
template <class T> T At(const Vector3D<T>& v, int a) {return a==0 ? v.x : (a==1 ? v.y : v.z);}
}

int Type2::WidthFor(double tol)
{
    if (!(tol>0.0)) throw std::invalid_argument("NUFFT::Type2: tolerance "+std::to_string(tol)+" must be > 0");
    return std::clamp(int(std::ceil(std::log10(1.0/tol)))+1, 2, 16);
}

double Type2::Bound() const
{
    double p=1.0;
    for (int a=0; a<3; a++) p*=1.0+AxisErrorMax(a);
    return p-1.0;
}

double Type2::AxisErrorMax(int a) const
{
    const int lo=At(itsLo,a), hi=At(itsHi,a), na=n[a];
    std::vector<double> ys;
    for (int i=0; i<512; i++) ys.push_back(i/512.0);
    for (double edge : {0.0, 0.5}) {ys.push_back(edge); ys.push_back(edge>0.0 ? edge-1e-12 : 1.0-1e-12);}
    double E=0.0;
    for (int k=lo; k<=hi; k++)
    {
        const double xi=2.0*Pi*k/na, inv=itsDeconv[a][k-lo];   // 1/psi^(xi)
        for (double y : ys)
        {
            const int j0=int(std::ceil(y-0.5*itsW));
            dcmplx s(0.0);
            for (int t=0; t<itsW; t++)
            {
                const int j=j0+t;
                s+=Kernel(y-j)*std::exp(dcmplx(0.0, xi*(j-y)));
            }
            E=NanMax(E, std::abs(inv*s-1.0));
        }
    }
    return E;
}

Type2::Type2(const ivec3_t& lo, const ivec3_t& hi, int w, int)
    : itsLo(lo), itsHi(hi), itsW(w), itsBeta(2.30*itsW)
{
    for (int a=0; a<3; a++)
    {
        // The alias error is governed by max|k|/n, not by the box's extent, so size from the SYMMETRIC hull
        // (an asymmetric box sized by its extent runs below sigma on that axis: measured 12x short at w 8).
        if (At(hi,a)<At(lo,a))
            throw std::invalid_argument("NUFFT::Type2: an empty index box on axis "+std::to_string(a)+" (hi "+std::to_string(At(hi,a))
                                        +" < lo "+std::to_string(At(lo,a))+")");
        const int nk=2*std::max(std::abs(At(lo,a)),std::abs(At(hi,a)))+1;
        n[a]=int(FFT::Next5Smooth(size_t(std::max(int(std::ceil(sigma*nk)), 2*itsW))));
    }
    itsN=ivec3_t(n[0],n[1],n[2]);
    for (int a=0; a<3; a++) itsDeconv[a]=MakeDeconvolution(a);
}

dcmplx Type2::Interpolate(const cvec_t& g, const rvec3_t& s) const
{
    if (g.size()!=size_t(itsN.x)*itsN.y*itsN.z)
        throw std::invalid_argument("NUFFT::Type2::Interpolate: a grid of "+std::to_string(g.size())+" values is not this plan's");
    constexpr int wMax=16;
    int    idx[3][wMax];
    double wt [3][wMax];
    for (int a=0; a<3; a++)
    {
        const double sa=At(s,a), y=n[a]*(sa-std::floor(sa));        // in [0, n)
        const int j0=int(std::ceil(y-0.5*itsW));
        for (int t=0; t<itsW; t++)
        {
            const int j=j0+t;
            idx[a][t]=int(Wrap(j,n[a]));
            wt [a][t]=Kernel(y-j);
        }
    }
    const size_t n1=itsN.y, n2=itsN.z;
    dcmplx f(0.0);
    for (int t0=0; t0<itsW; t0++)
    {
        dcmplx f1(0.0);
        for (int t1=0; t1<itsW; t1++)
        {
            const size_t base=(size_t(idx[0][t0])*n1+size_t(idx[1][t1]))*n2;
            dcmplx f2(0.0);
            for (int t2=0; t2<itsW; t2++) f2 += wt[2][t2]*g[base+idx[2][t2]];
            f1 += wt[1][t1]*f2;
        }
        f += wt[0][t0]*f1;
    }
    return f;
}

double Type2::Kernel(double x) const
{
    const double z=2.0*x/itsW, q=1.0-z*z;
    return q>0.0 ? std::exp(itsBeta*(std::sqrt(q)-1.0)) : 0.0;
}

std::vector<double> Type2::MakeDeconvolution(int a) const
{
    const int q=4*itsW+20;
    std::vector<double> x, wq;
    GaussLegendre(q, x, wq);                                    // on [-1, 1]
    const double half=0.5*itsW;
    const int lo=At(itsLo,a), hi=At(itsHi,a);
    std::vector<double> r(hi-lo+1);
    for (int k=lo; k<=hi; k++)
    {
        const double xi=2.0*Pi*k/n[a];
        double s=0.0;
        for (int i=0; i<q; i++)
        {
            const double xx=half*0.5*(x[i]+1.0);                // [0, w/2]
            s += wq[i]*Kernel(xx)*std::cos(xi*xx);
        }
        const double hat=2.0*half*0.5*s;                        // 2 * (w/4) * Sum
        assert(hat>0.0);
        r[k-lo]=1.0/hat;
    }
    return r;
}

void Type2::GaussLegendre(int q, std::vector<double>& x, std::vector<double>& w)
{
    x.assign(q,0.0); w.assign(q,0.0);
    for (int i=0; i<q; i++)
    {
        double z=std::cos(Pi*(i+0.75)/(q+0.5)), dp=0.0;
        for (int it=0; it<100; it++)
        {
            double p0=1.0, p1=z;
            for (int l=2; l<=q; l++) {const double p2=((2*l-1)*z*p1-(l-1)*p0)/l; p0=p1; p1=p2;}
            dp=q*(z*p1-p0)/(z*z-1.0);                 // P_q' from P_q, P_{q-1}
            const double dz=p1/dp;
            z-=dz;
            if (std::abs(dz)<1e-16) break;
        }
        x[i]=z; w[i]=2.0/((1.0-z*z)*dp*dp);
    }
}

} //namespace
