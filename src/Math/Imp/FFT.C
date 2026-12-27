// File: Math/Imp/FFT.C  The two FFT engines' bodies (see the interface for the conventions and why there are two).
// Out of line so PocketFFT stays out of the qchem.FFT BMI (module review of qcMath, M2): one call per transform, nothing beside the
// transform itself.
module;
#include "pocketfft_hdronly.h"   // submodules/pocketfft (header-only; include path on qcMath, PRIVATE)
module qchem.FFT;
import std.compat;
import qchem.Constants;   // Pi

namespace qchem::FFT
{

void FFT1D(cvec_t& a, int sign)
{
    const size_t n=a.size();
    if (!IsPow2(n)) throw std::invalid_argument("FFT::FFT1D: length "+std::to_string(n)+" is not a power of two");
    // Decimation-in-time bit-reversal permutation.
    for (size_t i=1, j=0; i<n; ++i)
    {
        size_t bit=n>>1;
        for (; j & bit; bit>>=1) j^=bit;
        j^=bit;
        if (i<j) {dcmplx t=a[i]; a[i]=a[j]; a[j]=t;}
    }
    // Butterflies.
    for (size_t len=2; len<=n; len<<=1)
    {
        const double  ang=sign*2.0*Pi/double(len);
        const dcmplx  wlen(std::cos(ang), std::sin(ang));
        for (size_t i=0; i<n; i+=len)
        {
            dcmplx w(1.0,0.0);
            for (size_t k=0; k<len/2; ++k)
            {
                dcmplx u=a[i+k], v=a[i+k+len/2]*w;
                a[i+k]        =u+v;
                a[i+k+len/2]  =u-v;
                w*=wlen;
            }
        }
    }
}

cvec_t FFT3D(cvec_t data, const ivec3_t& n, int sign)
{
    if (data.size()!=size_t(n.x)*n.y*n.z)
        throw std::invalid_argument("FFT::FFT3D: "+std::to_string(data.size())+" values for a "+std::to_string(n.x)+"x"+std::to_string(n.y)
                                    +"x"+std::to_string(n.z)+" grid");
    const size_t n0=n.x, n1=n.y, n2=n.z;
    if (!(IsPow2(n0) && IsPow2(n1) && IsPow2(n2)))
    {
        // PocketFFT mixed-radix path.  Row-major C layout; strides in BYTES; unnormalised (fct=1),
        // matching the radix-2 convention exactly (verified by the pow2 cross-check in the unit tests).
        const pocketfft::shape_t  shape{n0,n1,n2};
        const ptrdiff_t cs=ptrdiff_t(sizeof(dcmplx));
        const pocketfft::stride_t stride{ptrdiff_t(n1*n2)*cs, ptrdiff_t(n2)*cs, cs};
        const pocketfft::shape_t  axes{0,1,2};
        pocketfft::c2c(shape, stride, stride, axes, sign==-1 /*==pocketfft::FORWARD*/,
                       data.data(), data.data(), 1.0);
        return data;
    }
    // Axis 2 (innermost, contiguous stride 1).
    for (size_t i0=0; i0<n0; ++i0)
        for (size_t i1=0; i1<n1; ++i1)
        {
            cvec_t line(n2);
            const size_t base=(i0*n1+i1)*n2;
            for (size_t i2=0; i2<n2; ++i2) line[i2]=data[base+i2];
            FFT1D(line, sign);
            for (size_t i2=0; i2<n2; ++i2) data[base+i2]=line[i2];
        }
    // Axis 1 (stride n2).
    for (size_t i0=0; i0<n0; ++i0)
        for (size_t i2=0; i2<n2; ++i2)
        {
            cvec_t line(n1);
            const size_t base=i0*n1*n2+i2;
            for (size_t i1=0; i1<n1; ++i1) line[i1]=data[base+i1*n2];
            FFT1D(line, sign);
            for (size_t i1=0; i1<n1; ++i1) data[base+i1*n2]=line[i1];
        }
    // Axis 0 (outermost, stride n1*n2).
    for (size_t i1=0; i1<n1; ++i1)
        for (size_t i2=0; i2<n2; ++i2)
        {
            cvec_t line(n0);
            const size_t base=i1*n2+i2, stride=n1*n2;
            for (size_t i0=0; i0<n0; ++i0) line[i0]=data[base+i0*stride];
            FFT1D(line, sign);
            for (size_t i0=0; i0<n0; ++i0) data[base+i0*stride]=line[i0];
        }
    return data;
}

} // namespace qchem::FFT
