// File: Math/Imp/FFT.C  The FFT bodies: calls into PocketFFT, which stays out of the qchem.FFT BMI.
module;
#include "pocketfft_hdronly.h"   // header-only; include path on qcMath, PRIVATE
module qchem.FFT;
import std.compat;

namespace qchem::FFT
{
namespace
{
//! PocketFFT's c2c over every axis of a row-major array: strides in BYTES, unnormalised (fct = 1).
cvec_t Transform(cvec_t data, const pocketfft::shape_t& shape, int sign)
{
    if (sign!=-1 && sign!=1) throw std::invalid_argument("FFT: sign is -1 or +1, not "+std::to_string(sign));
    if (data.size()==0) return data;   // PocketFFT refuses a zero length
    pocketfft::stride_t stride(shape.size());
    pocketfft::shape_t  axes(shape.size());
    ptrdiff_t s=ptrdiff_t(sizeof(dcmplx));
    for (size_t a=shape.size(); a-- > 0; ) {stride[a]=s; s*=ptrdiff_t(shape[a]); axes[a]=a;}
    pocketfft::c2c(shape, stride, stride, axes, sign==-1 /*==pocketfft::FORWARD*/, data.data(), data.data(), 1.0);
    return data;
}
} //anonymous

cvec_t FFT1D(cvec_t data, int sign)
{
    const size_t n=data.size();
    return Transform(std::move(data), {n}, sign);
}

cvec_t FFT3D(cvec_t data, const ivec3_t& n, int sign)
{
    if (n.x<0 || n.y<0 || n.z<0 || data.size()!=size_t(n.x)*n.y*n.z)
        throw std::invalid_argument("FFT::FFT3D: "+std::to_string(data.size())+" values for a "+std::to_string(n.x)+"x"+std::to_string(n.y)
                                    +"x"+std::to_string(n.z)+" grid");
    return Transform(std::move(data), {size_t(n.x),size_t(n.y),size_t(n.z)}, sign);
}

size_t Next5Smooth(size_t n)
{
    if (n<=1) return 1;
    size_t best=std::bit_ceil(n);                  // a power of two is 5-smooth: the bound to beat
    for (size_t p5=1; p5<best; p5*=5)
        for (size_t p35=p5; p35<best; p35*=3)
        {
            size_t s=p35;
            while (s<n) s<<=1;                     // s = p35 * 2^a >= n
            if (s<best) best=s;
        }
    return best;
}

} // namespace qchem::FFT
