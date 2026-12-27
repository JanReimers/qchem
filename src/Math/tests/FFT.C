// File: src/Math/tests/FFT.C  Tests for qchem.FFT: any length, one and three dimensions, against the direct sum.
#include "gtest/gtest.h"
#include <complex>
#include <cmath>
import qchem.FFT;
import qchem.Constants;   // Pi
import qchem.Types;
import qchem.Blaze;   // scalar /= on cvec_t (the blaze operators live in Blaze's global fragment)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
using namespace qchem;

using qchem::FFT::FFT1D;
using qchem::FFT::FFT3D;

namespace
{
// O(N^2) reference 1-D DFT (unnormalised), same sign convention as FFT1D.
cvec_t DirectDFT1(const cvec_t& x, int sign)
{
    size_t n=x.size();
    cvec_t X(n);
    for (size_t k=0; k<n; ++k)
    {
        dcmplx s(0,0);
        for (size_t j=0; j<n; ++j)
        {
            double a=sign*2.0*Pi*double(j*k)/double(n);
            s += x[j]*dcmplx(std::cos(a),std::sin(a));
        }
        X[k]=s;
    }
    return X;
}

cvec_t Ramp(size_t n)   // a deterministic, non-symmetric test signal
{
    cvec_t x(n);
    for (size_t i=0; i<n; ++i) x[i]=dcmplx(0.3*double(i)-1.0, 0.7-0.2*double(i));
    return x;
}

double MaxAbsDiff(const cvec_t& a, const cvec_t& b)
{
    double m=0;
    for (size_t i=0; i<a.size(); ++i) m=qchem::NanMax(m, std::abs(a[i]-b[i]));
    return m;
}
} //anon

TEST(FFT, Forward1DMatchesDirectDFT)
{
    for (size_t n : {1u,2u,4u,16u,32u, 3u,12u,45u, 7u,22u,97u})   // powers of two, 5-smooth, and other lengths, a prime included
    {
        const cvec_t x=Ramp(n);
        for (int sign : {-1,+1}) EXPECT_LT(MaxAbsDiff(FFT1D(x,sign), DirectDFT1(x,sign)), 1e-10) << "n="<<n<<" sign="<<sign;
    }
}

TEST(FFT, RoundTrip1D)
{
    for (size_t n : {2u,64u, 45u, 97u})
    {
        const cvec_t x=Ramp(n);
        cvec_t y=FFT1D(FFT1D(x,-1),+1);   // forward, then inverse (unnormalised)
        y/=double(n);         // normalise
        EXPECT_LT(MaxAbsDiff(y,x), 1e-10) << "n="<<n;
    }
}

TEST(FFT, RoundTrip3D)
{
    ivec3_t n(4,8,2);
    size_t N=size_t(n.x)*n.y*n.z;
    cvec_t x=Ramp(N);
    cvec_t y=FFT3D(x, n, -1);
    y=FFT3D(y, n, +1);
    y/=double(N);
    EXPECT_LT(MaxAbsDiff(y,x), 1e-10);
}

// 3-D forward FFT == the separable product of 1-D DFTs (checked element-wise against a triple direct sum).
TEST(FFT, Forward3DMatchesDirect)
{
    ivec3_t n(4,4,2);
    size_t n0=n.x, n1=n.y, n2=n.z, N=n0*n1*n2;
    cvec_t x=Ramp(N);
    cvec_t X=FFT3D(x, n, -1);

    for (size_t k0=0;k0<n0;++k0) for (size_t k1=0;k1<n1;++k1) for (size_t k2=0;k2<n2;++k2)
    {
        dcmplx s(0,0);
        for (size_t j0=0;j0<n0;++j0) for (size_t j1=0;j1<n1;++j1) for (size_t j2=0;j2<n2;++j2)
        {
            double a=-2.0*Pi*(double(j0*k0)/n0 + double(j1*k1)/n1 + double(j2*k2)/n2);
            s += x[(j0*n1+j1)*n2+j2]*dcmplx(std::cos(a),std::sin(a));
        }
        EXPECT_LT(std::abs(X[(k0*n1+k1)*n2+k2]-s), 1e-10);
    }
}

TEST(FFT, Next5Smooth)
{
    using qchem::FFT::Next5Smooth;
    EXPECT_EQ(Next5Smooth(1),   1u);
    EXPECT_EQ(Next5Smooth(16), 16u);   // pow2 stays itself
    EXPECT_EQ(Next5Smooth(17), 18u);   // 2*3^2
    EXPECT_EQ(Next5Smooth(33), 36u);   // 2^2*3^2  (the CP2K NaF raster)
    EXPECT_EQ(Next5Smooth(37), 40u);   // 2^3*5
    EXPECT_EQ(Next5Smooth(41), 45u);   // 3^2*5
    EXPECT_EQ(Next5Smooth(129),135u);  // 3^3*5  (vs pow2 padding's 256 -- the raster-volume lever)
    EXPECT_EQ(Next5Smooth(73), 75u);   // 3*5^2
    auto smooth=[](size_t m) {for (size_t p : {2,3,5}) while (m%p==0) m/=p; return m==1;};
    for (size_t n=1; n<=1000; n++)     // against the definition: the first smooth number from n on, n itself included
    {
        size_t m=n;
        while (!smooth(m)) m++;
        EXPECT_EQ(Next5Smooth(n), m) << n;
    }
}

TEST(FFT, Forward3DMixedRadixMatchesDirect)
{
    ivec3_t n(6,10,9);                 // 2*3, 2*5, 3^2 -- all three axes non-pow2
    size_t n0=n.x, n1=n.y, n2=n.z, N=n0*n1*n2;
    cvec_t x=Ramp(N);
    cvec_t X=FFT3D(x, n, -1);
    for (size_t k0=0;k0<n0;++k0) for (size_t k1=0;k1<n1;++k1) for (size_t k2=0;k2<n2;++k2)
    {
        dcmplx s(0,0);
        for (size_t j0=0;j0<n0;++j0) for (size_t j1=0;j1<n1;++j1) for (size_t j2=0;j2<n2;++j2)
        {
            double a=-2.0*Pi*(double(j0*k0)/n0 + double(j1*k1)/n1 + double(j2*k2)/n2);
            s += x[(j0*n1+j1)*n2+j2]*dcmplx(std::cos(a),std::sin(a));
        }
        EXPECT_LT(std::abs(X[(k0*n1+k1)*n2+k2]-s), 1e-9);
    }
}

TEST(FFT, RoundTrip3DMixedRadix)
{
    for (ivec3_t n : {ivec3_t(36,36,36), ivec3_t(12,45,8), ivec3_t(6,10,15)})
    {
        size_t N=size_t(n.x)*n.y*n.z;
        cvec_t x=Ramp(N);
        cvec_t y=FFT3D(x, n, -1);
        y=FFT3D(y, n, +1);
        y/=double(N);
        EXPECT_LT(MaxAbsDiff(y,x), 1e-9) << "n=("<<n.x<<","<<n.y<<","<<n.z<<")";
    }
}

// Powers of two along two axes and not along the third.
TEST(FFT, Forward3DMixedPow2AxesMatchesDirect)
{
    ivec3_t n(8,12,8);
    size_t n0=n.x, n1=n.y, n2=n.z, N=n0*n1*n2;
    cvec_t x=Ramp(N);
    cvec_t X=FFT3D(x, n, -1);
    for (size_t k0=0;k0<n0;++k0) for (size_t k1=0;k1<n1;++k1) for (size_t k2=0;k2<n2;++k2)
    {
        dcmplx s(0,0);
        for (size_t j0=0;j0<n0;++j0) for (size_t j1=0;j1<n1;++j1) for (size_t j2=0;j2<n2;++j2)
        {
            double a=-2.0*Pi*(double(j0*k0)/n0 + double(j1*k1)/n1 + double(j2*k2)/n2);
            s += x[(j0*n1+j1)*n2+j2]*dcmplx(std::cos(a),std::sin(a));
        }
        EXPECT_LT(std::abs(X[(k0*n1+k1)*n2+k2]-s), 1e-9);
    }
}

// Checked at the entry and thrown (qcMath review M7: they were asserts, dead in Release).
TEST(FFT, AWrongSizeOrSignThrows)
{
    for (size_t wrong : {7,9}) EXPECT_THROW(FFT3D(cvec_t(wrong, dcmplx(0.0)), ivec3_t(2,2,2), +1), std::invalid_argument) << wrong;
    EXPECT_THROW(FFT1D(cvec_t(6, dcmplx(0.0)), 0), std::invalid_argument);
    EXPECT_EQ(FFT1D(cvec_t(), +1).size(), 0u);
}
