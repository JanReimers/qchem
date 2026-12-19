// File: LASolver/tests/NearNullSubspace.C  The nnW column's quantity (lane S 2026-12-19): an orbital's share of its S-norm in the overlap
// directions below a level, on a 2x2 block with a known near-null pair, real and complex.
#include "gtest/gtest.h"
import qchem.LASolver.NearNullSubspace;
import qchem.Symmetry.Factory;   // YFactory: cheap spatial symmetries to key the blocks
import qchem.Blaze;
import std.compat;
using namespace qchem;

namespace
{
constexpr double kDelta=1e-6;   // S = [[1, 1-δ],[1-δ, 1]]: λ = δ along (1,-1)/√2 (two near-cancelling functions), 2-δ along (1,1)/√2
sym_t Y(int l) {return Symmetry::YFactory(size_t(l));}
template <class U> hmat_t<U> PairOverlap(double delta)
{
    hmat_t<U> S(2); S(0,0)=1.0; S(1,1)=1.0; S(0,1)=1.0-delta;
    return S;
}
//! The S-normalised orbital a (near-null function) + b (well-conditioned function), a^2+b^2 = 1, with a phase on the near-null part.
template <class U> vec_t<U> Orbital(double a, double b, U phase)
{
    const double s=1.0/std::sqrt(2.0), lo=std::sqrt(kDelta), hi=std::sqrt(2.0-kDelta);
    vec_t<U> C(2);
    C[0]=phase*U(a*s/lo)+U(b*s/hi);
    C[1]=-phase*U(a*s/lo)+U(b*s/hi);
    return C;
}
template <class U> void WeightIsTheNearNullShareOfTheNorm(U phase)
{
    SpatialBlockedSpectrum sp;
    sp.Add<U>(SpatialIrrep(Y(0)), ReadOnly<hmat_t<U>>(PairOverlap<U>(kDelta)));
    sp.Add<U>(SpatialIrrep(Y(1)), ReadOnly<hmat_t<U>>(PairOverlap<U>(0.5)));   // λ 0.5 and 1.5: no near-null direction
    const NearNullSubspace nn(sp, 1e-4);
    EXPECT_EQ(nn.Directions(), 1u);
    EXPECT_NEAR(nn.LambdaMin(), kDelta, 1e-12);
    const SpatialIrrep g(Y(0));
    // the orbital's near-null share is a^2, whatever its norm: the weight divides by C^H S C
    for (double a : {0.0, 0.3, 0.8, 1.0})
    {
        const double b=std::sqrt(1.0-a*a);
        EXPECT_NEAR(nn.Weight<U>(g, Orbital<U>(a, b, phase)), a*a, 1e-6) << "a " << a;
        EXPECT_NEAR(nn.Weight<U>(g, vec_t<U>(3.0*Orbital<U>(a, b, phase))), a*a, 1e-6) << "a " << a << ", the orbital scaled by 3";
    }
    EXPECT_EQ(nn.Weight<U>(SpatialIrrep(Y(1)), vec_t<U>{U(1.0), U(0.0)}), 0.0) << "a block with no near-null direction weighs 0";
}
} // namespace

TEST(NearNullSubspace, AnOrbitalsWeightIsItsNearNullShareOfTheSNormReal)    {WeightIsTheNearNullShareOfTheNorm<double>(1.0);}
TEST(NearNullSubspace, AnOrbitalsWeightIsItsNearNullShareOfTheSNormComplex) {WeightIsTheNearNullShareOfTheNorm<dcmplx>(dcmplx(0.6, 0.8));}

TEST(NearNullSubspace, AWiringDefectThrows)
{
    SpatialBlockedSpectrum sp;
    sp.Add<double>(SpatialIrrep(Y(0)), ReadOnly<hmat_t<double>>(PairOverlap<double>(kDelta)));
    EXPECT_THROW(NearNullSubspace(sp, 0.0), std::invalid_argument);
    const NearNullSubspace nn(sp, 1e-4);
    EXPECT_THROW(nn.Weight<double>(SpatialIrrep(Y(1)), vec_t<double>{1.0, 0.0}), std::out_of_range) << "no such block";
    EXPECT_THROW(nn.Weight<dcmplx>(SpatialIrrep(Y(0)), vec_t<dcmplx>{1.0, 0.0}), std::out_of_range) << "the block is real, not complex";
    EXPECT_THROW(nn.Weight<double>(SpatialIrrep(Y(0)), vec_t<double>{1.0, 0.0, 0.0}), std::invalid_argument) << "three coefficients for two functions";
}
