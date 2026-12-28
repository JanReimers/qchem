// File: src/Math/tests/DIIS.C  qchem.Math.DIIS: Pulay's bordered system.
#include "gtest/gtest.h"
import std.compat;
import qchem.Math.DIIS;
import qchem.Blaze;
using namespace qchem;

namespace
{
rsmat_t GramMatrix(const std::vector<rvec_t>& e)
{
    rsmat_t B(e.size(), 0.0);
    for (size_t i=0; i<e.size(); i++) for (size_t j=i; j<e.size(); j++) B(i,j)=blazem::dot(e[i],e[j]);
    return B;
}
double ResidualNorm(const std::vector<rvec_t>& e, const rvec_t& c)
{
    rvec_t r(e[0].size(), 0.0);
    for (size_t i=0; i<e.size(); i++) r+=c[i]*e[i];
    return blazem::norm(r);
}
}

TEST(DIIS, TheBorderIsOnesWithAZeroCorner)
{
    rsmat_t B(2, 0.0);
    B(0,0)=4.0; B(0,1)=-1.0; B(1,1)=3.0;
    const rsmat_t b=Math::DIIS::Bordered(B);
    ASSERT_EQ(b.rows(), 3u);
    EXPECT_EQ(b(0,0), 4.0); EXPECT_EQ(b(1,0), -1.0); EXPECT_EQ(b(1,1), 3.0);
    EXPECT_EQ(b(0,2), 1.0); EXPECT_EQ(b(2,1), 1.0); EXPECT_EQ(b(2,2), 0.0);
}

// Orthogonal errors of length 1, 2 and 3: minimising sum c_i^2 n_i^2 with sum c_i = 1 gives c_i proportional to 1/n_i^2.
TEST(DIIS, OrthogonalErrorsAreWeightedByTheirInverseSquareLength)
{
    const std::vector<rvec_t> e{rvec_t{1,0,0}, rvec_t{0,2,0}, rvec_t{0,0,3}};
    const rvec_t c=Math::DIIS::Coefficients(Math::DIIS::Bordered(GramMatrix(e)));
    const double sum=1.0+1.0/4+1.0/9;
    ASSERT_EQ(c.size(), 3u);
    for (size_t i=0; i<3; i++) EXPECT_NEAR(c[i], 1.0/double((i+1)*(i+1))/sum, 1e-15) << "i=" << i;
}

// The answer is the minimum: any other combination whose coefficients add up to 1 has a larger error.
TEST(DIIS, NoOtherCombinationHasASmallerError)
{
    const std::vector<rvec_t> e{rvec_t{1.0,0.3,-0.2,0.1}, rvec_t{-0.4,0.5,0.1,0.2}, rvec_t{0.2,-0.1,0.3,-0.4}};
    const rvec_t c=Math::DIIS::Coefficients(Math::DIIS::Bordered(GramMatrix(e)));
    EXPECT_NEAR(c[0]+c[1]+c[2], 1.0, 1e-14);
    const double best=ResidualNorm(e,c);
    for (size_t i=0; i<3; i++) for (double h : {-1e-2, 1e-2})
    {
        rvec_t d=c;
        d[i]+=h; d[(i+1)%3]-=h;
        EXPECT_GT(ResidualNorm(e,d), best) << "i=" << i << " h=" << h;
    }
}

// The caller drops old vectors when MinSV is small, so it must see a dependent pair and not a healthy one.
TEST(DIIS, MinSVIsZeroForDependentErrors)
{
    EXPECT_LT(Math::DIIS::MinSV(Math::DIIS::Bordered(GramMatrix({rvec_t{1,2}, rvec_t{1,2}}))), 1e-15);
    EXPECT_GT(Math::DIIS::MinSV(Math::DIIS::Bordered(GramMatrix({rvec_t{1,0}, rvec_t{0,1}}))), 0.5);
}
