// File: Symmetry/tests/IrrepColumnsUT.C  Up from a block to the unsorted functions and down again, with several partners.
//
// The matrices have no symmetry at all.  With one that has it, a sum that takes the first partner alone gives the right block, and nothing would show.
#include <gtest/gtest.h>
#include <cmath>
#include <complex>
#include <random>
#include <vector>
import qchem.Symmetry.IrrepColumns;
import qchem.NanMax;
import qchem.Blaze;

using namespace qchem;
using namespace qchem::Symmetry;

namespace
{
template <class T> T Draw(std::mt19937& g) {std::normal_distribution<double> n; if constexpr (std::is_same_v<T,dcmplx>) {const double a=n(g); return dcmplx(a,n(g));} else return n(g);}
template <class T> hmat_t<T> AnyHermitian(size_t n, std::mt19937& g)
{
    hmat_t<T> H(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) H(i,j)= i==j ? T(std::real(Draw<T>(g))) : Draw<T>(g);
    return H;
}
template <class T> std::vector<mat_t<T>> AnyPartners(size_t d, size_t rows, size_t columns, std::mt19937& g)
{
    std::vector<mat_t<T>> O(d, mat_t<T>(rows,columns));
    for (auto& o : O) for (size_t i=0;i<rows;i++) for (size_t j=0;j<columns;j++) o(i,j)=Draw<T>(g);
    return O;
}
template <class T> T TraceOfProduct(const hmat_t<T>& A, const hmat_t<T>& B)
{
    T t(0);
    for (size_t i=0;i<A.rows();i++) for (size_t j=0;j<A.rows();j++) t+=T(A(i,j))*T(B(j,i));
    return t;
}
//! The sums written out element by element.
template <class T> void Check(size_t d)
{
    std::mt19937 gen(7);
    const auto O=AnyPartners<T>(d, 6, 3, gen);
    const IrrepColumns<T> columns(O);
    EXPECT_EQ(columns.NumPartners(), d); EXPECT_EQ(columns.NumFunctions(), 3u); EXPECT_EQ(columns.NumUnsorted(), 6u);
    const hmat_t<T> F=AnyHermitian<T>(6, gen), D=AnyHermitian<T>(3, gen);
    const hmat_t<T> up=columns.Unsorted(D), down=columns.Block(F);
    auto conj=[](T x) {if constexpr (std::is_same_v<T,dcmplx>) return std::conj(x); else return x;};
    double miss=0;
    for (size_t i=0;i<6;i++) for (size_t j=0;j<6;j++)
    {
        T s(0); for (const auto& o : O) for (size_t a=0;a<3;a++) for (size_t b=0;b<3;b++) s+=o(i,a)*T(D(a,b))*conj(o(j,b));
        miss=NanMax(miss, std::abs(T(up(i,j))-s/double(d)));
    }
    for (size_t a=0;a<3;a++) for (size_t b=0;b<3;b++)
    {
        T s(0); for (const auto& o : O) for (size_t i=0;i<6;i++) for (size_t j=0;j<6;j++) s+=conj(o(i,a))*T(F(i,j))*o(j,b);
        miss=NanMax(miss, std::abs(T(down(a,b))-s/double(d)));
    }
    EXPECT_LT(miss, 1e-13*60) << d;
    EXPECT_LT(std::abs(TraceOfProduct<T>(D,down)-TraceOfProduct<T>(up,F)), 1e-12*60) << "the two directions are mirror images, d = " << d;
}
}

TEST(IrrepColumns, UpAndDownAreMirrorImagesForMatricesWithoutSymmetry)
{
    for (size_t d : {1,2,3,5}) {Check<double>(d); Check<dcmplx>(d);}
}

//! Every run of today has one partner: its numbers are the plain products', to the last bit.
TEST(IrrepColumns, OnePartnerIsThePlainProduct)
{
    std::mt19937 gen(3);
    const auto O=AnyPartners<double>(1, 5, 2, gen);
    const rsmat_t F=AnyHermitian<double>(5, gen), D=AnyHermitian<double>(2, gen);
    const rmat_t up=O[0]*D*blazem::trans(O[0]), down=blazem::trans(O[0])*F*O[0];
    const IrrepColumns<double> columns(O);
    const rsmat_t u=columns.Unsorted(D), b=columns.Block(F);
    for (size_t i=0;i<5;i++) for (size_t j=0;j<5;j++) EXPECT_EQ(u(i,j), 0.5*(up  (i,j)+up  (j,i)));
    for (size_t i=0;i<2;i++) for (size_t j=0;j<2;j++) EXPECT_EQ(b(i,j), 0.5*(down(i,j)+down(j,i)));
}

TEST(IrrepColumns, WhatDoesNotFitIsRefused)
{
    EXPECT_THROW(IrrepColumns<double>(std::vector<rmat_t>{}), std::invalid_argument);
    EXPECT_THROW(IrrepColumns<double>({rmat_t(4,2,0.0), rmat_t(4,3,0.0)}), std::invalid_argument);
    EXPECT_THROW(IrrepColumns<double>({rmat_t(4,2,0.0), rmat_t(5,2,0.0)}), std::invalid_argument);
    const IrrepColumns<double> columns({rmat_t(4,2,0.0)});
    EXPECT_THROW((void)columns.Unsorted(rsmat_t(4,0.0)), std::invalid_argument);
    EXPECT_THROW((void)columns.Block   (rsmat_t(2,0.0)), std::invalid_argument);
    EXPECT_EQ(IrrepColumns<double>({rmat_t(4,0)}).NumFunctions(), 0u) << "an irrep without functions";
}
