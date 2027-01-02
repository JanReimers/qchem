// File: Symmetry/tests/OperationOnFunctionsUT.C  What a representation matrix MEANS, checked on the functions themselves.
//
// An operation g takes a function f to f(g^{-1} r).  Its matrix M says the same in the basis: phi_a(g^{-1} r) = sum_b M(b,a) phi_b(r) at every r.  So the
// functions are evaluated on both sides, at points of no symmetry, and nothing of the way M is built enters the test.
#include <gtest/gtest.h>
#include <cmath>
#include <complex>
#include <memory>
#include <vector>
import qchem.Symmetry.Lattice_3D.BlochOperationRep;
import qchem.Symmetry.OperationsOf;
import qchem.Symmetry.Molecule.LMultipletRep;   // CartesianRepFactory, SphericalRepFactory
import qchem.Symmetry.Molecule.OperationRep;
import qchem.Symmetry.Molecule.Internal.PointGroup;   // Op
import qchem.Constants;   // π
import qchem.NanMax;
import qchem.Blaze;

using namespace qchem;
using namespace qchem::Symmetry::Molecule;
using qchem::Symmetry::SeedKind;
using qchem::Symmetry::SeedList;
using qchem::Symmetry::StoredSeed;
using qchem::Symmetry::SymOp;
namespace SL=qchem::Symmetry::Lattice_3D;

namespace
{
//! Functions N_a P_a(r) exp(-zeta r^2) on one centre: each P_a a sum of monomials.
struct Functions
{
    qchem::Math::HarmonicC2S P; rvec_t N; double zeta;
    double operator()(size_t a, const rvec3_t& r) const
    {
        double p=0;
        for (const auto& [e,c] : P[a]) p+=c*std::pow(r.x,e.n)*std::pow(r.y,e.l)*std::pow(r.z,e.m);
        return N[a]*p*std::exp(-zeta*(r*r));
    }
};
//! s, p and the six Cartesian d functions, then the five spherical ones.  The norms differ inside each multiplet, on purpose.
const std::vector<Functions> kFunctions=
{
    {{{{{0,0,0},1.0}}}, {0.8}, 0.5},
    {{{{{1,0,0},1.0}}, {{{0,1,0},1.0}}, {{{0,0,1},1.0}}}, {1.3,0.7,1.1}, 0.6},
    {{{{{2,0,0},1.0}}, {{{1,1,0},1.0}}, {{{1,0,1},1.0}}, {{{0,2,0},1.0}}, {{{0,1,1},1.0}}, {{{0,0,2},1.0}}}, {0.6,1.0,0.9,0.7,1.2,0.5}, 0.7},
    {{{{{1,1,0},1.0}}, {{{0,1,1},1.0}}, {{{0,0,2},2.0},{{2,0,0},-1.0},{{0,2,0},-1.0}}, {{{1,0,1},1.0}}, {{{2,0,0},1.0},{{0,2,0},-1.0}}}, {1.0,1.4,0.3,0.8,0.5}, 0.8}
};
std::shared_ptr<const LMultipletRep> RepOf(size_t kind)
{
    if (kind==3) return SphericalRepFactory(kFunctions[kind].P);
    std::vector<qchem::Math::Monomial> e;
    for (const auto& p : kFunctions[kind].P) e.push_back(p[0].p);
    return CartesianRepFactory(e);
}
//! Every multiplet of kFunctions on every centre.
std::vector<StoredSeed> Basis(const std::vector<rvec3_t>& centres)
{
    std::vector<StoredSeed> b;
    for (const rvec3_t& c : centres)
        for (size_t k=0;k<kFunctions.size();k++) b.push_back({c, SeedKind{int(k)}, RepOf(k), kFunctions[k].N});
    return b;
}
const std::vector<rvec3_t> kPoints={{0.31,-0.42,0.77}, {1.13,0.58,-0.36}, {-0.64,1.21,0.49}, {0.05,0.93,1.68}, {2.2,1.7,3.4}};
}

TEST(OperationOnFunctions, AMoleculesMatrixMovesItsFunctions)
{
    const rvec3_t o(1.0,2.0,3.0), axis(1.0,-0.5,2.0);                                   // an axis through a point off the origin, along no axis of the frame
    const auto C3=Op::Cn(axis,3).W;
    rvec3_t arm=Cross(axis,rvec3_t(0,0,1)); arm=arm/std::sqrt(arm*arm);
    const std::vector<rvec3_t> ring={o+1.2*arm, o+1.2*(C3*arm), o+1.2*(C3*(C3*arm))};   // a flat triangle: C3, S3 and the mirrors hold
    const auto functions=Basis(ring);
    const SeedList basis(functions);
    for (const auto& W : {C3, Op::Sn(axis,3).W, Op::Sigma(axis).W, Op::Sigma(Cross(axis,arm)).W})
    {
        const rmat_t M=BuildOperationRep(basis, W, o, 1e-9), same=BuildOperationRep(basis, SymOp{W, o-W*o}, 1e-9);
        EXPECT_EQ(M, same);
        double worst=0;
        for (const rvec3_t& r0 : kPoints)
        {
            const rvec3_t r=o+0.7*r0, back=o+Transpose(W)*(r-o);
            for (size_t j=0;j<basis.NumSeeds();j++) for (size_t a=0;a<basis[j].NumFunctions();a++)
            {
                double sum=0;
                for (size_t i=0;i<basis.NumSeeds();i++) for (size_t b=0;b<basis[i].NumFunctions();b++) sum+=M(basis.First(i)+b,basis.First(j)+a)*kFunctions[size_t(basis[i].Kind())](b,r-basis[i].Centre());
                worst=NanMax(worst, std::fabs(sum-kFunctions[size_t(basis[j].Kind())](a,back-basis[j].Centre())));
            }
        }
        EXPECT_LT(worst, 1e-13);
    }
}

//! The same for Bloch orbitals of a hexagonal close-packed crystal (P6_3/mmc: a cell with no right angle in the plane, and half its operations with a translation).
//! The operation takes an orbital at k to one at k' = W^{-T} k.
TEST(OperationOnFunctions, ACrystalsMatrixMovesItsBlochOrbitals)
{
    const double a=4.0, c=6.5;
    const Matrix3D<double> A(a,-a/2,0, 0,a*std::sqrt(3.0)/2,0, 0,0,c);
    const std::vector<rvec3_t> f={{1.0/3,2.0/3,0.25}, {2.0/3,1.0/3,0.75}};
    const auto ops=OperationsOf(*qchem::Symmetry::StructureSymmetry::Detect(A, {12,12}, {f[0],f[1]}, 1e-6));
    ASSERT_EQ(ops.size(), 24u);
    const auto functions=Basis({A*f[0], A*f[1]});
    const SeedList basis(functions);
    const size_t nAO=basis.NumFunctions();
    auto bloch=[&](const rvec3_t& k, const rvec3_t& r)                                  // every orbital at r
    {
        std::vector<dcmplx> v(nAO, dcmplx(0.0));
        for (int x=-4;x<=4;x++) for (int y=-4;y<=4;y++) for (int z=-3;z<=3;z++)
        {
            const rvec3_t n(x,y,z), d=r-A*n;
            const dcmplx phase=std::polar(1.0, 2.0*π*(k*n));
            for (size_t s=0;s<basis.NumSeeds();s++) for (size_t i=0;i<basis[s].NumFunctions();i++) v[basis.First(s)+i]+=phase*kFunctions[size_t(basis[s].Kind())](i, d-basis[s].Centre());
        }
        return v;
    };
    for (const auto& [k,trim] : {std::pair(rvec3_t(0.11,0.23,0.37),false), std::pair(rvec3_t(0.5,0,0.5),false), std::pair(rvec3_t(0.5,0,0.5),true)})
        for (const SymOp& g : ops)
        {
            const mat_t<dcmplx> M=SL::BuildBlochOperationRep(basis, A, g, k, 1e-6, trim);
            const rvec3_t kp=SL::ImageOfK(g, k);
            const auto Winv=Invert(g.W);
            double worst=0;
            for (const rvec3_t& r0 : {kPoints[1], kPoints[4]})
            {
                const std::vector<dcmplx> from=bloch(k, A*(Winv*(Invert(A)*r0-g.tau))), to=bloch(kp, r0);
                for (size_t i=0;i<nAO;i++)
                {
                    dcmplx sum(0.0);
                    for (size_t j=0;j<nAO;j++) sum+=M(j,i)*to[j];
                    worst=NanMax(worst, std::abs(sum-from[i]));
                }
            }
            EXPECT_LT(worst, 1e-12) << "trim " << trim;
        }
}
