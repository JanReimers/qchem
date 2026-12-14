// File: LASolver/tests/Blocked.C  Blocked_LASolver + BlockedEigen (user rulings Q1-Q4 2026-12-14): one solver per SPATIAL block, both
// spins on it; the whole-run solves equal the per-block LASolver's bit for bit, at any thread count; a mismatch THROWS.
#include "gtest/gtest.h"
import qchem.LASolver.Blocked;
import qchem.Symmetry.Factory;   // YFactory: cheap spatial symmetries to key the blocks
import qchem.Parallel;           // ScopedWorkerThreads: the same solve serial and threaded in one process
import qchem.Blaze;
import std.compat;
using namespace qchem;

namespace
{
// A positive-definite overlap with a tag-dependent spectrum: S = 1 + c (all-ones off the diagonal scaled down), well-conditioned.
template <class U> hmat_t<U> Overlap(size_t n, double tag)
{
    hmat_t<U> S(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
    {
        const double re= i==j ? 1.0+0.1*tag : 0.2/(1.0+double(i+j)+tag);
        if constexpr (std::is_same_v<U,double>) S(i,j)=re; else S(i,j)=U(re, i==j ? 0.0 : 0.05*(double(j)-double(i)));
    }
    return S;
}
template <class U> hmat_t<U> Hamiltonian(size_t n, double tag)
{
    hmat_t<U> H(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
    {
        const double re= i==j ? -1.0+double(i)+tag : 0.3/(1.0+double(j-i));
        if constexpr (std::is_same_v<U,double>) H(i,j)=re; else H(i,j)=U(re, i==j ? 0.0 : 0.1*tag);
    }
    return H;
}
sym_t Y(int l) {return Symmetry::YFactory(size_t(l));}
template <class U> SpatialBlockedSpectrum Spectrum(const std::vector<std::pair<int,size_t>>& blocks)
{
    SpatialBlockedSpectrum sp;
    for (const auto& [l,n] : blocks) sp.Add<U>(SpatialIrrep(Y(l)), ReadOnly<hmat_t<U>>(Overlap<U>(n, double(l))));
    return sp;
}
template <class M> bool SameBits(const M& a, const M& b)
{
    if (a.rows()!=b.rows() || a.columns()!=b.columns()) return false;
    for (size_t i=0;i<a.rows();i++) for (size_t j=0;j<a.columns();j++) if (!(a(i,j)==b(i,j))) return false;
    return true;
}
bool SameBits(const rvec_t& a, const rvec_t& b)
{
    if (a.size()!=b.size()) return false;
    for (size_t i=0;i<a.size();i++) if (!(a[i]==b[i])) return false;
    return true;
}
} // namespace

// THE CONTRACT: every block {ms, Γ} is solved on Γ's solver, and the answer is the per-block LASolver's, bit for bit -- the stage-(b)
// clients move onto this class with zero movers.  Both spins of one spatial block meet the SAME solver.
template <class U> void SolveEqualsPerBlock()
{
    const std::vector<std::pair<int,size_t>> blocks{{0,5},{1,4},{2,3}};
    const OrthoChoice choice{.ortho=Auto};
    const Blocked_LASolver bls(Spectrum<U>(blocks), choice);
    BlockedMatrix H;
    for (const auto& [l,n] : blocks) for (Spin s : {Spin::Up, Spin::Down})
        H.Of<U>()[Irrep(s, Y(l))]=Hamiltonian<U>(n, double(l)+(s==Spin::Up ? 0.0 : 0.5));
    const BlockedEigen E=bls.Solve(H);
    const BlockedEigen Eo=bls.SolveOrtho(bls.Transform(H));
    EXPECT_EQ(E.size(), 2*blocks.size());
    const BlockedMatrix& Hc=H;
    for (const auto& [l,n] : blocks)
    {
        const std::unique_ptr<LASolver<U>> ref=choice.MakeSolver<U>();
        ref->SetBasisOverlap(Overlap<U>(n, double(l)));
        for (Spin s : {Spin::Up, Spin::Down})
        {
            const Irrep irr(s, Y(l));
            const auto [C,e]=ref->Solve(Hc.Of<U>()[irr].Ref());
            EXPECT_TRUE(SameBits(E.Of<U>(irr).C, C)) << irr.Label();
            EXPECT_TRUE(SameBits(E.Of<U>(irr).e, e)) << irr.Label();
            EXPECT_EQ(E.Of<U>(irr).Cprime.rows(), 0u) << "Solve keeps no frame coefficients";
            const auto [Co,Cp,eo]=ref->SolveOrtho(ref->Transform(Hc.Of<U>()[irr].Ref()));
            EXPECT_TRUE(SameBits(Eo.Of<U>(irr).C, Co)) << irr.Label();
            EXPECT_TRUE(SameBits(Eo.Of<U>(irr).Cprime, Cp)) << irr.Label();
            EXPECT_TRUE(SameBits(Eo.Of<U>(irr).e, eo)) << irr.Label();
        }
    }
}
TEST(Blocked_LASolver, RealSolveEqualsThePerBlockSolverBitForBit)    {SolveEqualsPerBlock<double>();}
TEST(Blocked_LASolver, ComplexSolveEqualsThePerBlockSolverBitForBit) {SolveEqualsPerBlock<dcmplx>();}

// A mixed run (a solid's real TRIM blocks beside complex ones): each block is solved at its own scalar, and a lookup at the other
// scalar THROWS rather than answering for a block it does not hold.
TEST(Blocked_LASolver, MixedScalarsSolveEachBlockAtItsOwnScalar)
{
    SpatialBlockedSpectrum sp;
    sp.Add<double>(SpatialIrrep(Y(0)), ReadOnly<hmat_t<double>>(Overlap<double>(4, 0.0)));
    sp.Add<dcmplx>(SpatialIrrep(Y(1)), ReadOnly<hmat_t<dcmplx>>(Overlap<dcmplx>(3, 1.0)));
    const Blocked_LASolver bls(sp, OrthoChoice{.ortho=Cholesky});
    BlockedMatrix H;
    H.Of<double>()[Irrep(Spin::None, Y(0))]=Hamiltonian<double>(4, 0.0);
    H.Of<dcmplx>()[Irrep(Spin::None, Y(1))]=Hamiltonian<dcmplx>(3, 1.0);
    const BlockedEigen E=bls.Solve(H);
    EXPECT_EQ(E.Of<double>(Irrep(Spin::None, Y(0))).e.size(), 4u);
    EXPECT_EQ(E.Of<dcmplx>(Irrep(Spin::None, Y(1))).e.size(), 3u);
    EXPECT_THROW(E.Of<dcmplx>(Irrep(Spin::None, Y(0))), std::out_of_range);
    EXPECT_THROW(bls.Of<dcmplx>(SpatialIrrep(Y(0))), std::out_of_range);
    EXPECT_NO_THROW(bls.Of<double>(SpatialIrrep(Y(0))));
}

// A block the run's basis does not hold, or one of another size, is a broken invariant: THROW, naming the block, never a silent skip.
TEST(Blocked_LASolver, AMatrixBlockWithNoOrAnotherSizedSpatialBlockThrows)
{
    const Blocked_LASolver bls(Spectrum<double>({{0,4}}), OrthoChoice{});
    BlockedMatrix absent;
    absent.Of<double>()[Irrep(Spin::Up, Y(1))]=Hamiltonian<double>(4, 0.0);
    EXPECT_THROW(bls.Solve(absent), std::out_of_range);
    BlockedMatrix resized;
    resized.Of<double>()[Irrep(Spin::Up, Y(0))]=Hamiltonian<double>(3, 0.0);
    EXPECT_THROW(bls.Solve(resized), std::logic_error);
    EXPECT_THROW(bls.Transform(resized), std::logic_error);
    EXPECT_THROW(bls.SolveOrtho(resized), std::logic_error);
}

// The blocks run through OuterFor, each into its own slot: the answer is the same BITS serial and threaded (CLAUDE.md: tests tolerate
// any thread count, and a change with the thread count is a code defect).  Eight blocks, so four threads take the outer loop.
TEST(Blocked_LASolver, SolveIsBitIdenticalAtAnyThreadCount)
{
    const std::vector<std::pair<int,size_t>> blocks{{0,6},{1,5},{2,6},{3,4}};
    const Blocked_LASolver bls(Spectrum<dcmplx>(blocks), OrthoChoice{.ortho=Eigen});
    BlockedMatrix H;
    for (const auto& [l,n] : blocks) for (Spin s : {Spin::Up, Spin::Down})
        H.Of<dcmplx>()[Irrep(s, Y(l))]=Hamiltonian<dcmplx>(n, double(l)+(s==Spin::Up ? 0.0 : 0.25));
    auto solveAt=[&](int threads){ ScopedWorkerThreads scope(threads); return bls.Solve(H); };
    const BlockedEigen serial=solveAt(1), threaded=solveAt(4);
    for (const Irrep& irr : serial.Irreps<dcmplx>())
    {
        EXPECT_TRUE(SameBits(serial.Of<dcmplx>(irr).C, threaded.Of<dcmplx>(irr).C)) << irr.Label();
        EXPECT_TRUE(SameBits(serial.Of<dcmplx>(irr).e, threaded.Of<dcmplx>(irr).e)) << irr.Label();
    }
}
// ...and so is SolveOrtho, the call the SCF's next-orbitals step makes (stage c2): U, U' and e, every block.
TEST(Blocked_LASolver, SolveOrthoIsBitIdenticalAtAnyThreadCount)
{
    const std::vector<std::pair<int,size_t>> blocks{{0,6},{1,5},{2,6},{3,4}};
    const Blocked_LASolver bls(Spectrum<dcmplx>(blocks), OrthoChoice{.ortho=Eigen});
    BlockedMatrix Fp;
    for (const auto& [l,n] : blocks) for (Spin s : {Spin::Up, Spin::Down})
        Fp.Of<dcmplx>()[Irrep(s, Y(l))]=Hamiltonian<dcmplx>(n, double(l)+(s==Spin::Up ? 0.0 : 0.25));
    auto solveAt=[&](int threads){ ScopedWorkerThreads scope(threads); return bls.SolveOrtho(Fp); };
    const BlockedEigen serial=solveAt(1), threaded=solveAt(4);
    ASSERT_EQ(serial.size(), 2*blocks.size());
    for (const Irrep& irr : serial.Irreps<dcmplx>())
    {
        EXPECT_TRUE(SameBits(serial.Of<dcmplx>(irr).C,      threaded.Of<dcmplx>(irr).C))      << irr.Label();
        EXPECT_TRUE(SameBits(serial.Of<dcmplx>(irr).Cprime, threaded.Of<dcmplx>(irr).Cprime)) << irr.Label();
        EXPECT_TRUE(SameBits(serial.Of<dcmplx>(irr).e,      threaded.Of<dcmplx>(irr).e))      << irr.Label();
    }
}
