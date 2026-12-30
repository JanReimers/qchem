// File: Calculation/tests/GeometryCache.C  THE INVARIANT: a geometry iteration builds a new Calculation; no cache outlives its geometry.
//
// doc/IntegralCacheOwnershipPlan.md S2b (lane H, 2026-11-13; the user: the cache must bust between geometry-optimization ITERATIONS, "not
// runs iterations").  The geometry driver steps a surface: GeometryOptimizer's PESCost does R = map.At(q), then surface.ConvergeAt(R), and
// MoleculeSession::ConvergeAt builds a NEW MoleculeCalculation at R (a new basis, a new Hamiltonian, a new Coulomb-fit slot), carrying only
// the previous point's coefficients.  So every integral a point uses, owned by that point or keyed by its exact geometry, is the point's
// own.  If someone later RE-POINTS a live Calculation at a new Structure (or lets any cache outlive its geometry), THIS is the test that
// must catch it: step 2's Coulomb-fit metric, its solve, the orbital overlap and the orbital x fit 3-centre Coulomb tensor must DIFFER
// from step 1's and EQUAL a cold run's at step 2's geometry.
//
// Driven through MoleculeSession::ConvergeAt, the surface the optimizer steps, not through GeometryOptimizer itself: only a DFT run has
// a Coulomb fit, and (written when LDA's molecular XC route refused its force; it has one since lane B 2026-11-22) driving the surface
// directly keeps the claim independent of which terms have a force.  The iteration under test is the surface's step; the optimizer adds only the choice of R.
// "Cold" is a fresh session at step 2's geometry after the first one is gone and the string-keyed global integral cache is EMPTY.
#include "gtest/gtest.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <optional>
#include <string>
#include <vector>
#include "forward.H"

import qchem.MoleculeCalculation;
import qchem.Hamiltonian.Factory;   // Hamiltonian::Model
import qchem.StructureData;
import qchem.SCFParams;
import qchem.Types;
import qchem.BasisSet;
import qchem.BasisSet.Orbital_DFT_IBS;
import qchem.BasisSet.Internal.ThreeCentreSource;   // the per-block tables' faces (tests may cheat)
import qchem.BasisSet.PairProjection;          // DensePairProjectionIntegrator: one dispatching contraction of the 3-centre record
import qchem.BasisSet.Internal.BasisSetImp;     // NuclearBuilds: the point's basis's count (tests may cheat)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
import qchem.WaveFunction;       // tWaveFunction: the orbitals' own save
import qchem.StateSink.HDF5;     // H5StateSource: the file's layout, block by block
import qchem.StateSink.Memory;
import qchem.Testing.Scratch;   // ScratchDir: the scalar gate's state file
using namespace qchem;

//! What one geometry point holds, read through the point (a friend: the facade hands none of it out).
class GeometryCacheTests
{
public:
    struct Snapshot
    {
        rsmat_t                metric;     //!< the Coulomb fit's metric
        rvec_t                 solution;   //!< its solve on a fixed vector
        std::vector<rsmat_t>   overlap;           //!< per orbital block
        std::vector<rsmat_t>   repulsion3C;       //!< per orbital block: Σ_f a_f ⟨ij|f⟩ at a fixed a (the dense 3-centre tensor, contracted)
    };
    //! The point's run blocks, as its restores pair them (\c StateBlocks is private): the saved-state key gate below reads them.
    static std::vector<StateBlock> Blocks(const MoleculeCalculation& c) {return c.StateBlocks(false);}
    static const WaveFunction::tWaveFunction<double>& WaveFunctionOf(const MoleculeCalculation& c) {return *c.Iterator()->GetWaveFunction();}
    //! How many times the point's basis built its nuclear matrix for the point's structure (user ruling Q2, 2026-12-13: once).
    static size_t NuclearBuilds(const MoleculeCalculation& c)
    {
        return dynamic_cast<const BasisSet::BasisSetImp<double>&>(*c.BasisView()).NuclearBuilds(*c.itsStructure);   // a cheat: the count
    }
    static Snapshot Take(const MoleculeCalculation& c)
    {
        Snapshot s;
        const auto* slot=c.itsCoulombFit.Read();
        EXPECT_NE(slot, nullptr) << "the point's Coulomb fit slot was never filled";
        if (!slot || !*slot) return s;
        // The Dunlap face (an abstract-to-abstract cross-cast): the metric, its solve and the charges live there.
        const auto* nonOrtho=dynamic_cast<const BasisSet::FIT_CD_NonOrtho*>(slot->get());
        EXPECT_NE(nonOrtho, nullptr) << "the run's Coulomb fit is not the Dunlap (non-orthogonal) kind";
        if (!nonOrtho) return s;
        const BasisSet::FIT_CD_NonOrtho& fit=*nonOrtho;
        s.metric=fit.Repulsion().Ref();
        rvec_t a(fit.GetNumFunctions());
        for (size_t f=0;f<a.size();++f) a[f]=1.0/(1.0+f);
        s.solution=fit.SolveRepulsion(a);
        for (auto ibs : c.BasisView()->Iterate<BasisSet::Real_OIBS>())
        {
            s.overlap.push_back(ibs->MakeOverlap());
            const auto* tables=dynamic_cast<const BasisSet::BlockTables<double>*>(ibs);   // abstract face to abstract face
            EXPECT_NE(tables, nullptr);
            if (!tables) continue;
            const auto held=tables->ShareRepulsion3C(fit);
            s.repulsion3C.push_back(DensePairProjectionIntegrator<double>(*held, fit.Charge()).Adjoint(a));
        }
        return s;
    }
};

namespace
{
//! (S6: every run builds its own basis set and so its own caches; a run is cold by construction, there is nothing global to clear.)
template <class M> double MaxAbsDiff(const M& x, const M& y)
{
    EXPECT_EQ(x.rows(), y.rows()); EXPECT_EQ(x.columns(), y.columns());
    double d=0.0;
    for (size_t i=0;i<x.rows();++i) for (size_t j=0;j<x.columns();++j) d=qchem::NanMax(d, std::fabs(x(i,j)-y(i,j)));
    return d;
}
//! The largest element difference of every matrix in two snapshots, and the largest element (for a relative judgement).
struct Compared {double diff=0.0, scale=0.0;};
Compared Compare(const GeometryCacheTests::Snapshot& x, const GeometryCacheTests::Snapshot& y)
{
    Compared c;
    auto one=[&](const rsmat_t& a, const rsmat_t& b)
    {
        c.diff=std::max(c.diff, MaxAbsDiff(a, b));
        for (size_t i=0;i<a.rows();++i) for (size_t j=0;j<a.columns();++j) c.scale=qchem::NanMax(c.scale, std::fabs(a(i,j)));
    };
    one(x.metric, y.metric);
    EXPECT_EQ(x.solution.size(), y.solution.size());
    for (size_t k=0;k<std::min(x.solution.size(), y.solution.size());++k)
    {
        c.diff =qchem::NanMax(c.diff,  std::fabs(x.solution[k]-y.solution[k]));
        c.scale=qchem::NanMax(c.scale, std::fabs(x.solution[k]));
    }
    EXPECT_EQ(x.overlap.size(), y.overlap.size());
    EXPECT_EQ(x.repulsion3C.size(), y.repulsion3C.size());
    for (size_t b=0;b<std::min(x.overlap.size(), y.overlap.size());++b) one(x.overlap[b], y.overlap[b]);
    for (size_t b=0;b<std::min(x.repulsion3C.size(), y.repulsion3C.size());++b) one(x.repulsion3C[b], y.repulsion3C[b]);
    return c;
}
} //anon

TEST(GeometryCache, AGeometryIterationBuildsANewCalculationAndNoCacheOutlivesItsGeometry)
{
    const auto setup=MoleculeSetup::Resolve(StructureData::GetMolecule("H2O"), {.model=Hamiltonian::Model::LDA, .coulomb={.fit=Hamiltonian::CoulombFit::Auxiliary}, .molecule={.basis="dzvp"}});   // the Dunlap fit STATED: its metric and 3-centre tensor are the cache
    SCFParams scf;   // the default gate: the claim is about integrals, not the SCF tail
    std::vector<rvec3_t> R1, R2;
    GeometryCacheTests::Snapshot s1, s2, cold;
    {
        MoleculeSession pes(setup, scf);
        R1=pes.Reference().R;
        R2=R1;
        R2.back().y+=0.05;   // one H moves 0.05 bohr: a geometry step
        ASSERT_TRUE(bool(pes.ConvergeAt(std::nullopt, R1)));
        s1=GeometryCacheTests::Take(*pes.Current());
        // ONE NUCLEAR BUILD PER POINT (user ruling Q2, 2026-12-13; lane B's guard): a converged point's basis built V once, for its own
        // structure -- the SCF's every refresh reads the Ven term's one copy, and the next point is a NEW basis that builds its own.
        EXPECT_EQ(GeometryCacheTests::NuclearBuilds(*pes.Current()), 1u) << "step 1's basis built its nuclear matrix more than once";
        ASSERT_TRUE(bool(pes.ConvergeAt(std::nullopt, R2)));   // the SECOND iteration of one surface
        s2=GeometryCacheTests::Take(*pes.Current());
        EXPECT_EQ(GeometryCacheTests::NuclearBuilds(*pes.Current()), 1u) << "step 2's NEW basis built its nuclear matrix more than once";
    }   // the surface and its points are gone before the cache is cleared (its Get hands out references)
    {
        MoleculeSession fresh(setup, scf);
        ASSERT_TRUE(bool(fresh.ConvergeAt(std::nullopt, R2)));
        cold=GeometryCacheTests::Take(*fresh.Current());
    }
    const Compared moved=Compare(s2, s1), stale=Compare(s2, cold);
    std::printf("  [geometry cache] step 2 vs step 1: max|Δ| %.3e;  step 2 vs a cold run at step 2: max|Δ| %.3e  (largest element %.3e)\n",
                moved.diff, stale.diff, stale.scale);
    EXPECT_GT(moved.diff, 1e-6) << "step 2's fit metric, overlap and 3-centre tensor must move with the atom: a cache outlived its geometry";
    EXPECT_LE(stale.diff, 1e-13*stale.scale) << "step 2 must equal a cold run at its geometry: something carried step 1's integrals";
}

// A SAVED BLOCK RESTORES ONTO ITS OWN IRREP, NOT ITS POSITION (lane B 2026-12-12, controller's call; found by V-BLOCKED-MATRIX's census).
// Every restore -- a file restart, a session step's carry onto the next point -- pairs saved blocks with the run's.  It paired them by
// POSITION, checking only size and spin, so two same-spin, same-size irreps written in the other order passed every check and each
// restored onto the other (a file restart is also shielded by its fingerprint's joined irrep labels; a session step's carry is not).  N2 in
// D2h on dzvp has same-size irreps (the first pair found: Ag and B1u, 8 functions each): swap them in a state and each block must still
// come back with its own D, and the electron count must not change.  RED on the positional pairing (2026-12-12):
// Ag and B1u each restored the other's D, and the count read 99.9995 for 76.5591.
// The friend above is the one that can read a point's blocks; the gate needs no SCF (StateBlocks(false) walks the basis alone).
TEST(SavedStateKeys, TwoSameSizeIrrepsSwappedInAStateRestoreOntoTheirOwnIrreps)
{
    auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(StructureData::GetMolecule("N2"), {.model=Hamiltonian::Model::HF, .imposeSymmetry=true,
                                                                                  .molecule={.basis="dzvp"}})).TakeValue();
    const std::vector<StateBlock> blocks=GeometryCacheTests::Blocks(*c);
    // A state in the run's order whose block b holds D = (b+1) x a fixed symmetric pattern: each block's D names the block it belongs to.
    SavedState ordered;
    ordered.kind="molecule";
    for (size_t b=0;b<blocks.size();b++)
    {
        const size_t n=blocks[b].n();
        SavedBlock sb;
        sb.ms=int(blocks[b].irrep.ms);
        sb.irrep=blocks[b].Label();
        sb.real=true;
        mat_t<double> D(n, n);
        for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) D(i,j)=double(b+1)/(1.0+i+j);
        sb.D=SavedMatrix(std::move(D));
        ordered.blocks.push_back(std::move(sb));
    }
    // The first pair of same-spin, same-size blocks with different irreps.
    size_t p=blocks.size(), q=blocks.size();
    for (size_t i=0;i<blocks.size() && p==blocks.size();i++)
        for (size_t j=i+1;j<blocks.size();j++)
            if (blocks[i].irrep.ms==blocks[j].irrep.ms && blocks[i].n()==blocks[j].n() && blocks[i].Label()!=blocks[j].Label()) {p=i; q=j; break;}
    ASSERT_LT(q, blocks.size()) << "N2 in D2h on dzvp should have two same-size irreps: the gate needs a pair to swap";
    std::printf("  [saved-state keys] %zu blocks; swapping '%s' and '%s' (%zu functions each)\n", blocks.size(), blocks[p].Label().c_str(),
                blocks[q].Label().c_str(), blocks[p].n());
    SavedState swapped=ordered;
    std::swap(swapped.blocks[p], swapped.blocks[q]);

    // The D each run block gets back is the one saved under its irrep.
    const auto D=CheckedBlockDensities(swapped, blocks);
    ASSERT_TRUE(bool(D));
    for (size_t b=0;b<blocks.size();b++)
        EXPECT_EQ((*D)[b](0,0).real(), double(b+1)) << "run block " << b << " ('" << blocks[b].Label() << "') restored another irrep's D";
    // The electron count reads each D against its own irrep's overlap.
    EXPECT_EQ(Electrons(swapped, blocks), Electrons(ordered, blocks));
}

// A SAVED BLOCK AT ANOTHER k NEVER RESTORES (doc/StateSinkDesign.md §8 step 5: the solid's own k match became every kind's check).  Labelled
// blocks pair by their k already; a state with NO irrep labels (a solid 1.x file) pairs by position, where the check is all that stands
// between a block and another k's D once the fingerprint has passed.  A pure check on the blocks, so a molecule's serve, given a k.
TEST(SavedStateKeys, AnUnlabelledBlockAtAnotherKIsABrokenInvariantNotARestore)
{
    auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(StructureData::GetMolecule("H2O"), {.model=Hamiltonian::Model::HF,
                                                                                   .molecule={.basis="dzvp"}})).TakeValue();
    std::vector<StateBlock> blocks=GeometryCacheTests::Blocks(*c);
    SavedState st;
    st.kind="solid";
    for (StateBlock& b : blocks)
    {
        b.extras["k"]={0.5, 0.0, 0.0};
        SavedBlock sb;
        sb.ms=int(b.irrep.ms);   // no irrep label, as a 1.x file holds none
        sb.real=true;
        sb.extras=b.extras;
        sb.D=SavedMatrix(mat_t<double>(b.n(), b.n(), 0.0));
        st.blocks.push_back(std::move(sb));
    }
    EXPECT_TRUE(bool(CheckedBlockDensities(st, blocks))) << "the same k restores";
    st.blocks.back().extras["k"]={0.0, 0.5, 0.0};
    EXPECT_THROW((void)CheckedBlockDensities(st, blocks), std::logic_error) << "another k";
    st.blocks.back().extras.clear();
    EXPECT_THROW((void)CheckedBlockDensities(st, blocks), std::logic_error) << "no k at all";
}

// THE SCALAR PER BLOCK, A MOLECULE (doc/StateSinkDesign.md §5, step 2; structure and scalar are orthogonal, user 2026-12-14): a molecule's
// blocks are real, and a save -> read -> restore keeps them real END TO END -- the file's D, S and C, and the D each run block gets back
// (CheckedBlockDensities) -- with no complex matrix on the path.  (Before step 2 the record held only complex matrices: the reader
// promoted every block and the restore check handed back complex D's.)  H2O in C2v (four irreps, so more than one block).
TEST(SavedStateKeys, AMoleculesRealBlocksStayRealFromTheFileToTheRestoredDensity)
{
    auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(StructureData::GetMolecule("H2O"), {.model=Hamiltonian::Model::HF, .imposeSymmetry=true,
                                                                                   .molecule={.basis="dzvp"}})).TakeValue();
    ASSERT_TRUE(bool(c->Converge()));
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("h2o_c2v_hf.h5");
    c->SaveState(path);
    const auto saved=ReadState(path);
    ASSERT_TRUE(saved) << saved.Error().details;
    const std::vector<StateBlock> blocks=GeometryCacheTests::Blocks(*c);
    ASSERT_GT(blocks.size(), 1u) << "H2O in C2v should have more than one irrep block";
    ASSERT_EQ(saved->blocks.size(), blocks.size());
    for (const SavedBlock& b : saved->blocks)
    {
        EXPECT_TRUE(b.real);
        EXPECT_TRUE(b.D.HoldsReal()) << "block " << b.irrep << "'s D was promoted on the way in";
        EXPECT_TRUE(b.C.HoldsReal()) << "block " << b.irrep << "'s C was promoted on the way in";
    }
    const auto D=CheckedBlockDensities(*saved, blocks);
    ASSERT_TRUE(bool(D)) << D.Error().details;
    ASSERT_EQ(D->size(), blocks.size());
    for (size_t b=0;b<blocks.size();b++)
    {
        EXPECT_TRUE((*D)[b].HoldsReal()) << "run block " << blocks[b].Label() << " got its D back complex";
        // the D restored is the D saved, symmetrised: the saved one is symmetric to roundoff (f c_a c_b and f c_b c_a round apart), so
        // they agree to a few ulps of the block's largest element
        const SavedMatrix& s=saved->blocks[SavedIndexFor(*saved, blocks, b)].D;
        const mat_t<double>& r=(*D)[b].Of<double>();
        double worst=0.0, scale=0.0;
        for (size_t i=0;i<r.rows();i++)
            for (size_t j=0;j<r.columns();j++) {worst=qchem::NanMax(worst, std::fabs(r(i,j)-s(i,j).real())); scale=qchem::NanMax(scale, std::fabs(r(i,j)));}
        EXPECT_LE(worst, 4*std::numeric_limits<double>::epsilon()*scale) << "run block " << blocks[b].Label();
    }
}

// EVERY BLOCK OF THE FILE IS WHAT THE RUN'S OBJECTS WROTE (doc/StateSinkDesign.md step 4): the basis set's description, the density's D, the
// wave function's orbitals, and nothing else (no overlap).  The parts come from different objects, so they are checked against each other:
// Σ_i f_i c_i c_i^T of the saved orbitals is the saved D, block by block, and C^T S C = 1 in the run's own overlap.  H2O in C2v.
TEST(SavedStateKeys, EveryBlockHoldsTheBasisTheDensityAndTheOrbitalsAndTheyAgree)
{
    auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(StructureData::GetMolecule("H2O"), {.model=Hamiltonian::Model::HF, .imposeSymmetry=true,
                                                                                   .molecule={.basis="dzvp"}})).TakeValue();
    ASSERT_TRUE(bool(c->Converge()));
    qchem::testsupport::ScratchDir scratch;
    const std::string path=scratch.File("h2o_c2v_blocks.h5");
    c->SaveState(path);
    const std::vector<StateBlock> blocks=GeometryCacheTests::Blocks(*c);
    ASSERT_GT(blocks.size(), 1u);
    {
        auto file=H5StateSource::OpenFile(path);
        ASSERT_TRUE(file) << file.Error();
        const auto all=(*file)->Open("blocks");
        ASSERT_EQ(all->Children().size(), blocks.size());
        for (size_t b=0;b<blocks.size();b++)
        {
            const auto g=all->Open(std::to_string(b));
            std::vector<std::string> data=g->Children(), attrs=g->AttrNames();
            std::ranges::sort(data); std::ranges::sort(attrs);
            EXPECT_EQ(data,  (std::vector<std::string>{"C", "D", "eps", "f"}));
            EXPECT_EQ(attrs, (std::vector<std::string>{"irrep", "ms", "n", "nmo", "real", "weight"}));
            EXPECT_EQ(g->AttrString("irrep"), blocks[b].Label()) << "the file keeps the run's block order";
        }
    }
    const auto saved=ReadState(path);
    ASSERT_TRUE(saved) << saved.Error().details;
    for (size_t b=0;b<blocks.size();b++)
    {
        const SavedBlock& sb=saved->blocks[b];
        rvec_t f(sb.f.size());
        for (size_t i=0;i<f.size();i++) f[i]=sb.f[i];
        const mat_t<double> D=BandDensity(sb.C, f).Of<double>(), &want=sb.D.Of<double>(), &C=sb.C.Of<double>();
        const auto Sb=blocks[b].Overlap<double>();
        const mat_t<double> one=blazem::trans(C)*mat_t<double>(mat_t<double>(Sb.Ref())*C);
        double dD=0.0, dOne=0.0;
        for (size_t i=0;i<D.rows();i++) for (size_t j=0;j<D.columns();j++) dD=qchem::NanMax(dD, std::fabs(D(i,j)-want(i,j)));
        for (size_t i=0;i<one.rows();i++) for (size_t j=0;j<one.columns();j++) dOne=qchem::NanMax(dOne, std::fabs(one(i,j)-(i==j ? 1.0 : 0.0)));
        EXPECT_LT(dD,   1e-12) << "block " << sb.irrep << ": the saved orbitals do not make the saved D";
        EXPECT_LT(dOne, 1e-11) << "block " << sb.irrep << ": the saved orbitals are not orthonormal in the run's own S";
    }
    // a spin this unpolarized run does not hold: refused, and nothing written
    MemoryStateSink sink;
    const auto none=sink.Open("none");
    EXPECT_THROW(GeometryCacheTests::WaveFunctionOf(*c).SaveBlock(Irrep(Spin::Up, blocks[0].irrep.sym), *none), std::logic_error);
    EXPECT_TRUE(MemoryStateSource(sink).Open("none")->Children().empty());
}
