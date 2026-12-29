// File: M_BasisCache.C  The parent-made basis cache and the partner's instance identity (doc/IntegralCacheOwnershipPlan.md S3a, §3b).
//
// The orbital parent's cache keys ⟨ab|c⟩ by (the block, the fit's INSTANCE serial), never by the fit's address or content.  The §3b gate:
//   1. build a fit basis, fill its 3-centre table on an orbital block, destroy the fit;
//   2. the orbital cache frees EXACTLY those entries;
//   3. build a second fit at the SAME address (placement-new into the freed storage forces it);
//   4. it gets a different serial, MISSES, and fills fresh.
// The address-reuse half is the bug class the token exists for: in June 2026 a density keyed by its pointer was served a freed one's
// matrices at the same address (M_DFT_Water diverged at iteration 5, allocator-dependent).
#include "gtest/gtest.h"
#include <cstdint>
#include <memory>
#include <new>
#include <string>
#include <cmath>
#include <bit>                  // std::bit_cast (the bit-for-bit compare)
#include <blaze/math/expressions/DMatDMatEqualExpr.h>   // op== inside gtest (as DBCache.C)

import qchem.BasisSet.Gaussian.Point.Factory;                 // Factory, BasisSetData, Engine, Angular
import qchem.BasisSet.Gaussian.PG_Cart;                       // EFit_IBS: the concrete Coulomb fit (placement-new needs the type)
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;
import qchem.BasisSet.Gaussian.Point.BasisFiles;
import qchem.BasisSet.Internal.BasisSetImp;                   // the parent's BlockCache() (tests may cheat)
import qchem.BasisSet;
import qchem.BasisSet.Orbital_DFT_IBS;
import qchem.Structure;
import qchem.Types;
import qchem.Mesh;                                            // MeshParams (the δ fit's XC mesh)
import qchem.Symmetry;                                        // SymmetryOrder: the old δ table key
import qchem.BasisSet.Internal.PrimitiveStore;                // S5: the parent's primitive store
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD;        // NR_Evaluator::Primitives (tests may cheat)
import qchem.BasisSet.Orbital_1E_IBS;                         // Real_OIBS::Overlap
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;   // GaussianRF (a test may cheat: the kernels and the store directly)
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;
import qchem.Structure.MeshFactory;   // MakeMeshMaker: the quadrature a delta fit is built over (V-MESH-FACTORY step 4)
import qchem.Parallel;                 // OuterFor + ScopedWorkerThreads (the serial-vs-threaded store gate)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
using namespace qchem;
using namespace qchem::BasisSet::Gaussian;

TEST(M_BasisCache, ATokenAtAReusedAddressIsANewInstance)
{
    struct Holder {InstanceToken token;};
    alignas(Holder) unsigned char storage[sizeof(Holder)];
    Holder* first=new (storage) Holder;
    const uint64_t s1=first->token.Serial();
    const auto alive1=first->token.Alive();
    EXPECT_FALSE(alive1.expired());
    first->~Holder();
    EXPECT_TRUE(alive1.expired()) << "the weak handle must see its owner die";
    Holder* second=new (storage) Holder;
    EXPECT_EQ(static_cast<void*>(first), static_cast<void*>(second)) << "placement-new did not reuse the address: the gate would be vacuous";
    EXPECT_NE(second->token.Serial(), s1) << "a new object at a reused address took the dead one's serial";
    const Holder copy(*second);
    EXPECT_NE(copy.token.Serial(), second->token.Serial()) << "a copy is a new instance";
    second->~Holder();
}

TEST(M_BasisCache, ADeadFitsTablesAreFreedAndANewFitAtItsAddressMisses)
{
    Molecule mol;
    mol.Insert(Site{8, rvec3_t( 0.0,     0.0,      0.0)});
    mol.Insert(Site{1, rvec3_t( 1.43042, 1.10715,  0.0)});
    mol.Insert(Site{1, rvec3_t(-1.43042, 1.10715,  0.0)});
    std::unique_ptr<BasisSet::Real_BS> bs(Factory(BasisSetData::DZVP, &mol, Engine::MnD, Angular::Cartesian));
    const auto& parent=dynamic_cast<const BasisSet::BasisSetImp<double>&>(*bs);   // a cheat: the cache the set MADE
    const BasisSet::BasisCache& cache=*parent.BlockCache();
    const BasisSet::Real_DFT_OIBS* ibs=nullptr;
    for (auto b : bs->Iterate<BasisSet::Real_DFT_OIBS>()) {ibs=b; break;}
    ASSERT_NE(ibs, nullptr);

    using Fit=PG_Cart::EFit_IBS;
    auto makeFit=[&](void* where)
    {
        Gaussian94Reader reader(BasisFile("A1_coul.bsd"));
        return new (where) Fit(std::make_shared<BasisSet::BasisCache>(), &reader, &mol, "A1_coul");
    };
    alignas(Fit) unsigned char storage[sizeof(Fit)];

    const size_t n0=cache.NumThreeCentre();
    Fit* fit1=makeFit(storage);
    const uint64_t serial1=fit1->Instance().Serial();
    const PairProjection<double>& R1=ibs->Repulsion3C(*fit1);
    const auto dense1=R1.dense;                                        // a copy: the stored one dies with its partner
    EXPECT_EQ(&R1, &ibs->Repulsion3C(*fit1)) << "the same fit asked twice must be a HIT";
    EXPECT_EQ(cache.NumThreeCentre(), n0+1);

    fit1->~Fit();
    EXPECT_EQ(cache.EvictDeadPartners(), 1u) << "exactly the dead fit's table is freed";
    EXPECT_EQ(cache.NumThreeCentre(), n0);
    EXPECT_EQ(cache.EvictDeadPartners(), 0u) << "a second sweep finds nothing";

    Fit* fit2=makeFit(storage);
    EXPECT_EQ(static_cast<void*>(fit1), static_cast<void*>(fit2)) << "placement-new did not reuse the address: the gate would be vacuous";
    EXPECT_NE(fit2->Instance().Serial(), serial1);
    const PairProjection<double>& R2=ibs->Repulsion3C(*fit2);           // a MISS: filled fresh
    EXPECT_EQ(cache.NumThreeCentre(), n0+1);
    EXPECT_EQ(R2.dense, dense1) << "the same fit content rebuilt gives the same numbers";
    fit2->~Fit();
}

// S3c, the latent defect the δ basis's own tables carried: they were keyed by the block's SPATIAL symmetry, so two blocks of equal
// symmetry (two basis sets, or one rebuilt at a new geometry, against a surviving fit) got the FIRST block's Φ.  Now the fit keys
// them by the block's InstanceToken: block 2 gets its own table, the one a fresh fit builds for it.
TEST(M_BasisCache, TwoBlocksOfEqualSymmetryAskedOfOneDeltaFitGetTheirOwnTables)
{
    auto water=[](double dy)
    {
        Molecule m;
        m.Insert(Site{8, rvec3_t( 0.0,     0.0,      0.0)});
        m.Insert(Site{1, rvec3_t( 1.43042, 1.10715,  0.0)});
        m.Insert(Site{1, rvec3_t(-1.43042, 1.10715+dy, 0.0)});
        return m;
    };
    const Molecule mol1=water(0.0), mol2=water(0.1);   // one H moved 0.1 bohr: the same symmetry, different functions
    std::unique_ptr<BasisSet::Real_BS> bs1(Factory(BasisSetData::DZVP, &mol1, Engine::MnD, Angular::Cartesian));
    std::unique_ptr<BasisSet::Real_BS> bs2(Factory(BasisSetData::DZVP, &mol2, Engine::MnD, Angular::Cartesian));
    auto firstBlock=[](const BasisSet::Real_BS& bs)
    {
        const BasisSet::Real_DFT_OIBS* b=nullptr;
        for (auto x : bs.Iterate<BasisSet::Real_DFT_OIBS>()) {b=x; break;}
        return b;
    };
    const auto* b1=firstBlock(*bs1);
    const auto* b2=firstBlock(*bs2);
    ASSERT_TRUE(b1 && b2);
    const SymmetryOrder less;
    ASSERT_FALSE(less(b1->GetSymt(), b2->GetSymt()) || less(b2->GetSymt(), b1->GetSymt()))
        << "the two blocks must share a spatial symmetry, or the gate is vacuous";

    const qcMesh::MeshParams mesh{.radial=qcMesh::RadialKind::MHL, .nRadial=40, .mhl_m=3, .mhl_alpha=2.0,
                                  .angular=qcMesh::AngularKind::Lebedev, .angularDegree=17, .beckeOrder=2};
    BasisSet::FitQuadrature quad=MakeMeshMaker(mol1)->Make(mesh, qcMesh::NoSymmetry());
    std::unique_ptr<const BasisSet::rFIT_SF_ABS> delta(qchem::BasisSet::RequireDFT(&*bs1, "test").CreateVxcFitBasisSet(&mol1, BasisSet::VxcFit::Delta, {.quad=&quad}));
    std::unique_ptr<const BasisSet::rFIT_SF_ABS> fresh(qchem::BasisSet::RequireDFT(&*bs1, "test").CreateVxcFitBasisSet(&mol1, BasisSet::VxcFit::Delta, {.quad=&quad}));

    const PairProjection<double>& r1=delta->Overlap3C(*b1);
    const PairProjection<double>& r2=delta->Overlap3C(*b2);
    const PairProjection<double>& f2=fresh->Overlap3C(*b2);
    EXPECT_NE(&r1, &r2) << "block 2 was served block 1's record";
    // Compare the records by what they DO: the adjoint Φ† diag(w c) Φ for one coefficient vector over the points.
    const size_t np=delta->GetNumFunctions();
    rvec_t c(np);
    for (size_t g=0; g<np; g++) c[g]=1.0+0.37*std::sin(0.11*double(g));
    const auto A1=r1.applyRawAdjoint(c), A2=r2.applyRawAdjoint(c), F2=f2.applyRawAdjoint(c);
    ASSERT_EQ(A2.rows(), F2.rows()); ASSERT_EQ(A2.rows(), A1.rows());
    double moved=0.0, stale=0.0;
    for (size_t i=0; i<A2.rows(); i++)
        for (size_t j=0; j<A2.columns(); j++)
        {
            moved=qchem::NanMax(moved, std::fabs(A2(i,j)-A1(i,j)));
            stale=qchem::NanMax(stale, std::fabs(A2(i,j)-F2(i,j)));
        }
    EXPECT_GT(moved, 1e-3) << "block 2's record must differ from block 1's (its H moved)";
    EXPECT_EQ(stale, 0.0) << "block 2's record must be the one a fresh fit builds for it";
    EXPECT_EQ(&r1, &delta->Overlap3C(*b1)) << "asked again, block 1 is a HIT";
}

// S5 (controller ruling 2026-11-14): the Gaussian primitive caches belong to their owner.  Two basis sets built from IDENTICAL primitives
// (one water, DZVP, built twice) get two stores, and the second one's integrals never hit the first one's entries: each store interns its
// own content keys (PrimitiveStore::KeyOf, ExponentSet S2), so equal content in two owners is two keys.  (The old process-wide registry interned them to ONE key: the second
// basis was served the first's Ω, and a dead geometry's entries were never freed.)  The blocks of ONE basis share their parent's store.
TEST(M_BasisCache, TwoOwnersOfEqualPrimitivesNeverShareAPrimitiveKey)
{
    Molecule mol;
    mol.Insert(Site{8, rvec3_t( 0.0,     0.0,      0.0)});
    mol.Insert(Site{1, rvec3_t( 1.43042, 1.10715,  0.0)});
    mol.Insert(Site{1, rvec3_t(-1.43042, 1.10715,  0.0)});
    std::unique_ptr<BasisSet::Real_BS> bs1(Factory(BasisSetData::DZVP, &mol, Engine::MnD, Angular::Cartesian));
    std::unique_ptr<BasisSet::Real_BS> bs2(Factory(BasisSetData::DZVP, &mol, Engine::MnD, Angular::Cartesian));
    auto storeOf=[](const BasisSet::Real_BS& bs) -> const BasisSet::PrimitiveStore&   // tests may cheat: the parent's store
        {return *dynamic_cast<const BasisSet::BasisSetImp<double>&>(bs).BlockCache()->Primitives();};
    const BasisSet::PrimitiveStore &s1=storeOf(*bs1), &s2=storeOf(*bs2);
    ASSERT_NE(&s1, &s2) << "two basis sets share one primitive store";
    auto first=[](const BasisSet::Real_BS& bs)
    {
        const BasisSet::Real_OIBS* b=nullptr;
        for (auto x : bs.Iterate<BasisSet::Real_OIBS>()) {b=x; break;}
        return b;
    };
    const auto* b1=first(*bs1);
    const auto* b2=first(*bs2);
    ASSERT_TRUE(b1 && b2);
    using NR=BasisSet::Gaussian::Evaluators::PG_Cart_MnD::NR_Evaluator;
    EXPECT_EQ(&dynamic_cast<const NR&>(*b1).Primitives(), &s1) << "a block's evaluator must look up in its PARENT's store";

    const size_t i1=s1.Omega().Inserts();
    const rsmat_t S1=b1->MakeOverlap();                    // fills bs1's store
    const size_t d1=s1.Omega().Inserts()-i1;
    ASSERT_GT(d1, 0u) << "the overlap built no Ω in its parent's store: the gate would be vacuous";
    const size_t i2=s2.Omega().Inserts(), l1=s1.Omega().Lookups();
    const rsmat_t S2=b2->MakeOverlap();                    // the same content in another owner
    EXPECT_EQ(s2.Omega().Inserts()-i2, d1) << "the second owner must build its own Ω for every primitive pair (none served from the first)";
    EXPECT_EQ(s1.Omega().Lookups(), l1) << "the second owner's integrals looked up in the first owner's store";
    EXPECT_EQ(S1, S2) << "the same primitives in two owners give the same numbers";
}

// ExponentSet S2 (lane S, 2026-12-09): a store keys a primitive by its CONTENT (exponent, centre, L, bit for bit), so equal primitives in
// ONE store share every entry.  Before S2 each PrimGaussian took a process-wide serial, so a copy of a radial (what a symmetry block or an
// irrep holds, what AtCenter makes for an image) built its own Ω for a pair the store already held.  The shared entry is the same number
// (the same inputs), and a radial of another L on the same exponents gets its own keys (an RNLM is not L-independent: Boys F_j is built by
// downward recursion from F_jmax, so its low entries move in the last bits with the bound).
TEST(M_BasisCache, EqualPrimitivesInOneStoreShareTheirEntries)
{
    using PG_Cart_MnD=BasisSet::Gaussian::Evaluators::PG_Cart_MnD::GaussianRF;
    using BasisSet::Gaussian::Evaluators::PG_Cart_MnD::Polarization;
    const rvec_t c={0.4,0.6,0.3}, e={5.1,1.2,0.31};
    const PG_Cart_MnD a(c,e,rvec3_t(0.0,0.0,0.0),1), b(c,e,rvec3_t(0.0,0.0,1.4),1);
    const PG_Cart_MnD a2(a), b2=b.AtCenter(rvec3_t(0.0,0.0,1.4));   // a copy, and an image clone at the same place
    const Polarization px(1,0,0), pz(0,0,1);
    const BasisSet::PrimitiveStore s;
    const double v=a.Overlap2C(s,b,px,px);
    const size_t inserts=s.Omega().Inserts(), keys=s.NumPrimitiveKeys();
    EXPECT_EQ(inserts, e.size()*e.size()) << "one Ω per primitive pair";
    EXPECT_EQ(keys, 2*e.size()) << "one key per distinct primitive";
    EXPECT_EQ(a2.Overlap2C(s,b2,px,px), v) << "the copies' value must be the original's bit for bit";
    EXPECT_EQ(s.Omega().Inserts(), inserts) << "a copy of a radial built its own Ω for a primitive pair the store already held";
    EXPECT_EQ(s.NumPrimitiveKeys(), keys) << "a copy of a primitive took a key of its own";
    (void)a.Repulsion2C(s,b,pz,pz);
    const size_t rk=s.NumPrimitiveKeys();
    EXPECT_EQ(rk, keys) << "another kernel on the same primitives must reuse their keys";
    const PG_Cart_MnD as(c,e,rvec3_t(0.0,0.0,0.0),0);   // the same exponents and centre at l = 0
    (void)as.Overlap2C(s,b,Polarization(0,0,0),px);
    EXPECT_EQ(s.NumPrimitiveKeys(), keys+e.size()) << "another l is another key (the RNLM bound)";
}

// ONE STORE, MANY THREADS: its lookups are the serial ones, bit for bit (lane B 2026-12-12, OOD row "The MnD geometry caches ... thread-safe
// ONLY by the serial-phase rule").  Every worker of the per-block threaded Fock assembly shares ONE parent's store, and TSan caught it
// building a static term through findΩ concurrently (2026-12-02); Cache2 was then locked (2026-12-07), but Cache3 (the 3-centre Hermite
// blocks) and the lazy self-RNLM were not, and the store's own guard only asserted one thread.  Here every 2-, 3- and 4-centre kernel runs over radials that SHARE exponents and centres (so
// the workers miss and hit the same keys at once), on a fresh store serially and then on a fresh store at 4 workers, three times: every value
// must match bit for bit, and each cache must hold exactly the serial run's entries (a race to one key keeps one).
TEST(M_BasisCache, TheStoresLookupsFromManyThreadsAreTheSerialOnes)
{
    using RF=BasisSet::Gaussian::Evaluators::PG_Cart_MnD::GaussianRF;
    using BasisSet::Gaussian::Evaluators::PG_Cart_MnD::Polarization;
    const rvec_t c={0.4,0.6,0.3}, e={5.1,1.2,0.31};
    const std::vector<rvec3_t> R={{0.0,0.0,0.0}, {0.0,0.0,1.4}, {1.1,-0.3,0.5}};
    std::vector<RF> rf;
    for (const rvec3_t& at : R) for (int L=0;L<=2;L++) rf.emplace_back(c,e,at,L);   // 9 radials, 3 primitives each, 6 distinct (alpha, centre) keys per L
    auto comps=[](int L){ std::vector<Polarization> p; for (int n=L;n>=0;n--) for (int l=L-n;l>=0;l--) p.push_back(Polarization(n,l,L-n-l)); return p; };
    const size_t n=rf.size();
    // One work item per (a, b): its 2-centre repulsion, every 3-centre <ab|c> overlap and repulsion, and the 4-centre (ab|cd) on the first
    // component of each slot.
    auto run=[&](const BasisSet::PrimitiveStore& s, std::vector<std::vector<double>>& out)
    {
        out.assign(n*n, {});
        qchem::OuterFor(n*n, [&](size_t ij)
        {
            const RF& a=rf[ij/n]; const RF& b=rf[ij%n];
            const auto pa=comps(a.GetL()), pb=comps(b.GetL());
            std::vector<double>& v=out[ij];
            for (const auto& x : pa) for (const auto& y : pb) v.push_back(a.Repulsion2C(s,b,x,y));
            for (const RF& cc : rf)
            {
                const auto pc=comps(cc.GetL());
                for (const auto& x : pa) for (const auto& y : pb) for (const auto& z : pc)
                {
                    v.push_back(cc.Overlap3C  (s,a,b,x,y,z));
                    v.push_back(cc.Repulsion3C(s,a,b,x,y,z));
                }
                for (const RF& d : rf) v.push_back(d.Repulsion4C(s,a,b,cc,pa[0],pb[0],pc[0],comps(d.GetL())[0]));
            }
        });
    };
    const BasisSet::PrimitiveStore s1;
    std::vector<std::vector<double>> serial;
    { qchem::ScopedWorkerThreads one(1); run(s1, serial); }
    for (int rep=0;rep<3;rep++)
    {
        const BasisSet::PrimitiveStore s4;
        std::vector<std::vector<double>> threaded;
        { qchem::ScopedWorkerThreads four(4); run(s4, threaded); }
        size_t differ=0, values=0;
        for (size_t k=0;k<serial.size();k++)
        {
            values+=serial[k].size();
            ASSERT_EQ(threaded[k].size(), serial[k].size());
            for (size_t q=0;q<serial[k].size();q++) if (std::bit_cast<std::uint64_t>(threaded[k][q])!=std::bit_cast<std::uint64_t>(serial[k][q])) ++differ;
        }
        EXPECT_EQ(differ, 0u) << "repeat " << rep << ": " << differ << " of " << values << " integrals at 4 workers on one store differ from the serial ones";
        EXPECT_EQ(s4.Omega().Inserts(), s1.Omega().Inserts()) << "repeat " << rep << ": one Ω per primitive pair, however many threads missed it";
        EXPECT_EQ(s4.RNLM ().Inserts(), s1.RNLM ().Inserts()) << "repeat " << rep;
        EXPECT_EQ(s4.H3   ().Inserts(), s1.H3   ().Inserts()) << "repeat " << rep;
        EXPECT_EQ(s4.NumPrimitiveKeys(), s1.NumPrimitiveKeys()) << "repeat " << rep;
    }
    EXPECT_GT(s1.H3().Inserts(), 0u) << "the 3-centre Hermite cache was never reached: the gate tests nothing there";
}
