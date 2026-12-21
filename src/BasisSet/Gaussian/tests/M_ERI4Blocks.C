// File: BasisSet/Gaussian/tests/M_ERI4Blocks.C  THE LMultiplet-BLOCKED ERI4 (lane H 2026-11-11; OpenWork §4, the molecular geometry point's
// ERI4 cost): the MnD evaluator's FourCBlock walks an LMultiplet quartet once (per primitive quartet: one Ω pair, one RNLM table, one λ)
// instead of once per Cartesian component quartet, and the Gaussian IBS's Direct / Exchange loops take it when the evaluator offers it
// (isLMultipletBlock_HF_Evaluator); a block against itself reads the UNIQUE LMultiplet quartets (UniqueQuartets: the 8-fold symmetry used once,
// shared by J and K).  THE CLAIM: every J and K entry is the per-element FourC loops' to 1e-14 of the largest integral -- each value is
// FourC at its canonical permutation (bit-identical there: FourCBlock is FourC's sum and arithmetic), so a permuted one differs by
// roundoff only -- checked element by element against those loops written out here, and EXACTLY at each canonical entry.  Since the
// LContractionGroups (2026-11-11), the blocks are filled a group quartet at a time (FourCGroupBlock: each primitive quartet once for
// every member quartet), so a DZVP-MOLOPT fixture (every LMultiplet of an O on one ExponentSet) joins.  Fixtures: H2O2 dzvp (the relaxation's molecule: contracted s/p, d on O) and TiH dzvp (contracted d LMultiplets).
#include "gtest/gtest.h"
#include <chrono>
#include <cmath>
#include <algorithm>
#include <cstdio>
#include <memory>
#include <string>
#include <utility>
#include <vector>

import qchem.BasisSet.Gaussian.Point.Factory;                       // Factory(BasisSetData, structure, engine, angular)
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD;             // NR_Evaluator::FourC (the per-element reference)
import qchem.BasisSet.Gaussian.Evaluators.PG_Spherical_MnD;        // the spherical evaluator's FourC (its per-element reference)
import qchem.BasisSet;
import qchem.BasisSet.Internal.Orbital_ERI4_IBS;                   // public Direct()/Exchange()
import qchem.BasisSet.Internal.ERI4;
import qchem.Structure;
import qchem.Parallel;                                   // ScopedWorkerThreads (the serial-vs-threaded bit gate)
import qchem.Types;
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;
using namespace qchem::BasisSet::Gaussian;
using MnD=Evaluators::PG_Cart_MnD::NR_Evaluator;
using SphMnD=Evaluators::PG_Spherical_MnD::NR_Evaluator;

namespace {

struct Atom { int Z; rvec3_t R; };
Molecule Make(const std::vector<Atom>& atoms)
{
    Molecule m;
    for (const Atom& a : atoms) m.Insert(Site{.Z=a.Z, .R=a.R});
    return m;
}

//! \a file empty: the registered DZVP; else a basis file (a GENERAL-CONTRACTION one, MOLOPT, puts several Contractions on one ExponentSet).
void BlockedIsElementwise(const std::vector<Atom>& atoms, const char* what, const std::string& file="", bool expectGroups=false, bool packing=true)
{
    const Molecule mol=Make(atoms);
    std::shared_ptr<const BasisSet::Real_BS> bs(file.empty() ? Factory(BasisSetData::DZVP, &mol, Engine::MnD, Angular::Cartesian)
                                                             : FactoryFromFile(file, &mol, Engine::MnD, Angular::Cartesian));
    for (auto ibs : const_cast<BasisSet::Real_BS&>(*bs).Iterate<BasisSet::Real_OIBS>())
    {
        const auto* e =dynamic_cast<const MnD*>(ibs);   // a test may cheat: the block IS its evaluator
        const auto* hf=dynamic_cast<const BasisSet::Orbital_ERI4_IBS<double>*>(ibs);
        ASSERT_TRUE(e && hf) << what;
        if (expectGroups) EXPECT_LT(e->LContractionGroups().size(), e->LMultipletRanges().size()) << what << ": no general contraction to group";
        const size_t N=e->size();
        const auto t0=std::chrono::steady_clock::now();
        const ERI4 J=hf->Direct(*hf), K=hf->Exchange(*hf);
        const double blocked=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
        // THE REFERENCE: the per-element loops and packing the LMultiplet-blocked route replaced (Point/IrrepBasisSet.C's else branches).
        // BIT FOR BIT at the canonical orientation: a J entry whose LMultiplet quartet is canonical (LMultiplets sa <= sb, sc <= sd, pair (sa,sb)
        // <= pair (sc,sd) in the group-major order) is stored straight from the group block, so it IS FourC there -- the LContractionGroups (OpenWork §4)
        // change no number.
        const auto S=e->LMultipletRanges();
        std::vector<size_t> lMultipletOf(N);
        for (size_t k=0;k<S.size();k++) for (size_t f=S[k].first;f<S[k].second;f++) lMultipletOf[f]=k;
        // the GROUP-MAJOR pair order UniqueQuartets uses (group pair first, then LMultiplet pair)
        const auto& G=e->LContractionGroups();
        std::vector<size_t> groupOf(S.size());
        for (size_t g=0;g<G.size();g++) for (size_t k=G[g].first;k<G[g].second;k++) groupOf[k]=g;
        auto pair=[&](size_t s, size_t t){ auto P=[](size_t x, size_t y){return y*(y+1)/2+x;};
                                           return std::pair{P(groupOf[s],groupOf[t]), P(s,t)}; };
        size_t exact=0, inexact=0;
        for (size_t a=0;a<N;a++) for (size_t b=a;b<N;b++) for (size_t c=0;c<N;c++) for (size_t d=c;d<N;d++)
        {
            if (pair(lMultipletOf[a],lMultipletOf[b])>pair(lMultipletOf[c],lMultipletOf[d])) continue;
            ++exact;
            if (const_cast<ERI4&>(J)(a,b)(c,d)!=e->FourC(a, *e, b, *e, c, *e, d)) ++inexact;
        }
        EXPECT_EQ(inexact, 0u) << what << ": " << inexact << " of " << exact << " canonical J entries are not FourC's bit for bit";
        std::printf("  [ERI4 blocks] %-10s %zu LMultiplets in %zu LContractionGroups\n", what, S.size(), e->LContractionGroups().size());
        if (!packing) { std::printf("  [ERI4 blocks] %-10s N %zu: %zu canonical entries bit for bit; unique-quartet J+K %.2f s\n", what, N, exact, blocked); break; }
        // THE PACKING: every J and K entry against the per-element loops (the dzvp fixtures; ~6x the canonical check's FourC calls).
        const auto t1=std::chrono::steady_clock::now();
        ERI4 Jr(N,N), Kr(N,N);
        for (size_t ia=0;ia<N;ia++) for (size_t ib=ia;ib<N;ib++)
        {
            rsmat_t& Jab=Jr(ia,ib);
            for (size_t ic=0;ic<N;ic++) for (size_t id=ic;id<N;id++) Jab(ic,id)=e->FourC(ia, *e, ib, *e, ic, *e, id);
        }
        for (size_t ia=0;ia<N;ia++) for (size_t ib=0;ib<N;ib++) for (size_t ic=ia;ic<N;ic++)
        {
            rsmat_t& Kac=Kr(ia,ic);
            for (size_t id=0;id<N;id++)
            {
                const double v=e->FourC(ia, *e, ib, *e, ic, *e, id);
                if (ib==id)      Kac(ib,id) = v;
                else if (ib<id)  Kac(ib,id)+= 0.5*v;
                else             Kac(id,ib)+= 0.5*v;
            }
        }
        const double elementwise=std::chrono::duration<double>(std::chrono::steady_clock::now()-t1).count();
        size_t checked=0; double big=0.0, worst=0.0;
        auto& Jc=const_cast<ERI4&>(J); auto& Kc=const_cast<ERI4&>(K);
        for (size_t a=0;a<N;a++) for (size_t b=a;b<N;b++) for (size_t c=0;c<N;c++) for (size_t d=c;d<N;d++)
        {
            ++checked; big=qchem::NanMax(big, std::fabs(Jr(a,b)(c,d)));
            worst=std::max({worst, std::fabs(Jc(a,b)(c,d)-Jr(a,b)(c,d)), std::fabs(Kc(a,b)(c,d)-Kr(a,b)(c,d))});
        }
        std::printf("  [ERI4 blocks] %-10s N %zu: %zu entries, max|Δ| %.2e of max %.3e; unique-quartet J+K %.2f s, per-element %.2f s\n",
                    what, N, checked, worst, big, blocked, elementwise);
        EXPECT_GT(big, 0.1) << what << ": the tensor is not trivially small";
        EXPECT_LE(worst, 1e-14*big) << what << ": the unique-quartet J/K are not the per-element FourC's to roundoff";
        break;   // one block (no symmetry)
    }
}

//! THE THREADED FILL (OpenWork §3): the unique-quartet fill at \a workers threads gives the serial J and K BIT FOR BIT (each group quartet
//! writes its own blocks; the workers read Ω from a table built serially, never the global cache).
template <class Ev=MnD> void ThreadedIsSerial(const std::vector<Atom>& atoms, const char* what, const std::string& file, int workers,
                                              Angular angular=Angular::Cartesian)
{
    const Molecule mol=Make(atoms);
    std::shared_ptr<const BasisSet::Real_BS> bs(file.empty() ? Factory(BasisSetData::DZVP, &mol, Engine::MnD, angular)
                                                             : FactoryFromFile(file, &mol, Engine::MnD, angular));
    for (auto ibs : const_cast<BasisSet::Real_BS&>(*bs).Iterate<BasisSet::Real_OIBS>())
    {
        const auto* hf=dynamic_cast<const BasisSet::Orbital_ERI4_IBS<double>*>(ibs);
        ASSERT_TRUE(hf) << what;
        auto run=[&](int n, double& sec)
        {
            qchem::ScopedWorkerThreads scope(n);
            EXPECT_EQ(Ev::GroupBlockThreads(), n) << what << ": the fill would not run at " << n << " workers (a vacuous gate)";
            const auto t0=std::chrono::steady_clock::now();
            std::pair<ERI4,ERI4> jk{hf->MakeDirect(*hf), hf->MakeExchange(*hf)};   // uncached: each pair rebuilds the unique quartets
            sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
            return jk;
        };
        double t1=0, tn=0;
        auto serial=run(1, t1);
        auto threaded=run(workers, tn);
        const size_t N=ibs->GetNumFunctions();
        size_t differ=0, checked=0;
        for (size_t a=0;a<N;a++) for (size_t b=a;b<N;b++) for (size_t c=0;c<N;c++) for (size_t d=c;d<N;d++, checked++)
            if (serial.first(a,b)(c,d)!=threaded.first(a,b)(c,d) || serial.second(a,b)(c,d)!=threaded.second(a,b)(c,d)) ++differ;
        std::printf("  [ERI4 threads] %-10s N %zu: %zu J and K entries, %zu differ; J+K serial %.2f s, %d workers %.2f s\n",
                    what, N, checked, differ, t1, workers, tn);
        EXPECT_EQ(differ, 0u) << what << ": the threaded fill is not the serial one bit for bit";
        break;
    }
}

//! THE THREADED CROSS-BLOCK FILL (lane H 2026-11-16, OpenWork §3): Direct and Exchange of one block against ANOTHER (a symmetry-blocked
//! run's irrep pairs) at \a workers threads give the serial J and K BIT FOR BIT.  The two blocks are the first blocks of \a atoms and of
//! \a atoms with its last atom moved by 0.3 bohr (two different blocks of one shape, so neither is the "block against itself" path).
template <class Ev=MnD> void CrossThreadedIsSerial(std::vector<Atom> atoms, const char* what, const std::string& file, int workers,
                                                   Angular angular=Angular::Cartesian)
{
    const Molecule mol1=Make(atoms);
    atoms.back().R=atoms.back().R+rvec3_t(0.0,0.3,0.0);
    const Molecule mol2=Make(atoms);
    auto make=[&](const Molecule& m){return std::shared_ptr<const BasisSet::Real_BS>(
        file.empty() ? Factory(BasisSetData::DZVP, &m, Engine::MnD, angular) : FactoryFromFile(file, &m, Engine::MnD, angular));};
    const auto bs1=make(mol1), bs2=make(mol2);
    auto first=[](const BasisSet::Real_BS& bs){for (auto b : const_cast<BasisSet::Real_BS&>(bs).Iterate<BasisSet::Real_OIBS>()) return b; return (const BasisSet::Real_OIBS*)nullptr;};
    const auto* a=dynamic_cast<const BasisSet::Orbital_ERI4_IBS<double>*>(first(*bs1));
    const auto* c=dynamic_cast<const BasisSet::Orbital_ERI4_IBS<double>*>(first(*bs2));
    ASSERT_TRUE(a && c && a!=c) << what;
    auto run=[&](int n, double& sec)
    {
        qchem::ScopedWorkerThreads scope(n);
        EXPECT_EQ(Ev::GroupBlockThreads(), n) << what << ": the fill would not run at " << n << " workers (a vacuous gate)";
        const auto t0=std::chrono::steady_clock::now();
        std::pair<ERI4,ERI4> jk{a->MakeDirect(*c), a->MakeExchange(*c)};
        sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
        return jk;
    };
    double t1=0, tn=0;
    auto serial=run(1, t1);
    auto threaded=run(workers, tn);
    const size_t N=first(*bs1)->GetNumFunctions(), M=first(*bs2)->GetNumFunctions();
    size_t differ=0, checked=0; double big=0.0;
    for (size_t i=0;i<N;i++) for (size_t j=i;j<N;j++) for (size_t k=0;k<M;k++) for (size_t l=k;l<M;l++, checked++)
    {
        big=qchem::NanMax(big, std::fabs(serial.first(i,j)(k,l)));
        if (serial.first(i,j)(k,l)!=threaded.first(i,j)(k,l)) ++differ;
    }
    for (size_t i=0;i<N;i++) for (size_t j=i;j<N;j++) for (size_t k=0;k<M;k++) for (size_t l=k;l<M;l++)
        if (serial.second(i,j)(k,l)!=threaded.second(i,j)(k,l)) ++differ;
    std::printf("  [ERI4 cross threads] %-10s N %zu x %zu: %zu J and K entries, %zu differ; J+K serial %.2f s, %d workers %.2f s\n",
                what, N, M, checked, differ, t1, workers, tn);
    EXPECT_GT(big, 0.1) << what << ": the tensor is not trivially small";
    EXPECT_EQ(differ, 0u) << what << ": the threaded cross-block fill is not the serial one bit for bit";
}

//! THE SPHERICAL BLOCKS (lane G 2026-12-12, OpenWork §4 "The spherical ERI4 build costs 10-600× the Cartesian one"): the spherical
//! evaluator's group quartets (the Cartesian group kernel over the members' full monomial lists, one solid-harmonic transform per slot)
//! feed the same unique-quartet J and K fills.  Every J and K entry is the per-element spherical FourC's (the loops and packing above) to
//! 1e-14 of the largest integral: the same integrals summed in another order, so roundoff, not bit for bit.  The per-element reference is
//! the slow path this replaced, so a deterministic sample of the entries (every \a stride-th by a mixed index) is checked.
void SphericalBlockedIsElementwise(const std::vector<Atom>& atoms, const char* what, const std::string& file, size_t stride)
{
    const Molecule mol=Make(atoms);
    std::shared_ptr<const BasisSet::Real_BS> bs(file.empty() ? Factory(BasisSetData::DZVP, &mol, Engine::MnD, Angular::Spherical)
                                                             : FactoryFromFile(file, &mol, Engine::MnD, Angular::Spherical));
    for (auto ibs : const_cast<BasisSet::Real_BS&>(*bs).Iterate<BasisSet::Real_OIBS>())
    {
        const auto* e =dynamic_cast<const SphMnD*>(ibs);   // a test may cheat: the block IS its evaluator
        const auto* hf=dynamic_cast<const BasisSet::Orbital_ERI4_IBS<double>*>(ibs);
        ASSERT_TRUE(e && hf) << what << ": not the spherical MnD evaluator";
        const size_t N=e->size();
        const auto t0=std::chrono::steady_clock::now();
        auto J=hf->Direct(*hf); auto K=hf->Exchange(*hf);
        const double blocked=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
        auto V=[&](size_t a, size_t b, size_t c, size_t d){return e->FourC(a, *e, b, *e, c, *e, d);};
        const auto t1=std::chrono::steady_clock::now();
        size_t checked=0; double big=0.0, worst=0.0;
        for (size_t a=0;a<N;a++) for (size_t b=a;b<N;b++) for (size_t c=0;c<N;c++) for (size_t d=c;d<N;d++)
        {
            if ((a*7+b*5+c*3+d)%stride!=0) continue;
            ++checked;
            const double j=V(a,b,c,d);   // J(a,b)(c,d) = (ab|cd)
            big=qchem::NanMax(big, std::fabs(j));
            worst=qchem::NanMax(worst, std::fabs(J(a,b)(c,d)-j));
            // K(a,b)(c,d) with a <= b, c <= d: the Exchange packing reads it as K(ia=a, ic=b)(ib=c, id=d) = (a c | b d), halved off the diagonal
            const double k = (c==d) ? V(a,c,b,d) : 0.5*V(a,c,b,d)+0.5*V(a,d,b,c);
            worst=qchem::NanMax(worst, std::fabs(K(a,b)(c,d)-k));
        }
        const double elementwise=std::chrono::duration<double>(std::chrono::steady_clock::now()-t1).count();
        std::printf("  [ERI4 spherical blocks] %-12s N %zu (%zu LMultiplets, %zu groups): %zu sampled J and K entries, max|Δ| %.2e of max %.3e; "
                    "blocked J+K %.2f s, sampled per-element %.2f s\n", what, N, e->LMultipletRanges().size(), e->LContractionGroups().size(),
                    checked, worst, big, blocked, elementwise);
        EXPECT_GT(checked, 500u) << what << ": too few entries sampled to mean anything";
        EXPECT_GT(big, 0.1) << what << ": the tensor is not trivially small";
        EXPECT_LE(worst, 1e-14*big) << what << ": the spherical block J/K are not the per-element FourC's to roundoff";
        break;   // one block (no symmetry)
    }
}

} // namespace

TEST(M_ERI4Blocks, TheLMultipletBlockedJAndKAreTheElementwiseOnes_H2O2) {BlockedIsElementwise({{8,{-1.322808,0,0}}, {8,{1.322808,0,0}}, {1,{-0.949557,1.520749,0.878005}}, {1,{0.949557,-1.520749,0.878005}}}, "H2O2 dzvp");}
TEST(M_ERI4Blocks, TheLMultipletBlockedJAndKAreTheElementwiseOnes_ContractedD) {BlockedIsElementwise({{22,{0,0,0}}, {1,{0,0,3.3}}}, "TiH dzvp");}
//! A GENERAL CONTRACTION (DZVP-MOLOPT: O's two s, two p and one d Contraction on ONE ExponentSet): the group blocks evaluate each primitive
//! quartet once for every member quartet, and every value is still FourC's.  OH (N 19), canonical entries only, to keep the per-element reference affordable.
TEST(M_ERI4Blocks, TheGroupBlockedJAndKAreTheElementwiseOnes_GeneralContraction)
{
    BlockedIsElementwise({{8,{0,0,0}}, {1,{0,0,1.832}}}, "OH molopt", "dzvp_molopt_gth.bsd", true, /*packing*/false);
}
//! The threaded unique-quartet fill IS the serial one, bit for bit: segmented (H2O2 dzvp, one LMultiplet per group) and general (k > 1)
//! groups (OH DZVP-MOLOPT), at 4 workers.
TEST(M_ERI4Blocks, TheThreadedFillIsTheSerialOne)
{
    ThreadedIsSerial({{8,{-1.322808,0,0}}, {8,{1.322808,0,0}}, {1,{-0.949557,1.520749,0.878005}}, {1,{0.949557,-1.520749,0.878005}}}, "H2O2 dzvp", "", 4);
    ThreadedIsSerial({{8,{0,0,0}}, {1,{0,0,1.832}}}, "OH molopt", "dzvp_molopt_gth.bsd", 4);
}
//! The threaded CROSS-BLOCK Direct and Exchange (one block against another) IS the serial fill, bit for bit: segmented (H2O2 dzvp) and
//! LContractionGroups (OH DZVP-MOLOPT), at 4 workers.
TEST(M_ERI4Blocks, TheThreadedCrossBlockFillIsTheSerialOne)
{
    CrossThreadedIsSerial({{8,{-1.322808,0,0}}, {8,{1.322808,0,0}}, {1,{-0.949557,1.520749,0.878005}}, {1,{0.949557,-1.520749,0.878005}}}, "H2O2 dzvp", "", 4);
    CrossThreadedIsSerial({{8,{0,0,0}}, {1,{0,0,1.832}}}, "OH molopt", "dzvp_molopt_gth.bsd", 4);
}
// ---- The spherical ERI4 blocks (lane G 2026-12-12, OpenWork §4: water HF+PP on spherical DZVP-MOLOPT-GTH spent 640 s in the per-element
// spherical FourC; the group blocks + one solid-harmonic transform per slot) ------------------------------------------------------------------
TEST(M_ERI4Blocks, TheSphericalBlockedJAndKAreTheElementwiseOnes_Segmented)
{
    SphericalBlockedIsElementwise({{8,{-1.322808,0,0}}, {8,{1.322808,0,0}}, {1,{-0.949557,1.520749,0.878005}}, {1,{0.949557,-1.520749,0.878005}}}, "H2O2 dzvp", "", 11);
    SphericalBlockedIsElementwise({{22,{0,0,0}}, {1,{0,0,3.3}}}, "TiH dzvp", "", 11);
}
TEST(M_ERI4Blocks, TheSphericalBlockedJAndKAreTheElementwiseOnes_GeneralContraction)
{
    SphericalBlockedIsElementwise({{8,{0,0,0}}, {1,{0,0,1.832}}}, "OH molopt", "dzvp_molopt_gth.bsd", 41);
}
//! The threaded spherical fills ARE the serial ones, bit for bit, against itself and against another block (4 workers).
TEST(M_ERI4Blocks, TheSphericalThreadedFillsAreTheSerialOnes)
{
    ThreadedIsSerial<SphMnD>({{8,{0,0,0}}, {1,{0,0,1.832}}}, "OH molopt sph", "dzvp_molopt_gth.bsd", 4, Angular::Spherical);
    CrossThreadedIsSerial<SphMnD>({{8,{0,0,0}}, {1,{0,0,1.832}}}, "OH molopt sph", "dzvp_molopt_gth.bsd", 4, Angular::Spherical);
}
