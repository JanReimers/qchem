// File: BasisSet/Gaussian/tests/M_AtomicCholeskyFit.C
//
// The atomic Cholesky fit generator (Gaussian/AtomicCholeskyFit.C) against an independent implementation: scripts/generated_fitbasis.py
// (PySCF / libcint four-centre integrals, its own Cholesky) wrote tools/oracle/generated_fitbasis.json with --gate -- every Q2 element's
// sets, and two molecules' densities with the Coulomb-fit error of each set at that fixed density.
#include "gtest/gtest.h"
#include <nlohmann/json.hpp>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <ranges>
#include <set>
#include <string>
#include <tuple>
#include <vector>

import qchem.BasisSet.Gaussian.MnD_Engine;
import qchem.BasisSet.Gaussian.PG_Cart;
import qchem.BasisSet.Gaussian.AtomicCholeskyFit;
import qchem.BasisSet.Gaussian.LibCint_Engine;
import qchem.BasisSet.Gaussian.FunctionList;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.PGData;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.BasisSet.Gaussian.Point.LMultipletTrim;
import qchem.BasisSet.Gaussian.PG_Cart.SymmetryAdapt;
import qchem.BasisSet.Gaussian.Evaluators.PG_Spherical_MnD;   // the spherical fit's own evaluator (a test may cheat)
import qchem.BasisSet;
import qchem.BasisSet.Internal.PrimitiveStore;
import qchem.Structure;
import qchem.Parallel;   // ScopedWorkerThreads
import qchem.NanMax;
import qchem.Types;
import qchem.Blaze;
using qchem::BasisSet::Gaussian::MakeMnD_Engine;
using namespace qchem;
using namespace qchem::BasisSet::Gaussian::PG_Cart;
using qchem::BasisSet::Gaussian::ElementLMultiplet;
using qchem::BasisSet::Gaussian::PolarizedParent;
using qchem::BasisSet::Gaussian::MakeAtomicCholeskyFit;
using qchem::BasisSet::Gaussian::AtomicCholeskyFits;
using qchem::BasisSet::Gaussian::FitNotGenerated;
using qchem::BasisSet::AtomicCholeskyRecipe;
using MnDEval = qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD::NR_Evaluator;
using json = nlohmann::json;

namespace
{
const auto theMnD=MakeMnD_Engine().twoCentre;
const int  theMnDLMax=theMnD->MaxL();

json Reference()
{
    std::ifstream f(std::filesystem::path(ORACLE_DATA_PATH) / "generated_fitbasis.json");
    if (!f) throw std::runtime_error("generated_fitbasis.json is missing: run scripts/generated_fitbasis.py --gate");
    return json::parse(f);
}

//! The element's contractions as the basis file states them (an SP block gives two).
std::vector<ElementLMultiplet> OrbitalLMultiplets(const std::string& file, int Z)
{
    const Site at{.Z=Z, .R={0,0,0}};
    qchem::BasisSet::Gaussian::Gaussian94Reader reader(std::string(BASISSET_DATA_PATH)+"/"+file);
    reader.FindAtom(at);
    std::vector<ElementLMultiplet> out;
    while (std::unique_ptr<GaussianRF> rf{reader.ReadNext(at)})
        for (int l : reader.GetLs())
        {
            ElementLMultiplet s{l, rf->GetExponents(), rf->GetCoeffs()};
            for (size_t i=0;i<s.exponents.size();i++)   // the reader folded each primitive's norm in, at the block's own L
                s.coefficients[i]/=GaussianRF(s.exponents[i],{0,0,0},rf->GetL()).GetNormalization(Polarization(rf->GetL(),0,0));
            out.push_back(std::move(s));
        }
    return out;
}

//! \a set placed at \a R, for the engine's code-built constructor (raw coefficients).
void PlaceAt(const rvec3_t& R, const std::vector<ElementLMultiplet>& set, std::vector<ContractedLMultiplet>& out)
{
    for (const ElementLMultiplet& s : set)
        out.push_back({R, s.l, s.exponents, GaussianRF(s.coefficients,s.exponents,{0,0,0},s.l).GetCoeffs()});
}

std::vector<ElementLMultiplet> MustMake(const std::vector<ElementLMultiplet>& orbital, AtomicCholeskyRecipe r)
{
    auto made=MakeAtomicCholeskyFit(orbital,r,*theMnD,theMnDLMax);
    if (!made) throw std::runtime_error(made.Error());
    return made.TakeValue();
}

//! \a s is the reference's shell \a r: the same l and the same exponents, in any order (1e-10: the two sides round a sum a_i+b_j apart).
bool Same(const ElementLMultiplet& s, const json& r)
{
    std::vector<double> a(s.exponents.begin(),s.exponents.end()), b=r["exponents"].get<std::vector<double>>();
    if (s.l!=r["l"].get<int>() || a.size()!=b.size()) return false;
    std::sort(a.begin(),a.end()); std::sort(b.begin(),b.end());
    for (size_t i=0;i<a.size();i++) if (std::fabs(a[i]-b[i])>1e-10*b[i]) return false;
    return true;
}

const std::vector<ElementLMultiplet> theToy{{0,{2.0,0.5},{0.6,0.5}}, {1,{0.7},{1.0}}, {1,{0.2},{1.0}}};
} //namespace

// The kernel under the metric, with one member to a group: one centre and two, equal to the per-element (k|l).  Each block mixes the l of its
// components, as an SP block of a tabulated fit set does: one radial at L serves lower-l components too.
TEST(AtomicCholeskyFit, TheTwoCentreBlockIsTheElementwiseIntegral)
{
    const GaussianRF a(rvec_t{0.4,0.7}, rvec_t{1.9,0.6}, {0,0,0}, 3);
    const std::vector<Polarization> pa{{3,0,0},{2,1,0},{1,1,1},{0,1,2},{0,0,1},{0,0,0}}, pb{{4,0,0},{2,2,0},{1,2,1},{0,1,3},{0,2,1},{0,0,0}};
    for (const rvec3_t& B : {rvec3_t(0,0,0), rvec3_t(0.3,-0.8,0.5)}) for (int lb : {3,4})
    {
        const GaussianRF b(rvec_t{0.5,0.3,0.2}, rvec_t{2.5,1.1,0.3}, B, lb);
        const std::vector<Polarization>& q=lb==3 ? pa : pb;
        std::vector<double> out(pa.size()*q.size());
        const GaussianRF *A=&a, *Bs=&b;
        GaussianRF::Repulsion2CGroupBlock(&A,1, &Bs,1, pa.data(),pa.size(), q.data(),q.size(), out.data());
        const qchem::BasisSet::PrimitiveStore store;
        for (size_t i=0;i<pa.size();i++) for (size_t j=0;j<q.size();j++)
        {
            // relative to sqrt((i|i)(j|j)), the largest the integral can be: a cancelling sum in another order keeps no more digits
            const double scale=std::sqrt(a.Repulsion2C(store,a,pa[i],pa[i])*b.Repulsion2C(store,b,q[j],q[j]));
            EXPECT_NEAR(out[i*q.size()+j], a.Repulsion2C(store,b,pa[i],q[j]), 1e-14*scale) << "l "<<lb<<" components "<<i<<","<<j;
        }
    }
}

// The Coulomb metric of a fit block, built by LMultiplet blocks with no primitive-pair store, against the element-wise kernel through a
// store (the route it replaced): contracted LMultiplets s..g on two centres, two to a group, within the block and between two blocks, serial and threaded.
TEST(CoulombMetric, TheBlockBuildIsTheStoreRoute)
{
    std::vector<ContractedLMultiplet> sa, sb;
    for (int l=0;l<=4;l++) for (const rvec3_t& R : {rvec3_t(0,0,0), rvec3_t(0.3,-0.8,1.5)})
    {
        sa.push_back({R, l, rvec_t{9.0/(l+1),1.1,0.3}, rvec_t{0.5,-0.4,0.7}});
        sa.push_back({R, l, rvec_t{9.0/(l+1),1.1,0.3}, rvec_t{-0.2,0.9,0.1}});   // the same exponents: one group with the one above
        sb.push_back({R, l, rvec_t{0.8},               rvec_t{1.0}});
        sb.push_back({R, l, rvec_t{0.8},               rvec_t{2.0}});
    }
    const Orbital_IBS A(std::make_shared<qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), sa), B(std::make_shared<qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), sb);
    const auto& a=dynamic_cast<const MnDEval&>(A); const auto& b=dynamic_cast<const MnDEval&>(B);   // a test may cheat
    const qchem::BasisSet::PrimitiveStore store;
    auto elementwise=[&](const MnDEval& x, size_t i, const MnDEval& y, size_t j)
        {return x.radials[i]->Repulsion2C(store, *y.radials[j], x.pols[i], y.pols[j])*x.ns[i]*y.ns[j];};
    const qchem::BasisSet::Gaussian::MnD_Engine MnD;
    const rsmat_t G=MnD.Coulomb2C(a.Functions());
    const rmat_t  X=MnD.Coulomb2C(a.Functions(),b.Functions());
    double worst=0.0;   // relative to sqrt(Gii Gjj), the largest an element can be
    for (size_t i=0;i<a.size();i++) for (size_t j=0;j<a.size();j++)
        worst=qchem::NanMax(worst, std::fabs(G(i,j)-elementwise(a,i,a,j))/std::sqrt(elementwise(a,i,a,i)*elementwise(a,j,a,j)));
    for (size_t i=0;i<a.size();i++) for (size_t j=0;j<b.size();j++)
        worst=qchem::NanMax(worst, std::fabs(X(i,j)-elementwise(a,i,b,j))/std::sqrt(elementwise(a,i,a,i)*elementwise(b,j,b,j)));
    std::printf("  worst relative difference %.1e over %zu and %zu functions\n", worst, a.size(), b.size());
    EXPECT_LE(worst, 1e-14);
    const qchem::ScopedWorkerThreads four(4);
    const rsmat_t G4=MnD.Coulomb2C(a.Functions());
    for (size_t i=0;i<a.size();i++) for (size_t j=i;j<a.size();j++) ASSERT_EQ(G4(i,j), G(i,j)) << "4 workers, element "<<i<<","<<j;
}

TEST(AtomicCholeskyFit, TheParentCopiesEveryHighestLMultipletOncePerAddedL)
{
    for (int addedL : {0,1,2})
    {
        const auto parent=PolarizedParent(theToy,addedL);
        ASSERT_EQ(parent.size(), theToy.size()+2*size_t(addedL));
        for (size_t k=0;k<2*size_t(addedL);k++)
        {
            const ElementLMultiplet &from=theToy[1+k%2], &copy=parent[theToy.size()+k];
            EXPECT_EQ(copy.l, from.l+1+int(k/2));
            EXPECT_TRUE(copy.exponents==from.exponents && copy.coefficients==from.coefficients);
        }
    }
}

// Every Q2 element, all-electron and PP: the same LMultiplets as the reference, by l and exponents.
static void CompareElementSets(const char* list)
{
    const json ref=Reference();
    ASSERT_FALSE(ref.at(list).empty());
    for (const json& e : ref[list])
    {
        const AtomicCholeskyRecipe recipe{.tau=e["tau"], .lMax=e["lMax"], .addedL=e["addedL"]};
        const std::string what=e["basis"].get<std::string>()+" Z="+std::to_string(e["Z"].get<int>())+" tau="+std::to_string(recipe.tau)
                               +" lMax="+std::to_string(recipe.lMax)+" addedL="+std::to_string(recipe.addedL);
        const auto t0=std::chrono::steady_clock::now();
        const auto ours=MustMake(OrbitalLMultiplets(e["basis"],e["Z"]), recipe);
        std::printf("  [%s] %zu LMultiplets, %.2f s\n", what.c_str(), ours.size(), std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
        std::vector<json> theirs=e["shells"].get<std::vector<json>>();
        EXPECT_EQ(ours.size(), theirs.size()) << what;
        for (const ElementLMultiplet& s : ours)
        {
            const auto it=std::find_if(theirs.begin(), theirs.end(), [&s](const json& r){return Same(s,r);});
            if (it==theirs.end()) {ADD_FAILURE() << what << ": the reference has no l=" << s.l << " LMultiplet on these " << s.exponents.size() << " exponents"; continue;}
            theirs.erase(it);
        }
    }
}

TEST(AtomicCholeskyFit, EveryElementsSetIsTheReferences)                {CompareElementSets("elements");}
TEST(AtomicCholeskyFit, EveryElementsSetIsTheReferencesAtOtherAddedL)   {CompareElementSets("elementsOtherL");}

// The set may not depend on whose integrals made it.  The elements of the fifteen molecules of doc/Records/GeneratedFitBasis.md section 15 in the shipped
// bases (no shipped basis has iodine, and three molecules used larger bases), at the settings of the accuracy table.
static void BothEnginesMakeTheSameSet(const std::vector<AtomicCholeskyRecipe>& recipes)
{
    const auto libcint=qchem::BasisSet::Gaussian::MakeLibCint_Engine().twoCentre;
    const std::vector<std::pair<const char*,std::vector<int>>> elements{{"dzvp.bsd",{1,6,8,9,15,16,17,22,52}}, {"tzvp.bsd",{1,8}},
                                                                        {"dzvp_molopt_gth.bsd",{1,6,8}}, {"dzvp_molopt_sr_gth.bsd",{9,52,74,92}}};
    for (const auto& [basis, Zs] : elements) for (int Z : Zs) for (const AtomicCholeskyRecipe& recipe : recipes)
    {
        SCOPED_TRACE(std::string(basis)+" Z="+std::to_string(Z)+" tau="+std::to_string(recipe.tau));
        const auto orbital=OrbitalLMultiplets(basis,Z);
        const auto ours=MustMake(orbital,recipe);
        const auto made=MakeAtomicCholeskyFit(orbital,recipe,*libcint,theMnDLMax);
        ASSERT_TRUE(made) << made.Error();
        ASSERT_EQ(made.Value().size(), ours.size());
        for (const auto& [a, b] : std::views::zip(ours, made.Value()))
            EXPECT_TRUE(a.l==b.l && a.exponents==b.exponents && a.coefficients==b.coefficients) << "another function, or another order, at l="<<a.l<<" and l="<<b.l;
    }
}
TEST(AtomicCholeskyFit, BothEnginesMakeTheSameSet)          {BothEnginesMakeTheSameSet({{.tau=1e-3,.lMax=3}, {.tau=1e-5,.lMax=3}});}
TEST(AtomicCholeskyFit, BothEnginesMakeTheSameSetWhenTight) {BothEnginesMakeTheSameSet({{.tau=1e-5,.lMax=4}, {.tau=1e-6,.lMax=4}});}

// E_RI - E_H at a fixed density: the reference's function count and error, on water all-electron and with pseudopotentials.
//! 1/2 p J^-1 p = 1/2 |L^-1 p|^2, J = L L^T.  Not blazem::inv(J): the explicit inverse is off by 1e-8 Ha already at these condition numbers
//! (6.8e7 on water; doc/Records/GeneratedFitBasis.md), ten times the gate.
static double FitEnergy(const rsmat_t& J, const rvec_t& p)
{
    const size_t n=p.size();
    rmat_t L(n,n,0.0);
    rvec_t y(n);
    double e=0.0;
    for (size_t i=0;i<n;i++)
    {
        for (size_t j=0;j<=i;j++)
        {
            double s=J(i,j);
            for (size_t k=0;k<j;k++) s-=L(i,k)*L(j,k);
            if (i==j && !(s>0.0)) throw std::runtime_error("the Coulomb metric is not positive definite");
            L(i,j)= i==j ? std::sqrt(s) : s/L(j,j);
        }
        double s=p[i];
        for (size_t k=0;k<i;k++) s-=L(i,k)*y[k];
        y[i]=s/L(i,i);
        e+=0.5*y[i]*y[i];
    }
    return e;
}

static void CompareFixedDensityErrors(const std::string& name)
{
    const json ref=Reference();
    for (const json& m : ref["molecules"])
    {
        if (m["case"]!=name) continue;
        std::vector<ContractedLMultiplet> orbitals;
        std::map<std::array<int,5>,size_t> index;   // (atom, contraction of that l, powers) -> our function
        size_t n=0;
        for (size_t a=0;a<m["atoms"].size();a++)
        {
            const json& at=m["atoms"][a];
            PlaceAt(rvec3_t(at["R"][0],at["R"][1],at["R"][2]), OrbitalLMultiplets(at["basis"],at["Z"]), orbitals);
        }
        const Orbital_IBS orb(std::make_shared<qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), orbitals);
        const auto& e=static_cast<const MnDEval&>(orb);   // a test may cheat
        for (size_t a=0;a<m["atoms"].size();a++)
        {
            const json& at=m["atoms"][a];
            std::map<int,int> seen;
            for (const ElementLMultiplet& s : OrbitalLMultiplets(at["basis"],at["Z"]))
            {
                const int k=seen[s.l]++;
                const size_t nc=size_t((s.l+1)*(s.l+2)/2);
                for (size_t c=0;c<nc;c++,n++) index[{int(a),k,e.pols[n].n,e.pols[n].l,e.pols[n].m}]=n;
            }
        }
        const size_t N=e.size();
        ASSERT_EQ(n,N); ASSERT_EQ(m["functions"].size(),N);
        std::vector<size_t> at(N);
        for (size_t i=0;i<N;i++) at[i]=index.at(m["functions"][i].get<std::array<int,5>>());
        rmat_t D(N,N);
        for (size_t i=0;i<N;i++) for (size_t j=0;j<N;j++) D(at[i],at[j])=m["D"][i][j].get<double>();

        const auto& G=e.LContractionGroups(); const auto S=e.LMultipletRanges();
        const auto pairs=e.MakeGroupPairΩ();
        const auto functions=[&](const auto& T, const auto& g, size_t k, size_t c){return T[g.first+k].first+c;};
        const auto width=[&](const auto& T, const auto& g){return T[g.first].second-T[g.first].first;};
        const double EH=m["EH"];   // the reference's four-centre energy of the same density: both engines must agree on it to see dE at all
        std::vector<double> out;
        size_t before=0; double dE=0.0;   // the previous rung's: nested sets of one size are one set, and its error is not computed twice
        for (const json& r : m["fits"])
        {
            std::vector<ContractedLMultiplet> placed;
            for (const json& a : m["atoms"])
                PlaceAt(rvec3_t(a["R"][0],a["R"][1],a["R"][2]), MustMake(OrbitalLMultiplets(a["basis"],a["Z"]), {.tau=r["tau"]}), placed);
            const Orbital_IBS fit(std::make_shared<qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), placed);
            const auto& f=static_cast<const MnDEval&>(fit);
            const size_t K=f.size();
            EXPECT_EQ(K, r["n"].get<size_t>()) << name;

            if (K==before) {EXPECT_NEAR(dE, r["dE"].get<double>(), 1e-9) << name; continue;}
            before=K;
            rvec_t p(K,0.0);   // (rho|k)
            const auto& GF=f.LContractionGroups(); const auto SF=f.LMultipletRanges();
            for (size_t gb=0;gb<G.size();gb++) for (size_t ga=0;ga<=gb;ga++) for (size_t gc=0;gc<GF.size();gc++)
            {
                const size_t ma=G[ga].second-G[ga].first, mb=G[gb].second-G[gb].first, mc=GF[gc].second-GF[gc].first;
                const size_t na=width(S,G[ga]), nb=width(S,G[gb]), nc=width(SF,GF[gc]);
                out.assign(ma*mb*mc*na*nb*nc,0.0);
                e.RepulsionThreeCGroupBlock(pairs,ga,gb,f,gc,out.data());
                const double w=ga==gb ? 1 : 2;
                size_t q=0;
                for (size_t ia=0;ia<ma;ia++) for (size_t ib=0;ib<mb;ib++) for (size_t ic=0;ic<mc;ic++)
                    for (size_t a=0;a<na;a++) for (size_t b=0;b<nb;b++) for (size_t c=0;c<nc;c++,q++)
                        p[functions(SF,GF[gc],ic,c)]+=w*D(functions(S,G[ga],ia,a),functions(S,G[gb],ib,b))*out[q];
            }
            rsmat_t J(K);      // (k|l), a block per LMultiplet pair
            for (const auto& [a0,a1] : SF) for (const auto& [b0,b1] : SF)
            {
                if (b0<a0) continue;
                out.assign((a1-a0)*(b1-b0),0.0);
                const GaussianRF *A=&*f.radials[a0], *B=&*f.radials[b0];
                GaussianRF::Repulsion2CGroupBlock(&A,1, &B,1, &f.pols[a0],a1-a0, &f.pols[b0],b1-b0, out.data());
                for (size_t a=a0;a<a1;a++) for (size_t b=std::max(a,b0);b<b1;b++) J(a,b)=out[(a-a0)*(b1-b0)+b-b0]*f.ns[a]*f.ns[b];
            }
            dE=FitEnergy(J,p)-EH;
            std::printf("  [%s tau %.0e] %zu functions, E_RI-E_H %.9e, reference %.9e\n", name.c_str(), r["tau"].get<double>(), K, dE, r["dE"].get<double>());
            // A difference of two ~50 Ha numbers from two engines: roundoff alone.
            EXPECT_NEAR(dE, r["dE"].get<double>(), 1e-9) << name;
        }
    }
}

TEST(AtomicCholeskyFit, TheFixedDensityErrorsAreTheReferencesOnWaterAllElectron) {CompareFixedDensityErrors("H2O_AE");}
TEST(AtomicCholeskyFit, TheFixedDensityErrorsAreTheReferencesOnWaterPP)          {CompareFixedDensityErrors("H2O_PP");}

TEST(AtomicCholeskyFit, ATighterTauOnlyAppends)
{
    const auto orbital=OrbitalLMultiplets("dzvp.bsd",8);
    std::vector<ElementLMultiplet> looser;
    for (double tau : {1e-2,1e-3,1e-4,1e-5,1e-6,1e-7})
    {
        const auto set=MustMake(orbital,{.tau=tau});
        ASSERT_GE(set.size(), looser.size());
        for (size_t k=0;k<looser.size();k++)
            EXPECT_TRUE(set[k].l==looser[k].l && set[k].exponents==looser[k].exponents && set[k].coefficients==looser[k].coefficients) << "tau "<<tau;
        looser=set;
    }
}

TEST(AtomicCholeskyFit, TheLCapHoldsAndAProductPastTheIntegralsIsRefusedByName)
{
    for (int lMax : {1,2,4})
        for (const ElementLMultiplet& s : MustMake(theToy,{.tau=1e-6,.lMax=lMax})) EXPECT_LE(s.l,lMax);
    // f orbitals: the parent has g, and g x g is l = 8.
    const std::vector<ElementLMultiplet> f{{0,{1.0},{1.0}}, {3,{0.75},{1.0}}};
    EXPECT_TRUE(MakeAtomicCholeskyFit(f,{.tau=1e-5,.lMax=6},*theMnD,theMnDLMax).IsOk());
    const auto refused=MakeAtomicCholeskyFit(f,{.tau=1e-5,.lMax=8},*theMnD,theMnDLMax);
    ASSERT_FALSE(refused.IsOk());
    for (const char* says : {"l=4 {0.75}", "l=3 {0.75}", "l=7", "stop at l=6"})
        EXPECT_NE(refused.Error().find(says), std::string::npos) << says << " in: " << refused.Error();
}

// Single primitives copied to several l: s*d and p*p are one function, and keeping both would make the metric singular.
TEST(AtomicCholeskyFit, NoFunctionIsKeptTwice)
{
    for (const auto& [orbital,what] : {std::pair{std::vector<ElementLMultiplet>{{0,{0.3},{1.0}}},"one s"}, std::pair{theToy,"the toy"}, std::pair{OrbitalLMultiplets("dzvp.bsd",1),"H"},
                                        std::pair{OrbitalLMultiplets("dzvp.bsd",8),"O"}})
    {
        const auto set=MustMake(orbital,{.tau=1e-7,.lMax=6,.addedL=2});
        std::map<std::pair<int,std::vector<double>>,std::vector<const ElementLMultiplet*>> same;   // by l and exponents to 1e-10
        for (const ElementLMultiplet& s : set)
        {
            std::vector<double> e;
            for (double a : s.exponents) e.push_back(std::round(std::log(a)*1e10));
            same[{s.l,e}].push_back(&s);
        }
        for (const auto& group : std::views::values(same))
            for (size_t i=0;i<group.size();i++) for (size_t j=0;j<i;j++)
            {
                const rvec_t &a=group[i]->coefficients, &b=group[j]->coefficients;
                const double cos=blazem::dot(a,b)/(blazem::norm(a)*blazem::norm(b));
                EXPECT_LT(std::fabs(cos), 1.0-1e-12) << what << ": two l=" << group[i]->l << " functions are one";
            }
    }
}

TEST(AtomicCholeskyFit, AnAddedLTheIntegralsCannotHoldIsRefusedByName)
{
    EXPECT_TRUE(MakeAtomicCholeskyFit(theToy,{.tau=1e-5,.lMax=6,.addedL=5},*theMnD,theMnDLMax).IsOk());   // p copied to i
    const AtomicCholeskyFits fits(theMnD,theMnDLMax);
    for (const std::string& why : {MakeAtomicCholeskyFit(theToy,{.tau=1e-5,.addedL=6},*theMnD,theMnDLMax).Error(), fits.Get(theToy,{.tau=1e-5,.addedL=6}).Error()})
        for (const char* says : {"addedL=6", "l=1 {0.7}", "beyond l=6", "the most it can add is 5"})
            EXPECT_NE(why.find(says), std::string::npos) << says << " in: " << why;
    EXPECT_FALSE(MakeAtomicCholeskyFit(theToy,{.tau=1e-5,.addedL=std::numeric_limits<int>::max()},*theMnD,theMnDLMax).IsOk());
    EXPECT_FALSE(MakeAtomicCholeskyFit(theToy,{.tau=1e-5,.addedL=-1},*theMnD,theMnDLMax).IsOk());
}

TEST(AtomicCholeskyFit, WhatCannotBeGeneratedIsRefused)
{
    EXPECT_FALSE(MakeAtomicCholeskyFit({},{.tau=1e-5},*theMnD,theMnDLMax).IsOk());
    EXPECT_FALSE(MakeAtomicCholeskyFit(theToy,{.tau=0.0},*theMnD,theMnDLMax).IsOk());
    EXPECT_FALSE(MakeAtomicCholeskyFit(theToy,{.tau=std::nan("")},*theMnD,theMnDLMax).IsOk());
    EXPECT_FALSE(MakeAtomicCholeskyFit(theToy,{.tau=1e-18},*theMnD,theMnDLMax).IsOk()) << "below the Cholesky's roundoff";
    EXPECT_FALSE(MakeAtomicCholeskyFit(theToy,{.tau=1e-5,.lMax=-1},*theMnD,theMnDLMax).IsOk());
    EXPECT_FALSE(MakeAtomicCholeskyFit({{0,{1.0,2.0},{1.0}}},{.tau=1e-5},*theMnD,theMnDLMax).IsOk());
    EXPECT_FALSE(MakeAtomicCholeskyFit({{0,{-1.0},{1.0}}},{.tau=1e-5},*theMnD,theMnDLMax).IsOk());
}

// The factory: a Cartesian basis makes its fit from its own functions, on every atom, whatever was read or trimmed.  Compared through the Coulomb
// metric (k|l), which sees every exponent, coefficient, centre and l.
static Molecule Water()
{
    Molecule m;
    m.Insert(Site{.Z=8, .R={0,0,0}});
    m.Insert(Site{.Z=1, .R={0, 1.43,1.11}});
    m.Insert(Site{.Z=1, .R={0,-1.43,1.11}});
    return m;
}
static rsmat_t MetricOf(const qchem::BasisSet::rFIT_CD_ABS& fit) {return qchem::BasisSet::Gaussian::MnD_Engine().Coulomb2C(dynamic_cast<const MnDEval&>(fit).Functions());}   // a test may cheat
static void ExpectSameMetric(const rsmat_t& A, const rsmat_t& B)
{
    ASSERT_EQ(A.rows(), B.rows());
    double worst=0.0;
    for (size_t i=0;i<A.rows();i++) for (size_t j=i;j<A.rows();j++)
        worst=qchem::NanMax(worst, std::fabs(A(i,j)-B(i,j))/std::sqrt(A(i,i)*A(j,j)));
    EXPECT_LE(worst, 1e-12);
}
// The factory's order of one atom's set: by l, and in the generator's order within an l.
static std::vector<ElementLMultiplet> InOrderOfL(const std::vector<ElementLMultiplet>& set)
{
    std::map<int,std::vector<ElementLMultiplet>> byL;
    for (const ElementLMultiplet& s : set) byL[s.l].push_back(s);
    std::vector<ElementLMultiplet> out;
    for (const auto& ofOneL : std::views::values(byL)) out.insert(out.end(), ofOneL.begin(), ofOneL.end());
    return out;
}
static std::unique_ptr<qchem::BasisSet::rFIT_CD_ABS> FactoryFit(const qchem::BasisSet::Real_BS& bs, const Molecule& m, const AtomicCholeskyRecipe& r)
{
    return std::unique_ptr<qchem::BasisSet::rFIT_CD_ABS>(qchem::BasisSet::RequireDFT(&bs,"test").CreateCDFitBasisSet(&m, {.generated=r}));
}

TEST(AtomicCholeskyFit, TheFactoryMakesTheGeneratorsSetOnEveryAtom)
{
    namespace G=qchem::BasisSet::Gaussian;
    const Molecule water=Water();
    const AtomicCholeskyRecipe recipe{.tau=1e-5};
    for (const char* file : {"dzvp.bsd","dzvp_molopt_gth.bsd"})
    {
        SCOPED_TRACE(file);
        std::vector<ContractedLMultiplet> placed;
        for (const Site& s : water.Sites()) PlaceAt(s.R, InOrderOfL(MustMake(OrbitalLMultiplets(file,s.Z),recipe)), placed);
        const EFit_IBS byHand(std::make_shared<qchem::BasisSet::BasisCache>(), MakeMnD_Engine().ForFit(), placed, "by hand");
        const std::shared_ptr<const qchem::BasisSet::Real_BS> raw(G::FactoryFromFile(file,&water));
        const auto fit=FactoryFit(*raw,water,recipe);
        EXPECT_EQ(fit->Name(), "generated");
        ExpectSameMetric(MetricOf(*fit), MetricOf(byHand));
        const std::unique_ptr<const qchem::BasisSet::Real_BS> adapted(SymmetryAdapt(raw,DetectSortingGroup(water, 1e-4)));   // the symmetry blocks ask the raw basis
        ExpectSameMetric(MetricOf(*FactoryFit(*adapted,water,recipe)), MetricOf(byHand));
    }
}

// The three-centre kernel shares its primitive work over LContractionGroups: consecutive functions of one l on one exponent list.  A MOLOPT
// element's set has one list, so in order of l each atom needs one group per l.
TEST(AtomicCholeskyFit, ThePlacedSetIsGroupedByLAndHoldsTheGeneratorsFunctions)
{
    namespace G=qchem::BasisSet::Gaussian;
    using Function=std::tuple<double,double,double,int,std::vector<double>,std::vector<double>>;   // centre, l, exponents, coefficients
    const auto numbers=[](const auto& v) {return std::vector<double>(v.begin(),v.end());};
    const auto functions=[&](const MnDEval& e)
    {
        std::vector<Function> out;
        for (const auto& [first,last] : e.LMultipletRanges())
        {
            const rvec3_t R=e.radials[first]->GetCenter();
            out.push_back({R.x,R.y,R.z, e.pols[first].GetTotalL(), numbers(e.radials[first]->GetExponents()), numbers(e.radials[first]->GetCoeffs())});
        }
        return out;
    };
    const Molecule water=Water();
    const AtomicCholeskyRecipe recipe{.tau=1e-5};
    std::vector<ContractedLMultiplet> placed;
    for (const Site& s : water.Sites()) PlaceAt(s.R, MustMake(OrbitalLMultiplets("dzvp_molopt_gth.bsd",s.Z),recipe), placed);
    const EFit_IBS generatorsOrder(std::make_shared<qchem::BasisSet::BasisCache>(), MakeMnD_Engine().ForFit(), placed, "in the generator's order");
    const std::unique_ptr<const qchem::BasisSet::Real_BS> bs(G::FactoryFromFile("dzvp_molopt_gth.bsd",&water));
    const auto fit=FactoryFit(*bs,water,recipe);
    const auto& grouped=dynamic_cast<const MnDEval&>(*fit);   // a test may cheat

    auto have=functions(grouped), want=functions(generatorsOrder);
    std::set<std::tuple<double,double,double,int>> atomAndL;
    for (const auto& [x,y,z,l,exponents,coefficients] : have) atomAndL.insert({x,y,z,l});
    EXPECT_EQ(grouped.LContractionGroups().size(), atomAndL.size()) << "an l of an atom is split over several groups";
    EXPECT_GT(generatorsOrder.LContractionGroups().size(), atomAndL.size()) << "the generator's own order is grouped already: this case shows nothing";
    std::ranges::sort(have);
    std::ranges::sort(want);
    EXPECT_TRUE(have==want) << "the grouped set is not the generator's functions";
}

TEST(AtomicCholeskyFit, ATrimmedBasisMakesTheFitOfWhatIsLeft)
{
    namespace G=qchem::BasisSet::Gaussian;
    const Molecule water=Water();
    const AtomicCholeskyRecipe recipe{.tau=1e-5};
    auto oxygen=OrbitalLMultiplets("dzvp.bsd",8);
    const auto d=std::ranges::find(oxygen,2,&ElementLMultiplet::l);
    ASSERT_NE(d,oxygen.end());
    G::LMultipletTrim trim;
    trim.removed.push_back({8,2,d->exponents});
    oxygen.erase(d);
    std::vector<ContractedLMultiplet> placed;
    for (const Site& s : water.Sites()) PlaceAt(s.R, InOrderOfL(MustMake(s.Z==8 ? oxygen : OrbitalLMultiplets("dzvp.bsd",s.Z),recipe)), placed);
    const EFit_IBS byHand(std::make_shared<qchem::BasisSet::BasisCache>(), MakeMnD_Engine().ForFit(), placed, "by hand");
    for (auto angular : {G::Angular::Cartesian,G::Angular::Spherical})
    {
        const std::unique_ptr<const qchem::BasisSet::Real_BS> bs(G::FactoryFromFile("dzvp.bsd",&water,G::Engine::MnD,angular,trim));
        const auto fit=FactoryFit(*bs,water,recipe);
        ExpectSameMetric(dynamic_cast<const qchem::BasisSet::FIT_CD_NonOrtho&>(*fit).Repulsion().Ref(), MetricOf(byHand));
    }
}

TEST(AtomicCholeskyFit, WhatCannotBeGeneratedIsRefusedWithTheReason)
{
    namespace G=qchem::BasisSet::Gaussian;
    const Molecule water=Water();
    for (auto angular : {G::Angular::Cartesian,G::Angular::Spherical})
    {
        const std::unique_ptr<const qchem::BasisSet::Real_BS> bs(G::FactoryFromFile("dzvp.bsd",&water,G::Engine::MnD,angular));
        try { (void)FactoryFit(*bs,water,{.tau=1e-5,.addedL=9}); ADD_FAILURE() << "accepted"; }
        catch (const FitNotGenerated& e) { EXPECT_NE(std::string(e.what()).find("generated for O"),std::string::npos) << e.what(); }
    }
}

// Beside spherical orbitals the fit is the SAME Cartesian set: its charges and metric are the Cartesian basis's.  (The three-centre
// integrals: CoulombFitCheck compares a spherical run's fitted energy with the four-centre one.)
TEST(AtomicCholeskyFit, SphericalOrbitalsGetTheWholeCartesianProducts)
{
    namespace G=qchem::BasisSet::Gaussian;
    using qchem::BasisSet::FIT_CD_NonOrtho;
    const Molecule water=Water();
    const AtomicCholeskyRecipe recipe{.tau=1e-5};
    const std::unique_ptr<const qchem::BasisSet::Real_BS> cartesian(G::FactoryFromFile("dzvp.bsd",&water)),
                                                          spherical(G::FactoryFromFile("dzvp.bsd",&water,G::Engine::MnD,G::Angular::Spherical));
    const auto fc=FactoryFit(*cartesian,water,recipe), fs=FactoryFit(*spherical,water,recipe);
    const auto &C=dynamic_cast<const FIT_CD_NonOrtho&>(*fc), &S=dynamic_cast<const FIT_CD_NonOrtho&>(*fs);
    EXPECT_EQ(fs->Name(), "generated");
    ExpectSameMetric(S.Repulsion().Ref(), C.Repulsion().Ref());
    const rvec_t qc=C.Charge(), qs=S.Charge();
    ASSERT_EQ(qs.size(), qc.size());
    const auto& functions=dynamic_cast<const MnDEval&>(*fc);   // a test may cheat
    double worst=0.0, dCharge=0.0;
    for (size_t k=0;k<qc.size();k++)
    {
        worst=qchem::NanMax(worst, std::fabs(qs[k]-qc[k]));
        if (functions.pols[k].GetTotalL()==2) dCharge=std::max(dCharge, std::fabs(qs[k]));
    }
    EXPECT_LE(worst, 1e-12);
    EXPECT_GT(dCharge, 0.1) << "a d product keeps its r^2 part, which a pure harmonic would drop";
    // the transforming kernels, element by element, give the table the fit hands out: they are what pairs it with spherical orbitals
    const G::Evaluators::PG_Spherical_MnD::NR_Evaluator eval(dynamic_cast<const G::GaussianBlock&>(*fs).Functions(), G::MakePairTable());
    const rsmat_t table=S.Repulsion().Ref();
    double off=0.0;
    for (size_t i=0;i<eval.size();i+=7) for (size_t j=i;j<eval.size();j+=5)
        off=qchem::NanMax(off, std::fabs(eval.Repulsion2C(i,j)-table(i,j))/std::sqrt(table(i,i)*table(j,j)));
    EXPECT_LE(off, 1e-12);
}

// f(points) shares an atom's exponentials between its contractions; f(r), one point and one contraction at a time, is the reference.
TEST(AtomicCholeskyFit, TheValuesAtManyPointsAreTheValuesAtEach)
{
    namespace G=qchem::BasisSet::Gaussian;
    const Molecule water=Water();
    rvec3vec_t points(200);
    for (size_t q=0;q<points.size();q++)   // from on top of the oxygen out to 30 bohr, where the screens drop functions
    {
        const double r=30.0*std::pow(double(q)/double(points.size()-1),3), polar=0.7*double(q), azimuth=2.3*double(q);
        points[q]=rvec3_t(r*std::sin(polar)*std::cos(azimuth), r*std::sin(polar)*std::sin(azimuth), r*std::cos(polar));
    }
    for (const char* file : {"dzvp.bsd","dzvp_molopt_gth.bsd"}) for (auto angular : {G::Angular::Cartesian,G::Angular::Spherical})
    {
        SCOPED_TRACE(std::string(file)+(angular==G::Angular::Spherical ? " spherical" : " Cartesian"));
        const std::unique_ptr<const qchem::BasisSet::Real_BS> bs(G::FactoryFromFile(file,&water,G::Engine::MnD,angular));
        const auto fit=FactoryFit(*bs,water,{.tau=1e-5});
        const auto& f=dynamic_cast<const qchem::VectorFunction<double>&>(*fit);
        const auto together=f(points);
        ASSERT_EQ(together.rows(), points.size());
        ASSERT_EQ(together.columns(), f.GetVectorSize());
        double worst=0.0, largest=0.0;
        size_t dropped=0;
        for (size_t q=0;q<points.size();q++)
        {
            const rvec_t alone=f(points[q]);
            for (size_t i=0;i<alone.size();i++)
            {
                worst  =qchem::NanMax(worst,   std::fabs(together(q,i)-alone[i]));
                largest=qchem::NanMax(largest, std::fabs(alone[i]));
                if (alone[i]==0.0) ++dropped;
            }
        }
        EXPECT_LE(worst, 1e-14*largest);
        EXPECT_GT(largest, 0.1);
        EXPECT_GT(dropped, 0u) << "no function is screened out anywhere: the screen is not tested";
    }
}

// The limit is the engine's that will USE the set: a lower one than the generator's own is honoured, and named.
TEST(AtomicCholeskyFit, TheEnginesOwnLLimitIsHonoured)
{
    EXPECT_TRUE(MakeAtomicCholeskyFit(theToy,{.tau=1e-5,.lMax=4},*theMnD,4).IsOk());
    const auto refused=MakeAtomicCholeskyFit(theToy,{.tau=1e-5,.lMax=4},*theMnD,3);
    ASSERT_FALSE(refused.IsOk());
    EXPECT_NE(refused.Error().find("l=3"),std::string::npos) << refused.Error();
    EXPECT_TRUE(MakeAtomicCholeskyFit(theToy,{.tau=1e-5,.lMax=4},*theMnD,theMnDLMax+5).IsOk()) << "an engine that reaches further is no obstacle";
}

TEST(AtomicCholeskyFit, TheSetsAreKeptByValue)
{
    const AtomicCholeskyFits fits(theMnD,theMnDLMax);
    const auto set=fits.Get(theToy,{.tau=1e-5}).TakeValue();
    const std::vector<ElementLMultiplet> copy=theToy;                                  // the same element at another address
    EXPECT_EQ(fits.Get(copy,{.tau=1e-5}).TakeValue(), set);
    EXPECT_NE(fits.Get(theToy,{.tau=1e-6}).TakeValue(), set);
    EXPECT_NE(fits.Get(theToy,{.tau=1e-5,.lMax=3}).TakeValue(), set);
    EXPECT_NE(fits.Get(theToy,{.tau=1e-5,.addedL=2}).TakeValue(), set);
    std::vector<ElementLMultiplet> other=theToy;
    other[0].coefficients[1]=std::nextafter(other[0].coefficients[1],1.0);
    EXPECT_NE(fits.Get(other,{.tau=1e-5}).TakeValue(), set) << "one ulp in one coefficient is another key";
    EXPECT_FALSE(fits.Get(theToy,{.tau=-1.0}).IsOk());
}

// A NaN compares equivalent to every key in the map's order: it must fail, not find a stored set.
TEST(AtomicCholeskyFit, ANaNNeverFindsAKeptSet)
{
    const double nan=std::nan("");
    const AtomicCholeskyFits fits(theMnD,theMnDLMax);
    ASSERT_TRUE(fits.Get(theToy,{.tau=1e-5}).IsOk());
    EXPECT_FALSE(fits.Get(theToy,{.tau=nan}).IsOk());
    auto exponent=theToy, coefficient=theToy;
    exponent   [0].exponents   [1]=nan;
    coefficient[0].coefficients[1]=nan;
    EXPECT_FALSE(fits.Get(exponent,   {.tau=1e-5}).IsOk());
    EXPECT_FALSE(fits.Get(coefficient,{.tau=1e-5}).IsOk());
}
