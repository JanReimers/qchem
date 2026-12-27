// File: src/Calculation/tests/FixedDCanary.C  ONE HAMILTONIAN EVALUATION AT A VENDORED D, per route, no SCF (CleanCode D-FAST-TIER,
// lane H 2026-12-27; what these gates catch and what they cannot: doc/Records/FastTierMeasurement.md).
//
// A canary restores a saved converged D (decks/states/) on the point its deck states (decks/canary/<name>.json), builds that point's
// Hamiltonian and evaluates it ONCE.  No iterator exists, so nothing here speaks for the SCF path, the mixers or the grid pilot.  It pins:
//   E_t      every term's own energy at D;
//   Q_tp     the PROBES of every term's matrix, Q_tp = sum over spins and blocks of x_p^dagger H_t x_p for fixed pseudo-random real vectors
//            x_p.  For a symmetric change dH, Var(x^dagger dH x) = 2 |dH|_F^2 to within the diagonal's share, and |dH|_F >= max|dH_ij|, so a
//            probe sees a change in H on functions D hardly occupies, which E_t cannot, with three numbers a term instead of a matrix file;
//   [F,D]    max|F D S - S D F| over the blocks, the commutator the SCF drives to zero.
// The entropy -TS is the fill's, not a Hamiltonian term: it is not in the sum, so the total is not the saved run's energy.
//
// TOLERANCE.  The unit roundoff u = 1.1e-16; a term is a sum of N ~ 1e6 samples whose absolute values add to at most ~1e3 Ha (the
// Hartree and local-PP terms of these cells), so its random-walk roundoff is u sqrt(N) 1e3 ~ 1e-10 Ha.  kTolE = 1e-9 stands a decade above that
// and a decade under the 1e-8 Ha move the canary must show.  A probe sums n^2 ~ 1e4 elements against |x|^2 ~ n: kTolQ = 1e-8.
//
// A PIN THAT MOVES is re-judged against an independent route (doc/Pins.md pin 10), never refreshed to make the test pass.  The test prints the
// command that would install the new numbers.
#include <gtest/gtest.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include <nlohmann/json.hpp>
#include "forward.H"
import qchem.Deck;
import qchem.SolidCalculation;
import qchem.SolidState;
import qchem.Accuracy;   // ClientConsumes
import qchem.ChargeDensity;
import qchem.Hamiltonian;
import qchem.Hamiltonian.Internal.Hamiltonian;   // the per-term lists (MakeTermEnergies / MakeTermMatrices): a test may read internals
import qchem.BasisSet;
import qchem.BasisSet.Orbital_1E_IBS;
import qchem.Symmetry.Spin;
import qchem.Blaze;
import qchem.Types;
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using json=nlohmann::json;

namespace
{
constexpr double kTolE=1e-9, kTolQ=1e-8;   // see TOLERANCE above
constexpr size_t kProbes=3;

struct Reading
{
    struct Term { double E=0.0; std::vector<double> Q=std::vector<double>(kProbes,0.0); };
    std::map<std::string,Term> terms;   // by the term's label
    double commutator=0.0;              // max|FDS - SDF|
    std::optional<double> savedEnergy;  // the producer's total energy, when this point is an EXACT resume of a run at kT = 0 (no entropy)
};

class Stopwatch
{
public:
    void Lap(const char* what)
    {
        const auto now=std::chrono::steady_clock::now();
        std::printf("[canary]   %-34s %6.2f s\n", what, std::chrono::duration<double>(now-itsLast).count());
        itsLast=now;
    }
private:
    std::chrono::steady_clock::time_point itsLast=std::chrono::steady_clock::now();
};

//! The probe vector of block \a block, probe \a p: components of either sign with sizes in [1/2, 3/2], the same on every machine (the
//! generator's raw output is standard-fixed; a std distribution's mapping is not).
std::vector<double> Probe(size_t n, size_t block, size_t p)
{
    std::mt19937_64 g(1000003u*(block+1)+p);
    std::vector<double> x(n);
    for (double& v : x)
    {
        const std::uint64_t r=g();
        const double size=0.5+double(r>>12)/double(std::uint64_t(1)<<52);
        v = (r&1) ? size : -size;
    }
    return x;
}
} // namespace

//! The friend (forward.H): builds a solid's point up to its Hamiltonian and reads the terms at the restored D.
class FixedDCanaryTests
{
public:
    static Reading Evaluate(const qchem::deck::RunSpec& spec, qchem::ClientConsumes client)
    {
        using namespace qchem;
        Stopwatch watch;
        auto setup=deck::Setup(spec);
        if (auto h=setup->ForClient(client)) setup=h;   // a geometry client's image-tail screen and pair routing; null for an energy run
        const SCFParams params=deck::ScheduleToRun(spec).back().params;
        std::unique_ptr<SolidCalculation> c(new SolidCalculation(SolidCalculation::BuildOnly{}));
        c->BuildPoint(setup, setup->lattice, setup->mol);
        auto state=ReadSolidState(spec.state.restartFrom);
        if (!state) throw std::runtime_error(state.Error().details);
        const auto judged=c->RestoreStart(state.TakeValue(), params, "[canary] ", spec.state.restartFrom);
        if (!judged) throw std::runtime_error(judged.Error().details);
        watch.Lap("setup, basis, restore");
        c->BuildHamiltonian(params);
        watch.Lap("Hamiltonian (meshes, static terms)");

        const SavedState D=c->FixedD();
        const auto cd=c->TakeRestoredStart();
        c->Ham()->RefreshForDensity(c->BasisView(), cd.get());
        watch.Lap("refresh (density, fields, blocks)");

        const auto& imp =dynamic_cast<const Hamiltonian::cHamiltonianImp&>(*c->Ham());
        const auto& real=static_cast<const Hamiltonian::HamiltonianImp_RealBlock<Hamiltonian::cHamiltonianImp>&>(imp);   // the real TRIM blocks
        const auto* dm=dynamic_cast<const ChargeDensity::cDM_CD*>(cd.get());
        if (!dm) throw std::logic_error("canary: the restored density is not a density matrix");
        Reading R;
        if (judged.Value().exact && params.SmearingkT==0.0) R.savedEnergy=D.summary.energy;
        std::vector<std::string> labels;
        for (const auto& t : imp.MakeTermEnergies(dm)) { labels.push_back(t.label); R.terms[t.label].E+=t.E; }
        watch.Lap("term energies");

        const bool polarized=c->Ham()->GetSpinGroup()==SpinGroup::Polarized;
        size_t channel=0;
        for (Spin s : polarized ? std::vector<Spin>{Spin::Up,Spin::Down} : std::vector<Spin>{Spin::None})
            c->BasisView()->ForEachBlock([&]<class U>(size_t, const BasisSet::Orbital_1E_IBS<U>* b)
            {
                auto read=[&](const auto& terms)
                {
                    if (terms.size()!=labels.size()) throw std::logic_error("canary: the term matrices do not pair with the term energies");
                    const size_t n=b->GetNumFunctions();
                    mat_t<dcmplx> F(n,n,dcmplx(0.0));
                    for (size_t t=0;t<terms.size();t++)
                    {
                        const auto& h=terms[t];
                        for (size_t p=0;p<kProbes;p++)
                        {
                            const auto x=Probe(n, channel, p);
                            double q=0.0;
                            for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) q+=x[i]*std::real(dcmplx(h(i,j)))*x[j];
                            R.terms[labels[t]].Q[p]+=q;
                        }
                        for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) F(i,j)+=dcmplx(h(i,j));
                    }
                    const auto S=b->MakeOverlap();
                    mat_t<dcmplx> d(n,n), o(n,n);
                    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) { d(i,j)=D.blocks.at(channel).D(i,j); o(i,j)=dcmplx(S(i,j)); }
                    const mat_t<dcmplx> FD=F*d, FDS=FD*o, SD=o*d, SDF=SD*F;
                    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) R.commutator=NanMax(R.commutator, std::abs(FDS(i,j)-SDF(i,j)));
                };
                if constexpr (std::is_same_v<U,double>) read(real.MakeTermMatrices(b,s,cd.get()));
                else                                    read(imp.MakeTermMatrices(b,s,cd.get()));
                channel++;
            });
        watch.Lap("term matrices, probes, [F,D]");
        return R;
    }
};

namespace
{
json ToJson(const Reading& r)
{
    json j;
    for (const auto& [name,t] : r.terms) j["terms"][name]={{"E",t.E},{"Q",t.Q}};
    j["commutator"]=r.commutator;
    return j;
}

//! Evaluate decks/canary/<name>.json for \a client against its pins (decks/canary/<name><suffix>.pins).
void Check(const std::string& name, qchem::ClientConsumes client=qchem::ClientConsumes::Energy, const std::string& suffix="")
{
    namespace fs=std::filesystem;
    const fs::path decks=DECKS_DIR, deckPath=decks/"canary"/(name+".json"), pinPath=decks/"canary"/(name+suffix+".pins");
    const json deck=qchem::deck::LoadDeck(deckPath, "canary");   // the basis file and the state are named relative to the deck
    qchem::deck::RunSpec spec; qchem::deck::FromJson(deck, spec);
    const Reading r=FixedDCanaryTests::Evaluate(spec, client);

    double E=0.0;
    for (const auto& [term,v] : r.terms) E+=v.E;
    std::printf("[canary] %s: sum of terms %.10f Ha, max|[F,D]| %.3e\n", name.c_str(), E, r.commutator);
    // THE RESTART CLAIM: what the file stored, put back on the producer's own grids, is the density it converged.  The one absolute check here:
    // the producer's SCF summed this energy at D through its own iterator.  (A smeared state's summary holds -TS, which no term owns.)
    if (r.savedEnergy) EXPECT_NEAR(E, *r.savedEnergy, kTolE) << name << ": an exact resume does not reproduce its producer's energy";
    json pins;
    if (std::ifstream p(pinPath); p) pins=json::parse(p);
    EXPECT_FALSE(pins.is_null()) << "no pins at " << pinPath;
    if (!pins.is_null())
    {
        EXPECT_EQ(pins["terms"].size(), r.terms.size()) << "a term appeared or vanished";
        for (const auto& [term,v] : r.terms)
        {
            if (!pins["terms"].contains(term)) { ADD_FAILURE() << "no pin for the term " << term; continue; }
            const json& pin=pins["terms"][term];
            const double dE=v.E-pin["E"].get<double>();
            double dQ=0.0;
            for (size_t p=0;p<kProbes;p++) dQ=qchem::NanMax(dQ, std::fabs(v.Q[p]-pin["Q"][p].get<double>()));
            std::printf("[canary]   %-18s dE %+.2e  max|dQ| %.2e\n", term.c_str(), dE, dQ);
            EXPECT_LT(std::fabs(dE), kTolE) << name << ": the energy of " << term << " at the vendored D moved";
            EXPECT_LT(dQ, kTolQ)            << name << ": the matrix of " << term << " at the vendored D moved";
        }
        EXPECT_NEAR(r.commutator, pins["commutator"].get<double>(), kTolQ) << name << ": [F,D] at the vendored D";
    }
    if (::testing::Test::HasFailure())
    {
        qchem::testsupport::ScratchDir scratch;   // kept when the test fails, which is the only way here
        const fs::path out=scratch.Path()/(name+suffix+".pins");
        std::ofstream(out)<<ToJson(r).dump(1)<<"\n";
        std::printf("[canary] to install the new numbers AFTER judging them (pin 10): cp %s %s\n", out.c_str(), pinPath.c_str());
    }
}
} // namespace

TEST(FixedDCanary, NaF_k333_raster)    { Check("NaF_k333_raster"); }
TEST(FixedDCanary, NaF_k333_default)   { Check("NaF_k333_default"); }
TEST(FixedDCanary, NaF_k333_becke_eps) { Check("NaF_k333_becke_eps"); }
//! The same point as a GEOMETRY client sizes it: the energy run's canary cannot see a change to the matrix-element calibrations.
TEST(FixedDCanary, NaF_k333_becke_eps_geometry) { Check("NaF_k333_becke_eps", qchem::ClientConsumes::MatrixElements, "_geometry"); }
TEST(FixedDCanary, MnO_raster)      { Check("MnO_raster"); }
//! +U on a FOLDED k mesh: n is a k-sum over the irreducible blocks that the fold group must complete (Hubbard_U::CompleteKSum).
TEST(FixedDCanary, MnO_k222_raster_U) { Check("MnO_k222_raster_U"); }
TEST(FixedDCanary, MnO_raster_U)    { Check("MnO_raster_U"); }
TEST(FixedDCanary, MnO_becke)       { Check("MnO_becke"); }
TEST(FixedDCanary, MnO_becke_PBE)   { Check("MnO_becke_PBE"); }
TEST(FixedDCanary, MnO2_becke_dD)   { Check("MnO2_becke_dD"); }
TEST(FixedDCanary, NiO_k222_becke)  { Check("NiO_k222_becke"); }
