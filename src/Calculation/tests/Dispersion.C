// File: Calculation/tests/Dispersion.C  The dispersion POLICY (qchem.DispersionPolicy) and the deck's `dispersion` key end to end
// (OpenWork §2 D3 row, lane A 2026-12-02).  The library's evaluation (its conventions, its radius, QE as the oracle) is gated in
// UTHamiltonian Dispersion.*; these gate what the policy layer chooses and that a solid run carries the term in its energy, forces and stress.
#include <gtest/gtest.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <nlohmann/json.hpp>
import qchem.Hamiltonian.Factory;
import qchem.DispersionPolicy;
import qchem.Deck;
import qchem.Policy;
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)

using namespace qchem;
using qchem::deck::json;
namespace H = qchem::Hamiltonian;

namespace
{
// A small sheared, displaced cell with the cathode elements (the QE oracle's CoO2, UTHamiltonian Dispersion.*).
H::D3Geometry Cell()
{
    const double bohr=0.529177210903, a=2.826/bohr, c=4.921/bohr, z=0.23;
    rmat3d_t A(a, -a/2, 0.3, 0, a*std::sqrt(3.0)/2, -0.2, 0, 0, c);
    H::D3Geometry g; g.lattice=A; g.Z={27,8,8}; g.R.resize(3);
    const double frac[3][3]={{0.0,0.0,0.0},{1.0/3,2.0/3,z},{2.0/3,1.0/3,-z}};
    for (size_t n=0;n<3;n++) g.R[n]=A*rvec3_t(frac[n][0],frac[n][1],frac[n][2]);
    g.R[0]+=rvec3_t(0.05,-0.03,0.02);
    return g;
}
}

// THE TABLE IS THE LIBRARY'S: for every functional the policy offers, our (s6, s8, a1, a2) record evaluates to the same E, gradient and
// virial as simple-dftd3's own parameter loader for that functional (assets/parameters.toml at the pin), two-body and with ATM.  So the
// table cannot drift from the library unseen; a functional the table lacks is refused, never run on another's parameters.
TEST(Dispersion, ThePolicyTableIsTheLibrarysOwnFitForEveryFunctionalItOffers)
{
    if (!H::D3Available()) GTEST_SKIP() << "not built: " << H::D3Unavailable();
    const H::D3Geometry g=Cell();
    for (const policy::D3BJRow& row : policy::kD3BJTable)
        for (H::Dispersion d : {H::Dispersion::D3BJ, H::Dispersion::D3BJ_ATM})
        {
            const auto p=policy::D3ParamsFor(d, row.model);
            ASSERT_TRUE(p) << row.functional;
            EXPECT_EQ(p->s9, d==H::Dispersion::D3BJ ? 0.0 : 1.0) << "D3(BJ) is two-body, stated (the library defaults ATM on)";
            const auto ours=H::EvaluateD3AtRadius(g, *p, 60.0, 40.0);
            const auto lib =H::EvaluateD3LibraryParams(g, row.functional, d==H::Dispersion::D3BJ_ATM, 60.0, 40.0);
            ASSERT_TRUE(ours) << ours.Error(); ASSERT_TRUE(lib) << lib.Error();
            EXPECT_NEAR(ours->energy, lib->energy, 1e-14*std::fabs(lib->energy)) << row.functional << " " << H::Name(d);
            for (size_t a=0;a<g.Z.size();a++) EXPECT_LT(norm(ours->gradient[a]-lib->gradient[a]), 1e-14) << row.functional;
            for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) EXPECT_NEAR(ours->virial(i,j), lib->virial(i,j), 1e-14) << row.functional;
        }
    for (H::Model m : {H::Model::LDA, H::Model::PADE, H::Model::Xalpha, H::Model::HF})
        EXPECT_FALSE(policy::D3ParamsFor(H::Dispersion::D3BJ, m)) << H::Name(m) << " has no D3(BJ) fit";
    EXPECT_FALSE(policy::D3ParamsFor(H::Dispersion::None, H::Model::PBE));
}

// THE KEY round-trips under its literature names, and what cannot run is refused at --check (deck::Resolve, before any SCF), each naming the
// fix: LDA (no D3(BJ) fit), a molecule (the term is a solid's so far).
TEST(Dispersion, TheDeckKeyRoundTripsAndWhatCannotRunIsRefusedByName)
{
    for (const char* name : {"none", "D3(BJ)", "D3(BJ)-ATM"})
    {
        deck::RunSpec s; deck::FromJson(json{{"structure","Si_diamond"},{"model","PBE"},{"dispersion",name}}, s);
        EXPECT_EQ(H::Name(s.opts.dispersion), name);
        const json j=deck::ToJson(s); deck::RunSpec back; deck::FromJson(j,back); EXPECT_EQ(deck::ToJson(back), j) << name;
    }
    deck::RunSpec unstated; deck::FromJson(json{{"structure","Si_diamond"}}, unstated);
    EXPECT_FALSE(deck::ToJson(unstated).contains("dispersion")) << "an unstated key is not written: older records reload unchanged";
    EXPECT_THROW({ deck::RunSpec s; deck::FromJson(json{{"structure","Si_diamond"},{"dispersion","D3"}}, s); }, std::runtime_error)
        << "an unknown name is refused, not guessed";
    auto refusal=[](json d)
    {
        try { deck::RunSpec s; deck::FromJson(d,s); (void)deck::Prepare(s); } catch (const std::exception& e) { return std::string(e.what()); }
        return std::string("NO THROW");
    };
    const std::string lda=refusal(json{{"structure","Si_diamond"},{"basis",{{"data","SIPP_SR"}}},{"dispersion","D3(BJ)"}});
    if (H::D3Available())
        EXPECT_NE(lda.find("no D3(BJ) fit for LDA"), std::string::npos) << lda;
    else   // without the library every D3 deck is refused for that first, naming the fix
        EXPECT_NE(lda.find("scripts/deps-install"), std::string::npos) << lda;
    const std::string mol=refusal(json{{"structure","H2O"},{"model","PBE"},{"dispersion","D3(BJ)"}});
    EXPECT_NE(mol.find("SOLID Hamiltonian only"), std::string::npos) << mol;
}

// END TO END: the same Si Γ PBE deck (one atom displaced, a coarse stated Becke mesh: ~10 s) with and without D3(BJ), each with a gradient
// action.  D3 is a constant of the geometry, so the SCF must be the SAME (iterations and electronic energy), Etot must move by exactly
// E_disp, and the force and stress must move by exactly D3's own gradient and virial at that geometry (the independent evaluation through
// the library at the policy's parameters and eps).  So the term reaches the energy breakdown, the session's force sum and its stress.
TEST(Dispersion, ASolidRunAddsEdispToItsEnergyForceAndStressAndNothingElse)
{
    if (!H::D3Available()) GTEST_SKIP() << "not built: " << H::D3Unavailable();
    namespace fs=std::filesystem;
    const double h=5.13;
    auto deckWith=[&](const char* disp)
    {
        return json{{"structure",{{"name","Si_off"},{"lattice",{{"vectors_bohr",{{0,h,h},{h,0,h},{h,h,0}}}}},
                                  {"atoms",{{{"el","Si"},{"frac",{0,0,0}}},{{"el","Si"},{"frac",{0.26,0.25,0.25}}}}}}},
                    {"model","PBE"},{"pp","gth-pbe-valence"},{"basis",{{"data","SIPP_SR"}}},{"dispersion",disp},
                    {"xc",{{"fit","Delta"},{"mesh",{{"cellKind","Becke"},{"nRadial",20},{"angularDegree",11}}}}},
                    {"scf",{{"minDeltaRhoPerElectron",1e-8}}},{"solid",{{"meshSymmetric",false}}},
                    {"postSCF",{{{"gradient",{{"cell",true}}}}}}};
    };
    struct Out { double Etot; json grad; };
    auto run=[&](const char* disp)
    {
        deck::RunSpec spec; deck::FromJson(deckWith(disp), spec);
        qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
        const fs::path dir=scratch.Path()/("qchem_ut_d3_"+std::string(disp[0]=='n' ? "off" : "on"));
        fs::remove_all(dir);
        deck::Provenance pv; pv.codeVersion="ut";
        const auto out=deck::Run(spec, pv, dir);
        EXPECT_TRUE(out.converged) << out.summary;
        std::ifstream in(out.revision); const json rec=json::parse(in); in.close();
        fs::remove_all(dir);
        return Out{*out.energy, rec.at("results").at("postSCF").at(0)};
    };
    const Out off=run("none"), on=run("D3(BJ)");
    // The independent D3 at this geometry: the library at the policy's PBE parameters, summed far tighter than the run's eps.
    H::D3Geometry g;
    g.lattice=rmat3d_t(0,h,h, h,0,h, h,h,0);
    g.Z={14,14}; g.R.resize(2);
    g.R[0]=rvec3_t(0,0,0); g.R[1]=(*g.lattice)*rvec3_t(0.26,0.25,0.25);
    const auto d3=H::EvaluateD3(g, *policy::D3ParamsFor(H::Dispersion::D3BJ, H::Model::PBE), 1e-11);
    ASSERT_TRUE(d3) << d3.Error();
    // The run's D3 sum is converged to a tenth of its accuracy eps (1e-5 by default) per atom (policy::kD3EpsFraction); the SCF is the same
    // run with a zero matrix added, so everything else agrees to roundoff.
    const double epsD3=policy::kD3EpsFraction*1e-5, N=2.0;
    std::cout << std::setprecision(12) << "[D3 run] Etot off " << off.Etot << ", on " << on.Etot << ", shift " << on.Etot-off.Etot
              << ", E_disp " << d3->energy << std::endl;
    EXPECT_LT(d3->energy, 0.0);
    EXPECT_NEAR(on.Etot-off.Etot, d3->energy, N*epsD3) << "Etot moves by E_disp and nothing else";
    const double Omega=2*h*h*h;   // |det A| of the fcc cell (0,h,h),(h,0,h),(h,h,0)
    for (size_t a=0;a<2;a++)
        for (size_t k=0;k<3;k++)
        {
            const double dF=on.grad.at("forces")[a][k].get<double>()-off.grad.at("forces")[a][k].get<double>();
            const double want = -(k==0 ? d3->gradient[a].x : k==1 ? d3->gradient[a].y : d3->gradient[a].z);
            EXPECT_NEAR(dF, want, epsD3) << "the force moves by D3's: atom " << a << " direction " << k;
        }
    for (size_t i=0;i<3;i++)
        for (size_t j=0;j<3;j++)
        {
            const double dS=on.grad.at("stress")[i][j].get<double>()-off.grad.at("stress")[i][j].get<double>();
            EXPECT_NEAR(dS, d3->virial(i+1,j+1)/Omega, N*epsD3/Omega) << "the stress moves by D3's virial / Omega: (" << i << "," << j << ")";
        }
}
