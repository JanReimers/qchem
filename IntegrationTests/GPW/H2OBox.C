// File: IntegrationTests/GPW/H2OBox.C  GPW H2O in a box on CP2K's DZVP-MOLOPT-GTH: the CONTRACTED-basis routing gate through a full SCF (long tier).
//
// Almost every GPW test runs an uncontracted basis, where a contraction pair IS one primitive pair and its grid level cannot be wrong in
// the way 0becd2eaf fixed: on a MOLOPT basis every contraction of an atom carries the atom's sharpest exponent, so routing by contraction
// pair put every diffuse primitive pair on the finest grid (LiCoO2: 1.29e12 box points per collocation against 7.1e10 at their own levels;
// user ruling 2026-12-07, "no code path leads to diffuse pairs being cached in the finest grid").  Only the long-tier H2O MOLOPT probe
// exercised that, so a routing regression went unseen by the sweep (controller 2026-12-07).  This gate is the probe deck
// (decks/probes/H2O_dzvp_molopt.json) cut down: unpolarized, a 12 bohr box, densityEcut 25 Ha, a coarse Becke mesh, the grids STATED.
// COST: ~600 s serial on 2026-12-07 (13 SCF iterations at ~35 s: collocate 15 s + gather 20 s, ~60k cubes per collocation, one per
// CONTRACTION pair); 64 s since the set-pair walk (ExponentSet note step S3, lane S 2026-12-08: ~7.2k cubes, one per ExponentSet-pair
// primitive pair as CP2K's task list; collocate 1.75 s + gather 1.70 s per call).  The routing claim's SHORT-tier gate is the fixed-D twin
// M_PrimitiveLevels.MoloptWaterPairsCollocateOnTheirOwnLevelAndGatherIsTheAdjoint (UTGaussian_BS: the same box and ladder, one collocation
// and one gather, no SCF); this one carries what only an SCF can: the run's own collocations and the energy anchor (controller 2026-12-07).
#include "gtest/gtest.h"
#include <cstdio>
#include <string>
#include <filesystem>
#include <nlohmann/json.hpp>
import qchem.Deck;          // deck::Run: the gate is a deck
import qchem.Reporting;     // the run report the census writes into
import qchem.Diagnostics;   // collocate_census
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)

namespace
{
namespace fs=std::filesystem;
nlohmann::json H2ODeck()
{
    const double L=12.0;   // the probe's geometry (15 bohr box) re-expressed in a 12 bohr one: the same bond lengths and angle
    auto frac=[&](double x, double y, double z){ return nlohmann::json::array({0.5+(x-0.5)*15.0/L, 0.5+(y-0.5)*15.0/L, 0.5+(z-0.5)*15.0/L}); };
    return {
        {"structure",{{"name","H2O_molopt_gate"},{"lattice",{{"vectors_bohr",{{L,0,0},{0,L,0},{0,0,L}}}}},
                      {"atoms",{{{"el","O"},{"frac",frac(0.5,0.5,0.4508)}},{{"el","H"},{"frac",frac(0.5,0.5954,0.5246)}},
                                {{"el","H"},{"frac",frac(0.5,0.4046,0.5246)}}}},{"pp","gth-lda-valence"}}},
        {"schema",2},{"multiplicity",1},{"spin","UnPolarized"},
        {"species",nlohmann::json::array({nlohmann::json::array({"O",6}),nlohmann::json::array({"H",1})})},
        {"imposeSymmetry",false},
        {"accuracy",0},   // the grids are STATED (the raster pilot's own restatement of its round-1 rasters): no pilot rounds, a seconds-scale gate
        {"xc",{{"mesh",{{"cellKind","Becke"},{"nRadial",30},{"mhlAlpha",2.0},{"angularDegree",17},{"angular","Lebedev"},{"angRot",0.5},{"beckeOrder",3},{"mhlM",2}}}}},
        {"basis",{{"data","dzvp_molopt_gth"},{"angular","spherical"}}},
        {"solid",{{"xcMeshSymmetric",false},{"densityEcut",25.0},{"cutoffFactor",2.0},
                   {"tolerances",{{"rasterX",12.40779174202249},{"vlocRasterX",0.0},{"xcRasterX",0.0},{"vlocEps",1e-6}}}}},
        {"scf",{{"minDeltaRhoPerElectron",1e-7},{"NMaxIter",60}}}};
}
//! Every object under \a key anywhere in \a j (the census is written one level into whichever scope collocates).
void Collect(const nlohmann::json& j, const std::string& key, std::vector<nlohmann::json>& out)
{
    if (j.is_object()) for (auto it=j.begin(); it!=j.end(); ++it) { if (it.key()==key) out.push_back(it.value()); Collect(it.value(), key, out); }
    else if (j.is_array()) for (const auto& e : j) Collect(e, key, out);
}
} // namespace

// THE ROUTING GATE (lane S 2026-12-07).  Every density collocation of the run, through the census (QCHEM_DIAGNOSTICS collocate_census, the
// kernel's own tally): NO cube walked on a finer level than its primitive pair's own, and the walk lighter than the contraction-pair routing
// would have been (the diffuse primitive pairs reached coarser levels).  The energy is a regression anchor of this cheap recipe, banked on
// lane-s-short3c; the recipe's accuracy is the probe's business (it meets CP2K's -17.1824875 to 1.3 uHa at 100 Ha / Becke (60, GL48)).
TEST(GPW_H2OBox, Γ_Becke_PrimitivePairsTakeTheirOwnLevel_Long)
{
    qchem::Diagnostics::Scoped on("collocate_census");
    qchem::deck::RunSpec spec; qchem::deck::FromJson(H2ODeck(), spec);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_it_h2o_molopt");
    fs::remove_all(dir);
    qchem::deck::Provenance pv; pv.codeVersion="it";
    const auto out=qchem::deck::Run(spec, pv, dir);
    fs::remove_all(dir);
    ASSERT_TRUE(out.converged) << out.summary;
    std::vector<nlohmann::json> census;
    Collect(qchem::report::GlobalReport(), "collocateCensus", census);
    ASSERT_FALSE(census.empty()) << "the run collocated no density through the census";
    long finer=0; double walked=0.0, routed=0.0;
    for (const auto& c : census)
    {
        finer +=c.at("finerThanOwn").get<long>();
        walked+=c.at("walked").at("boxPoints").get<double>();
        routed+=c.at("contractionRouted").at("boxPoints").get<double>();
    }
    std::printf("[H2O MOLOPT gate] %zu collocations: finer than own %ld; box points %.3e walked vs %.3e at contraction-pair levels; Etot %.10f\n",
                census.size(), finer, walked, routed, out.energy.value_or(0.0));
    EXPECT_EQ(finer, 0) << "a primitive pair was collocated on a finer level than its own exponent needs";
    EXPECT_LT(walked, 0.9*routed) << "the diffuse primitive pairs did not reach coarser levels";
    ASSERT_TRUE(out.energy.has_value());
    // The anchor (pin 10: judged against an independent route before banking).  This recipe gave -17.1821786024 (lane-s-short3c, two runs
    // agree to 1e-14); the periodic partition gather's tight P-set bound (a3e0bf80e: admission by the excluded sum below the mesh's eps
    // 1e-6) moved it -1.42e-7 to -17.1821787440, re-judged: the gap to the independent route goes -3.364e-5 -> -3.379e-5, 0.4% of the
    // recipe's own grid error and inside eps.  RE-JUDGED 2026-12-10 (lane B, pin 10; the default beckeEps 1e-6 -> 1e-7, user 2026-12-10
    // "Tight admission, beckeEps 1e-7"): the same deck with the Becke mesh's eps stated, 4 threads, against eps -> 0:
    //      eps 1e-6 -17.1821787426 (-1.43e-7)   1e-7 -17.1821786030 (-3.2e-9)   1e-8 -17.1821785994 (+4e-10)   1e-9 -17.1821785998
    // so the default 1e-7 sits 3.2e-9 from the exact partition (the old per-member admission at 1e-6 read -17.1821786024, 2.6e-9).
    // ~/Code/qchem6-runs/laneB-eps/h2o/.  The independent route is the SAME cell and geometry at 100 Ha with a Becke (60, GL48) mesh: -17.1821449588.  The
    // gap, -3.36e-5 Ha, is the cheap recipe's grid error (25 Ha density ball, Becke (30, L17)); the pilot's own audit of these grids
    // delivers 2.8e-4 Ha (ball) and 1.5e-4 Ha (radial XC) per term against eps x 3 atoms, so the gap is inside what the grids promise.
    // The tolerance absorbs roundoff only: E is stationary at the converged D ([F,D] 2e-8, so its SCF error is ~1e-15), and a re-ordered
    // sum over the ~5e9 box points of a collocation moves E by ~1e-10 (NaF's Becke anchor moved 3e-10 on this lane's re-ordered local
    // Gaussian sum); 1e-8 leaves a decade of room for any thread count and nothing for a routing or screening change.
    // RE-JUDGED 2026-12-11 (lane A, pin 10; the static V_long route's quadrature floor on the absolute pair bound): -17.1821786030 ->
    // -17.1821776625 (+0.94 uHa).  The same deck with vlocEps + pairRoutingEps 1e-12: -17.18217723, 0.43 uHa from the new value (the deck's
    // stated vlocEps 1e-6), 1.37 uHa from the old.  ~/Code/qchem6-runs/anchors/lane-a-pairrouting/judge2/h2o_tight.log.
    // RE-JUDGED 2026-12-23 (lane H, pin 10; land150's l-aware pair reach, GPWTolerances::SpectralReach, seats an L>0 pair on its
    // largest degree): -17.1821776625 -> -17.1821776498 (+1.27e-8).  The same deck, routes stated one at a time:
    //      pairRoutingEps 1e-12 -17.1821776498 (bit-identical to the default)   vlocEps 1e-12 -17.1821772330   both 1e-12 -17.1821772330
    // so the move is V_long's static route, TOWARD its tight value: the gap goes 4.295e-7 -> 4.168e-7, all of it the deck's stated
    // vlocEps 1e-6.  ~/Code/qchem6-runs/anchors/lane-h-overtrig/h2o/.
    EXPECT_NEAR(*out.energy, -17.1821776498, 1e-8) << "the banked anchor of this recipe (independent route: -17.1821449588 at 100 Ha / Becke 60, GL48)";
}
