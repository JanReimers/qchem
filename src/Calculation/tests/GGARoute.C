// File: Calculation/tests/GGARoute.C  GGA stage 1 (user ruling 2026-11-20): the GGA models are named, map to their libxc ids and to the
// GTH PPs fitted with them, and EVERY XC route refuses them by policy (GGARoute) until it samples the density gradient -- never an LDA in
// their place.
#include <gtest/gtest.h>
#include <filesystem>
#include <functional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
import qchem.MoleculeCalculation;
import qchem.AtomCalculation;
import qchem.SolidCalculation;
import qchem.Hamiltonian.Factory;   // Model, ModelToXC, LibxcIDs, ModelForGTHFitted, ConsumesDensityGradient
import qchem.Materials;
import qchem.Lattice_3D;
import qchem.UnitCell;
import qchem.BasisSet.Gaussian.Point.Factory;   // BasisSetData::SIPP_SR
import qchem.Structure;
import qchem.Types;
import qchem.Mesh;                    // UnitCellKind, BeckeXCParams: the solid route families
import qchem.Reporting;               // the filed run's policy row
import qchem.Policy;                            // policy::Rows: a run's policy rows, wherever they fired
import qchem.Deck;                    // a deck stating model PBE

using namespace qchem;

TEST(GGARoute, TheGGAModelsAreTheirLibxcPairsAndMatchTheirGTHFits)
{
    using H=Hamiltonian::Model;
    for (const auto& [m, name, ids] : std::vector<std::tuple<H,std::string,std::vector<int>>>{
             {H::PBE, "PBE", {101,130}}, {H::PBEsol, "PBESOL", {116,133}}, {H::BLYP, "BLYP", {106,131}}})
    {
        EXPECT_TRUE(Hamiltonian::IsDFT(m));
        EXPECT_EQ(Hamiltonian::ModelFromName(Hamiltonian::Name(m)), m) << "a deck spells it back";
        const auto xc=Hamiltonian::ModelToXC(m);
        EXPECT_EQ(Hamiltonian::LibxcIDs(xc), ids);
        EXPECT_EQ(Hamiltonian::GTHFittedName(xc), name);
        EXPECT_EQ(Hamiltonian::ModelForGTHFitted(name), m) << "a GTH-" << name << " PP now names the model that matches it";
        EXPECT_TRUE(Hamiltonian::ConsumesDensityGradient(xc));
    }
    for (H m : {H::LDA, H::PADE, H::Xalpha}) EXPECT_FALSE(Hamiltonian::ConsumesDensityGradient(Hamiltonian::ModelToXC(m)));
}

namespace
{
//! The filed run's GGARoute policy rows (the report's \c policy arrays, any depth).
std::vector<report::json> GGARouteRows(const std::string& runName)
{
    const auto& G=report::GlobalReport();
    const report::json* last=nullptr;
    for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind(runName+"@",0)==0) last=&it.value();
    if (!last) throw std::logic_error("no filed run "+runName);
    return policy::Rows(*last, "GGARoute");
}

//! One XC route family, and the setup call that would take a GGA down it.
struct RouteCase
{
    std::string label;
    std::function<std::string()> admit;   //!< the refusal's policy name ("" if it ADMITTED)
};

template <class O> std::string PolicyOf(const O& o) {return o ? std::string() : o.Error().policy;}

RunOptions SiPBE()
{
    RunOptions o; o.Nelec=8; o.solid.densityEcut=20.0; o.model=Hamiltonian::Model::PBE;
    return o;
}
std::string AdmitSi(const RunOptions& o)
{
    const auto si=Materials::Get("Si_diamond");
    return PolicyOf(SolidSetup::Admit(Lattice_3D(*si.cell, ivec3_t(1,1,1)), GaussianBasisRecipe{.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o));
}
std::string AdmitHe(Hamiltonian::Model m, Hamiltonian::VxcFit fit)
{
    Molecule he; he.Insert(Site{2, rvec3_t(0,0,0)});
    RunOptions o; o.model=m; o.vxcFit=fit; o.molecule.basis="dzvp";
    return PolicyOf(MoleculeSetup::Admit(he, o));
}

std::vector<RouteCase> RouteFamilies()
{
    using H=Hamiltonian::Model; using F=Hamiltonian::VxcFit;
    std::vector<RouteCase> cs;
    for (H m : {H::PBE, H::PBEsol, H::BLYP})
    {
        const std::string n=Hamiltonian::Name(m);
        // (the molecular delta route, Auto or Delta, samples the gradient since stage 2: TheMolecularDeltaRouteRunsAGGAAndSaysSo)
        cs.push_back({"molecule auxiliary ("+n+")", [m]{return AdmitHe(m, F::Auxiliary);}});
        cs.push_back({"atom radial ("     +n+")", [m]{RunOptions o; o.model=m; return PolicyOf(AtomSetup::Admit(Atom(8), o));}});
        cs.push_back({"atom atom.xc ("    +n+")", [m]{RunOptions o; o.atom.xc=Hamiltonian::ModelToXC(m); return PolicyOf(AtomSetup::Admit(Atom(8), o));}});
    }
    // (the free Becke delta route -- chosen for an unstated mesh, or stated -- samples the gradient since stage 3:
    //  TheBeckeDeltaRouteRunsAGGAAndSaysSo)
    // (the GPW raster samples the gradient spectrally since lane S 2026-12-09: TheUniformRasterRunsAGGAAndSaysSo; what it still refuses:)
    auto raster=[]{RunOptions o=SiPBE(); o.quadratureMesh=qcMesh::QuadratureMeshDefault(); o.quadratureMesh->cellKind=qcMesh::UnitCellKind::Uniform; return o;};
    cs.push_back({"GPW raster, delta fit stated", [raster]{RunOptions o=raster(); o.vxcFit=Hamiltonian::VxcFit::Delta; return AdmitSi(o);}});
    cs.push_back({"GPW raster, imposed",          [raster]{RunOptions o=raster(); o.imposeSymmetry=true; return AdmitSi(o);}});
    cs.push_back({"GPW raster, linear response",  [raster]{RunOptions o=raster(); o.solid.responseQMeshes={ivec3_t(1,1,1)}; return AdmitSi(o);}});
    // (an imposed run takes the Becke delta route too since lane S 2026-12-02: TheBeckeDeltaRouteRunsAGGAAndSaysSo, imposed arm)
    cs.push_back({"GPW Becke, Kerker mixing stated", []{RunOptions o=SiPBE(); o.scf.Mixer=SCFParams::Mixing::Kerker; o.scf.KerkerG0=1.0; return AdmitSi(o);}});
    // (stated image orbital tables run since the GGA gradient images, lane S 2026-12-01: OpenWork §4 "GGA XC-mesh cost" item 3)
    // (a linear response runs on the free Becke delta route since stage 6: the GGA response kernel)
    cs.push_back({"plane-wave orbitals", []{RunOptions o=SiPBE(); o.solid.orbitalBasis=RunOptions::Solid::OrbitalBasis::PlaneWave; o.solid.planeWaveEcut=4.0; return AdmitSi(o);}});
    cs.push_back({"plane-wave orbitals, polarized", []{RunOptions o=SiPBE(); o.solid.orbitalBasis=RunOptions::Solid::OrbitalBasis::PlaneWave; o.solid.planeWaveEcut=4.0; o.spin=SpinGroup::Polarized; return AdmitSi(o);}});
    return cs;
}
} // namespace

// THE NO-SILENT-SUBSTITUTION INVARIANT (GGA stage 1): a GGA is REFUSED by name -- policy GGARoute, a "refuse" row in the run report's
// policy scope -- on EVERY XC route family that has no density-gradient sampler (since stage 2 that is all but the molecular delta route;
// stages 3-4 take the periodic ones).  This is the factory side's ONE
// run-time check (user 2026-11-20: the gradient is a TYPE): past it, a GGA term cannot be constructed without a GGA functional and a
// gradient sampler, and a GGA functional has no rho-only face to be misused through (GGA_XC.C's static_asserts) -- so there is no
// "ran with v_sigma dropped" state left to guard at run time.
TEST(GGARoute, EveryRouteWithoutAGradientSamplerRefusesAGGA)
{
    for (const RouteCase& c : RouteFamilies())
    {
        const std::string run="ggaroute "+c.label;
        std::string policy;
        {
            report::Run r(run);
            policy=c.admit();
        }
        EXPECT_EQ(policy, "GGARoute") << c.label << ": refused by name (empty = ADMITTED, a silent substitution)";
        const auto rows=GGARouteRows(run);
        ASSERT_EQ(rows.size(), 1u) << c.label << ": one GGARoute row in the report's policy scope";
        EXPECT_EQ(rows[0]["verdict"], "refuse") << c.label;
        const std::string decided=rows[0]["decided"], reason=rows[0]["reason"];
        EXPECT_NE(decided.find("libxc"), std::string::npos) << c.label << ": the row names the functional: " << decided;
        EXPECT_NE(reason.find("state "), std::string::npos) << c.label << ": and says what to do: " << reason;
    }
}

// GGA STAGE 2: the molecular delta route (the default Vxc fit, Auto, and Delta stated) samples grad rho, so a GGA there is ADMITTED, and
// the policy says which route it took -- a "choose" row, never silence.
TEST(GGARoute, TheMolecularDeltaRouteRunsAGGAAndSaysSo)
{
    using H=Hamiltonian::Model; using F=Hamiltonian::VxcFit;
    for (H m : {H::PBE, H::PBEsol, H::BLYP})
        for (F f : {F::Auto, F::Delta})
        {
            const std::string run="ggaroute molecule "+Hamiltonian::Name(m)+(f==F::Auto ? " auto" : " delta");
            std::string policy;
            {
                report::Run r(run);
                policy=AdmitHe(m, f);
            }
            EXPECT_EQ(policy, "") << run << ": the delta route samples the gradient, so it admits";
            const auto rows=GGARouteRows(run);
            ASSERT_EQ(rows.size(), 1u) << run << ": one GGARoute row";
            EXPECT_EQ(rows[0]["verdict"], "choose") << run;
            const std::string decided=rows[0]["decided"];
            EXPECT_NE(decided.find("delta"), std::string::npos) << run << ": the row names the route: " << decided;
        }
}

// GGA STAGE 3: the Becke delta route (free, and imposed since lane S 2026-12-02) samples grad rho, so a GGA on a cell is ADMITTED there with a "choose" row -- and when the XC mesh
// is UNSTATED the setup picks that route itself (CLAUDE.md priority 3: the code carries the burden), saying so, rather than refusing.
TEST(GGARoute, TheBeckeDeltaRouteRunsAGGAAndSaysSo)
{
    using H=Hamiltonian::Model;
    for (H m : {H::PBE, H::PBEsol, H::BLYP})
        for (int stated : {0, 1})
        for (int imposed : {0, 1})
        {
            const std::string run="ggaroute solid "+Hamiltonian::Name(m)+(stated ? " becke delta stated" : " mesh unstated")
                                 +(imposed ? " imposed" : "");
            RunOptions o=SiPBE(); o.model=m; o.imposeSymmetry=imposed;
            if (stated) {o.quadratureMesh=qcMesh::BeckeXCParams(); o.vxcFit=Hamiltonian::VxcFit::Delta;}
            std::string policy;
            {
                report::Run r(run);
                policy=AdmitSi(o);
            }
            EXPECT_EQ(policy, "") << run << ": the free Becke delta route samples the gradient, so it admits";
            const auto rows=GGARouteRows(run);
            ASSERT_EQ(rows.size(), 1u) << run << ": one GGARoute row";
            EXPECT_EQ(rows[0]["verdict"], "choose") << run;
            const std::string decided=rows[0]["decided"];
            EXPECT_EQ(decided.find("chose the ")!=std::string::npos, !stated)
                << run << ": an unstated mesh is CHOSEN by the setup (soft Si's Auto would be the raster), and the row says so: " << decided;
            EXPECT_EQ(decided.find("imposed")!=std::string::npos, bool(imposed)) << run << ": the row names the imposed route: " << decided;
        }
}

// THE RASTER GGA (lane S 2026-12-09; OpenWork §3B): a stated uniform XC mesh (or the CP2K veto of the Becke mesh) samples grad rho
// spectrally on the GPW raster, so a GGA there is ADMITTED with a "choose" row naming the route, the Vxc fit unstated or the plane-wave fit
// stated.  (Imposed, response and a delta fit on the raster are still refused: RouteFamilies.)
TEST(GGARoute, TheUniformRasterRunsAGGAAndSaysSo)
{
    using H=Hamiltonian::Model; using F=Hamiltonian::VxcFit;
    for (H m : {H::PBE, H::PBEsol, H::BLYP})
        for (F f : {F::Auto, F::PlaneWave})
        {
            const std::string run="ggaroute solid "+Hamiltonian::Name(m)+" uniform raster"+(f==F::Auto ? " fit unstated" : " plane-wave fit");
            RunOptions o=SiPBE(); o.model=m; o.vxcFit=f;
            o.quadratureMesh=qcMesh::QuadratureMeshDefault(); o.quadratureMesh->cellKind=qcMesh::UnitCellKind::Uniform;
            std::string policy;
            {
                report::Run r(run);
                policy=AdmitSi(o);
            }
            EXPECT_EQ(policy, "") << run << ": the raster samples grad rho spectrally, so it admits";
            const auto rows=GGARouteRows(run);
            ASSERT_EQ(rows.size(), 1u) << run << ": one GGARoute row";
            EXPECT_EQ(rows[0]["verdict"], "choose") << run;
            const std::string decided=rows[0]["decided"], reason=rows[0]["reason"];
            EXPECT_NE(decided.find("uniform XC raster"), std::string::npos) << run << ": the row names the route: " << decided;
            EXPECT_NE(reason.find("strained spectral operator"), std::string::npos) << run << ": and says how its stress is built: " << reason;
        }
}

// QuadratureMeshInvariance (4), ITS FIRST GATE (controller 2026-12-02): with the mesh unstated, an imposed run and a free run with symmetric numerics
// (quadratureMeshSymmetric, the default) build the SAME site-adapted invariant mesh, so they must enter the SAME rung.  Before, the entry asked
// `imposed` alone: Li bcc PBE k222 entered L 47 imposed and L 53 free, a 3.6e-7 Ha split that was the mesh, not the gradient fold.  A free
// run on the PLAIN mesh (quadratureMeshSymmetric false) is a different mesh, and its ladder is the plain one.
TEST(GGARoute, AnUnstatedMeshEntersTheSameRungImposedAndFreeOnTheInvariantMesh)
{
    const auto si=Materials::Get("Si_diamond");
    auto resolve=[&](bool imposed, bool symmetric)
    {
        RunOptions o=SiPBE(); o.imposeSymmetry=imposed; o.solid.quadratureMeshSymmetric=symmetric;
        report::Run r(std::string("xc mesh invariance ")+(imposed ? "imposed" : "free")+(symmetric ? "" : " plain"));
        return SolidSetup::Resolve(Lattice_3D(*si.cell, ivec3_t(1,1,1)), GaussianBasisRecipe{.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o);
    };
    const auto imp=resolve(true, true), sym=resolve(false, true), plain=resolve(false, false);
    EXPECT_TRUE (imp  ->InvariantQuadratureMesh());
    EXPECT_TRUE (sym  ->InvariantQuadratureMesh()) << "a free run with symmetric numerics builds the invariant mesh too";
    EXPECT_FALSE(plain->InvariantQuadratureMesh());
    ASSERT_EQ(imp->quadratureMesh.cellKind, qcMesh::UnitCellKind::Becke) << "a GGA with the mesh unstated takes the Becke delta route";
    ASSERT_EQ(sym->quadratureMesh.cellKind, qcMesh::UnitCellKind::Becke);
    EXPECT_EQ(sym->quadratureMesh.angularDegree, imp->quadratureMesh.angularDegree) << "the same invariant mesh enters the same angular rung";
    EXPECT_EQ(sym->quadratureMesh.nRadial,       imp->quadratureMesh.nRadial);
    EXPECT_EQ(sym->quadratureMesh.angular,       imp->quadratureMesh.angular);
    EXPECT_EQ(sym->quadratureMesh.angRot,        imp->quadratureMesh.angRot);
}

// A DECK stating model PBE on a route with no gradient sampler is refused the same way: by deck::Vet (vet-decks, before anything is built)
// and by deck::Prepare (what Run builds through), both naming the policy.  (On the stated Becke delta route and, since lane S 2026-12-09, on
// the uniform raster a PBE deck vets clean; the delta fit stated on the uniform mesh is a route with no gradient sampler.)
TEST(GGARoute, ADeckStatingPBEOnARouteWithoutAGradientIsRefusedByName)
{
    for (const auto& [fit, kind] : std::vector<std::pair<std::string,std::string>>{{"Delta","Becke"}, {"PlaneWave","Uniform"}})
    {
        deck::RunSpec ok;
        deck::FromJson(report::json{{"structure","Si_diamond"},{"model","PBE"},{"basis",{{"data","SIPP_SR"}}},
                                    {"xc",{{"fit",fit},{"mesh",{{"cellKind",kind}}}}}}, ok);
        EXPECT_NO_THROW((void)deck::Vet(ok, std::filesystem::temp_directory_path())) << "a PBE deck on the "<<kind<<" "<<fit<<" route vets clean";
    }
    deck::RunSpec spec;
    deck::FromJson(report::json{{"structure","Si_diamond"},{"model","PBE"},{"basis",{{"data","SIPP_SR"}}},
                                {"xc",{{"fit","Delta"},{"mesh",{{"cellKind","Uniform"}}}}}}, spec);
    for (const auto& [door, call] : std::vector<std::pair<std::string,std::function<void()>>>{
             {"Vet",     [&]{(void)deck::Vet(spec, std::filesystem::temp_directory_path());}},
             {"Prepare", [&]{(void)deck::Prepare(spec);}}})
    {
        try
        {
            call();
            ADD_FAILURE() << "deck::" << door << " ADMITTED a PBE deck with the delta fit on the uniform mesh: that route samples no gradient";
        }
        catch (const std::exception& e)
        {
            EXPECT_NE(std::string(e.what()).find("density gradient"), std::string::npos) << door << ": " << e.what();
        }
    }
}
