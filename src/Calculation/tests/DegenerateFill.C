// File: Calculation/tests/DegenerateFill.C  The facades' degenerate-level fill policy beside a direct minimiser (D-DEGEN-FILL follow-up,
// user 2026-11-08: "Many users will have no idea that GDM only works for integers. So we need to guide them."): a GDM run with the
// fill unstated takes the integer fill and the `choose` row teaches why; a GDM run that STATES Shared gets a `warn` row naming the
// fallback that will run instead.  One test per case and facade; the rows are filed at the start of the converge, before its first iteration.
#include <gtest/gtest.h>
#include <functional>
#include <string>
#include <vector>
import qchem.DegenerateFillReport;
import qchem.MoleculeCalculation;
import qchem.AtomCalculation;
import qchem.SolidCalculation;
import qchem.Materials;
import qchem.Lattice_3D;
import qchem.Structure;
import qchem.UnitCell;
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.SCFParams;
import qchem.SCFRecipe;   // ResolveStageMixer: the stage's mixer, as the solid resolves it
import qchem.SCFAccelerator.Factory;
import qchem.SCFCap;
import qchem.Mesh;
import qchem.Reporting;
import qchem.Policy;                            // policy::Rows: a run's policy rows, wherever they fired
import qchem.Types;

using namespace qchem;
using Fill=SCFParams::DegenerateLevelFill;

namespace
{
const report::json& FiledRun(const std::string& prefix)
{
    const auto& G=report::GlobalReport();
    const report::json* last=nullptr;
    for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind(prefix,0)==0) last=&it.value();
    if (!last) throw std::logic_error("no filed run "+prefix);
    return *last;
}
bool Has(const report::json& row, const char* key, const std::string& text)
{
    return row.contains(key) && row[key].get<std::string>().find(text)!=std::string::npos;
}
//! The row is filed at the start of each converge stage (it reads that stage's settings), so these tests run a 2-iteration SCF.
SCFParams Bounded(Fill f)
{
    SCFParams p; p.NMaxIter=2; p.DegenerateLevels=f;
    p.MinΔE=std::nullopt; p.MinΔFD=std::nullopt; p.MinVirial=std::nullopt; p.MinFD=std::nullopt;
    return p;
}
//! Boron (2p^1) under LDA: the facade's own default is Shared -- what a stated GDM must override.
std::shared_ptr<const MoleculeSetup> BoronGDM(Fill f)
{
    Molecule b; b.Insert(Site{5, Vector3D<double>(0,0,0)});
    return MoleculeSetup::Resolve(b, {.multiplicity=2, .model=Model::LDA, .accelerator=qchem::SCFAccelerators::Type::GDM,
                                      .scf=Bounded(f), .molecule={.basis="dzvp"}});
}
//! The Boron atom (2p^1) under LDA on the stated accelerator: its configuration prescribes every block's count.
std::shared_ptr<const AtomSetup> BoronAtom(Fill f, SCFAccelerators::Type acc)
{
    return AtomSetup::Resolve(5, 0, {.model=Model::LDA, .accelerator=acc, .scf=Bounded(f), .atom={.type=AtomType::Gaussian}});
}
//! Si Γ, small, stated grids (no pilot), GDM.
std::shared_ptr<const SolidSetup> SiGammaGDM(const char* label, Fill f)
{
    const auto mat=Materials::Get("Si_diamond");
    RunOptions o; o.Nelec=8; o.solid.densityEcut=20.0; o.label=label; o.scf=Bounded(f);
    o.accuracy.eps=0.0; SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;
    o.accelerator=SCFAccelerators::Type::GDM;
    return SolidSetup::Resolve(Lattice_3D(*mat.cell, ivec3_t(1,1,1)), GaussianBasisRecipe{.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o);
}
} // namespace

TEST(DegenerateFillPolicy, TheDeclinedFallbackIsNamedWithTheRelaxItRunsAt)
{
    SCFParams p; p.StartingRelaxRo=0.5;
    p.Mixer=SCFParams::Mixing::Linear;
    EXPECT_EQ(DescribeDeclinedFallback(p), "linear D-mixing at relax 0.25") << "under the DeclinedDirectMinRelax ceiling";
    p.Mixer=SCFParams::Mixing::Pulay; p.KerkerG0=0.0; p.PulayDepth=8;
    EXPECT_EQ(DescribeDeclinedFallback(p), "Pulay D-mixing (depth 8) at relax 0.5") << "a history mixer is not capped (measured)";
    SCFParams a;    // the periodic Auto mixer: what a solid GDM run falls back to, at the relax the stage policy resolves
    EXPECT_EQ(DescribeDeclinedFallback(ResolveStageMixer(a, /*gSpace*/true, SCFAccelerators::Type::GDM, AutoMixingRecipe(), "a test")),
              "Pulay D-mixing (depth 8) at relax 0.45");
}

TEST(DegenerateFillPolicy, AMoleculeWithGDMAndTheFillUnstatedTakesTheIntegerFillAndSaysWhy)
{
    {
        report::Run run("degen gdm molecule auto");
        BoundedSCF bounded("the policy rows are filed before the first iteration; the SCF is not the subject");
        auto c=MoleculeCalculation::Prepare(BoronGDM(Fill::Auto)).TakeValue(); (void)c->Converge();
    }
    const auto rows=policy::Rows(FiledRun("degen gdm molecule auto@"), "DegenerateLevelFill");
    ASSERT_EQ(rows.size(), 1u);
    EXPECT_TRUE(Has(rows[0], "decided", "IntegerOccupancy")) << rows[0].dump(1);
    EXPECT_TRUE(Has(rows[0], "reason", "GDM works only on integer occupations")) << rows[0].dump(1);
    EXPECT_TRUE(Has(rows[0], "reason", "degenerateLevelFill: Shared")) << "the row names how to get the symmetric state";
    EXPECT_TRUE(policy::Rows(FiledRun("degen gdm molecule auto@"), "DegenerateLevelFillUnderGDM").empty());
}

TEST(DegenerateFillPolicy, AMoleculeWithGDMAndSharedStatedIsWarnedWhatWillRun)
{
    {
        report::Run run("degen gdm molecule shared");
        BoundedSCF bounded("the policy rows are filed before the first iteration; the SCF is not the subject");
        auto c=MoleculeCalculation::Prepare(BoronGDM(Fill::Shared)).TakeValue(); (void)c->Converge();
    }
    const auto& R=FiledRun("degen gdm molecule shared@");
    const auto choose=policy::Rows(R, "DegenerateLevelFill");
    ASSERT_EQ(choose.size(), 1u);
    EXPECT_TRUE(Has(choose[0], "decided", "SharedDegenerateOccupancy"));
    EXPECT_TRUE(Has(choose[0], "reason", "stated by the caller"));
    const auto warn=policy::Rows(R, "DegenerateLevelFillUnderGDM");
    ASSERT_EQ(warn.size(), 1u);
    EXPECT_EQ(warn[0]["verdict"], "warn");
    EXPECT_TRUE(Has(warn[0], "decided", "GDM will DECLINE")) << warn[0].dump(1);
    EXPECT_TRUE(Has(warn[0], "decided", "linear D-mixing at relax 0.25")) << "the molecule's fallback, at the relax it runs at";
}

TEST(DegenerateFillPolicy, ASolidWithGDMAndTheFillUnstatedTakesTheIntegerFillAndSaysWhy)
{
    {
        report::Run run("degen gdm solid auto");
        BoundedSCF bounded("the policy rows are filed before the first iteration; the SCF is not the subject");
        auto c=SolidCalculation::Prepare(SiGammaGDM("degen gdm solid auto", Fill::Auto)).TakeValue(); (void)c->Converge();
    }
    const auto rows=policy::Rows(FiledRun("degen gdm solid auto@"), "DegenerateLevelFill");
    ASSERT_EQ(rows.size(), 1u);
    EXPECT_TRUE(Has(rows[0], "decided", "IntegerOccupancy")) << rows[0].dump(1);
    EXPECT_TRUE(Has(rows[0], "reason", "GDM works only on integer occupations")) << rows[0].dump(1);
    EXPECT_TRUE(policy::Rows(FiledRun("degen gdm solid auto@"), "DegenerateLevelFillUnderGDM").empty());
}

TEST(DegenerateFillPolicy, ASolidWithGDMAndSharedStatedIsWarnedWhatWillRun)
{
    {
        report::Run run("degen gdm solid shared");
        BoundedSCF bounded("the policy rows are filed before the first iteration; the SCF is not the subject");
        auto c=SolidCalculation::Prepare(SiGammaGDM("degen gdm solid shared", Fill::Shared)).TakeValue(); (void)c->Converge();
    }
    const auto& R=FiledRun("degen gdm solid shared@");
    const auto choose=policy::Rows(R, "DegenerateLevelFill");
    ASSERT_EQ(choose.size(), 1u);
    EXPECT_TRUE(Has(choose[0], "decided", "SharedDegenerateOccupancy"));
    const auto warn=policy::Rows(R, "DegenerateLevelFillUnderGDM");
    ASSERT_EQ(warn.size(), 1u);
    EXPECT_EQ(warn[0]["verdict"], "warn");
    EXPECT_TRUE(Has(warn[0], "decided", "GDM will DECLINE")) << warn[0].dump(1);
    EXPECT_TRUE(Has(warn[0], "decided", "instead")) << warn[0].dump(1);
}

//! THE ATOM FILES BOTH ROWS (OOD-SOLID V-FACADE-HOIST (6)), as the molecule and the solid do: the degenerate-level rule it takes and
//! why (its configuration prescribes every block's count), and the recipe policy's row (the molecular column).
TEST(DegenerateFillPolicy, AnAtomWithTheFillUnstatedFilesItsRuleAndItsRecipe)
{
    {
        report::Run run("degen atom auto");
        BoundedSCF bounded("the policy rows are filed before the first iteration; the SCF is not the subject");
        auto c=AtomCalculation::Prepare(BoronAtom(Fill::Auto, SCFAccelerators::Type::Auto)).TakeValue(); (void)c->Converge();
    }
    const auto& R=FiledRun("degen atom auto@");
    const auto rows=policy::Rows(R, "DegenerateLevelFill");
    ASSERT_EQ(rows.size(), 1u);
    EXPECT_EQ(rows[0]["verdict"], "choose");
    EXPECT_TRUE(Has(rows[0], "decided", "IntegerOccupancy")) << rows[0].dump(1);
    EXPECT_TRUE(Has(rows[0], "reason", "configuration prescribes every block's electron count")) << rows[0].dump(1);
    EXPECT_TRUE(policy::Rows(R, "DegenerateLevelFillUnderGDM").empty());
    const auto recipe=policy::Rows(R, "SCFRecipe");
    ASSERT_EQ(recipe.size(), 1u);
    EXPECT_TRUE(Has(recipe[0], "decided", "the atom's column")) << recipe[0].dump(1);
    EXPECT_TRUE(Has(recipe[0], "decided", "accelerator DIIS")) << "Auto = DIIS, as a molecule's: "+recipe[0].dump(1);
    EXPECT_TRUE(Has(recipe[0], "decided", "linear D-mixing")) << "the mixer the stage resolved and iterated: "+recipe[0].dump(1);
}

//! THE MOLECULE'S RECIPE ROW NAMES THE MIXER IT RAN (OOD-SOLID G5, lane B's report-line check, 2026-12-16): at its default DIIS a molecule's
//! stage resolves its mixer ONCE (policy StageMixer) and both the recipe row and the iterate read that one resolve: linear D-mixing.
TEST(DegenerateFillPolicy, AMoleculeAtItsDefaultDIISReportsTheLinearMixerItRuns)
{
    {
        report::Run run("degen molecule diis");
        BoundedSCF bounded("the policy rows are filed before the first iteration; the SCF is not the subject");
        Molecule b; b.Insert(Site{5, Vector3D<double>(0,0,0)});
        auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(b, {.multiplicity=2, .model=Model::LDA, .scf=Bounded(Fill::Auto),
                                                                       .molecule={.basis="dzvp"}})).TakeValue();
        (void)c->Converge();
    }
    const auto recipe=policy::Rows(FiledRun("degen molecule diis@"), "SCFRecipe");
    ASSERT_EQ(recipe.size(), 1u);
    EXPECT_TRUE(Has(recipe[0], "decided", "accelerator DIIS")) << recipe[0].dump(1);
    EXPECT_TRUE(Has(recipe[0], "decided", "linear D-mixing")) << recipe[0].dump(1);
    EXPECT_EQ(recipe[0]["detail"]["mixer"].get<std::string>().rfind("linear D-mixing", 0), 0u) << recipe[0].dump(1);
}

TEST(DegenerateFillPolicy, AnAtomWithGDMAndSharedStatedIsWarnedWhatWillRun)
{
    {
        report::Run run("degen gdm atom shared");
        BoundedSCF bounded("the policy rows are filed before the first iteration; the SCF is not the subject");
        auto c=AtomCalculation::Prepare(BoronAtom(Fill::Shared, SCFAccelerators::Type::GDM)).TakeValue(); (void)c->Converge();
    }
    const auto& R=FiledRun("degen gdm atom shared@");
    const auto choose=policy::Rows(R, "DegenerateLevelFill");
    ASSERT_EQ(choose.size(), 1u);
    EXPECT_TRUE(Has(choose[0], "decided", "SharedDegenerateOccupancy"));
    EXPECT_TRUE(Has(choose[0], "reason", "stated by the caller"));
    const auto warn=policy::Rows(R, "DegenerateLevelFillUnderGDM");
    ASSERT_EQ(warn.size(), 1u);
    EXPECT_EQ(warn[0]["verdict"], "warn");
    EXPECT_TRUE(Has(warn[0], "decided", "linear D-mixing at relax 0.25")) << "the atom's fallback, the molecule's: "+warn[0].dump(1);
}

//! Without GDM nothing changes: the facade's own default and no warning.
TEST(DegenerateFillPolicy, WithoutGDMTheFacadeDefaultStandsAndNothingWarns)
{
    report::Run run("degen nogdm pure");
    const SCFParams p=ResolveDegenerateLevelFill(SCFParams{}, Fill::Shared, "the facade's reason", true, {});
    EXPECT_EQ(p.DegenerateLevels, Fill::Shared);
    const SCFParams q=ResolveDegenerateLevelFill(SCFParams{}, Fill::Shared, "the facade's reason", true,
                                                 DegenerateFillContext{.directMin=true, .fallback="linear D-mixing at relax 0.25"});
    EXPECT_EQ(q.DegenerateLevels, Fill::OrbitalByOrbital) << "GDM overrides the facade's Shared default";
}
