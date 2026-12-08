// File: Calculation/tests/XCQuadratureShare.C  A fixed-D reference at the run's geometry and XC mesh REUSES the run's XC quadrature (hub option
// B stage 1, 2026-11-30): it is handed in, not rebuilt, and the reference's XC term is bit-identical to a rebuild's.  Si Γ on a stated Becke
// mesh, a free run: the self-reference (the run's own tolerances) is handed the quadrature; the XC-mesh audit at the SAME recipe rebuilds it
// (a stated reference mesh is never handed one).  Both must read ΔH_xc = 0 exactly against the run, so the two paths agree bit for bit.
#include <gtest/gtest.h>
#include <memory>
#include <string>
#include <vector>
#include <optional>
#include <algorithm>
import qchem.SolidCalculation;
import qchem.Materials;
import qchem.Lattice_3D;
import qchem.UnitCell;
import qchem.BasisSet;
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.SCFParams;
import qchem.SCFAccelerator.Factory;   // SCFAccelerators::Type::Null (the density-mixing run)
import qchem.SCFIterator;             // IterationRow (the samp/τ column)
import qchem.Types;

using namespace qchem;

namespace
{
std::shared_ptr<const SolidSetup> SiBecke(bool densityMixing=false)
{
    RunOptions o; o.Nelec=8; o.solid.densityEcut=20.0; o.label="xcquad";
    o.scf.NMaxIter=100; o.scf.MinΔρPerElectron=1e-8; o.scf.MinΔE=std::nullopt; o.scf.MinΔFD=std::nullopt; o.scf.MinVirial=std::nullopt; o.scf.MinFD=std::nullopt;
    // eps 0: the stated rasters and mesh, no pilot.  The density-mixing run keeps the default eps: the sampler is SIZED from it (the
    // run's MeshParams::sampling), which is what makes its slot carry state (tau, loads, the samp/τ window) for the check to watch.
    if (!densityMixing) o.accuracy.eps=0.0;
    o.solid.quadratureMeshSymmetric=false;
    if (densityMixing)   // the singles route samples rho-tilde every iteration, so every row carries a samp/τ value
    {
        o.scf.Mixer=SCFParams::Mixing::Kerker; o.scf.KerkerG0=1.0; o.scf.StartingRelaxRo=0.4;   // Kerker at relax 1 diverges on this Si cell
        o.accelerator=SCFAccelerators::Type::Null;
        o.scf.MinΔρPerElectron=1e-6;                                       // the check compares rows, not a converged number: keep it short
        SolidQuadratureMesh(o).nRadial=20; SolidQuadratureMesh(o).angularDegree=11;          // a small stated Becke mesh (the pilot only warns on a stated one)
    }
    SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);   // the facade's quadratureMesh holds the Becke recipe
    return SolidSetup::Resolve(Lattice_3D(UnitCell(*Materials::Get("Si_diamond").cell), ivec3_t(1,1,1)),
                               GaussianBasisRecipe{.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o);
}
double MaxXCΔH(const SolidCalculation::GridAuditResult& R)
{
    double d=-1.0;
    for (const auto& t : R.terms) if (t.entries=="Exc") d=std::max(d, t.maxAbsΔH);
    return d;
}
} // namespace

TEST(XCQuadratureShare, ASameMeshReferenceIsHandedTheRunsQuadratureAndAStatedOneAtItsRecipeIsMatchedByValue)
{
    auto c=SolidCalculation::Prepare(SiBecke()).TakeValue(); (void)c->Converge();

    testing::internal::CaptureStdout();
    const auto handed=c->ToleranceAudit(c->SizedSetup()->opts.solid.tolerances, "self");
    const std::string handedOut=testing::internal::GetCapturedStdout();
    ASSERT_TRUE(handed) << handed.Error().Summary();
    EXPECT_NE(handedOut.find("[XC quadrature] handed in, built by the run"), std::string::npos) << handedOut;
    EXPECT_EQ(MaxXCΔH(*handed), 0.0) << "the handed-in quadrature is the run's: the XC term at the same D is the run's, bit for bit";

    testing::internal::CaptureStdout();
    const auto rebuilt=c->MeshAudit(c->ResolvedQuadratureMesh());
    const std::string rebuiltOut=testing::internal::GetCapturedStdout();
    ASSERT_TRUE(rebuilt) << rebuilt.Error().Summary();
    // A STATED reference mesh equal to the run's recipe is matched BY VALUE in the run's registry (XCQuadratureDiffers, hub option B stage
    // 3), not by being the same object, so it too is handed the run's points.  (A rebuild at the run's recipe is gated by
    // GPW_O2Box.Γ_Becke_Imp_M3_Pulay_PilotRebuildsItsReferencesWhenRetentionSaysSo: rebuilt references, the same anchor.)
    EXPECT_NE(rebuiltOut.find("[XC quadrature] handed in"), std::string::npos) << "a stated mesh at the run's recipe is the run's points" << rebuiltOut;
    EXPECT_EQ(MaxXCΔH(*rebuilt), 0.0) << "so the XC term at the same D is the run's, bit for bit";
}

// THE RUN'S SAMPLER STATE IS ITS OWN (controller ruling 2026-11-30, commit 2's gate): a reference handed the run's quadrature samples
// through ITS OWN sampler's SamplingTarget, so it leaves the run's untouched -- the run's next SCF rows (samp/τ included) are identical
// with and without the audit in between.  (Before the SamplingTarget moved off the mesh, a shared mesh shared the slot: the reference's
// loads and its samp/τ window would have landed in the run's next row.)
TEST(XCQuadratureShare, AReferenceOnTheSharedMeshLeavesTheRunsSamplerStateUntouched)
{
    using Col=std::vector<std::optional<double>>;
    auto NextSCF=[](SolidCalculation& c, Col& col)
    {
        c.OnIteration([&col](const SCFIterator::IterationRow& r){ col.push_back(r.eb.charge.samplingOverTau); });
        return c.Converge();
    };
    auto audited=SolidCalculation::Prepare(SiBecke(true)).TakeValue(), plain=SolidCalculation::Prepare(SiBecke(true)).TakeValue();
    ASSERT_TRUE(audited->Converge()); ASSERT_TRUE(plain->Converge());

    testing::internal::CaptureStdout();
    const auto handed=audited->ToleranceAudit(audited->SizedSetup()->opts.solid.tolerances, "self");
    const std::string out=testing::internal::GetCapturedStdout();
    ASSERT_TRUE(handed) << handed.Error().Summary();
    ASSERT_NE(out.find("[XC quadrature] handed in, built by the run"), std::string::npos) << "the reference must share the run's mesh" << out;

    Col a, p;
    ASSERT_TRUE(NextSCF(*audited, a)); ASSERT_TRUE(NextSCF(*plain, p));
    ASSERT_TRUE(std::any_of(p.begin(), p.end(), [](const auto& v){return v.has_value();})) << "the run's sampler must have sampled";
    ASSERT_EQ(a.size(), p.size()) << "the audit changed the run's next SCF";
    for (size_t i=0;i<a.size();i++)
    {
        ASSERT_EQ(a[i].has_value(), p[i].has_value()) << "row " << i;
        if (a[i]) EXPECT_EQ(*a[i], *p[i]) << "row " << i << ": the reference wrote into the run's sampling slot";
    }
    EXPECT_EQ(audited->Result()->Energy(), plain->Result()->Energy());
}
