// File: Calculation/tests/GDMNoDescent.C  GDM's exit under an inconsistent H (OpenWork "Under an inconsistent H, GDM has no exit",
// lane A 2026-12-21; user 2026-12-21: "It should stop and say \"E does not descend along [F,D]: suspect H ≠ dE/dD\"").
//
// THE INJECTED DEFECT.  A static term whose matrix is lambda x (the kinetic block) and whose energy is NOTHING: F carries a perturbation
// the energy does not see, the shape of every H ≠ dE/dD defect (doc/Pins.md pin 32a; the trigger seen in production was a coarse pair
// routing on LiCoO2).  It is added to a PREPARED water HF run's Hamiltonian (the graph stands for the stage, so Converge runs on it).
// GDM's direction follows F; at F's fixed point E still has a gradient lambda x T_ov, so somewhere along the run a direction meets an
// energy that rises where its first-order slope promised a resolved drop, and the SCF must STOP there with the message, the predicted
// drop, the observed change and sigmaE -- not bail onto a mixed step and accept a zero step to the cap.  The twin with lambda = 0 (the
// same term, consistent: matrix and energy both zero) must converge: the stop never fires on a consistent H.
#include <gtest/gtest.h>
#include <memory>
#include <string>
#include <ostream>
#include <optional>
#include <stdexcept>
#include "forward.H"
import qchem.MoleculeCalculation;
import qchem.StructureData;
import qchem.SCFParams;
import qchem.SCFAccelerator.Factory;
import qchem.SCFCap;
import qchem.Hamiltonian;
import qchem.Hamiltonian.Types;
import qchem.BasisSet.Orbital_1E_IBS;
import qchem.ChargeDensity;
import qchem.Energy;
import qchem.Types;

using namespace qchem;
using namespace qchem::Hamiltonian;
using qchem::ChargeDensity::rDM_CD;

namespace
{
//! lambda x 1/2 <-∇²> in F, nothing in E.  A static term: its matrix is density-free, so the Hamiltonian folds it into every Fock.
class ShadowKinetic : public virtual rStatic_HT
{
public:
    explicit ShadowKinetic(double lambda) : itsLambda(lambda) {}
    virtual ReadOnly<rsmat_t> GetMatrix(const robs_t* bs, const Spin&) const override
    {
        const auto* k=dynamic_cast<const BasisSet::Integrals_Kinetic<double>*>(bs);
        if (!k) throw std::logic_error("ShadowKinetic: the basis block has no kinetic face");
        return ReadOnly<rsmat_t>(rsmat_t(0.5*itsLambda*k->MakeKinetic()));
    }
    virtual void BuildBlocks(const rbs_t*, const ρ*) const override {}
    virtual void GetEnergy(EnergyBreakdown&, const rDM_CD*) const override {}   // THE DEFECT: the energy does not see the matrix
    virtual std::ostream& Write(std::ostream& os) const override {return os << "ShadowKinetic(" << itsLambda << ")";}
    virtual TermRoles Role() const override {return TermRole::External;}
    virtual std::string_view Name() const override {return "ShadowKinetic";}   //!< my canonical name (CLAUDE.md term naming)
private:
    double itsLambda;
};
} // namespace

class GDMNoDescentTests
{
public:
    //! Water HF/dzvp on standalone GDM, its Hamiltonian carrying a ShadowKinetic(lambda): the converge's failure, or none.
    static std::optional<SCFFailure> Run(double lambda)
    {
        SCFParams p; p.NMaxIter=100;
        auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(StructureData::GetMolecule("H2O"),
            {.model=Model::HF, .accelerator=SCFAccelerators::Type::GDM, .scf=p, .molecule={.basis="dzvp"}})).TakeValue();
        c->Ham()->Add(new ShadowKinetic(lambda));
        const auto r=c->Converge();
        if (r) return std::nullopt;
        return r.Error();
    }
};

TEST(GDMNoDescent, AFockTheEnergyDoesNotFollowStopsTheSCFAndSaysWhy)
{
    const auto f=GDMNoDescentTests::Run(0.05);
    ASSERT_TRUE(f.has_value()) << "an F carrying 0.05 T that E does not see cannot converge as if it were consistent";
    EXPECT_EQ(f->why, SCFFailure::Why::NoDescent) << f->details;
    const std::string& d=f->details;
    EXPECT_NE(d.find("E does not descend along [F,D]: suspect H ≠ dE/dD"), std::string::npos) << d;
    EXPECT_NE(d.find("predicts a drop of"), std::string::npos) << "the predicted drop is reported: " << d;
    EXPECT_NE(d.find("E moved +"), std::string::npos) << "the observed change (a rise) is reported: " << d;
    EXPECT_NE(d.find("sigmaE"), std::string::npos) << "the noise it was judged against is reported: " << d;
    EXPECT_LT(f->iterations, 100u) << "it stopped, not at the cap";
}

TEST(GDMNoDescent, TheSameRunOnAConsistentHConverges)
{
    const auto f=GDMNoDescentTests::Run(0.0);
    EXPECT_FALSE(f.has_value()) << "lambda 0: F is dE/dD, the stop must not fire -- " << (f ? f->details : std::string());
}
