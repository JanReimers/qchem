// File: Calculation/tests/NuclearBuildHealth.C  A run builds its nuclear matrix ONCE per (basis, structure): the guard's run gates.
//
// User ruling Q2, 2026-12-13 (lane B's BasisSet design note): "'The Ven term caches it.' yes I think that is the right solution.  We
// should just make sure that basisSet.MakeNuclear does not accidentally get called many time because of the some glitch in the client
// code."  And on the report: "We have a couple of recent incidences where some expensive function as accidentally/needlessly called
// twice per iteration or per setup."  tBasisSet::MakeNuclear counts every call per structure value; a REPEAT (the same basis asked
// again for the same structure) adds to the run's health tally basisHealth.makeNuclearRepeats.  These gates run each route's full SCF
// and assert NO repeat anywhere in the run's record (its own tree and every run nested in it: a seed's atoms, a pilot's references):
// a molecule (unpolarized and polarized, so a spin-blind term meeting Up and Down cannot rebuild), an atom, and a solid.  A solid on a
// pseudopotential has no Ven, so it builds none today; the gate (no repeat) holds an all-electron solid to one build with no edit.
// The geometry step's gate (each new point's basis builds once) is in GeometryCache.C, which reads a point's basis.
// RED on arrival (2026-12-13): every Hamiltonian a point built had its own Ven term and built V again -- H2O LDA dzvp 5 builds (2 at
// the run root, 3 in the mesh pilot's reference runs), a GeometryCache point 6 and 2.  Fixed by the point's ONE nuclear share
// (Hamiltonian::NuclearShare, held by MoleculeCalculation and handed to every Hamiltonian it builds): 1 each.
#include "gtest/gtest.h"
#include <cstdio>
#include <string>

import qchem.MoleculeCalculation;
import qchem.AtomCalculation;
import qchem.SolidCalculation;
import qchem.Hamiltonian.Factory;                 // Hamiltonian::Model
import qchem.StructureData;
import qchem.Materials;
import qchem.Lattice_3D;
import qchem.UnitCell;
import qchem.BasisSet.Gaussian.Point.Factory;     // BasisSetData::SIPP_SR
import qchem.Mesh;
import qchem.Reporting;
import qchem.Types;
using namespace qchem;
using StructureData::GetMolecule;
using Hamiltonian::Model;

namespace
{
struct NuclearTally {double calls=0.0, repeats=0.0; std::string where;};
//! Sum basisHealth over every filed run (the record is cleared first, so that is this test's runs, nested ones included).
NuclearTally Tally()
{
    NuclearTally t;
    auto walk=[&](this auto&& self, const report::json& x, const std::string& at) -> void
    {
        if (x.is_object())
            for (auto it=x.begin(); it!=x.end(); ++it)
            {
                if (it.key()=="basisHealth" && it.value().is_object())
                {
                    const double c=it.value().value("makeNuclearCalls", 0.0), r=it.value().value("makeNuclearRepeats", 0.0);
                    t.calls+=c; t.repeats+=r;
                    t.where+="    "+at+": "+std::to_string(int(c))+" build(s), "+std::to_string(int(r))+" repeat(s)\n";   // who called: the scope
                }
                self(it.value(), at+"/"+it.key());
            }
        else if (x.is_array()) for (size_t i=0;i<x.size();++i) self(x[i], at+"["+std::to_string(i)+"]");
    };
    walk(report::GlobalReport(), "");
    return t;
}
void ExpectNoRepeat(const std::string& what, bool expectSome)
{
    const NuclearTally t=Tally();
    std::printf("  [nuclear builds] %s: %g build(s), %g repeat(s)\n", what.c_str(), t.calls, t.repeats);
    EXPECT_EQ(t.repeats, 0.0) << what << ": a basis built its nuclear matrix twice for one structure (a client glitch); where:\n" << t.where;
    if (expectSome) EXPECT_GE(t.calls, 1.0) << what << ": the run has a Ven term, so it builds the matrix at least once";
}
} // anon

TEST(NuclearBuildHealth, AMoleculeBuildsItsNuclearMatrixOncePerBasis)
{
    report::ClearGlobal();
    {
        report::Run r("nuclear builds H2O LDA");
        auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::LDA, .molecule={.basis="dzvp"}})).TakeValue();
        EXPECT_TRUE(c->Converge());
    }
    ExpectNoRepeat("H2O LDA dzvp, unpolarized", true);
    report::ClearGlobal();
    {
        report::Run r("nuclear builds O2 HF triplet");
        auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("O2"), {.multiplicity=3, .model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue();
        EXPECT_TRUE(c->Converge());
    }
    ExpectNoRepeat("O2 HF dzvp, polarized triplet", true);
}

TEST(NuclearBuildHealth, AnAtomBuildsItsNuclearMatrixOncePerBasis)
{
    report::ClearGlobal();
    {
        report::Run r("nuclear builds C atom");
        RunOptions o; o.spin=SpinGroup::Polarized;
        auto c=AtomCalculation::Prepare(AtomSetup::Resolve(6, 0, o)).TakeValue();
        EXPECT_TRUE(c->Converge());
    }
    ExpectNoRepeat("C atom HF, polarized", true);
}

TEST(NuclearBuildHealth, ASolidNeverBuildsANuclearMatrixTwice)
{
    report::ClearGlobal();
    {
        report::Run r("nuclear builds Si");
        RunOptions o; o.Nelec=8; o.solid.densityEcut=20.0; o.label="nuclear builds Si"; o.accuracy.eps=0.0;
        SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;
        auto setup=SolidSetup::Resolve(Lattice_3D(UnitCell(*Materials::Get("Si_diamond").cell), ivec3_t(1,1,1)),
                                       GaussianBasisRecipe{.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o);
        auto c=SolidCalculation::Prepare(setup).TakeValue();
        EXPECT_TRUE(c->Converge());
    }
    ExpectNoRepeat("Si Γ SIPP_SR (a pseudopotential: no Ven)", false);
}
