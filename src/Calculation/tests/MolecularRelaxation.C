// File: Calculation/tests/MolecularRelaxation.C  REAL MOLECULAR RELAXATIONS (doc/OpenWork.md §2 "Real relaxations end to end"): the
// geometry optimizer over a MoleculeSession, SCF-driven, analytic forces.  HF/DZVP, because every HF term has its analytic force today
// (LDA's XC term does not: MissingdE_dR names it).  The oracle is PySCF at the SAME model: the Cartesian DGauss DZVP basis read from
// BasisSetData/dzvp.bsd, RHF, analytic gradients, scipy BFGS to max|g| < 1e-7 Ha/bohr (~/Code/pyscf-runs/Relax/hf_dzvp_relax.py, its
// output beside it).  The starting geometries are experimental (H2O) and a torsion 54 degrees off the minimum (H2O2).  NH3 (the same
// recipe, 4 steps, E and geometry on PySCF's to 1e-10 Ha / 3e-6 bohr) is banked in doc/GeometryOptimizationPlan.md §15, not gated.
#include <gtest/gtest.h>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <vector>
import qchem.MoleculeCalculation;
import qchem.GeometryOptimizer;
import qchem.StructureData;
import qchem.Structure;
import qchem.SCFParams;
import qchem.Types;
import qchem.Blaze;
import qchem.FormatGuard;   // qchem::FormatGuard

using namespace qchem;

namespace
{
//! The SCF gate is the DEFAULT (MinΔρ/N 1e-4): this file's claims are a geometry and the energy AT it, and a force is first order in the
//! density error, an energy second order.  Measured on both paths (lane A gate table, 2026-11-12, after the exact cache keys 946a2e59a):
//! the default gate's worst force error is 3 % of FromEps(1e-6)'s step tolerance 4.5e-5 Ha/bohr (|ΔE| ≤ 2.5e-11 Ha), H2O2 takes the same
//! 12 BFGS steps to the same minimum as MinΔρ/N 1e-9, and the tests below spend 103 SCF iterations instead of 182 (H2O2) and 87 instead of
//! 143 (H2O, both algorithms).  Their wall time barely moves: a point's cost is its setup, not its SCF tail.
//! Record: doc/Records/OpenWork_History5.md, "the relaxation tests' SCF gate".
SCFParams RelaxationGate() {return SCFParams{};}

struct Atom_ {int Z; rvec3_t R;};
Molecule Make(const std::vector<Atom_>& atoms)
{
    Molecule m;
    for (const auto& a : atoms) m.Insert(Site{.Z=a.Z, .R=a.R});
    return m;
}

double Distance(const std::vector<rvec3_t>& R, size_t i, size_t j) {return norm(R[i]-R[j]);}
double Angle(const std::vector<rvec3_t>& R, size_t i, size_t j, size_t k)   //!< degrees, at j
{
    const rvec3_t a=R[i]-R[j], b=R[k]-R[j];
    return std::acos((a*b)/(norm(a)*norm(b)))*180.0/M_PI;
}
double Dihedral(const std::vector<rvec3_t>& R, size_t i, size_t j, size_t k, size_t l)   //!< degrees, i-j-k-l
{
    rvec3_t b1=R[k]-R[j]; b1/=norm(b1);
    const rvec3_t b0=R[i]-R[j], b2=R[l]-R[k];
    const rvec3_t v=b0-(b0*b1)*b1, w=b2-(b2*b1)*b1;
    return std::atan2(Cross(b1, v)*w, v*w)*180.0/M_PI;
}

//! Relax \a m from its given positions; print the history; hand back the result (asserting it converged).
OptimizedGeometry Relax(const Molecule& m, OptimizerOptions::Algorithm algorithm, const std::string& what)
{
    MoleculeSession pes(MoleculeSetup::Resolve(m, {.model=Model::HF, .molecule={.basis="dzvp"}}), RelaxationGate());
    CartesianMap map(pes.Reference());
    OptimizerOptions o=OptimizerOptions::FromEps(1e-6);
    o.algorithm=algorithm;
    GeometryOptimizer opt(pes, map, o);
    auto r=opt.Run();
    EXPECT_TRUE(bool(r)) << what << ": " << (r ? std::string() : r.Error().details);
    if (!r) return {};
    qchem::FormatGuard keep(std::cout);
    std::cout<<"[relax] "<<what<<(algorithm==OptimizerOptions::Algorithm::L_BFGS ? " L-BFGS" : " BFGS-RFO")<<": "<<r->Steps()
             <<" steps, "<<r->history.size()<<" evaluations"<<std::endl;
    for (const auto& h : r->history)
        std::cout<<"[relax]   "<<std::setw(3)<<h.index<<"  E "<<std::setprecision(10)<<std::fixed<<h.value<<std::defaultfloat
                 <<"  max|g| "<<std::setprecision(3)<<std::scientific<<h.maxGradient<<"  |s| "<<h.stepLength
                 <<std::defaultfloat<<(h.accepted ? "" : "  rejected")<<std::endl;
    return r.TakeValue();
}
} // namespace

// H2O, HF/DZVP, from the experimental geometry.  PySCF: E -76.0232244736, r(OH) 1.788807 bohr, HOH 106.4775 degrees.  ONE ALGORITHM PER
// TEST (lane B 2026-12-15, the controller's slow-test pass: both in one test were 67 s serial, 6 HF points each): BFGS-RFO, the one
// Algorithm::Auto picks for a molecule this size, rides the short tier; L-BFGS on the same water is the _Long twin (L-BFGS's own unit
// gates are GeometryOptimizer.* and WyckoffMap.*).
namespace
{
void ExpectWaterReachesPySCFsMinimum(OptimizerOptions::Algorithm alg)
{
    const Molecule h2o=StructureData::GetMolecule("H2O");
    const auto r=Relax(h2o, alg, "H2O");
    const auto& R=r.geometry.R;
    ASSERT_FALSE(R.empty()) << "H2O: the relaxation failed (above), so there is no geometry to measure";
    std::cout<<"[relax]   E "<<std::setprecision(12)<<r.value<<" (PySCF -76.0232244736)  r(OH) "<<Distance(R,0,1)<<" "<<Distance(R,0,2)
             <<" (1.788807)  HOH "<<Angle(R,1,0,2)<<" (106.4775)"<<std::endl;
    EXPECT_NEAR(r.value, -76.0232244736, 1e-7);
    EXPECT_NEAR(Distance(R,0,1), 1.788807, 1e-4);
    EXPECT_NEAR(Distance(R,0,2), 1.788807, 1e-4);
    EXPECT_NEAR(Angle(R,1,0,2), 106.4775, 0.05);
}
} // namespace
TEST(MolecularRelaxation, HFWaterReachesPySCFsMinimum)            {ExpectWaterReachesPySCFsMinimum(OptimizerOptions::Algorithm::BFGS_RFO);}
TEST(MolecularRelaxation, HFWaterReachesPySCFsMinimumByLBFGS_Long) {ExpectWaterReachesPySCFsMinimum(OptimizerOptions::Algorithm::L_BFGS);}

// H2O2, HF/DZVP, the SOFT TORSION: started at HOOH 60 degrees (O-O 1.40 A, OOH 102), relaxed to PySCF's E -150.7819917055, r(OO) 2.636291,
// r(OH) 1.792327 bohr, OOH 102.7434, HOOH 113.7064 degrees.  The molecular family's ONE end-to-end relaxation (user 2026-11-10, the test
// budget), 13 points.  It was `_Long` at ~150 s, ~80 % of it the MnD ERI4 rebuilt per point; since the unique-quartet ERI4 (2026-11-11,
// OpenWork §4) it is ~32 s, so it runs in the short tier.
TEST(MolecularRelaxation, HFPeroxideUnwindsItsTorsionToPySCFsMinimum_Long)
{
    const Molecule h2o2=Make({{8,{-1.322808,0,0}}, {8,{1.322808,0,0}}, {1,{-0.949557,1.520749,0.878005}}, {1,{0.949557,-1.520749,0.878005}}});
    const auto r=Relax(h2o2, OptimizerOptions::Algorithm::BFGS_RFO, "H2O2");
    const auto& R=r.geometry.R;
    ASSERT_FALSE(R.empty()) << "H2O2: the relaxation failed (above), so there is no geometry to measure";
    std::cout<<"[relax]   E "<<std::setprecision(12)<<r.value<<" (PySCF -150.7819917055)  r(OO) "<<Distance(R,0,1)<<" (2.636291)  r(OH) "<<Distance(R,0,2)
             <<" (1.792327)  OOH "<<Angle(R,1,0,2)<<" (102.7434)  HOOH "<<Dihedral(R,2,0,1,3)<<" (113.7064)"<<std::endl;
    EXPECT_NEAR(r.value, -150.7819917055, 1e-7);
    EXPECT_NEAR(Distance(R,0,1), 2.636291, 1e-4);
    EXPECT_NEAR(Distance(R,0,2), 1.792327, 1e-4);
    EXPECT_NEAR(std::fabs(Dihedral(R,2,0,1,3)), 113.7064, 0.5);
}

namespace
{
//! A surface that breaks: from its \a from-th point on every energy is 0.21 Ha too high and every force component off by up to 0.05 Ha/bohr, as in the thread-checker run of 2026-12-02,
//! whose SCFs came out wrong.
class BreakingSurface : public virtual PotentialEnergySurface
{
public:
    BreakingSurface(PotentialEnergySurface& s, size_t from) : itsSurface(s), itsFrom(from) {}
    PESGeometry Reference() const override {return itsSurface.Reference();}
    Outcome<PESPoint, PESFailure> ConvergeAt(const std::optional<rmat3_t>& cell, const std::vector<rvec3_t>& R, const PESRequest& want) override
    {
        auto e=itsSurface.ConvergeAt(cell, R, want);
        if (!e) return e;
        PESPoint p=e.TakeValue();
        if (++itsPoints>=itsFrom)
        {
            p.energy+=0.21;
            if (p.forces)
                for (size_t i=0;i<p.forces->size();++i)
                {
                    auto off=[&](double k) {return 0.05*std::sin(12.9898*double(itsPoints)+k*double(i+1));};
                    (*p.forces)[i]+=rvec3_t(off(78.233), off(37.719), off(11.135));
                }
        }
        return Outcome<PESPoint, PESFailure>::Ok(p);
    }
private:
    PotentialEnergySurface& itsSurface;
    size_t itsFrom, itsPoints=0;
};

//! Relax \a atoms on a surface that breaks at its \a from-th point until the run collapses, then go on from its last good point, with what it hands on, on the healthy surface.
OptimizedGeometry RelaxAfterACollapse(const std::vector<Atom_>& atoms, const std::string& what, size_t from)
{
    auto session=[](const std::vector<Atom_>& a) {return MoleculeSession(MoleculeSetup::Resolve(Make(a), {.model=Model::HF, .molecule={.basis="dzvp"}}), RelaxationGate());};
    OptimizerOptions o=OptimizerOptions::FromEps(1e-6);
    o.algorithm=OptimizerOptions::Algorithm::BFGS_RFO;
    o.maxSteps=40;
    MoleculeSession pes=session(atoms);
    BreakingSurface broken(pes, from);
    CartesianMap map(broken.Reference());
    GeometryOptimizer first(broken, map, o);
    const auto failed=first.Run();
    EXPECT_FALSE(bool(failed)) << what;
    if (failed) return {};
    EXPECT_EQ(failed.Error().why, Optimize::Failure::Why::TrustCollapsed) << what << ": " << failed.Error().details;
    const auto carried=first.Carried();
    EXPECT_TRUE(carried.has_value());
    if (!carried) return {};
    EXPECT_EQ(carried->trustRadius, o.trust.initial) << what;
    EXPECT_LT(blazem::max(blazem::abs(carried->curvature)), 10.0) << what << ": Ha/bohr^2, a molecule's; the failing steps wrote 1e4 and more";

    std::vector<Atom_> at=atoms;
    const PESGeometry good=map.At(failed.Error().q);
    for (size_t i=0;i<at.size();++i) at[i].R=good.R[i];
    MoleculeSession healthy=session(at);
    CartesianMap from2(healthy.Reference());
    GeometryOptimizer second(healthy, from2, o);
    EXPECT_TRUE(second.Seed(*carried));
    auto r=second.Run();
    EXPECT_TRUE(bool(r)) << what << ": " << (r ? std::string() : r.Error().details);
    if (!r) return {};
    std::cout<<"[relax] "<<what<<" after a collapse: "<<failed.Error().history.size()<<" evaluations, then "<<r->history.size()<<std::endl;
    return r.TakeValue();
}
} // namespace

// A RELAXATION THAT COLLAPSED CAN BE GONE ON WITH.  Its deck hands on the curvature of the last accepted point and the initial radius.  MEASURED 2026-12-27 (doc/Records/ModuleReview_qcOptimize.md,
// F10): with the curvature the failing steps left, peroxide did not converge in 41 evaluations; with this one, in about 10.
TEST(MolecularRelaxation, HFWaterGoesOnAfterACollapse)
{
    const Molecule m=StructureData::GetMolecule("H2O");
    MoleculeSession s(MoleculeSetup::Resolve(m, {.model=Model::HF, .molecule={.basis="dzvp"}}), RelaxationGate());
    const PESGeometry g=s.Reference();
    std::vector<Atom_> h2o;
    for (size_t i=0;i<g.R.size();++i) h2o.push_back({int(g.Z[i]), g.R[i]});
    const auto r=RelaxAfterACollapse(h2o, "H2O", 3);
    ASSERT_FALSE(r.geometry.R.empty());
    EXPECT_NEAR(r.value, -76.0232244736, 1e-7);
    EXPECT_LE(r.history.size(), 10u) << "a fresh relaxation takes 6";
}
TEST(MolecularRelaxation, HFPeroxideGoesOnAfterACollapse_Long)
{
    for (size_t from : {3, 8})
    {
        const auto r=RelaxAfterACollapse({{8,{-1.322808,0,0}}, {8,{1.322808,0,0}}, {1,{-0.949557,1.520749,0.878005}}, {1,{0.949557,-1.520749,0.878005}}}, "H2O2", from);
        ASSERT_FALSE(r.geometry.R.empty());
        EXPECT_NEAR(r.value, -150.7819917055, 1e-7);
        EXPECT_LE(r.history.size(), 20u) << "a fresh relaxation takes 13";
    }
}
