// File: StructureSymmetryUT.C  Structure::MakeSymmetry (lane H Group face, migration step 2): each structure kind issues its own
// group, and the step-2 Admits bridge answers from it.
#include <memory>
#include <stdexcept>
#include <string>
#include <cstdio>
#include <cmath>
#include <vector>
#include "gtest/gtest.h"

import qchem.Structure;
import qchem.UnitCell;
import qchem.Matrix3D;
import qchem.Types;
import qchem.Symmetry.Group;    // Group::Contains, CrystalGroup
import qchem.Symmetry.Internal.Generator;   // Generator: one operation or a family, to ask a group about
import qchem.Symmetry.OperationsOf;
import qchem.StructureData;   // the MnO AFM-II cell (the displaced-site gate)
using namespace qchem;
using Symmetry::Generator;
using Mat=Matrix3D<double>;

namespace
{
constexpr Symmetry::GroupTolerance tol{.length=1e-6, .angle=1e-8};
Generator Op(const Mat& R, const rvec3_t& t) {return Generator::Op({R, t, Symmetry::SpinAction::None});}
const Mat I3(1,0,0, 0,1,0, 0,0,1);
}

//! Diamond Si in its FCC primitive cell: the group holds the cell's lattice and every sublattice of it (the conventional cube), but
//! no finer lattice; it holds the inversion through the BOND midpoint and not through an atom; and it is the detected space group.
TEST(StructureSymmetry, DiamondIssuesItsSpaceGroup)
{
    const double a=10.26;
    FCCUnitCell si(a);
    si.AddAtom(14,{0,0,0});
    si.AddAtom(14,{0.25,0.25,0.25});
    const auto G=si.MakeSymmetry(tol);
    EXPECT_TRUE (G->Contains(Generator::Translations(si.GetCellMatrix())));
    EXPECT_TRUE (G->Contains(Generator::Translations(a*I3)))      << "the conventional cube's lattice is a sublattice of FCC";
    EXPECT_FALSE(G->Contains(Generator::Translations(0.5*a*I3)))  << "a/2 (1,0,0) is not an FCC lattice vector";
    EXPECT_TRUE (G->Contains(Op(-1.0*I3, rvec3_t(a/4,a/4,a/4))))  << "inversion through the bond midpoint a/8 (1,1,1)";
    EXPECT_FALSE(G->Contains(Op(-1.0*I3, rvec3_t(0,0,0))))        << "an atom is not an inversion centre in diamond";
    EXPECT_FALSE(G->Contains(Generator::FullRotations(rvec3_t(0,0,0))));

    const auto symmetry=si.DetectSymmetry(tol.length);
    EXPECT_EQ(symmetry->NumOps(), 48u);
    const Mat& A=si.GetCellMatrix();
    for (const auto& op : OperationsOf(*symmetry)) EXPECT_TRUE(G->Contains(Op(A*op.W*Invert(A), A*op.tau))) << "the group holds each operation that was detected";
}

//! A CENTRED cell (bcc in its conventional cube) keeps its centring translation: \c Detect keeps every τ coset per W, and the crystal
//! group joins the centring to the lattice.
TEST(StructureSymmetry, ACentredCellKeepsItsCentringTranslation)
{
    const double a=6.0;
    UnitCell bcc(a);
    bcc.AddAtom(26,{0,0,0});
    bcc.AddAtom(26,{0.5,0.5,0.5});
    const auto G=bcc.MakeSymmetry(tol);
    EXPECT_TRUE (G->Contains(Op(I3, rvec3_t(a/2,a/2,a/2))))       << "the body-centring translation";
    const Mat bccPrimitive(-a/2, a/2, a/2,   a/2,-a/2, a/2,   a/2, a/2,-a/2);   // columns: the bcc primitive vectors
    EXPECT_TRUE (G->Contains(Generator::Translations(bccPrimitive)));
    EXPECT_FALSE(G->Contains(Generator::Translations(0.5*a*I3)))  << "a/2 (1,0,0) is not a bcc lattice vector";
    EXPECT_TRUE (G->Contains(Op(-1.0*I3, rvec3_t(0,0,0))));
}

//! Water issues its point group, C2v, about its own frame: the C2 and both mirrors
//! through the molecular axis, no inversion, and no continuous family.
TEST(StructureSymmetry, WaterIssuesC2v)
{
    Molecule w;
    w.Insert(Site{8, {0,0,0}});
    w.Insert(Site{1, {0, 1.43,1.11}});
    w.Insert(Site{1, {0,-1.43,1.11}});
    const auto G=w.MakeSymmetry(tol);
    EXPECT_TRUE (G->Contains(Op(Mat(-1,0,0, 0,-1,0, 0,0,1), rvec3_t(0,0,0)))) << "C2 about z";
    EXPECT_TRUE (G->Contains(Op(Mat(-1,0,0, 0, 1,0, 0,0,1), rvec3_t(0,0,0)))) << "the molecular plane x=0";
    EXPECT_TRUE (G->Contains(Op(Mat( 1,0,0, 0,-1,0, 0,0,1), rvec3_t(0,0,0)))) << "the plane y=0";
    EXPECT_FALSE(G->Contains(Op(-1.0*I3, rvec3_t(0,0,0))));
    EXPECT_FALSE(G->Contains(Op(Mat(-1,0,0, 0,-1,0, 0,0,1), rvec3_t(1,0,0)))) << "the C2 about a shifted axis";
    EXPECT_FALSE(G->Contains(Generator::FullRotations(rvec3_t(0,0,0))));
    EXPECT_FALSE(G->Contains(Generator::Translations(I3)));
    EXPECT_NE(G->Describe().find("C2v"), std::string::npos) << G->Describe();
}

//! A molecule issues its WHOLE point group.  A linear one has every turn about its line, and D∞h exchanges its ends as well.
TEST(StructureSymmetry, AMoleculesGroupIsItsWholePointGroup)
{
    Molecule h2; h2.Insert(Site{1, {0,0,0}}); h2.Insert(Site{1, {0,0,1.4}});
    const auto G=h2.MakeSymmetry(tol);
    EXPECT_NE(G->Describe().find("D∞h"), std::string::npos) << G->Describe();
    EXPECT_TRUE (G->Contains(Generator::AxialRotations(rvec3_t(0,0,0.7), rvec3_t(0,0,1))));
    EXPECT_FALSE(G->Contains(Generator::AxialRotations(rvec3_t(0,0,0.7), rvec3_t(1,0,0))));
    EXPECT_TRUE (G->Contains(Op(-1.0*I3, rvec3_t(0,0,1.4)))) << "the inversion about the middle of the bond";
    EXPECT_EQ(h2.DetectSymmetry(tol.length)->PointGroupName(), "D∞h");

    Molecule hf; hf.Insert(Site{1, {0,0,0}}); hf.Insert(Site{9, {0,0,1.7}});
    const auto H=hf.MakeSymmetry(tol);
    EXPECT_TRUE (H->Contains(Generator::AxialRotations(rvec3_t(0,0,0), rvec3_t(0,0,1))));
    EXPECT_FALSE(H->Contains(Op(-1.0*I3, rvec3_t(0,0,1.7))));
    EXPECT_TRUE (G->Contains(*Symmetry::LineRotationGroup(rvec3_t(0,0,0), rvec3_t(0,0,1), tol)));

    Molecule nh3;   // three-fold: the largest abelian subgroup is Cs, two operations of six
    nh3.Insert(Site{7, {0,0,0}});
    for (int i=0;i<3;i++) nh3.Insert(Site{1, {1.77*std::cos(2*M_PI*i/3), 1.77*std::sin(2*M_PI*i/3), 0.72}});
    const Mat C3(-0.5,-0.5*std::sqrt(3.0),0, 0.5*std::sqrt(3.0),-0.5,0, 0,0,1);
    EXPECT_TRUE(nh3.MakeSymmetry(tol)->Contains(Op(C3, rvec3_t(0,0,0))));
    EXPECT_EQ(nh3.DetectSymmetry(tol.length)->NumOps(), 6u);
    nh3.Insert(Site{1, {0.01,0.0,-1.9}});   // a fourth hydrogen, a little off the axis
    EXPECT_EQ(nh3.DetectSymmetry(0.05)->NumOps(), 6u);
    EXPECT_EQ(nh3.DetectSymmetry(1e-4)->NumOps(), 2u) << "the mirror through it is left";
}

//! An atom issues O(3) about ITS site, not about any other point.
TEST(StructureSymmetry, AnAtomIssuesO3AboutItsSite)
{
    Atom fe(26, rvec3_t(1,2,3));
    const auto G=fe.MakeSymmetry(tol);
    EXPECT_TRUE (G->Contains(Generator::FullRotations(rvec3_t(1,2,3))));
    EXPECT_TRUE (G->Contains(Generator::AxialRotations(rvec3_t(1,2,3), rvec3_t(0,1,1))));
    EXPECT_FALSE(G->Contains(Generator::FullRotations(rvec3_t(2,2,3))));
    EXPECT_FALSE(G->Contains(Generator::Translations(I3)));
}

//! Pin 30's three answers, now asked of each group directly (Group face step 3b; the step-2 \c Admits bridge is deleted): a molecule (one
//! site included: it is not an Atom) has no lattice and no O(3), a cell has a lattice, the atom O(3) about its own site.  An empty site set
//! has no finite group to issue and says so.
TEST(StructureSymmetry, EachKindsGroupAnswersPin30sQuestions)
{
    const rvec3_t R(0.3,0,0);
    Atom h(1, R);
    Molecule one; one.Insert(Site{1, R});
    Molecule h2;  h2.Insert(Site{1, {0,0,0}}); h2.Insert(Site{1, {0,0,1.4}});
    UnitCell cell(8.0); cell.AddAtom(14,{0.1,0.2,0.3});
    struct Row {const Structure* st; const char* name; bool lattice, o3;};
    for (const auto& [st, name, lattice, o3] : {Row{&h,"atom",false,true}, Row{&one,"one-site molecule",false,false},
                                                Row{&h2,"H2",false,false}, Row{&cell,"P1 cell",true,false}})
    {
        const auto G=st->MakeSymmetry(tol);
        EXPECT_TRUE(G->Contains(*Symmetry::TrivialGroup())) << name;
        EXPECT_EQ  (G->HasLattice(), lattice) << name;
        EXPECT_EQ  (G->Contains(Generator::FullRotations(st->Sites()[0].R)), o3) << name;
    }
    EXPECT_THROW(Molecule().MakeSymmetry(tol), std::invalid_argument);
}

//! A NEAR-SYMMETRIC CELL ISSUES A GROUP (lane B 2026-11-29; a relaxation's or a finite difference's step near a symmetric geometry).
//! MnO AFM-II with one Mn moved by d, along x and along a generic direction, at the admission tolerance and at 1e-6: the group is
//! always CLOSED and never throws (it threw "a crystal's pure translation is irrational" at d = 2e-4 bohr, and gave 16 to 20 "cosets"
//! of a group of 12 or 24 between 1e-4 and 3e-4).  Its contract, the length tolerance being Cartesian (bohr): d well below tol keeps
//! the higher group (the [111] doubling's centring translation joins the lattice, as for the undisplaced cell); d well above tol drops
//! it.  In between, either, but a group: the coset count divides the parent's (24 cosets of the AFM cell's lattice, or 12 of the
//! centred one).
TEST(StructureSymmetry, ANearSymmetricCellIssuesAGroupAndNeverThrows)
{
    const UnitCell base=StructureData::GetCell("MnO_AFM2");
    std::vector<rvec3_t> R0; for (const Site& s : base.Sites()) R0.push_back(s.R);
    const Mat& A=base.GetCellMatrix();
    const double det0=std::fabs(Determinant(A));
    const auto G0=base.MakeSymmetry(Symmetry::kAdmissionTolerance);
    const rvec3_t centring(0.5*(A(0,0)+A(0,1)+A(0,2)), 0.5*(A(1,0)+A(1,1)+A(1,2)), 0.5*(A(2,0)+A(2,1)+A(2,2)));   // the rhombohedral [111] doubling's half-body diagonal
    ASSERT_TRUE(G0->Contains(Op(I3, centring))) << "the undisplaced AFM cell's spatial group holds its doubling's centring: " << G0->Describe();
    for (const Symmetry::GroupTolerance t : {Symmetry::kAdmissionTolerance, tol})
        for (const rvec3_t dir : {rvec3_t(1,0,0), rvec3_t(0.3,-0.7,0.648)})
            for (double d : {1e-2, 3e-3, 1e-3, 3e-4, 2e-4, 1e-4, 5e-5, 3e-5, 1e-5, 3e-6, 1e-6, 1e-7, 1e-8})
            {
                UnitCell c=base; std::vector<rvec3_t> R=R0; R[0]+=d*(dir/norm(dir)); c.MoveSites(R);
                Symmetry::GroupPtr G;
                ASSERT_NO_THROW(G=c.MakeSymmetry(t)) << "tol " << t.length << ", d " << d;
                // "a crystal group with N cosets of its lattice (det V bohr^3)": the coset count divides the parent's.
                const std::string desc=G->Describe();
                const size_t n=std::stoul(desc.substr(desc.find("with ")+5));
                const double det=std::stod(desc.substr(desc.find("(det ")+5));
                const size_t parent= std::fabs(det-det0)<1e-6*det0 ? 24 : 12;
                EXPECT_EQ(parent % n, 0u) << "tol " << t.length << ", d " << d << ": not a group, " << desc;
                const bool centred=G->Contains(Op(I3, centring));
                if (d<=0.1*t.length) EXPECT_TRUE (centred) << "tol " << t.length << ", d " << d << ": well inside tol keeps the higher group, " << desc;
                if (d>=10*t.length)  EXPECT_FALSE(centred) << "tol " << t.length << ", d " << d << ": well outside tol drops the centring, " << desc;
                std::printf("[near-symmetric] tol %.0e dir (%.2f,%.2f,%.2f) d %.0e: %s\n", t.length, dir.x, dir.y, dir.z, d, desc.c_str());
            }
}
