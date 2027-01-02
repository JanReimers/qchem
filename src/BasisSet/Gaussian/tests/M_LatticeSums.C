// File: BasisSet/Gaussian/tests/M_LatticeSums.C  The Bloch matrices on the engine interface (LatticeSums), and the lattice one-electron integrals of our engine.
// - Each block is the integral of a molecule that holds the two contractions where the image puts them: libcint computes the reference.
// - The result does not depend on how many integrals one call returns, nor on the engine behind the handle.
// - A group of integrals that was not given is refused by name, and so is an engine that returns too few.
// The sums themselves are gated against an explicit sum per k in M_TransitionCollocation (LatticeSeries.*), the bounds there too.
#include "gtest/gtest.h"
#include <array>
#include <cmath>
#include <complex>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
import qchem.BasisSet.Gaussian.Lattice.LatticeSums;
import qchem.BasisSet.Gaussian.MnD_Engine;
import qchem.BasisSet.Gaussian.LibCint_Engine;
import qchem.Blaze;
import qchem.Math.SolidHarmonics;
import qchem.NanMax;
import qchem.Structure;
import qchem.StructureData;
import qchem.Types;
import qchem.UnitCell;
using namespace qchem;
using namespace qchem::BasisSet::Gaussian;

namespace
{
FunctionList::Input Contraction(const rvec3_t& R, const rvec_t& a, const rvec_t& c, int l)
{
    std::vector<Math::Monomial> m;
    for (int z=0;z<=l;z++) for (int y=0;y<=l-z;y++) m.push_back({l-y-z,y,z});
    rvec_t norms(m.size());
    for (size_t i=0;i<norms.size();i++) norms[i]=0.5+0.1*double(i);   // not 1, and not equal: a norm on the wrong function shows
    return {R, a, c, l, m, {}, norms};
}
//! s, p and d on two sites of an oblique cell, one at the origin.
UnitCell Oblique()
{
    UnitCell c(Matrix3D<double>(6.0,1.5,-2.0, 0.0,5.0,1.7, 0.0,0.0,7.0));
    c.AddAtom(3, {0.0,0.0,0.0});
    c.AddAtom(8, {0.9,0.1,0.85});
    return c;
}
std::vector<FunctionList::Input> Contractions(const UnitCell& c)
{
    const rvec3_t A(0,0,0), B=c.ToCartesian(rvec3_t(0.9,0.1,0.85));
    return {Contraction(A,{1.9,0.6},{0.5,0.8},0), Contraction(A,{0.4},{0.9},1), Contraction(B,{1.3,0.35},{0.7,-0.2},1), Contraction(B,{0.8},{1.0},2)};
}
LatticeSums::cellphase_t PhaseOf(const rvec3_t& k)
{
    return [k](const ivec3_t& n) {return std::polar(1.0, 6.283185307179586*(k.x*n.x+k.y*n.y+k.z*n.z));};
}
const rvec3_t theGeneralK(0.25,0.1,-0.3);
double Worst(const chmat_t& A, const chmat_t& B, double& scale)
{
    double d=0.0; scale=0.0;
    for (size_t i=0;i<A.rows();i++) for (size_t j=i;j<A.rows();j++)
    {
        d=NanMax(d, std::abs(dcmplx(A(i,j))-dcmplx(B(i,j))));
        scale=NanMax(scale, std::abs(dcmplx(B(i,j))));
    }
    return d;
}
}

TEST(M_LatticeSums, EachBlockIsTheIntegralOfTheTwoContractionsWhereTheImagePutsThem)
{
    const UnitCell cell=Oblique();
    const std::vector<FunctionList::Input> in=Contractions(cell);
    const FunctionList f(in);
    const auto ours=MakeMnD_Engine().latticeOneElectron;
    const auto reference=MakeLibCint_Engine().oneElectron;
    ImageList which;
    which.offsets={{0,0,0}, cell.ToCartesian(rvec3_t(-1,0,0)), cell.ToCartesian(rvec3_t(0,1,-1))};
    for (unsigned a=0;a<in.size();a++) for (unsigned b=0;b<in.size();b++) for (unsigned R=0;R<3;R++) which.entries.push_back({a,b,R});
    const std::vector<double> S=ours->Overlap(f,f,which), T=ours->Kinetic(f,f,which), V=ours->Nuclear(f,f,which,&cell);
    size_t at=0;
    double largest=0.0;
    for (const auto& e : which.entries)
    {
        FunctionList::Input moved=in[e.b];
        moved.centre=moved.centre+which.offsets[e.offset];
        const FunctionList pair({in[e.a],moved});
        const rsmat_t s=reference->Overlap(pair,MakePairTable()), t=reference->Kinetic(pair,MakePairTable()), v=reference->Nuclear(pair,MakePairTable(),&cell);
        const size_t na=in[e.a].monomials.size(), nb=in[e.b].monomials.size();
        ASSERT_LE(at+na*nb, S.size());
        for (size_t i=0;i<na;i++) for (size_t j=0;j<nb;j++,at++)
        {
            const std::string where="contractions "+std::to_string(e.a)+", "+std::to_string(e.b)+", offset "+std::to_string(e.offset);
            EXPECT_NEAR(S[at], s(i,na+j), 1e-12) << where;
            EXPECT_NEAR(T[at], t(i,na+j), 1e-12) << where;
            EXPECT_NEAR(V[at], v(i,na+j), 1e-11) << where;
            largest=NanMax(largest, std::abs(S[at]));
        }
    }
    EXPECT_EQ(at, S.size());
    EXPECT_EQ(at, T.size());
    EXPECT_EQ(at, V.size());
    EXPECT_GT(largest, 0.1);

    which.entries={{0,0,3}};
    EXPECT_THROW(ours->Overlap(f,f,which), std::out_of_range);
}

//! One integral a call, about a hundred, and everything at once.
TEST(M_LatticeSums, TheSizeOfACallDoesNotMoveTheResult)
{
    const UnitCell cell=Oblique();
    const FunctionList f(Contractions(cell));
    const auto engine=MakeMnD_Engine().latticeOneElectron;
    const LatticeSums one(f,engine,1), hundred(f,engine,100), all(f,engine,size_t(1)<<40);
    const auto phase=PhaseOf(theGeneralK);
    for (const LatticeSums* s : {&one,&hundred})
    {
        double scale=0.0;
        EXPECT_LE(Worst(s->Overlap(phase,cell), all.Overlap(phase,cell), scale), 1e-14*scale);
        EXPECT_GT(scale, 0.1);
        EXPECT_LE(Worst(s->Kinetic(phase,cell), all.Kinetic(phase,cell), scale), 1e-14*scale);
        EXPECT_LE(Worst(s->Nuclear(phase,cell,&cell), all.Nuclear(phase,cell,&cell), scale), 1e-14*scale);
    }
}

namespace
{
//! An engine with a closed form of its own: s functions of one exponent, whose overlap is \f$n_an_bc_ac_b(\pi/2\alpha)^{3/2}e^{-\alpha d^2/2}\f$.
class SOnly : public virtual LatticeOneElectronIntegrals
{
public:
    virtual std::string Name() const override {return "s only";}
    virtual size_t MaxPrimitives() const override {return 1;}
    virtual std::vector<double> Overlap(const FunctionList& a, const FunctionList& b, const ImageList& which) const override
    {
        std::vector<double> out;
        for (const auto& e : which.entries)
        {
            const double x=a.Exponents(e.a)[0], d=norm(a.Centre(e.a)-b.Centre(e.b)-which.offsets[e.offset]);
            out.push_back(a.Norms()[e.a]*b.Norms()[e.b]*a.LMultiplets()[e.a].coefficients[0]*b.LMultiplets()[e.b].coefficients[0]
                          *std::pow(3.141592653589793/(2*x),1.5)*std::exp(-x/2*d*d));
        }
        return out;
    }
    virtual std::vector<double> Kinetic(const FunctionList&, const FunctionList&, const ImageList&) const override {return {1.0};}   // too few
    virtual std::vector<double> Nuclear(const FunctionList&, const FunctionList&, const ImageList&, const Structure*) const override {return {};}
};
}
TEST(M_LatticeSums, AnyEngineBehindTheHandleWillDo)
{
    const UnitCell cell=Oblique();
    const FunctionList f({Contraction({0,0,0},{0.3},{0.8},0), Contraction(cell.ToCartesian(rvec3_t(0.9,0.1,0.85)),{0.3},{0.6},0)});
    const LatticeSums made(f, std::make_shared<const SOnly>()), ours(f, MakeMnD_Engine().latticeOneElectron);
    double scale=0.0;
    EXPECT_LE(Worst(made.Overlap(PhaseOf(theGeneralK),cell), ours.Overlap(PhaseOf(theGeneralK),cell), scale), 1e-13);
    EXPECT_GT(scale, 0.1);
    EXPECT_THROW(made.Kinetic(PhaseOf(theGeneralK),cell), std::logic_error) << "an engine that returns too few integrals";

    const LatticeSums none(f, nullptr);
    try {none.Overlap(PhaseOf(theGeneralK),cell); FAIL() << "no engine, and no refusal";}
    catch (const std::logic_error& e) {EXPECT_NE(std::string(e.what()).find("lattice one-electron"), std::string::npos) << e.what();}
}
