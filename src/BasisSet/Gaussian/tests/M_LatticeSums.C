// File: BasisSet/Gaussian/tests/M_LatticeSums.C  The Bloch matrices on the engine interface (LatticeSums), and the lattice one-electron integrals of our engine.
// - Each block is the integral of a molecule that holds the two contractions where the image puts them: libcint computes the reference.
// - The result does not depend on how many integrals one call returns, nor on the engine behind the handle.
// - A group of integrals that was not given is refused by name, and so is an engine that returns too few.
// - The pseudopotential's field and overlaps the same way, and their finite forms against a molecule.
// - The derivatives the same way.  Those of the sums are held to finite differences of the sums in M_LatticePullback.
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
import qchem.BasisSet.PairWeights;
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

namespace
{
//! A polynomial of mixed degree, -1.3 + 0.4 x^2 - 0.7 yz + 0.2 z, times a Gaussian.
Math::CartGaussian Loose(const rvec3_t& C, double alpha)
{
    Math::CartGaussian g;
    g.center=C;
    g.alpha=alpha;
    g.terms.push_back({{0,0,0},-1.3});
    g.terms.push_back({{2,0,0}, 0.4});
    g.terms.push_back({{0,1,1},-0.7});
    g.terms.push_back({{0,0,1}, 0.2});
    return g;
}
Math::CartGaussian FieldOf(int Z) {return Loose({0,0,0}, Z==3 ? 0.9 : 1.4);}
}
//! Each block against the same integral in a molecule, from libcint; every entry with its own list of Gaussians, an empty one among them.
TEST(M_LatticeSums, EachPseudopotentialBlockIsTheIntegralWhereTheImagePutsTheFunctions)
{
    const UnitCell cell=Oblique();
    const std::vector<FunctionList::Input> in=Contractions(cell);
    const FunctionList f(in);
    const auto ours=MakeMnD_Engine().latticePseudopotential;
    const auto reference=MakeLibCint_Engine().pseudopotential;
    const std::vector<Math::CartGaussian> g{Loose({0.3,-0.2,0.5},0.9), Loose({1.0,0.8,-0.4},0.35), Loose({-1.2,0.1,0.2},2.0)};
    ImageList which;
    which.offsets={{0,0,0}, cell.ToCartesian(rvec3_t(-1,0,0)), cell.ToCartesian(rvec3_t(0,1,-1))};
    FieldLists fields;
    const std::vector<std::vector<unsigned>> lists{{0,1,2},{2},{},{0,2}};
    for (const auto& l : lists) fields.Add(l);
    for (unsigned R=0;R<3;R++) for (unsigned a=0;a<in.size();a++) for (unsigned b=0;b<in.size();b++)
    {
        which.entries.push_back({a,b,R});
        fields.of.push_back((R+a/2+b/3)%4);
    }
    const std::vector<double> V=ours->GaussianField(f,f,which,g,fields);
    size_t at=0;
    double largest=0.0;
    for (size_t k=0;k<which.entries.size();k++)
    {
        const auto& e=which.entries[k];
        FunctionList::Input moved=in[e.b];
        moved.centre=moved.centre+which.offsets[e.offset];
        std::vector<Math::CartGaussian> some;
        for (unsigned x : lists[fields.of[k]]) some.push_back(g[x]);
        const size_t na=in[e.a].monomials.size(), nb=in[e.b].monomials.size();
        rsmat_t v(na+nb);
        for (size_t i=0;i<na+nb;i++) for (size_t j=i;j<na+nb;j++) v(i,j)=0.0;
        if (!some.empty()) v=reference->GaussianField(FunctionList({in[e.a],moved}),some);
        ASSERT_LE(at+na*nb, V.size());
        for (size_t i=0;i<na;i++) for (size_t j=0;j<nb;j++,at++)
        {
            EXPECT_NEAR(V[at], v(i,na+j), 1e-12) << "entry " << k;
            largest=NanMax(largest, std::abs(V[at]));
        }
    }
    EXPECT_EQ(at, V.size());
    EXPECT_GT(largest, 0.1);

    ImageList with;
    with.offsets=which.offsets;
    for (unsigned a=0;a<in.size();a++) for (unsigned k=0;k<g.size();k++) for (unsigned R=0;R<3;R++) with.entries.push_back({a,k,R});
    const std::vector<double> S=ours->OverlapWith(f,g,with);
    at=0;
    for (const auto& e : with.entries)
    {
        Math::CartGaussian moved=g[e.b];
        moved.center=moved.center+with.offsets[e.offset];
        const rmat_t s=reference->OverlapWith(FunctionList({in[e.a]}),{moved});
        ASSERT_LE(at+s.rows(), S.size());
        for (size_t i=0;i<s.rows();i++) EXPECT_NEAR(S[at++], s(i,0), 1e-12);
    }
    EXPECT_EQ(at, S.size());

    with.entries={{0,3,0}};
    EXPECT_THROW(ours->OverlapWith(f,g,with), std::out_of_range) << "there are three Gaussians";
    fields.of.pop_back();
    EXPECT_THROW(ours->GaussianField(f,f,which,g,fields), std::out_of_range) << "an entry without a list";
}
//! The finite forms are a molecule's integrals.
TEST(M_LatticeSums, WithoutACellTheSumsAreAMoleculesIntegrals)
{
    const UnitCell cell=Oblique();
    const FunctionList f(Contractions(cell));
    LatticeSums sums(f, MakeMnD_Engine().ForLattice());
    sums.BindScreen(1e-16);
    const auto reference=MakeLibCint_Engine().pseudopotential;
    std::vector<Math::CartGaussian> g;
    for (const Site& s : cell.Sites()) {g.push_back(FieldOf(s.Z)); g.back().center=s.R;}
    const chmat_t V=sums.Field(&cell, FieldOf);
    const rsmat_t v=reference->GaussianField(f,g);
    const cvec_t  b=sums.Overlap(g[1]);
    const rmat_t  s=reference->OverlapWith(f,{g[1]});
    for (size_t i=0;i<f.size();i++)
    {
        EXPECT_NEAR(std::abs(b[i]-s(i,0)), 0.0, 1e-13);
        for (size_t j=i;j<f.size();j++) EXPECT_NEAR(std::abs(dcmplx(V(i,j))-v(i,j)), 0.0, 1e-12);
    }
    // Two Gaussians without a norm: one of them as functions, a list for each degree.
    const Math::CartGaussian h=Loose(g[0].center+rvec3_t(0.7,-0.4,0.9),0.6);
    double want=0.0;
    for (const auto& t : g[0].terms)
    {
        const int l=t.p.n+t.p.l+t.p.m;
        want+=reference->OverlapWith(FunctionList({{g[0].center, {g[0].alpha}, {1.0}, l, {t.p}, {}, {t.c}}}),{h})(0,0);
    }
    EXPECT_NEAR(sums.Overlap(g[0],h), want, 1e-13);
    EXPECT_GT(std::abs(want), 1e-3);
}
//! \f$\langle a|g\rangle\f$ with g one of the functions, and \f$\langle g|h\rangle\f$ of two of them, are elements of the overlap matrix.
TEST(M_LatticeSums, TheOverlapWithAFunctionOfTheBasisIsAColumnOfTheOverlap)
{
    const UnitCell cell=Oblique();
    const rvec3_t B=cell.ToCartesian(rvec3_t(0.9,0.1,0.85));
    const FunctionList f({Contraction({0,0,0},{0.4},{0.9},1), Contraction(B,{0.8},{1.0},2)});
    LatticeSums sums(f, MakeMnD_Engine().ForLattice());
    sums.BindScreen(1e-14);
    auto function=[&f](size_t c, size_t i)
    {
        Math::CartGaussian g;
        const LMultiplet& m=f.LMultiplets()[c];
        g.center=f.Centre(c);
        g.alpha=f.Exponents(c)[0];
        g.terms.push_back({m.monomials[i], m.coefficients[0]*f.Norms()[m.begin+i]});
        return g;
    };
    const auto phase=PhaseOf(theGeneralK);
    const chmat_t S=sums.Overlap(phase,cell);
    for (size_t j=0;j<6;j++)
    {
        const cvec_t b=sums.Overlap(phase,cell,function(1,j));
        for (size_t i=0;i<3;i++)
        {
            EXPECT_NEAR(std::abs(b[i]-dcmplx(S(i,3+j))), 0.0, 1e-12);
            EXPECT_NEAR(std::abs(sums.Overlap(phase,cell,function(0,i),function(1,j))-dcmplx(S(i,3+j))), 0.0, 1e-12);
        }
    }
}

namespace
{
//! Weights of no special form, all different.
std::vector<double> SomeWeights(size_t n)
{
    std::vector<double> w(n);
    for (size_t i=0;i<n;i++) w[i]=std::sin(1.0+2.3*double(i));
    return w;
}
//! \a w[at ...] as the weights of the block (functions of a x functions of b) in a molecule of the two: half on each triangle.
rsmat_t BlockWeights(const std::vector<double>& w, size_t at, size_t na, size_t nb)
{
    rsmat_t D(na+nb);
    for (size_t i=0;i<na+nb;i++) for (size_t j=i;j<na+nb;j++) D(i,j) = i<na && j>=na ? 0.5*w[at+i*nb+j-na] : 0.0;
    return D;
}
double Distance(const rvec3_t& a, const rvec3_t& b) {return norm(a-b);}
}
//! Each derivative against the same one in a molecule, from libcint.
TEST(M_LatticeSums, EachDerivativeIsTheMoleculesWhereTheImagePutsTheFunctions)
{
    const UnitCell cell=Oblique();
    const std::vector<FunctionList::Input> in=Contractions(cell);
    const FunctionList f(in);
    const IntegralHandles ours=MakeMnD_Engine(), reference=MakeLibCint_Engine();
    const std::vector<Math::CartGaussian> g{Loose({0.3,-0.2,0.5},0.9), Loose({1.0,0.8,-0.4},0.35), Loose({-1.2,0.1,0.2},2.0)};
    ImageList which;
    which.offsets={{0.4,0.3,-0.2}, cell.ToCartesian(rvec3_t(-1,0,0)), cell.ToCartesian(rvec3_t(0,1,-1))};   // no two centres in one place
    FieldLists fields;
    const std::vector<std::vector<unsigned>> lists{{0,1,2},{2},{},{0,2}};
    for (const auto& l : lists) fields.Add(l);
    size_t n=0;
    for (unsigned R=0;R<3;R++) for (unsigned a=0;a<in.size();a++) for (unsigned b=0;b<in.size();b++)
    {
        which.entries.push_back({a,b,R});
        fields.of.push_back((R+a/2+b/3)%4);
        n+=in[a].monomials.size()*in[b].monomials.size();
    }
    const std::vector<double> w=SomeWeights(n);
    const std::vector<rvec3_t> dS=ours.latticeOneElectronGradients->OverlapPullback(f,f,which,w), dT=ours.latticeOneElectronGradients->KineticPullback(f,f,which,w);
    const FieldGradients dV=ours.latticePseudopotentialGradients->GaussianFieldPullback(f,f,which,g,fields,w);
    ASSERT_EQ(dS.size(), which.entries.size());
    ASSERT_EQ(dT.size(), which.entries.size());
    ASSERT_EQ(dV.a.size(), which.entries.size());
    ASSERT_EQ(dV.b.size(), which.entries.size());
    ASSERT_EQ(dV.gaussians.size(), g.size());
    std::vector<rvec3_t> onGaussians(g.size(), rvec3_t(0,0,0));
    double largest=0.0;
    size_t at=0;
    for (size_t k=0;k<which.entries.size();k++)
    {
        const auto& e=which.entries[k];
        FunctionList::Input moved=in[e.b];
        moved.centre=moved.centre+which.offsets[e.offset];
        const FunctionList pair({in[e.a],moved});
        const size_t na=in[e.a].monomials.size(), nb=in[e.b].monomials.size();
        const rsmat_t D=BlockWeights(w,at,na,nb);
        const BasisSet::DensePairWeights<double> weights(D);
        at+=na*nb;
        Molecule sites;
        sites.Insert({1,in[e.a].centre});
        sites.Insert({1,moved.centre});
        std::vector<Math::CartGaussian> some;
        std::vector<size_t> on;
        for (unsigned x : lists[fields.of[k]])
        {
            on.push_back(sites.GetNumAtoms());
            some.push_back(g[x]);
            sites.Insert({1,g[x].center});
        }
        const std::string where="entry "+std::to_string(k);
        EXPECT_LT(Distance(dS[k], reference.oneElectronGradients->OverlapPullback(pair,weights,&sites)[1]), 1e-11) << where;
        EXPECT_LT(Distance(dT[k], reference.oneElectronGradients->KineticPullback(pair,weights,&sites)[1]), 1e-11) << where;
        largest=NanMax(largest, norm(dS[k]));
        if (some.empty())
        {
            EXPECT_EQ(norm(dV.a[k])+norm(dV.b[k]), 0.0) << where;
            continue;
        }
        const rvec3vec_t v=reference.pseudopotentialGradients->GaussianFieldPullback(pair,some,on,rmat_t(D),&sites);
        EXPECT_LT(Distance(dV.a[k], v[0]), 1e-11) << where;
        EXPECT_LT(Distance(dV.b[k], v[1]), 1e-11) << where;
        for (size_t x=0;x<on.size();x++) onGaussians[lists[fields.of[k]][x]]+=v[on[x]];
    }
    for (size_t x=0;x<g.size();x++) EXPECT_LT(Distance(dV.gaussians[x], onGaussians[x]), 1e-10) << "Gaussian " << x;
    EXPECT_GT(largest, 0.1);

    ImageList with;
    with.offsets=which.offsets;
    for (unsigned a=0;a<in.size();a++) for (unsigned k=0;k<g.size();k++) for (unsigned R=0;R<3;R++) with.entries.push_back({a,k,R});
    size_t m=0;
    for (const auto& e : with.entries) m+=in[e.a].monomials.size();
    const std::vector<double> u=SomeWeights(m);
    const std::vector<rvec3_t> dG=ours.latticePseudopotentialGradients->OverlapWithPullback(f,g,with,u);
    ASSERT_EQ(dG.size(), with.entries.size());
    at=0;
    for (size_t k=0;k<with.entries.size();k++)
    {
        const auto& e=with.entries[k];
        Math::CartGaussian moved=g[e.b];
        moved.center=moved.center+with.offsets[e.offset];
        Molecule sites;
        sites.Insert({1,in[e.a].centre});
        sites.Insert({1,moved.center});
        rmat_t W(in[e.a].monomials.size(),1);
        for (size_t i=0;i<W.rows();i++) W(i,0)=u[at++];
        EXPECT_LT(Distance(dG[k], reference.pseudopotentialGradients->OverlapWithPullback(FunctionList({in[e.a]}),{moved},{1},W,&sites)[1]), 1e-11) << "entry " << k;
    }

    EXPECT_THROW(ours.latticeOneElectronGradients->OverlapPullback(f,f,which,u), std::invalid_argument) << "weights for other integrals";
    EXPECT_THROW(ours.latticePseudopotentialGradients->GaussianFieldPullback(f,f,which,g,fields,u), std::invalid_argument);
    EXPECT_THROW(ours.latticePseudopotentialGradients->OverlapWithPullback(f,g,with,w), std::invalid_argument);
}
//! The pullbacks do not depend on the size of a call, and one without a derivative face, a site or the right weights is refused.
TEST(M_LatticeSums, ThePullbacksTakeAnyCallSizeAndRefuseWhatTheyCannotDo)
{
    const UnitCell cell=Oblique();
    const FunctionList f(Contractions(cell));
    const LatticeIntegrals integrals=MakeMnD_Engine().ForLattice();
    const LatticeSums all(f, integrals, size_t(1)<<40), one(f, integrals, 1), some(f, integrals, 100);
    rsmat_t D(f.size());
    for (size_t i=0;i<f.size();i++) for (size_t j=i;j<f.size();j++) D(i,j)=std::cos(double(3*i+j));
    //! The same weight in every cell.
    class Everywhere : public BasisSet::DensePairWeights<double>
    {
    public:
        using BasisSet::DensePairWeights<double>::DensePairWeights;
        using BasisSet::DensePairWeights<double>::Fill;
        virtual void Fill(size_t i0, size_t ni, size_t j0, size_t nj, const ivec3_t&, double* W) const override
        {
            BasisSet::DensePairWeights<double>::Fill(i0,ni,j0,nj,ivec3_t(0,0,0),W);
        }
    };
    const Everywhere w(D);
    const Math::CartGaussian g=Loose({0,0,0},0.8);
    cvec_t u(f.size());
    for (size_t i=0;i<u.size();i++) u[i]=dcmplx(std::cos(double(i)),std::sin(2.0*double(i)));
    auto each=[&](const LatticeSums& s)
    {
        return std::array<LatticeSums::GeometryPullback,4>{s.OverlapPullback(w,cell,&cell), s.KineticPullback(w,cell,&cell), s.FieldPullback(w,cell,&cell,FieldOf),
                                                           s.OverlapPullback(PhaseOf(theGeneralK),cell,g,0,u,&cell)};
    };
    const auto reference=each(all);
    for (const LatticeSums* s : {&one,&some})
    {
        const auto got=each(*s);
        for (size_t k=0;k<got.size();k++)
        {
            double scale=0.0, worst=0.0;
            for (size_t A=0;A<2;A++)
            {
                scale=NanMax(scale, norm(reference[k].gradient[A]));
                worst=NanMax(worst, Distance(got[k].gradient[A], reference[k].gradient[A]));
            }
            for (int i=0;i<3;i++) for (int j=0;j<3;j++) worst=NanMax(worst, std::abs(got[k].virial(i,j)-reference[k].virial(i,j)));
            EXPECT_GT(scale, 1e-2) << k;
            EXPECT_LT(worst, 1e-12*std::max(1.0,scale)) << k;
        }
    }

    LatticeIntegrals valuesOnly=integrals;
    valuesOnly.oneElectronGradients=nullptr;
    const LatticeSums noForce(f, valuesOnly);
    try {noForce.OverlapPullback(w,cell,&cell); FAIL() << "no derivative, and no refusal";}
    catch (const std::logic_error& e) {EXPECT_NE(std::string(e.what()).find("lattice one-electron gradient"), std::string::npos) << e.what();}
    EXPECT_THROW(all.FieldPullback(w,cell,nullptr,FieldOf), std::invalid_argument) << "no structure";
    EXPECT_THROW(all.OverlapPullback(PhaseOf(theGeneralK),cell,g,2,u,&cell), std::invalid_argument) << "two atoms, and the Gaussian on the third";
    UnitCell elsewhere(Matrix3D<double>(6.0,1.5,-2.0, 0.0,5.0,1.7, 0.0,0.0,7.0));
    elsewhere.AddAtom(3, {0.5,0.0,0.0});
    EXPECT_THROW(all.KineticPullback(w,cell,&elsewhere), std::logic_error) << "the functions sit on none of its sites";
}

//! One integral a call, about a hundred, and everything at once.
TEST(M_LatticeSums, TheSizeOfACallDoesNotMoveTheResult)
{
    const UnitCell cell=Oblique();
    const FunctionList f(Contractions(cell));
    const LatticeIntegrals engine=MakeMnD_Engine().ForLattice();
    const LatticeSums one(f,engine,1), hundred(f,engine,100), all(f,engine,size_t(1)<<40);
    const auto phase=PhaseOf(theGeneralK);
    for (const LatticeSums* s : {&one,&hundred})
    {
        double scale=0.0;
        EXPECT_LE(Worst(s->Overlap(phase,cell), all.Overlap(phase,cell), scale), 1e-14*scale);
        EXPECT_GT(scale, 0.1);
        EXPECT_LE(Worst(s->Kinetic(phase,cell), all.Kinetic(phase,cell), scale), 1e-14*scale);
        EXPECT_LE(Worst(s->Nuclear(phase,cell,&cell), all.Nuclear(phase,cell,&cell), scale), 1e-14*scale);
        EXPECT_LE(Worst(s->Field(phase,cell,&cell,FieldOf), all.Field(phase,cell,&cell,FieldOf), scale), 1e-14*scale);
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
    const LatticeSums made(f, {std::make_shared<const SOnly>(), nullptr}), ours(f, MakeMnD_Engine().ForLattice());
    double scale=0.0;
    EXPECT_LE(Worst(made.Overlap(PhaseOf(theGeneralK),cell), ours.Overlap(PhaseOf(theGeneralK),cell), scale), 1e-13);
    EXPECT_GT(scale, 0.1);
    EXPECT_THROW(made.Kinetic(PhaseOf(theGeneralK),cell), std::logic_error) << "an engine that returns too few integrals";

    try {made.Field(&cell,FieldOf); FAIL() << "no pseudopotential integrals, and no refusal";}
    catch (const std::logic_error& e) {EXPECT_NE(std::string(e.what()).find("lattice pseudopotential"), std::string::npos) << e.what();}
    const LatticeSums none(f, {});
    try {none.Overlap(PhaseOf(theGeneralK),cell); FAIL() << "no engine, and no refusal";}
    catch (const std::logic_error& e) {EXPECT_NE(std::string(e.what()).find("lattice one-electron"), std::string::npos) << e.what();}
}
