// File: GDMDirection.C  Unit tests of the GDM search-direction models (PR-CG, L-BFGS) on a FLAT toy tangent space.
//
// The models are block-blind: they see only a GDM_TangentSpace.  So they are tested here on the simplest space there is -- R^n
// split into blocks, a quadratic energy E(x) = 1/2 x^T A x - b^T x, identity transport -- where the right answer is known.  The
// toy's preconditioner is the floored diagonal of a DIFFERENT matrix than A when a test wants the model to be wrong, which is the
// Mn-O dimer's situation (lane A OT study, 2026-11-13): the diagonal model was ~2x too soft on one block and ~45x too stiff on
// the other.
#include <gtest/gtest.h>
import std.compat;
import qchem.SCFAccelerator.Internal.GDMDirection;
import qchem.Blaze;

using namespace qchem;
using namespace qchem::SCFAccelerators;

namespace
{
//! R^n as a direct sum of blocks (sizes \c dims); a tangent component is a (dim x 1) real matrix.  The line search is EXACT for
//! the quadratic (t* = -<g,d>/<d,Ad>) or the unit step, as the test chooses; the step is then committed.
class ToySpace : public GDM_TangentSpace
{
public:
    ToySpace(rmat_t A, rvec_t b, rvec_t pdiag, std::vector<size_t> dims, bool exactLineSearch)
        : itsA(std::move(A)), itsB(std::move(b)), itsP(std::move(pdiag)), itsDims(std::move(dims)), itsExact(exactLineSearch)
        , itsX(itsB.size(),0.0) {}
    virtual bool    Continues() const {return itsCommitted;}
    virtual Tangent Gradient() const {return Split(Grad());}
    virtual Tangent PreconditionedGradient() const {return Precondition(Gradient());}
    virtual Tangent Precondition(const Tangent& x) const
    {
        rvec_t v=Join(x); for (size_t i=0;i<v.size();i++) v[i]/=itsP[i]; return Split(v);
    }
    virtual double  ModelCurvature(const Tangent& d) const
    {
        const rvec_t v=Join(d); double c=0; for (size_t i=0;i<v.size();i++) c+=v[i]*v[i]*itsP[i]; return c;
    }
    virtual Tangent Transport(const Tangent& x) const {return x;}   // flat: the identity
    virtual Tangent LastStep() const {return Split(itsLastStep);}
    virtual Tangent OccupiedFrame() const {return Tangent(itsDims.size());}                  // flat: no frame
    virtual Tangent CarryFrom(const Tangent& x, const Tangent&) const {return x;}           // ...so a carry is the identity
    void StartAt(const rvec_t& x) {itsX=x; itsCommitted=false;}                             // a "restore" at x
    virtual void    SetDirection(const Tangent& d)
    {
        const rvec_t dv=Join(d), g=Grad();
        double t=1.0;
        if (itsExact) { const rvec_t Ad=itsA*dv; t=-blazem::dot(g,dv)/blazem::dot(dv,Ad); }
        itsLastStep=t*dv; itsX+=itsLastStep; itsCommitted=true;
        itsDirs.push_back(dv);
    }
    double GradNorm() const {return blazem::norm(Grad());}
    double Energy()   const {return 0.5*blazem::dot(itsX,itsA*itsX)-blazem::dot(itsB,itsX);}
    const std::vector<rvec_t>& Directions() const {return itsDirs;}
private:
    rvec_t Grad() const {return itsA*itsX-itsB;}
    Tangent Split(const rvec_t& v) const
    {
        Tangent t; size_t o=0;
        for (size_t d:itsDims) { rmat_t m(d,1); for (size_t i=0;i<d;i++) m(i,0)=v[o+i]; t.push_back(BlockTangent(m)); o+=d; }
        return t;
    }
    rvec_t Join(const Tangent& t) const
    {
        rvec_t v(itsB.size()); size_t o=0;
        for (size_t k=0;k<itsDims.size();k++) { const rmat_t& m=t[k].As<double>(); for (size_t i=0;i<itsDims[k];i++) v[o+i]=m(i,0); o+=itsDims[k]; }
        return v;
    }
    rmat_t itsA; rvec_t itsB, itsP; std::vector<size_t> itsDims; bool itsExact;
    rvec_t itsX, itsLastStep; bool itsCommitted=false;
    std::vector<rvec_t> itsDirs;
};

//! An SPD test matrix with a known spectrum: two coupled blocks (sizes 3 and 3) -- block 0 stiff, block 1 soft.
rmat_t TwoBlockA()
{
    const size_t n=6;
    rmat_t A(n,n,0.0);
    const double diag[n]={2.0, 1.6, 1.2, 0.004, 0.003, 0.002};
    for (size_t i=0;i<n;i++) A(i,i)=diag[i];
    // off-diagonal coupling inside and ACROSS the blocks (the minority/majority coupling), kept SPD by diagonal dominance
    A(0,1)=A(1,0)=0.3; A(1,2)=A(2,1)=0.2; A(0,3)=A(3,0)=0.001; A(4,5)=A(5,4)=0.0005; A(2,4)=A(4,2)=0.0008;
    return A;
}
rvec_t Rhs() {rvec_t b(6); for (size_t i=0;i<6;i++) b[i]=1.0+0.1*i; return b;}
//! The diagonal model the Mn-O dimer's GDM had: block 0 about 2x too SOFT (P = diag/2), block 1 floored to 0.1 (~45x too STIFF).
rvec_t WrongDiagonal() {rvec_t p(6); const double v[6]={1.0,0.8,0.6,0.1,0.1,0.1}; for (size_t i=0;i<6;i++) p[i]=v[i]; return p;}

size_t Iterate(GDM_DirectionModel& m, ToySpace& sp, size_t cap, double tol)
{
    for (size_t k=1;k<=cap;k++) { m.Step(sp); if (sp.GradNorm()<tol) return k; }
    return cap+1;
}
} //anon

// The defining property of (L-)BFGS with an exact line search on a quadratic: with memory >= n it terminates in at most n steps
// (it then IS preconditioned CG), whatever the initial inverse Hessian -- so here even with the WRONG diagonal model.
TEST(GDMDirection, LBFGSTerminatesOnAQuadraticWithAnExactLineSearch)
{
    ToySpace sp(TwoBlockA(), Rhs(), WrongDiagonal(), {3,3}, /*exact*/true);
    LBFGS m(8);
    const size_t steps=Iterate(m,sp,50,1e-9);
    EXPECT_LE(steps, 7u) << "n = 6: finite termination (one step of slack for roundoff)";
}

// THE CASE THE SEAM WAS BUILT FOR: no line search at all (t = 1 every step), the diagonal model wrong by ~2x on one block and ~45x
// on the other.  The quasi-Newton step must still converge -- the pairs learn the curvature the diagonal got wrong -- while the
// diagonal-model steepest-descent step it starts from would 2-cycle on the soft-modelled block.
TEST(GDMDirection, LBFGSUnitStepsLearnTheCurvatureTheDiagonalModelGotWrong)
{
    ToySpace sp(TwoBlockA(), Rhs(), WrongDiagonal(), {3,3}, /*exact*/false);
    LBFGS m(8);
    const size_t steps=Iterate(m,sp,200,1e-8);
    EXPECT_LE(steps, 60u) << "the quasi-Newton unit step converges on a wrongly-scaled diagonal model";
    // ...and it does not 2-cycle.  An isolated reversal is legitimate: after a run of accelerating steps the unit step overshoots
    // once and the next direction corrects it (measured: steps 17 and 27 of 43, each followed by a forward step).  A 2-CYCLE is
    // the per-block CG's pattern on the dimer: reversal after reversal, step after step.  So: no two consecutive reversals.
    const auto& D=sp.Directions();
    auto cosine=[&](size_t k){return blazem::dot(D[k],D[k-1])/(blazem::norm(D[k])*blazem::norm(D[k-1]));};
    for (size_t k=2;k<D.size();k++)
        EXPECT_FALSE(cosine(k)<-0.95 && cosine(k-1)<-0.95) << "steps " << k-1 << "," << k << ": consecutive reversals = a 2-cycle";
}

// The same quadratic under PR-CG with an exact line search also terminates (n steps) -- the baseline the refactor kept: CG
// behind the seam is still CG.
TEST(GDMDirection, PolakRibiereCGTerminatesOnAQuadraticWithAnExactLineSearch)
{
    ToySpace sp(TwoBlockA(), Rhs(), WrongDiagonal(), {3,3}, /*exact*/true);
    PolakRibiereCG m;
    EXPECT_LE(Iterate(m,sp,50,1e-9), 7u);
}

// The CG coefficient itself, by hand, after an INEXACT step.  With an exact line search on a quadratic <g1,P^-1 g0> = 0, so
// Polak-Ribiere and Fletcher-Reeves are the same formula and the termination test above cannot tell them apart: a planted error that
// dropped the Polak-Ribiere term passed every test (CleanCode D-FAST-TIER, 2026-12-27).  From x = 0 the first step is d0 = -P^-1 g0.
TEST(GDMDirection, PolakRibiereCGsSecondDirectionIsTheFormulaByHandAfterAnInexactStep)
{
    const rmat_t A=TwoBlockA();
    const rvec_t b=Rhs(), p=WrongDiagonal();
    ToySpace sp(A, b, p, {3,3}, /*exact*/false);
    PolakRibiereCG m;
    m.Step(sp);
    m.Step(sp);
    const rvec_t g0=-1.0*b, d0=sp.Directions()[0], g1=A*d0-b;
    double g0Pg0=0.0, g1Pg1=0.0, g1Pg0=0.0;
    for (size_t i=0;i<b.size();i++) { g0Pg0+=g0[i]*g0[i]/p[i]; g1Pg1+=g1[i]*g1[i]/p[i]; g1Pg0+=g1[i]*g0[i]/p[i]; }
    const double beta=(g1Pg1-g1Pg0)/g0Pg0;
    ASSERT_GT(beta, 0.0) << "the case must not restart";
    ASSERT_GT(std::fabs(g1Pg0), 0.1*g1Pg1) << "the case must tell Polak-Ribiere from Fletcher-Reeves";
    rvec_t expected(b.size());
    for (size_t i=0;i<b.size();i++) expected[i]=-g1[i]/p[i]+beta*d0[i];
    ASSERT_LT(blazem::dot(g1,expected), 0.0) << "the case must not restart";
    const rvec_t d1=sp.Directions()[1];   // the model scales the length, never the direction
    const rvec_t miss=d1/blazem::norm(d1)-expected/blazem::norm(expected);
    EXPECT_LT(blazem::norm(miss), 1e-13);
}

// With no history both models take the SAME first step (-Pg at the diagonal-model length), so an A/B between them starts
// from one iterate.
TEST(GDMDirection, BothModelsTakeTheSameFirstStep)
{
    ToySpace a(TwoBlockA(), Rhs(), WrongDiagonal(), {3,3}, false), b(TwoBlockA(), Rhs(), WrongDiagonal(), {3,3}, false);
    LBFGS l(8); PolakRibiereCG c;
    l.Step(a); c.Step(b);
    ASSERT_EQ(a.Directions().size(), 1u);
    for (size_t i=0;i<6;i++) EXPECT_DOUBLE_EQ(a.Directions()[0][i], b.Directions()[0][i]);
}

// The CURVATURE CONDITION: on a direction of negative curvature <s,y> < 0, and storing that pair would make the inverse-Hessian
// model indefinite.  It must be skipped.
TEST(GDMDirection, LBFGSSkipsAPairWithNegativeCurvature)
{
    rmat_t A(2,2,0.0); A(0,0)=-1.0; A(1,1)=1.0;   // a saddle
    rvec_t b(2); b[0]=1.0; b[1]=1.0;
    rvec_t p(2); p[0]=1.0; p[1]=1.0;
    ToySpace sp(A,b,p,{2},false);
    LBFGS m(4);
    m.Step(sp); m.Step(sp);
    // the first step moved along both coordinates: <s,y> = s0^2 (-1) + s1^2 (1) = 0 for this symmetric start -> not stored
    EXPECT_EQ(m.Pairs(), 0u) << "a pair with <s,y> <= 0 must not enter the history";
}

// Reset drops the history: the next step is the first step again.
TEST(GDMDirection, ResetDropsTheHistory)
{
    ToySpace sp(TwoBlockA(), Rhs(), WrongDiagonal(), {3,3}, false);
    LBFGS m(8);
    m.Step(sp); m.Step(sp); m.Step(sp);
    EXPECT_GT(m.Pairs(), 0u);
    m.Reset();
    EXPECT_EQ(m.Pairs(), 0u);
}

// A model is BLOCK-BLIND: the partition is the space's.  On a block-DIAGONAL quadratic, one L-BFGS over the joint space and two
// over one-block spaces must both converge (to the same minimizer).
TEST(GDMDirection, TheModelIsBlockBlindJointAndPerBlockBothConverge)
{
    rmat_t A=TwoBlockA();
    A(0,3)=A(3,0)=0.0; A(2,4)=A(4,2)=0.0;   // decouple the blocks
    ToySpace joint(A, Rhs(), WrongDiagonal(), {3,3}, true);
    LBFGS lj(8);
    EXPECT_LE(Iterate(lj,joint,50,1e-9), 7u);
    // per block: two independent spaces, each a 3x3 sub-problem
    for (size_t blk=0;blk<2;blk++)
    {
        rmat_t Ab(3,3); rvec_t bb(3), pb(3);
        const rvec_t b=Rhs(), p=WrongDiagonal();
        for (size_t i=0;i<3;i++) { bb[i]=b[3*blk+i]; pb[i]=p[3*blk+i]; for (size_t j=0;j<3;j++) Ab(i,j)=A(3*blk+i,3*blk+j); }
        ToySpace one(Ab,bb,pb,{3},true);
        LBFGS lb(8);
        EXPECT_LE(Iterate(lb,one,50,1e-9), 4u) << "block " << blk;
    }
}

// A stage that starts EXACTLY at the answer (b = 0, x = 0: g = 0) gives PR-CG a previous <g,Pg> of zero, and its next beta was
// 0/0 = NaN -- a NaN direction from a converged state (the beta-denominator note of lane A's seam commit).  Guarded, beta restarts
// at 0 and every direction stays finite.
TEST(GDMDirection, PolakRibiereCGStaysFiniteFromAZeroGradient)
{
    rvec_t zero(6,0.0);
    ToySpace sp(TwoBlockA(), zero, WrongDiagonal(), {3,3}, /*exact*/false);
    PolakRibiereCG m;
    for (int k=0;k<3;k++) m.Step(sp);
    for (const rvec_t& d : sp.Directions()) for (size_t i=0;i<d.size();i++) EXPECT_TRUE(std::isfinite(d[i])) << "a NaN/inf direction from g = 0";
    EXPECT_EQ(sp.GradNorm(), 0.0) << "nothing to move: the iterate stays at the answer";
}

// A SAVED HISTORY (OpenWork [G7], user ruling 2026-12-23): a model that adopts the pairs another run learned starts with that curvature.
// The toy "restore": a second space started where the first left off (half-way to the answer), on the wrongly scaled diagonal model and
// unit steps.  With the adopted pairs it converges in fewer steps than a fresh model; its first step forms no new pair.
TEST(GDMDirection, AnLBFGSThatAdoptsASavedHistoryStartsWithItsCurvature)
{
    ToySpace first(TwoBlockA(), Rhs(), WrongDiagonal(), {3,3}, /*exact*/false);
    LBFGS producer(8);
    for (int k=0;k<12;k++) producer.Step(first);
    const auto h=producer.MakeHistory();
    ASSERT_TRUE(h) << "twelve unit steps stored pairs";
    EXPECT_EQ(h->s.size(), producer.Pairs());
    const rvec_t restart=[&]{ rvec_t x(6); for (size_t i=0;i<6;i++) x[i]=0.0; return x; }();   // the restore starts afresh at 0
    auto stepsFrom=[&](bool adopt)
    {
        ToySpace sp(TwoBlockA(), Rhs(), WrongDiagonal(), {3,3}, /*exact*/false);
        sp.StartAt(restart);
        LBFGS m(8);
        if (adopt) EXPECT_TRUE(m.Adopt(*h));
        return Iterate(m,sp,200,1e-8);
    };
    const size_t fresh=stepsFrom(false), adopted=stepsFrom(true);
    EXPECT_LT(adopted, fresh) << "the adopted pairs hold the curvature the diagonal model got wrong";
    PolakRibiereCG cg;
    EXPECT_FALSE(cg.MakeHistory()) << "PR-CG keeps no curvature to save";
    EXPECT_FALSE(cg.Adopt(*h)) << "...nor takes one";
}

// THE CARRY (CarryToFrame): a restore's frame is the saved frame rotated within the same occupied span, Ynew = Yold U, so a tangent is
// relabelled, X U, exactly; and what it returns lies in the new frame's virtual space.  Real and complex.
template <class T> static void ExpectCarryRelabelsTheFrame()
{
    const size_t n=7, no=3;
    auto rnd=[k=0.37](size_t r, size_t c) mutable { mat_t<T> m(r,c); for (size_t i=0;i<r;i++) for (size_t j=0;j<c;j++)
        { k=std::fmod(k*7.13+0.29,1.0); if constexpr (std::is_same_v<T,double>) m(i,j)=k-0.5; else m(i,j)=T(k-0.5, std::fmod(k*3.7,1.0)-0.5); }
        return m; };
    auto orthonormal=[](mat_t<T> A)   // Gram-Schmidt on the columns
    {
        for (size_t j=0;j<A.columns();j++)
        {
            for (size_t i=0;i<j;i++) { const T c=blazem::dot(blazem::conj(blazem::column(A,i)), blazem::column(A,j)); blazem::column(A,j)-=c*blazem::column(A,i); }
            const double nn=std::sqrt(std::real(blazem::dot(blazem::conj(blazem::column(A,j)), blazem::column(A,j))));
            blazem::column(A,j)/=nn;
        }
        return A;
    };
    const mat_t<T> Yold=orthonormal(rnd(n,no));
    const mat_t<T> U=orthonormal(rnd(no,no));
    const mat_t<T> Ynew=Yold*U;
    mat_t<T> X=rnd(n,no);
    X-=Yold*mat_t<T>(blazem::ctrans(Yold)*X);   // a tangent at Yold: orthogonal to its occupied span
    const mat_t<T> carried=CarryToFrame<T>(X, Yold, Ynew);
    const mat_t<T> expect=X*U;
    double err=0.0, leak=0.0;
    for (size_t i=0;i<n;i++) for (size_t j=0;j<no;j++) err=std::max(err, std::abs(carried(i,j)-expect(i,j)));
    const mat_t<T> overlap=blazem::ctrans(Ynew)*carried;
    for (size_t i=0;i<no;i++) for (size_t j=0;j<no;j++) leak=std::max(leak, std::abs(overlap(i,j)));
    EXPECT_LT(err, 1e-13) << "a rotated frame relabels the tangent's columns exactly";
    EXPECT_LT(leak, 1e-13) << "the carried tangent lies in the new frame's virtual space";
}
TEST(GDMDirection, ACarryToARotatedFrameRelabelsTheTangent_Real)    { ExpectCarryRelabelsTheFrame<double>(); }
TEST(GDMDirection, ACarryToARotatedFrameRelabelsTheTangent_Complex) { ExpectCarryRelabelsTheFrame<dcmplx>(); }
