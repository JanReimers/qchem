// File: GDMDirection.C  The GDM direction models (PR-CG, L-BFGS) and the tangent algebra they use.
module qchem.SCFAccelerator.Internal.GDMDirection;
import std.compat;
import qchem.Blaze;

namespace qchem::SCFAccelerators
{

//=== BlockTangent / Tangent algebra =========================================================================================
double Dot(const BlockTangent& a, const BlockTangent& b)
{
    if (a.isComplex!=b.isComplex) throw std::logic_error("GDM tangent Dot: a real and a complex block tangent");
    if (a.isComplex)
    {
        if (a.cplx.rows()==0 && b.cplx.rows()==0) return 0.0;   // a passive block
        return std::real(blazem::sum(Schur(blazem::conj(a.cplx), b.cplx)));
    }
    if (a.real.rows()==0 && b.real.rows()==0) return 0.0;
    return blazem::sum(Schur(a.real, b.real));
}
void Axpy(BlockTangent& y, double a, const BlockTangent& x)
{
    if (y.isComplex!=x.isComplex)
    {
        // An empty y (default-constructed) takes x's realization; a populated mismatch is a broken invariant.
        if ((y.isComplex ? y.cplx.rows() : y.real.rows())!=0) throw std::logic_error("GDM tangent Axpy: a real and a complex block tangent");
        y.isComplex=x.isComplex;
    }
    if (x.isComplex)
    {
        if (x.cplx.rows()==0) return;
        if (y.cplx.rows()==0) { y.cplx = a*x.cplx; return; }
        y.cplx += a*x.cplx;
    }
    else
    {
        if (x.real.rows()==0) return;
        if (y.real.rows()==0) { y.real = a*x.real; return; }
        y.real += a*x.real;
    }
}
Tangent Scaled(const Tangent& x, double a)
{
    Tangent r(x.size());
    for (size_t b=0;b<x.size();b++) Axpy(r[b],a,x[b]);
    return r;
}
Tangent Negated(const Tangent& x) {return Scaled(x,-1.0);}

double GDM_TangentSpace::Dot(const Tangent& a, const Tangent& b) const
{
    if (a.size()!=b.size()) throw std::logic_error("GDM tangent Dot: tangents of different spaces");
    double s=0.0;
    for (size_t k=0;k<a.size();k++) s += qchem::SCFAccelerators::Dot(a[k],b[k]);
    return s;
}
void GDM_TangentSpace::Axpy(Tangent& y, double a, const Tangent& x) const
{
    if (y.size()!=x.size()) throw std::logic_error("GDM tangent Axpy: tangents of different spaces");
    for (size_t k=0;k<x.size();k++) qchem::SCFAccelerators::Axpy(y[k],a,x[k]);
}

//=== The diagonal-model step shared by both models ==========================================================================
// Scale d by the diagonal quadratic model's step t* = -<g,d>/<d,P^-1 d>; a non-positive t* restarts as -Pg at t = 1 (exactly
// GDM's step length rule before the seam).  Returns the scaled direction; d may be replaced by -Pg.
static Tangent ModelScaled(const GDM_TangentSpace& sp, const Tangent& G, const Tangent& PG, Tangent& D)
{
    const double gd=sp.Dot(G,D), dHd=sp.ModelCurvature(D);
    double t = (dHd>0.0) ? -gd/dHd : 1.0;
    if (t<=0.0) { D=Negated(PG); t=1.0; }
    return Scaled(D,t);
}

//=== Polak-Ribiere CG =======================================================================================================
void PolakRibiereCG::Step(GDM_TangentSpace& sp)
{
    const Tangent G =sp.Gradient();
    const Tangent PG=sp.PreconditionedGradient();
    const double denom=sp.Dot(G,PG);
    Tangent D;
    if (itsHave && sp.Continues())
    {
        const Tangent PGt=sp.Transport(itsPG);
        const Tangent Dt =sp.Transport(itsD);
        // PR+ restarts (beta = 0) when beta is negative, AND when the previous <g,Pg> cannot be divided by: zero (a step taken
        // exactly at the answer gave 0/0 = NaN, a NaN direction from a converged state) or non-positive (P is SPD, so only
        // roundoff on a vanishing g reaches it).  A non-finite quotient restarts too.
        double beta = (itsDenom>0.0) ? (sp.Dot(G,PG) - sp.Dot(G,PGt))/itsDenom : 0.0;
        if (!(beta>0.0) || !std::isfinite(beta)) beta=0.0;
        D=Negated(PG);
        sp.Axpy(D,beta,Dt);
        if (sp.Dot(G,D) >= 0.0) D=Negated(PG);   // not a descent direction: restart
    }
    else
        D=Negated(PG);
    const Tangent step=ModelScaled(sp,G,PG,D);
    itsPG=PG; itsD=D; itsDenom=denom; itsHave=true;
    sp.SetDirection(step);
}

//=== L-BFGS =================================================================================================================
LBFGS::LBFGS(size_t depth) : itsDepth(depth)
{
    if (depth==0) throw std::invalid_argument("LBFGS: a history depth of 0 is steepest descent -- state PolakRibiereCG or depth >= 1");
}
void LBFGS::Reset() {itsHave=false; itsS.clear(); itsY.clear(); itsRho.clear();}
std::string LBFGS::Name() const {return "L-BFGS("+std::to_string(itsDepth)+")";}

std::optional<GDM_DirectionModel::History> LBFGS::MakeHistory() const
{
    if (itsS.empty()) return std::nullopt;
    return History{std::vector<double>(itsRho.begin(), itsRho.end()), std::vector<Tangent>(itsS.begin(), itsS.end()),
                   std::vector<Tangent>(itsY.begin(), itsY.end()), itsFrame};
}
bool LBFGS::Adopt(History h)
{
    if (h.rho.size()!=h.s.size() || h.s.size()!=h.y.size())
        throw std::invalid_argument("LBFGS::Adopt: a history whose rho, s and y counts differ");
    Reset();
    itsAdopted=std::move(h);
    return true;
}

void LBFGS::Step(GDM_TangentSpace& sp)
{
    const Tangent G =sp.Gradient();
    const Tangent PG=sp.PreconditionedGradient();
    // A SAVED HISTORY (Adopt): the first step of this run carries it onto this point's frame, keeping at most the depth's newest pairs,
    // and forms no new pair here (no step connects the saving run's last point to this one).
    bool carried=false;
    if (!itsHave && itsAdopted)
    {
        History h=std::move(*itsAdopted);
        itsAdopted.reset();
        const size_t m=h.s.size(), from=m>itsDepth ? m-itsDepth : 0;
        for (size_t k=from;k<m;k++)   // rho again on the carried pair, under the same curvature condition a new pair meets
        {
            Tangent cs=sp.CarryFrom(h.s[k], h.frame), cy=sp.CarryFrom(h.y[k], h.frame);
            const double sy=sp.Dot(cs,cy);
            if (!(sy > 1e-12*std::sqrt(sp.Dot(cs,cs)*sp.Dot(cy,cy)))) continue;
            itsS.push_back(std::move(cs)); itsY.push_back(std::move(cy)); itsRho.push_back(1.0/sy);
        }
        carried=!itsS.empty();
    }
    if (carried) {}
    else if (itsHave && sp.Continues())
    {
        // Carry the stored pairs here, then add the newest: s = the committed step, y = g - T(g_prev).
        for (auto& s:itsS) s=sp.Transport(s);
        for (auto& y:itsY) y=sp.Transport(y);
        Tangent s=sp.LastStep();
        Tangent y=G;
        sp.Axpy(y,-1.0,sp.Transport(itsGprev));
        const double sy=sp.Dot(s,y);
        // The curvature condition: only a pair with <s,y> > 0 keeps the inverse-Hessian model positive definite.  The scale
        // guard keeps a pair whose <s,y> is roundoff (a step along which the gradient did not measurably change) out too.
        if (sy > 1e-12*std::sqrt(sp.Dot(s,s)*sp.Dot(y,y)))
        {
            itsS.push_back(std::move(s)); itsY.push_back(std::move(y)); itsRho.push_back(1.0/sy);
            if (itsS.size()>itsDepth) { itsS.pop_front(); itsY.pop_front(); itsRho.pop_front(); }
        }
    }
    else
        Reset();
    itsGprev=G; itsHave=true;
    itsFrame=sp.OccupiedFrame();   // where the pairs now live (MakeHistory)

    if (itsS.empty())   // no curvature learned yet: the diagonal-model steepest-descent step (= PR-CG's first step)
    {
        Tangent D=Negated(PG);
        sp.SetDirection(ModelScaled(sp,G,PG,D));
        return;
    }
    // The two-loop recursion, H0 = gamma P.
    const size_t m=itsS.size();
    std::vector<double> alpha(m);
    Tangent q=G;
    for (size_t k=m;k-- >0;)
    {
        alpha[k]=itsRho[k]*sp.Dot(itsS[k],q);
        sp.Axpy(q,-alpha[k],itsY[k]);
    }
    const Tangent Py=sp.Precondition(itsY.back());
    const double yPy=sp.Dot(itsY.back(),Py);
    const double gamma = (yPy>0.0) ? 1.0/(itsRho.back()*yPy) : 1.0;
    Tangent r=Scaled(sp.Precondition(q),gamma);
    for (size_t k=0;k<m;k++)
    {
        const double beta=itsRho[k]*sp.Dot(itsY[k],r);
        sp.Axpy(r,alpha[k]-beta,itsS[k]);
    }
    Tangent D=Negated(r);
    if (sp.Dot(G,D) >= 0.0)   // the model lost positive definiteness (transport, a non-convex patch): restart
    {
        Reset(); itsGprev=G; itsHave=true;
        D=Negated(PG);
        sp.SetDirection(ModelScaled(sp,G,PG,D));
        return;
    }
    sp.SetDirection(D);       // t = 1 is the quasi-Newton step
}

} //namespace
