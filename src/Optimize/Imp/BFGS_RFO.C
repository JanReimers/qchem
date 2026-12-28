// File: Optimize/Imp/BFGS_RFO.C  BFGS + the RFO step (the interface unit gives the formulas).
module qchem.Optimize.BFGS_RFO;
import std.compat;
import qchem.Blaze;

namespace qchem::Optimize
{

namespace
{
//! An orthonormal basis (the columns) of the step space at q: the eigenvectors of the projector with eigenvalue ~ 1.
rmat_t StepBasis(const Projected* P, const rvec_t& q)
{
    const size_t n=q.size();
    if (!P) { rmat_t B(n, n, 0.0); for (size_t i=0;i<n;++i) B(i,i)=1.0; return B; }
    rhmat_t M(n);
    for (size_t j=0;j<n;++j)
    {
        rvec_t e(n, 0.0); e[j]=1.0;
        const rvec_t c=P->Project(q, e);
        for (size_t i=0;i<=j;++i) M(i,j)=c[i];   // P = Pᵀ (an orthogonal projector): the upper triangle carries it
    }
    rvec_t w; rmat_t U;
    blazem::eigen(M, w, U);
    size_t m=0; for (double x : w) if (x>0.5) ++m;
    rmat_t B(n, m);
    size_t k=0;
    for (size_t j=0;j<n;++j) if (w[j]>0.5) { for (size_t i=0;i<n;++i) B(i,k)=U(i,j); ++k; }
    return B;
}
}

BFGS_RFO::BFGS_RFO() : BFGS_RFO(Options{}) {}

BFGS_RFO::BFGS_RFO(const Options& options) : TrustStepper(options.trust), itsInitialCurvature(options.initialCurvature)
{
    if (!(itsInitialCurvature>0.0)) throw std::invalid_argument("BFGS_RFO: the initial curvature must be > 0");
}

void BFGS_RFO::Begin(const Cost& cost, const rvec_t& q)
{
    const size_t n=q.size();
    itsH=rmat_t(n, n, 0.0);
    const std::optional<CarriedCurvature> seed=std::exchange(itsSeed, std::nullopt);   // one seed serves one run
    itsSeeded = seed && seed->curvature.rows()==n && seed->curvature.columns()==n;
    if (itsSeeded)
    {
        itsH=0.5*(seed->curvature+blazem::trans(seed->curvature));
        if (seed->trustRadius>0.0) Trust().ResetTo(seed->trustRadius);
    }
    else if (const auto* M=dynamic_cast<const ModelHessian*>(&cost))
    {
        for (size_t j=0;j<n;++j) { rvec_t e(n, 0.0); e[j]=1.0; const rvec_t c=M->ApplyH0(q, e); for (size_t i=0;i<n;++i) itsH(i,j)=c[i]; }
        itsH=0.5*(itsH+blazem::trans(itsH));
    }
    else
        for (size_t i=0;i<n;++i) itsH(i,i)=itsInitialCurvature;
}

CarriedCurvature BFGS_RFO::Carried() const {return itsSeed ? *itsSeed : CarriedCurvature{itsH, Trust().Radius()};}

TrustStepper::Step BFGS_RFO::Move(const rvec_t& q, const rvec_t& g, double radius)
{
    const rmat_t B=StepBasis(StepSpace(), q);
    const size_t m=B.columns();
    if (m==0) return {};   // nothing may move
    const rmat_t Hr=blazem::trans(B)*itsH*B;
    const rvec_t gr=blazem::trans(B)*g;
    rhmat_t A(m+1);
    for (size_t i=0;i<m;++i) { for (size_t j=i;j<m;++j) A(i,j)=0.5*(Hr(i,j)+Hr(j,i)); A(i,m)=gr[i]; }
    A(m,m)=0.0;
    rvec_t w; rmat_t V;
    blazem::eigen(A, w, V);
    rvec_t sr(m);
    if (std::fabs(V(m,0))>1e-12) for (size_t i=0;i<m;++i) sr[i]=V(i,0)/V(m,0);
    else                         sr=-gr;   // the RFO's degenerate case: fall back on steepest descent, which the radius then caps
    Step step;
    if (const double l=blazem::norm(sr); l>radius) { sr*=radius/l; step.limited=true; }
    step.s=Project(q, rvec_t(B*sr));
    step.predicted=blazem::dot(g, step.s)+0.5*blazem::dot(step.s, rvec_t(itsH*step.s));
    return step;
}

void BFGS_RFO::Learn(const rvec_t& s, const rvec_t& y, double sy)
{
    const rvec_t Hs=itsH*s;
    const double sHs=blazem::dot(s, Hs);
    itsH+=(y*blazem::trans(y))/sy;
    if (sHs>0.0) itsH-=(Hs*blazem::trans(Hs))/sHs;
}

} // namespace qchem::Optimize
