// File: Optimize/Imp/L_BFGS.C  Limited-memory BFGS (the interface unit says what it does).
module qchem.Optimize.L_BFGS;
import std.compat;
import qchem.Blaze;

namespace qchem::Optimize
{

L_BFGS::L_BFGS() : L_BFGS(Options{}) {}

L_BFGS::L_BFGS(const Options& options) : TrustStepper(options.trust), itsInitialCurvature(options.initialCurvature), itsMemory(options.memory)
{
    if (!(itsInitialCurvature>0.0)) throw std::invalid_argument("L_BFGS: the initial curvature must be > 0");
    if (itsMemory==0)               throw std::invalid_argument("L_BFGS: the memory must be > 0");
}

void L_BFGS::Begin(const Cost&, const rvec_t&) { itsS.clear(); itsY.clear(); }

rvec_t L_BFGS::InverseHessianTimes(const rvec_t& g) const
{
    const size_t m=itsS.size();
    std::vector<double> alpha(m), rho(m);
    rvec_t r=g;
    for (size_t k=m;k-->0;)
    {
        rho[k]=1.0/blazem::dot(itsY[k], itsS[k]);
        alpha[k]=rho[k]*blazem::dot(itsS[k], r);
        r-=alpha[k]*itsY[k];
    }
    const double gamma = m ? blazem::dot(itsS[m-1], itsY[m-1])/blazem::dot(itsY[m-1], itsY[m-1]) : 1.0/itsInitialCurvature;
    r*=gamma;
    for (size_t k=0;k<m;++k)
    {
        const double beta=rho[k]*blazem::dot(itsY[k], r);
        r+=(alpha[k]-beta)*itsS[k];
    }
    return r;
}

TrustStepper::Step L_BFGS::Move(const rvec_t& q, const rvec_t& g, double radius)
{
    rvec_t d=Project(q, rvec_t(-InverseHessianTimes(g)));
    double gd=blazem::dot(g, d);
    if (!(gd<0.0))   // not a descent direction (a pair that broke positive definiteness): forget the memory, steepest descent
    {
        itsS.clear(); itsY.clear();
        d=Project(q, rvec_t(-g/itsInitialCurvature));
        gd=blazem::dot(g, d);
    }
    const double l=blazem::norm(d);
    if (!(l>0.0)) return {};   // nothing may move, or nothing to move for
    const bool   limited = l>radius;
    const double a       = limited ? radius/l : 1.0;
    // The quadratic model with B = H⁻¹ along d = −H g: m(a d) = a gᵀd + ½ a² dᵀBd = (a − a²/2) gᵀd.
    return {rvec_t(a*d), (a-0.5*a*a)*gd, limited};
}

void L_BFGS::Learn(const rvec_t& s, const rvec_t& y, double)
{
    itsS.push_back(s); itsY.push_back(y);
    if (itsS.size()>itsMemory) { itsS.pop_front(); itsY.pop_front(); }
}

} // namespace qchem::Optimize
